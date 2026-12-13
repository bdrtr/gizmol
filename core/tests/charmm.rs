//! CHARMM's and NAMD's files, as psfgen, ParmEd and OpenMM made them (`tests/data/charmm/`, see its
//! README): the PSF, written three ways, read over the PDB file psfgen wrote with it, over NAMD's
//! binary coordinates and over a run.

use std::path::{Path, PathBuf};

use gizmol_core::formats::read_over;
use gizmol_core::polymer::Polymer;
use gizmol_core::select::Selection;
use gizmol_core::{bonds, Element, Trajectory};

fn file(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/charmm")
        .join(name)
}

fn over(topology: &str, runs: &[&str]) -> Trajectory {
    let runs: Vec<PathBuf> = runs.iter().map(|run| file(run)).collect();
    read_over(&file(topology), &runs).unwrap_or_else(|e| panic!("{e}"))
}

/// Each atom's CHARMM type, as the PSF lists it.
fn types(psf: &str) -> Vec<String> {
    let bytes = std::fs::read(file(psf)).expect("the PSF");
    let mut text = String::new();
    std::io::Read::read_to_string(&mut flate2::read::GzDecoder::new(&bytes[..]), &mut text)
        .expect("gzipped");
    let mut lines = text.lines().skip_while(|l| !l.contains("!NATOM"));
    let count: usize = lines
        .next()
        .expect("its atoms")
        .split_whitespace()
        .next()
        .expect("a count")
        .parse()
        .expect("a count");
    lines
        .take(count)
        .map(|l| l.split_whitespace().nth(5).expect("a type").to_string())
        .collect()
}

/// The element CHARMM36's type of an atom says: its first letter's, but for its ions'.
fn of_type(kind: &str) -> Element {
    let symbol = match kind {
        "SOD" => "Na",
        "CLA" => "Cl",
        _ => &kind[..1],
    };
    Element::parse(symbol).expect("an element")
}

fn most_apart(a: &[[f64; 3]], b: &[[f64; 3]]) -> f64 {
    let off = a
        .iter()
        .zip(b)
        .flat_map(|(p, q)| (0..3).map(move |i| (p[i] - q[i]).abs()));
    off.fold(0.0, f64::max)
}

#[test]
fn a_psf_says_who_the_atoms_are_and_a_pdb_after_it_where() {
    let system = over("trp-cage.psf.gz", &["trp-cage.pdb.gz"]);
    assert_eq!(system.elements.len(), 2790);
    let typed: Vec<Element> = types("trp-cage.psf.gz")
        .iter()
        .map(|t| of_type(t))
        .collect();
    assert_eq!(system.elements, typed);
    // Its segments are its chains: the protein, 827 waters and 5 ions.
    let chain = |name: &str| {
        system
            .labels
            .iter()
            .filter(|l| l.chain.as_str() == name)
            .count()
    };
    assert_eq!((chain("PROA"), chain("W"), chain("I")), (304, 3 * 827, 5));
    assert_eq!(system.labels[1].to_string(), "HT1 ASN 1 PROA");
    let polymer = Polymer::of(&system);
    let water = Selection::parse("chain W").expect("a selection");
    let selected = water.atoms(&system, &polymer, 0).expect("selected");
    assert_eq!(selected.iter().filter(|&&s| s).count(), 3 * 827);
    // Where the PDB file says, and who.
    let written = gizmol_core::read(&file("trp-cage.pdb.gz")).unwrap_or_else(|e| panic!("{e}"));
    for (ours, theirs) in system.labels.iter().zip(&written.labels) {
        assert_eq!(
            (&ours.name, &ours.residue, &ours.number),
            (&theirs.name, &theirs.residue, &theirs.number)
        );
    }
    assert_eq!(
        system.frames.first().positions,
        written.frames.first().positions
    );
    assert!(system.states_bonds);
    assert_eq!(system.frames.count(), 1);
}

#[test]
fn its_bonds_are_those_its_atoms_distances_show_but_a_water_s_hydrogens() {
    let run = over("trp-cage.psf.gz", &["trp-cage.dcd"]);
    // Every bond the PSF lists, 2791, but the waters' between their hydrogens.
    assert_eq!(run.bonds.len(), 2791 - 827);
    let alone = Trajectory::single("", run.elements.clone(), run.frames.at(0).positions.clone());
    // (but for an ion to the waters about it: with no box, distances show those too)
    let is_ion = |i: u32| run.labels[i as usize].chain.as_str() == "I";
    let mut found = bonds::of(&alone);
    found.retain(|&(i, j)| !is_ion(i) && !is_ion(j));
    assert_eq!(found, run.bonds);
}

#[test]
fn a_psf_is_read_the_same_whoever_wrote_it() {
    let psfgen = over("trp-cage.psf.gz", &["trp-cage.coor"]);
    for other in ["trp-cage-charmm.psf.gz", "trp-cage-parmed.psf.gz"] {
        let read = over(other, &["trp-cage.coor"]);
        assert_eq!(read.elements, psfgen.elements, "{other}");
        assert_eq!(read.labels, psfgen.labels, "{other}");
        assert_eq!(read.charges, psfgen.charges, "{other}");
        assert_eq!(read.bonds, psfgen.bonds, "{other}");
    }
    let charge: f32 = psfgen.charges.iter().sum();
    assert!(
        charge.abs() < 1e-3,
        "the system is neutral, its ions with it: {charge}"
    );
}

#[test]
fn namd_s_coordinates_are_where_the_pdb_file_says() {
    let coordinates = over("trp-cage.psf.gz", &["trp-cage.coor"]);
    let pdb = over("trp-cage.psf.gz", &["trp-cage.pdb.gz"]);
    let apart = most_apart(
        &coordinates.frames.first().positions,
        &pdb.frames.first().positions,
    );
    assert!(apart <= 0.000_51, "{apart} Å");
}

#[test]
fn a_run_opens_over_its_psf_bonded_as_it_says() {
    let run = over("trp-cage.psf.gz", &["trp-cage.pdb.gz", "trp-cage.dcd"]);
    assert_eq!(run.frames.count(), 1 + 5);
    for k in 1..6 {
        let frame = run.frames.at(k);
        assert!(
            (frame.time.expect("a time") - k as f64).abs() < 1e-3,
            "frame {k}"
        );
        // A rhombic dodecahedron, as OpenMM's water was laid in.
        let (sides, angles) = frame.cell.expect("a box").sides();
        assert!(sides.iter().all(|s| (s - 35.580).abs() < 0.01), "{sides:?}");
        for (angle, wanted) in angles.iter().zip([60.0, 60.0, 90.0]) {
            assert!((angle - wanted).abs() < 0.01, "{angles:?}");
        }
        // The atoms are the PSF's, in its order: each bond as long as a bond.
        let p = &frame.positions;
        let longest = run.bonds.iter().map(|&(i, j)| {
            let (a, b) = (p[i as usize], p[j as usize]);
            (0..3).map(|c| (a[c] - b[c]).powi(2)).sum::<f64>().sqrt()
        });
        let longest = longest.fold(0.0, f64::max);
        assert!(longest < 1.9, "frame {k}: a bond of {longest} Å");
    }
}

#[test]
fn a_structure_of_other_atoms_is_no_psf_s_places() {
    let runs = [Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/1crn.pdb")];
    let refused = read_over(&file("trp-cage.psf.gz"), &runs)
        .expect_err("refused")
        .to_string();
    assert!(
        refused.contains("1crn.pdb (PDB): it is of 327 atoms"),
        "{refused}"
    );
    assert!(refused.ends_with("of 2790"), "{refused}");
}
