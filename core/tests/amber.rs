//! Amber's files, as AmberTools made them (`tests/data/amber/`, see its README): its topology, read with
//! each kind of its coordinates, and the run against what cpptraj writes of it.

use std::path::{Path, PathBuf};

use gizmol_core::formats::{read, read_over, ReadError};
use gizmol_core::{Element, Trajectory};

fn file(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/amber")
        .join(name)
}

fn over(topology: &str, runs: &[&str]) -> Result<Trajectory, ReadError> {
    let runs: Vec<PathBuf> = runs.iter().map(|run| file(run)).collect();
    read_over(&file(topology), &runs)
}

fn read_over_or_panic(topology: &str, runs: &[&str]) -> Trajectory {
    over(topology, runs).unwrap_or_else(|e| panic!("{e}"))
}

fn length(v: [f64; 3]) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}

fn angle(a: [f64; 3], b: [f64; 3]) -> f64 {
    let dot: f64 = a.iter().zip(b).map(|(x, y)| x * y).sum();
    (dot / length(a) / length(b)).acos().to_degrees()
}

#[test]
fn the_run_is_where_cpptraj_says_it_is() {
    let run = read_over_or_panic("peptide.parm7", &["md.nc"]);
    let written = read(&file("md.pdb.gz")).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(run.elements.len(), 1360);
    assert_eq!((run.frames.count(), written.frames.count()), (5, 5));
    // Who the atoms are, as cpptraj has it from the same topology.
    assert_eq!(run.elements, written.elements);
    for (ours, theirs) in run.labels.iter().zip(&written.labels) {
        assert_eq!(
            (&ours.name, &ours.residue, &ours.number),
            (&theirs.name, &theirs.residue, &theirs.number)
        );
    }
    assert_eq!(run.labels[56].to_string(), "Na+ Na+ 6");
    // Where they are, to the three decimals a PDB file has.
    for k in 0..5 {
        let (ours, theirs) = (run.frames.at(k), written.frames.at(k));
        let off = ours
            .positions
            .iter()
            .zip(&theirs.positions)
            .flat_map(|(a, b)| (0..3).map(move |i| (a[i] - b[i]).abs()));
        let most = off.fold(0.0, f64::max);
        assert!(most <= 0.000_51, "frame {}: {most} Å off", k + 1);
        assert!((ours.time.expect("a time") - 0.1 * (k + 1) as f64).abs() < 1e-4);
        // A truncated octahedron, as CRYST1 says: 28.639 28.639 28.639 109.47 109.47 109.47.
        let [a, b, c] = ours.cell.expect("a box").edges;
        for edge in [a, b, c] {
            assert!((length(edge) - 28.639).abs() < 0.001);
        }
        for (x, y) in [(b, c), (a, c), (a, b)] {
            assert!((angle(x, y) - 109.47).abs() < 0.01);
        }
    }
}

#[test]
fn the_topology_says_who_is_bonded_and_charged() {
    let run = read_over_or_panic("peptide.parm7", &["md.nc"]);
    assert!(run.states_bonds);
    // All its bonds but the 434 waters' between their hydrogens.
    assert_eq!(run.bonds.len(), 1331 + 26 - 434);
    let is_hydrogen = |i: u32| run.elements[i as usize] == Element::H;
    assert!(!run
        .bonds
        .iter()
        .any(|&(i, j)| is_hydrogen(i) && is_hydrogen(j)));
    let atom = |name: &str, number: &str| {
        run.labels
            .iter()
            .position(|l| l.name == name && l.number == number)
            .expect("there")
    };
    let peptide = (atom("C", "1"), atom("N", "2"));
    assert!(run.bonds.contains(&(peptide.0 as u32, peptide.1 as u32)));
    // Lysine's +1, aspartate's -1, the ions'.
    assert!(run.charges.iter().map(|&q| f64::from(q)).sum::<f64>().abs() < 1e-3);
    assert!((run.charges[56] - 1.0).abs() < 1e-6);
}

#[test]
fn every_kind_of_coordinates() {
    // tleap's restart, text with a box and no time; sander's, the same with its time; NetCDF's.
    for restart in ["peptide.rst7", "min.rst7", "md.ncrst"] {
        let run = read_over_or_panic("peptide.parm7", &[restart]);
        assert_eq!(run.frames.count(), 1, "{restart}");
        assert!(run.frames.first().cell.is_some(), "{restart}");
    }
    // The restart is where the run's last frame is, to a float's precision.
    let last = read_over_or_panic("peptide.parm7", &["md.nc"]).frames.at(4);
    let restart = read_over_or_panic("peptide.parm7", &["md.ncrst"])
        .frames
        .first();
    let off = last
        .positions
        .iter()
        .zip(&restart.positions)
        .map(|(a, b)| length([0, 1, 2].map(|i| a[i] - b[i])));
    assert!(off.fold(0.0, f64::max) < 1e-4);
    // The parts of a run, in their order.
    assert_eq!(
        read_over_or_panic("peptide.parm7", &["min.rst7", "md.nc"])
            .frames
            .count(),
        6
    );
    // The peptide alone, in no box: a chain, so one bond fewer than atoms.
    let alone = read_over_or_panic("alone.parm7", &["alone.rst7"]);
    assert_eq!((alone.elements.len(), alone.bonds.len()), (56, 55));
    assert!(alone.frames.first().cell.is_none());
}

#[test]
fn a_topology_alone_or_with_another_s_frames_is_refused() {
    let alone = read(&file("peptide.parm7")).expect_err("refused");
    assert!(matches!(alone, ReadError::Placeless(..)));
    let said = alone.to_string();
    assert!(
        said.contains("who atoms are and not where") && said.contains(".nc"),
        "{said}"
    );
    let other = over("alone.parm7", &["md.nc"])
        .expect_err("refused")
        .to_string();
    assert!(
        other.contains("1360 atoms") && other.contains("of 56"),
        "{other}"
    );
}
