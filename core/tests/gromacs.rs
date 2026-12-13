//! GROMACS's run inputs, as eleven of its versions wrote them of the same systems
//! (`tests/data/gromacs/`, see its README): each has its atoms as the `.gro` file it was made of
//! has them, and its bonds as its `.top` file lists them.

use std::path::{Path, PathBuf};

use gizmol_core::formats::read;
use gizmol_core::{Element, Trajectory};

const VERSIONS: [&str; 11] = [
    "4.6.5",
    "2018.6",
    "2019.6",
    "2020.6",
    "2021.3",
    "2022.4",
    "2023.4",
    "2024.5",
    "2025.4",
    "2026.3",
    "2026.3-double",
];

fn file(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/gromacs")
        .join(name)
}

fn read_or_panic(name: &str) -> Trajectory {
    read(&file(name)).unwrap_or_else(|e| panic!("{e}"))
}

/// The run inputs of `system`: each version's, but GROMACS 4.6's of beads.
fn runs(system: &str) -> impl Iterator<Item = (&'static str, Trajectory)> + '_ {
    let made = VERSIONS
        .into_iter()
        .filter(move |&v| !(system == "beads" && v == "4.6.5"));
    made.map(move |v| (v, read_or_panic(&format!("{v}-{system}.tpr.gz"))))
}

/// The bonds the `.top` file lists for its first type of molecule, numbered from 0.
fn listed(top: &str) -> Vec<(u32, u32)> {
    let text = std::fs::read_to_string(file(top)).expect("the topology");
    let mut lines = text.lines().skip_while(|l| l.trim() != "[ bonds ]").skip(1);
    let mut bonds = Vec::new();
    for line in lines
        .by_ref()
        .take_while(|l| !l.trim_start().starts_with('['))
    {
        let line = line.split(';').next().unwrap_or("");
        let mut words = line
            .split_whitespace()
            .map(|w| w.parse::<u32>().expect("an atom"));
        if let (Some(i), Some(j)) = (words.next(), words.next()) {
            bonds.push((i.min(j) - 1, i.max(j) - 1));
        }
    }
    bonds
}

#[test]
fn the_atoms_are_where_the_gro_file_has_them() {
    for system in ["water", "vacuum", "beads"] {
        let gro = read_or_panic(&format!("{system}.gro"));
        let mut read = 0;
        for (version, run) in runs(system) {
            let what = format!("{version}, {system}");
            assert_eq!(run.elements.len(), gro.elements.len(), "{what}");
            for (ours, theirs) in run.labels.iter().zip(&gro.labels) {
                assert_eq!(
                    (&ours.name, &ours.residue, &ours.number, &ours.chain),
                    (&theirs.name, &theirs.residue, &theirs.number, &theirs.chain),
                    "{what}"
                );
            }
            // The same numbers, in single precision or double, as the three decimals of nanometres
            // a .gro file has.
            let (ours, theirs) = (run.frames.at(0), gro.frames.at(0));
            let off = ours
                .positions
                .iter()
                .zip(&theirs.positions)
                .flat_map(|(a, b)| (0..3).map(move |i| (a[i] - b[i]).abs()));
            let most = off.fold(0.0, f64::max);
            assert!(most < 1e-5, "{what}: {most} Å off");
            let (a, b) = (ours.cell.expect("a box"), theirs.cell.expect("a box"));
            for (x, y) in a.edges.as_flattened().iter().zip(b.edges.as_flattened()) {
                assert!((x - y).abs() < 1e-5, "{what}: the box is {a:?}, not {b:?}");
            }
            // (editconf gave the system in vacuum a title of its own)
            if system != "vacuum" {
                assert_eq!(ours.comment, theirs.comment, "{what}");
            }
            read += 1;
        }
        assert_eq!(read, if system == "beads" { 10 } else { 11 });
    }
}

#[test]
fn elements_are_the_force_field_s() {
    for system in ["water", "vacuum"] {
        let gro = read_or_panic(&format!("{system}.gro"));
        for (version, run) in runs(system) {
            assert_eq!(run.elements, gro.elements, "{version}, {system}");
        }
    }
    // A bead is of no element; its name is not read as one, as BB would be boron.
    for (version, run) in runs("beads") {
        assert!(
            run.elements.iter().all(|&e| e == Element::UNKNOWN),
            "{version}"
        );
    }
    let water = read_or_panic("2026.3-water.tpr.gz");
    let count = |z: u32| {
        let e = Element::from_number(z);
        water.elements.iter().filter(|&&x| Some(x) == e).count()
    };
    // H, C, N, O, Na, Cl
    assert_eq!([1, 6, 7, 8, 11, 17].map(count), [456, 13, 4, 222, 1, 1]);
}

#[test]
fn the_bonds_are_those_the_topology_lists() {
    // The peptide's, its bonds to hydrogens among them, which are constraints; then each water's
    // two, which SETTLE holds; and none of an ion's.
    let mut water = listed("water.top");
    assert_eq!(water.len(), 46);
    for w in 0..216 {
        let oxygen = 47 + 3 * w;
        water.extend([(oxygen, oxygen + 1), (oxygen, oxygen + 2)]);
    }
    let vacuum = listed("vacuum.top");
    // Two bonds, a constraint, and none between the waters' beads.
    let beads = vec![(0, 1), (0, 3), (1, 2), (3, 4), (4, 5)];
    for (system, bonds) in [("water", water), ("vacuum", vacuum), ("beads", beads)] {
        for (version, run) in runs(system) {
            assert!(run.states_bonds);
            assert_eq!(run.bonds, bonds, "{version}, {system}");
        }
    }
}

#[test]
fn the_charges_are_the_force_field_s() {
    for system in ["water", "vacuum", "beads"] {
        for (version, run) in runs(system) {
            let total: f32 = run.charges.iter().sum();
            assert!(total.abs() < 1e-4, "{version}, {system}: {total} e");
        }
    }
    for (version, run) in runs("water") {
        let ions = [&run.charges[695], &run.charges[696]];
        assert_eq!(ions, [&1.0, &-1.0], "{version}");
        assert_eq!(run.labels[695].to_string(), "NA NA 221");
    }
    for (version, run) in runs("beads") {
        assert_eq!(
            &run.charges[..6],
            [0.0, 0.0, 1.0, 0.0, 0.0, -1.0],
            "{version}"
        );
    }
}
