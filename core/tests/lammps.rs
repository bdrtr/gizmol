//! LAMMPS's files, as LAMMPS made them of its example of a peptide in water (`tests/data/lammps/`,
//! see its README): its data file, its dumps, as the styles custom and atom write them, and the
//! same in a tilted box.

use std::path::{Path, PathBuf};

use gizmol_core::formats::{read, read_over};
use gizmol_core::{Element, Trajectory, UnitCell};

fn file(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/lammps")
        .join(name)
}

fn read_or_panic(name: &str) -> Trajectory {
    read(&file(name)).unwrap_or_else(|e| panic!("{e}"))
}

fn over(data: &str, runs: &[&str]) -> Trajectory {
    let runs: Vec<PathBuf> = runs.iter().map(|run| file(run)).collect();
    read_over(&file(data), &runs).unwrap_or_else(|e| panic!("{e}"))
}

/// How far `a` and `b` are apart at most, an atom from its own, of any of the box's images: a data
/// file and a dump each put an atom in the box their own way.
fn apart(a: &[[f64; 3]], b: &[[f64; 3]], cell: &UnitCell) -> f64 {
    let off = a
        .iter()
        .zip(b)
        .map(|(p, q)| length(nearest([0, 1, 2].map(|k| p[k] - q[k]), cell)));
    off.fold(0.0, f64::max)
}

/// `v`, less as many of the box's edges as it is long: of the box's images, the nearest. LAMMPS's
/// edges are a matrix of zeros above its diagonal, which is solved row by row.
fn nearest(v: [f64; 3], cell: &UnitCell) -> [f64; 3] {
    let [a, b, c] = cell.edges;
    let along_c = (v[2] / c[2]).round();
    let along_b = ((v[1] - along_c * c[1]) / b[1]).round();
    let along_a = ((v[0] - along_b * b[0] - along_c * c[0]) / a[0]).round();
    [0, 1, 2].map(|k| v[k] - along_a * a[k] - along_b * b[k] - along_c * c[k])
}

fn length(v: [f64; 3]) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}

#[test]
fn a_data_file_s_atoms_are_of_their_types_masses() {
    let peptide = read_or_panic("peptide.data.gz");
    assert_eq!(peptide.elements.len(), 2004);
    // Its 14 types, as the example's masses say: carbons, oxygens, hydrogens, a nitrogen, a sulfur,
    // and water's oxygen and hydrogens.
    let symbols = [
        "C", "C", "O", "H", "N", "C", "C", "C", "O", "H", "H", "S", "O", "H",
    ];
    for (element, label) in peptide.elements.iter().zip(&peptide.labels) {
        let kind: usize = label.name.as_str().parse().expect("a type's number");
        assert_eq!(element.symbol(), symbols[kind - 1], "type {kind}");
    }
    let count = |symbol: &str| {
        peptide
            .elements
            .iter()
            .filter(|e| e.symbol() == symbol)
            .count()
    };
    let counted = ["C", "H", "N", "O", "S"].map(count);
    assert_eq!(
        counted,
        [30, 40 + 2 * 640, 6, 7 + 640, 1],
        "a peptide of 84 atoms, and 640 waters"
    );
    // Each molecule a residue: the peptide, then the waters.
    assert_eq!(peptide.labels[0].number.as_str(), "1");
    assert_eq!(peptide.labels[2003].number.as_str(), "641");
    assert!(peptide.states_bonds);
    assert_eq!(peptide.bonds.len(), 1365);
    let charge: f32 = peptide.charges.iter().sum();
    assert!(charge.abs() < 1e-3, "{charge}");
    let cell = peptide.frames.first().cell.expect("a box");
    assert_eq!(cell.corner, [36.840194, 41.013691, 29.768095]);
}

#[test]
fn a_dump_s_frames_are_its_data_file_s_atoms_in_their_order() {
    let run = over("peptide.data.gz", &["peptide.lammpstrj"]);
    assert_eq!(run.frames.count(), 3);
    let start = read_or_panic("peptide.data.gz");
    let cell = start.frames.first().cell.expect("a box");
    // Its first frame is where the data file has them, to the four decimals it was written with
    // (√3 · 0.00005 Å), and the little SHAKE moved its hydrogens by as the run began.
    let first = run.frames.at(0);
    let off = apart(&first.positions, &start.frames.first().positions, &cell);
    assert!(off < 0.000_1, "{off} Å");
    assert_eq!(first.comment, "step 0");
    assert_eq!(first.cell, start.frames.first().cell);
    // Its last, where the dump of the style atom has them, in parts of the box.
    let scaled = over("peptide.data.gz", &["peptide-atom.lammpstrj"]);
    let last = run.frames.at(2);
    assert_eq!(last.comment, "step 200");
    let off = apart(&last.positions, &scaled.frames.at(0).positions, &cell);
    assert!(off < 0.001, "{off} Å");
    // Each bond as long as a bond, of these atoms in this order.
    for k in 0..3 {
        let p = &run.frames.at(k).positions;
        let longest = run.bonds.iter().map(|&(i, j)| {
            length(nearest(
                [0, 1, 2].map(|c| p[i as usize][c] - p[j as usize][c]),
                &cell,
            ))
        });
        let longest = longest.fold(0.0, f64::max);
        assert!(longest < 1.9, "frame {}: a bond of {longest} Å", k + 1);
    }
}

#[test]
fn a_tilted_box_is_as_lammps_tilted_it() {
    let run = over("tilted.data.gz", &["tilted.lammpstrj"]);
    assert_eq!(run.frames.count(), 2);
    let start = read_or_panic("tilted.data.gz");
    let cell = start.frames.first().cell.expect("a box");
    let sides = [
        64.21156 - 36.840194,
        68.385058 - 41.013691,
        57.139462 - 29.768095,
    ];
    let wanted = [
        [sides[0], 0.0, 0.0],
        [4.0, sides[1], 0.0],
        [2.0, 3.0, sides[2]],
    ];
    for (edge, wanted) in cell.edges.iter().zip(wanted) {
        assert!(
            (0..3).all(|c| (edge[c] - wanted[c]).abs() < 1e-9),
            "{edge:?}"
        );
    }
    let first = run.frames.at(0);
    let dumped = first.cell.expect("a box");
    for (edge, wanted) in dumped.edges.iter().zip(wanted) {
        assert!(
            (0..3).all(|c| (edge[c] - wanted[c]).abs() < 1e-6),
            "{edge:?}"
        );
    }
    assert!((0..3).all(|c| (dumped.corner[c] - cell.corner[c]).abs() < 1e-6));
    // Unwrapped in the dump, in the box in the data file: the same places, an image apart.
    let off = apart(&first.positions, &start.frames.first().positions, &cell);
    assert!(off < 0.000_1, "{off} Å");
    // In parts of a tilted box, as the style atom writes them: where the last frame has them.
    let scaled = over("tilted.data.gz", &["tilted-atom.lammpstrj"]);
    let last = run.frames.at(1);
    assert_eq!(last.comment, "step 300");
    let off = apart(&last.positions, &scaled.frames.at(0).positions, &cell);
    assert!(off < 0.001, "{off} Å");
    assert_eq!(start.elements, read_or_panic("peptide.data.gz").elements);
    assert!(start
        .elements
        .contains(&Element::from_number(16).expect("sulfur")));
}
