//! Structures written and read again: who each atom is and where, its bonds, and what a file needs that
//! the system does not have.

use std::path::Path;

use gizmol_core::assembly::{Assembly, Operation};
use gizmol_core::formats::{mmcif, pdb, sdf};
use gizmol_core::polymer::Polymer;
use gizmol_core::select::Selection;
use gizmol_core::writing::{write, Format, Written};
use gizmol_core::{bonds, read, samples, Filling, Trajectory, UnitCell};

const FORMATS: [Format; 2] = [Format::Pdb, Format::Mmcif];

fn entry(file: &str) -> Trajectory {
    let folder = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    read(&folder.join(file)).unwrap_or_else(|e| panic!("{e}"))
}

/// What `of` says of `t`, written.
fn written(t: &Trajectory, of: &str, format: Format) -> Result<Written, String> {
    let polymer = Polymer::of(t);
    let of = Selection::parse(of).expect("it reads");
    let atoms = of.atoms(t, &polymer, 0).expect("there are some");
    write(t, &polymer, &bonds::of(t), &atoms, 0, format)
}

fn read_again(written: &Written, format: Format) -> Trajectory {
    let read = match format {
        Format::Pdb => pdb::parse(&written.text),
        Format::Mmcif => mmcif::parse(&written.text),
    };
    read.unwrap_or_else(|e| panic!("{e}\n{}", written.text))
}

#[test]
fn crambin_written_is_crambin() {
    for file in ["1crn.pdb", "1crn.cif"] {
        let t = entry(file);
        for format in FORMATS {
            let again = read_again(&written(&t, "all", format).expect("it fits"), format);
            assert_eq!(again.labels, t.labels);
            assert_eq!(again.elements, t.elements);
            assert_eq!(again.b_factors, t.b_factors);
            assert_eq!(again.orders, t.orders);
            // (its three disulfides are stated, its helices and strands too)
            assert_eq!(again.secondary, t.secondary);
            assert_eq!(bonds::of(&again), bonds::of(&t));
            assert!(again.bonds.len() >= 3);
            let (is, was) = (again.frames.at(0), t.frames.at(0));
            assert_eq!(is.positions, was.positions);
            assert_eq!(is.comment, was.comment);
            // A crystal's cell is not stated without its symmetry.
            assert!(was.cell.is_some() && is.cell.is_none());
        }
    }
}

#[test]
fn what_is_selected_alone_is_written_and_no_bond_to_the_rest() {
    let t = entry("1crn.pdb");
    for format in FORMATS {
        let some = written(&t, "residues within 4 of 16", format).expect("it fits");
        let again = read_again(&some, format);
        assert_eq!(some.atoms, again.elements.len());
        assert!(some.atoms > 30 && some.atoms < 100, "{}", some.atoms);
        assert!(again.labels.iter().all(|l| t.labels.contains(l)));
    }
    let half = written(&t, "3 and atom SG", Format::Pdb).expect("it fits");
    assert!(!half.text.contains("CONECT"), "{}", half.text);
}

#[test]
fn chains_of_one_name_in_two_structures_are_two_chains() {
    let (mut one, mut other) = (entry("1crn.pdb"), entry("1crn.pdb"));
    for (t, name) in [(&mut one, "first"), (&mut other, "second")] {
        t.structures[0].name = name.into();
    }
    let turned = Operation {
        rotation: [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
        translation: [105.0, 0.0, -2.5],
    };
    let both = Trajectory::together(&[(&one, Operation::IDENTITY), (&other, turned)]);
    for (format, name) in FORMATS.into_iter().zip(["B", "A-2"]) {
        let file = written(&both, "all", format).expect("it fits");
        assert_eq!(file.renamed, [format!("chain A of second is {name}")]);
        let again = read_again(&file, format);
        let chains: Vec<&str> = again.labels.iter().map(|l| l.chain.as_str()).collect();
        assert!(chains[..327].iter().all(|c| *c == "A"));
        assert!(chains[327..].iter().all(|c| *c == name));
        // Where it was laid, and its helices with it.
        let [x, y, z] = one.frames.at(0).positions[10];
        let is = again.frames.at(0).positions[337];
        let wanted = [105.0 - y, x, z - 2.5];
        assert!((0..3).all(|k| (is[k] - wanted[k]).abs() < 6e-4), "{is:?}");
        assert_eq!(again.secondary.len(), 2 * one.secondary.len());
        assert_eq!(bonds::of(&again).len(), 2 * bonds::of(&one).len());
    }
}

#[test]
fn an_assembly_s_copies_have_a_letter_each_in_pdb() {
    let mut t = entry("1crn.pdb");
    let mut three = Assembly::new("1", "");
    for k in 0..3 {
        let moved = Operation {
            translation: [60.0 * f64::from(k), 0.0, 0.0],
            ..Operation::IDENTITY
        };
        three.add(moved, 327, |_| true);
    }
    t.assemblies = vec![three];
    let made = t.assembled(0);
    let pdb = written(&made, "all", Format::Pdb).expect("it fits");
    assert_eq!(pdb.renamed, ["chain A-2 is B", "chain A-3 is C"]);
    let ends = pdb.text.lines().filter(|line| line.starts_with("TER"));
    assert_eq!(ends.count(), 3);
    let cif = written(&made, "all", Format::Mmcif).expect("it fits");
    assert!(cif.renamed.is_empty());
    assert_eq!(read_again(&cif, Format::Mmcif).labels, made.labels);
}

#[test]
fn atoms_with_no_names_are_given_some() {
    let benzene = samples::benzene();
    for format in FORMATS {
        let file = written(&benzene, "all", format).expect("it fits");
        let again = read_again(&file, format);
        let names: Vec<&str> = again.labels.iter().map(|l| l.name.as_str()).collect();
        assert!(names.contains(&"C6") && names.contains(&"H6"), "{names:?}");
        assert!(again.labels.iter().all(|l| l.residue.as_str() == "UNL"));
        assert_eq!(bonds::of(&again), bonds::of(&benzene));
    }
    // A ligand's orders and charge, as its file states them; and not the pose of another frame.
    let pose = |x: f64| {
        format!(
            "cyanide\n  by hand\n\n  2  1  0  0  0  0  0  0  0  0999 V2000\n\
             {x:10.4}    0.0000    0.0000 C   0  0\n\
             {x:10.4}    1.1600    0.0000 N   0  0\n  1  2  3  0\nM  CHG  1   1  -1\nM  END\n$$$$\n"
        )
    };
    let t = sdf::parse(&(pose(0.0) + &pose(9.0))).expect("it reads");
    let file = written(&t, "all", Format::Mmcif).expect("it fits");
    let again = read_again(&file, Format::Mmcif);
    assert_eq!((again.elements.len(), &again.orders), (2, &t.orders));
    assert_eq!(t.orders.len(), 1);
    // PDB has no room for its title, which is its residue's name.
    let pdb = written(&t, "all", Format::Pdb).expect("it fits");
    assert_eq!(pdb.renamed, ["residue cyanide is UNL"]);
    assert!(pdb.text.contains(" C1-"), "{}", pdb.text);
}

#[test]
fn ligands_of_one_name_keep_their_own_bonds() {
    let molecule = |bonds: &str, count: usize| {
        let atom = |k: usize| format!("{:10.4}    0.0000    0.0000 C   0  0\n", 1.4 * k as f64);
        let atoms: String = (0..3).map(atom).collect();
        let sdf = format!(
            "\n\n\n  3  {count}  0  0  0  0  0  0  0  0999 V2000\n{atoms}{bonds}M  END\n$$$$\n"
        );
        sdf::parse(&sdf).expect("it reads")
    };
    let one = molecule("  1  2  2  0\n  2  3  1  0\n", 2);
    let other = molecule("  1  2  1  0\n  2  3  3  0\n", 2);
    let away = Operation {
        translation: [0.0, 30.0, 0.0],
        ..Operation::IDENTITY
    };
    let both = Trajectory::together(&[(&one, Operation::IDENTITY), (&other, away)]);
    let file = written(&both, "all", Format::Mmcif).expect("it fits");
    let again = read_again(&file, Format::Mmcif);
    assert_eq!(bonds::of(&again), bonds::of(&both));
    let orders = [(0, 1), (1, 2), (3, 4), (4, 5)].map(|bond| again.orders.get(&bond).copied());
    use gizmol_core::bonds::Order::{Double, Triple};
    assert_eq!(
        orders,
        [Some(Double), None, None, Some(Triple)],
        "{}",
        file.text
    );
}

#[test]
fn a_simulation_s_box_is_written_where_it_lies_as_the_formats_have_it() {
    let mut t = entry("1crn.pdb");
    let mut frame = (*t.frames.at(0)).clone();
    let boxed = UnitCell::of_sides([50.0, 60.0, 70.0], [90.0, 90.0, 120.0]);
    frame.cell = boxed;
    t.frames = gizmol_core::frames::Frames::held(vec![frame.clone()]);
    for format in FORMATS {
        let again = read_again(&written(&t, "all", format).expect("it fits"), format);
        let cell = again.frames.at(0).cell.expect("a box");
        assert_eq!(cell.filling, Filling::Box);
        let (sides, angles) = cell.sides();
        let near = |is: [f64; 3], was: [f64; 3]| (0..3).all(|k| (is[k] - was[k]).abs() < 1e-3);
        assert!(near(sides, [50.0, 60.0, 70.0]) && near(angles, [90.0, 90.0, 120.0]));
    }
    // One turned with its molecule cannot be said.
    let turned = Operation {
        rotation: [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
        translation: [0.0; 3],
    };
    frame.cell = boxed.map(|cell| cell.moved(&turned));
    t.frames = gizmol_core::frames::Frames::held(vec![frame]);
    let file = written(&t, "all", Format::Pdb).expect("it fits");
    assert!(!file.text.contains("CRYST1"));
}

#[test]
fn what_pdb_has_no_room_for_is_refused_and_mmcif_has_it() {
    let refused = |change: &dyn Fn(&mut Trajectory), what: &str| {
        let mut t = entry("1crn.pdb");
        change(&mut t);
        let why = written(&t, "all", Format::Pdb).expect_err(what);
        assert!(why.contains(what) && why.contains("into a .cif"), "{why}");
        let again = read_again(
            &written(&t, "all", Format::Mmcif).expect(what),
            Format::Mmcif,
        );
        assert_eq!(again.labels, t.labels);
    };
    refused(
        &|t| t.labels[0].number = "10000".into(),
        "number like 10000",
    );
    refused(&|t| t.labels[0].name = "HO5''".into(), "name like HO5''");
    refused(
        &|t| {
            let mut frame = (*t.frames.at(0)).clone();
            frame.positions[0] = [-1234.5, 0.0, 0.0];
            t.frames = gizmol_core::frames::Frames::held(vec![frame]);
        },
        "so far from the origin",
    );
    // Sixty-two chains have a letter or a digit each, and the next has none.
    let mut t = Trajectory::single("", vec![gizmol_core::Element::C; 63], Vec::new());
    let place = |k: usize| [4.0 * k as f64, 0.0, 0.0];
    let frame = gizmol_core::Frame {
        positions: (0..63).map(place).collect(),
        ..Default::default()
    };
    t.frames = gizmol_core::frames::Frames::held(vec![frame]);
    t.labels = (0..63)
        .map(|k| gizmol_core::AtomLabel {
            name: "C".into(),
            residue: "LIG".into(),
            number: "1".into(),
            chain: format!("L{k}").into(),
            alternate: None,
        })
        .collect();
    let why = written(&t, "all", Format::Pdb).expect_err("too many chains");
    assert!(why.contains("there are 63"), "{why}");
    assert!(written(&t, "not chain L9", Format::Pdb).is_ok());
}
