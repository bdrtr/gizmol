//! Martini 3's systems, as martinize2, insane and GROMACS made them (`tests/data/martini/`, see its
//! README): each bead of the size and kind its type says, its bonds the topology's but for its
//! elastic network, a GRO file's beads of the kinds their names say, and ubiquitin's backbone drawn
//! as a cartoon of the structure DSSP found in its atoms.

use std::path::{Path, PathBuf};

use gizmol_core::bead::{Kind, Size};
use gizmol_core::formats::read;
use gizmol_core::polymer::Polymer;
use gizmol_core::secondary::{self, Secondary};
use gizmol_core::{Bead, Element, Trajectory};

fn file(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/martini")
        .join(name)
}

fn read_or_panic(name: &str) -> Trajectory {
    read(&file(name)).unwrap_or_else(|e| panic!("{name}: {e}"))
}

/// What martinize2's topology of ubiquitin says.
struct Listed {
    /// Each bead's type, name and charge.
    atoms: Vec<(String, String, f64)>,
    /// Its bonds and constraints, numbered from 0, but its elastic network's and those of a
    /// flexible run only.
    bonds: Vec<(u32, u32)>,
    /// The structure DSSP found, a letter an amino acid.
    structure: String,
}

fn ubiquitin() -> Listed {
    let text = std::fs::read_to_string(file("ubiquitin.itp")).expect("the topology");
    let mut listed = Listed {
        atoms: Vec::new(),
        bonds: Vec::new(),
        structure: String::new(),
    };
    let (mut section, mut elastic, mut flexible) = (String::new(), false, false);
    let mut lines = text.lines().peekable();
    while let Some(line) = lines.next() {
        let line = line.trim();
        if line.starts_with("; was used for the full system") {
            let next = lines.next().expect("the structure");
            listed.structure = next.trim_start_matches(';').trim().to_string();
        } else if let Some(name) = line.strip_prefix('[') {
            section = name.trim_end_matches(']').trim().to_string();
            elastic = false;
        } else if let Some(comment) = line.strip_prefix(';') {
            elastic = comment.contains("elastic") || comment.contains("Rubber");
        } else if line == "#ifdef FLEXIBLE" {
            flexible = true;
        } else if line.starts_with("#endif") || line == "#ifndef FLEXIBLE" {
            flexible = false;
        } else if !line.is_empty() {
            let words: Vec<&str> = line.split_whitespace().collect();
            match section.as_str() {
                "atoms" => {
                    let charge = words[6].parse().expect("a charge");
                    listed
                        .atoms
                        .push((words[1].to_string(), words[4].to_string(), charge));
                }
                "bonds" | "constraints" if !elastic && !flexible => {
                    let [i, j] =
                        [words[0], words[1]].map(|w| w.parse::<u32>().expect("an atom") - 1);
                    listed.bonds.push((i.min(j), i.max(j)));
                }
                _ => {}
            }
        }
    }
    listed.bonds.sort_unstable();
    listed.bonds.dedup();
    listed
}

/// The bead of a type of Martini 3's, as its manual has it: its size by the letter before its type,
/// its kind by the type's letter, a charged one's by its charge.
fn of_martini_3(kind: &str, charge: f64) -> Bead {
    let (size, rest) = match kind.split_at(1) {
        ("S", rest) => (Size::Small, rest),
        ("T", rest) => (Size::Tiny, rest),
        _ => (Size::Regular, kind),
    };
    let kind = match rest.chars().next() {
        Some('C') => Kind::Apolar,
        Some('N') => Kind::Intermediate,
        Some('P') => Kind::Polar,
        Some('W') => Kind::Water,
        Some('Q') if charge > 0.0 => Kind::Positive,
        Some('Q') => Kind::Negative,
        _ => panic!("a type of Martini 3's: {kind}"),
    };
    Bead {
        size,
        kind: Some(kind),
    }
}

#[test]
fn each_bead_is_of_the_size_and_kind_its_type_says() {
    let listed = ubiquitin();
    let t = read_or_panic("water.tpr.gz");
    assert_eq!(t.elements, vec![Element::UNKNOWN; 2135]);
    for (k, (kind, name, charge)) in listed.atoms.iter().enumerate() {
        assert_eq!(t.labels[k].name.as_str(), name);
        assert_eq!(
            t.bead(k),
            Some(of_martini_3(kind, *charge)),
            "{k} {name} {kind}"
        );
    }
    // Then 1,927 beads of water, 21 sodiums and 21 chlorides (TQ5).
    let rest = (166..2135).map(|k| (t.labels[k].residue.to_string(), t.bead(k)));
    let mut counted = std::collections::BTreeMap::new();
    for (residue, bead) in rest {
        *counted.entry((residue, bead.expect("a bead"))).or_insert(0) += 1;
    }
    let bead = |size, kind| Bead {
        size,
        kind: Some(kind),
    };
    let expected = [
        (("CL".to_string(), bead(Size::Tiny, Kind::Negative)), 21),
        (("NA".to_string(), bead(Size::Tiny, Kind::Positive)), 21),
        (("W".to_string(), bead(Size::Regular, Kind::Water)), 1927),
    ];
    assert_eq!(counted.into_iter().collect::<Vec<_>>(), expected);
}

#[test]
fn the_bonds_are_the_topology_s_but_its_elastic_network() {
    let listed = ubiquitin();
    let t = read_or_panic("water.tpr.gz");
    assert_eq!(t.bonds, listed.bonds);
    // martinize2's PDB file states them too.
    assert_eq!(read_or_panic("ubiquitin.pdb").bonds, listed.bonds);
    // POPC's twelve beads in a chain that forks at its glycerol: eleven bonds.
    let bilayer = read_or_panic("bilayer.tpr.gz");
    assert_eq!(bilayer.bonds.len(), 128 * 11);
    let names = |&(i, j): &(u32, u32)| {
        let name = |k: u32| bilayer.labels[k as usize].name.to_string();
        format!("{}–{}", name(i), name(j))
    };
    let first: Vec<String> = bilayer.bonds[..11].iter().map(names).collect();
    let popc =
        "NC3–PO4 PO4–GL1 GL1–GL2 GL1–C1A GL2–C1B C1A–D2A D2A–C3A C3A–C4A C1B–C2B C2B–C3B C3B–C4B";
    assert_eq!(first.join(" "), popc);
}

#[test]
fn a_gro_file_s_beads_are_of_the_kinds_their_names_say() {
    for system in ["water", "bilayer"] {
        let gro = read_or_panic(&format!("{system}.gro.gz"));
        let tpr = read_or_panic(&format!("{system}.tpr.gz"));
        assert_eq!(gro.elements, tpr.elements);
        let kind = |t: &Trajectory, k: usize| t.bead(k).expect("a bead").kind;
        let differ: Vec<String> = (0..tpr.elements.len())
            .filter(|&k| kind(&gro, k) != kind(&tpr, k))
            .map(|k| format!("{} {:?} {:?}", gro.labels[k], kind(&gro, k), kind(&tpr, k)))
            .collect();
        // But for ubiquitin's ends, which are charged.
        let expected: &[&str] = match system {
            "water" => &[
                "BB MET 1 Some(Polar) Some(Positive)",
                "BB GLY 76 Some(Polar) Some(Negative)",
            ],
            _ => &[],
        };
        assert_eq!(differ, expected, "{system}");
        // Of a GRO file, beads are as large as Martini's regular ones.
        assert!(gro
            .beads
            .iter()
            .all(|b| b.is_some_and(|b| b.size == Size::Regular)));
    }
}

/// DSSP's structure of ubiquitin's atoms, as martinize2's topology says it, of three kinds:
/// `H` a helix, `E` a strand, `-` the rest.
fn dssp() -> String {
    let three = |c| match c {
        'H' => 'H',
        'E' => 'E',
        _ => '-',
    };
    ubiquitin().structure.chars().map(three).collect()
}

/// The structure of `t`'s one backbone of 76 beads in frame `frame`, as [`dssp`] writes it.
fn found(t: &Trajectory, frame: usize) -> String {
    let polymer = Polymer::of(t);
    assert_eq!(polymer.backbones.len(), 1);
    let residues = &polymer.backbones[0].residues;
    assert_eq!(residues.len(), 76);
    assert!(residues
        .iter()
        .all(|r| t.labels[r.ca as usize].name == "BB" && r.o.is_none()));
    let letter = |k: &Secondary| match k {
        Secondary::Helix => 'H',
        Secondary::Sheet => 'E',
        Secondary::Coil => '-',
    };
    secondary::assign(t, &polymer, frame)[0]
        .iter()
        .map(letter)
        .collect()
}

fn same(a: &str, b: &str) -> usize {
    a.chars().zip(b.chars()).filter(|(a, b)| a == b).count()
}

#[test]
fn ubiquitin_s_backbone_is_a_cartoon_of_the_structure_dssp_found() {
    let dssp = dssp();
    assert_eq!(
        dssp,
        "-EEEEEE----EEEEE------HHHHHHHHHHHH------EEEEE--EE----------------EEEEEE-----"
    );
    // The same but for a 3₁₀ helix, 56–60, which the PDB's entry states as a helix too, and three
    // strands each an amino acid longer: 68 of 76.
    let traced = "-EEEEEE---EEEEEE------HHHHHHHHHHHH------EEEEE--EEE-----HHHHH----EEEEEEE-----";
    assert_eq!(same(&dssp, traced), 68);
    for name in ["ubiquitin.pdb", "water.gro.gz", "water.tpr.gz"] {
        assert_eq!(found(&read_or_panic(name), 0), traced, "{name}");
    }
}

#[test]
fn through_a_run_its_helix_and_strands_stay() {
    // Its beads every 0.5 ns of 5 ns at 310 K, as GROMACS ran it with Martini's elastic network.
    let t = gizmol_core::formats::read_over(&file("ubiquitin.pdb"), &[file("ubiquitin.xtc")])
        .unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(t.frames.count(), 11);
    let dssp = dssp();
    for frame in 0..11 {
        let found = found(&t, frame);
        // 64 to 73 of 76.
        assert!(same(&found, &dssp) >= 62, "frame {frame}\n{dssp}\n{found}");
        let helix = &found[22..34];
        assert!(helix.matches('H').count() >= 8, "frame {frame}: {helix}");
    }
}
