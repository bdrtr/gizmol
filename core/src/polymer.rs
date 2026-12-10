//! Proteins as chains of amino acids: which atoms make each one's backbone, and where a chain
//! runs unbroken — what a cartoon is drawn along.
//!
//! A residue is the atoms, one after another in the file, that share a chain, a residue number
//! and a residue name ([`AtomLabel`]). It is an amino acid when it has a backbone nitrogen, alpha
//! carbon and carbonyl carbon (`N`, `CA`, `C`), whatever its name: a selenomethionine (`MSE`,
//! written as `HETATM`) is one too, and a calcium ion named `CA` is not. Consecutive amino acids of
//! a chain are one backbone while the peptide bond between them is there; a stretch the crystal
//! did not resolve breaks it.

use std::ops::Range;

use crate::model::distance;
use crate::{AtomLabel, Element, Trajectory};

/// The longest a peptide bond, carbonyl carbon to the next nitrogen, is taken to be, Å: 1.33 in a
/// structure, with room for a strained or poorly resolved one.
const PEPTIDE_BOND: f64 = 2.0;

/// An amino acid, by its atoms' indices.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Residue {
    /// All its atoms, side chain and hydrogens too.
    pub atoms: Range<u32>,
    /// The backbone nitrogen.
    pub n: u32,
    /// The alpha carbon: where the cartoon passes.
    pub ca: u32,
    /// The carbonyl carbon.
    pub c: u32,
    /// The carbonyl oxygen, which turns a cartoon's ribbon; a file may leave it out.
    pub o: Option<u32>,
    /// Whether it is a proline, whose nitrogen has no hydrogen for a hydrogen bond.
    pub proline: bool,
}

/// Amino acids joined by peptide bonds, in order: an unbroken stretch of a protein chain.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Backbone {
    /// At least two.
    pub residues: Vec<Residue>,
}

/// A system's proteins.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Polymer {
    /// Each unbroken stretch of two amino acids or more, in file order.
    pub backbones: Vec<Backbone>,
    /// Whether each atom belongs to an amino acid of one of the backbones.
    pub members: Vec<bool>,
}

impl Polymer {
    /// The proteins in `trajectory`, found from its atoms' labels and, for the breaks, frame 0.
    /// None for a file that labels no atoms.
    pub fn of(trajectory: &Trajectory) -> Polymer {
        let mut members = vec![false; trajectory.elements.len()];
        if trajectory.labels.len() != trajectory.elements.len() {
            return Polymer {
                backbones: Vec::new(),
                members,
            };
        }
        let positions = &trajectory.frames[0].positions;
        let mut backbones: Vec<Backbone> = Vec::new();
        let mut open: Vec<Residue> = Vec::new();
        let mut open_chain = "";
        for atoms in residues(&trajectory.labels) {
            let Some(residue) = amino_acid(trajectory, atoms) else {
                continue;
            };
            let chain = trajectory.labels[residue.ca as usize].chain.as_str();
            let joined = open.last().is_some_and(|last| {
                chain == open_chain
                    && distance(positions[last.c as usize], positions[residue.n as usize])
                        <= PEPTIDE_BOND
            });
            if !joined {
                close(&mut open, &mut backbones);
                open_chain = chain;
            }
            open.push(residue);
        }
        close(&mut open, &mut backbones);
        for residue in backbones.iter().flat_map(|b| &b.residues) {
            for atom in residue.atoms.clone() {
                members[atom as usize] = true;
            }
        }
        Polymer { backbones, members }
    }

    /// How many amino acids its backbones hold.
    pub fn residue_count(&self) -> usize {
        self.backbones.iter().map(|b| b.residues.len()).sum()
    }
}

/// Ends the stretch being gathered: a backbone if it has two amino acids or more.
fn close(open: &mut Vec<Residue>, backbones: &mut Vec<Backbone>) {
    if open.len() >= 2 {
        backbones.push(Backbone {
            residues: std::mem::take(open),
        });
    } else {
        open.clear();
    }
}

/// The residues: runs of atoms sharing a chain, a number and a residue name.
fn residues(labels: &[AtomLabel]) -> impl Iterator<Item = Range<u32>> + '_ {
    let same = |a: &AtomLabel, b: &AtomLabel| {
        a.chain == b.chain && a.number == b.number && a.residue == b.residue
    };
    let mut start = 0;
    std::iter::from_fn(move || {
        if start >= labels.len() {
            return None;
        }
        let first = &labels[start];
        let end = (start + 1..labels.len())
            .find(|&i| !same(first, &labels[i]))
            .unwrap_or(labels.len());
        let run = start as u32..end as u32;
        start = end;
        Some(run)
    })
}

/// The residue `atoms` as an amino acid, if it has the backbone of one.
fn amino_acid(trajectory: &Trajectory, atoms: Range<u32>) -> Option<Residue> {
    let find = |names: &[&str], element: Element| {
        atoms.clone().find(|&i| {
            trajectory.elements[i as usize] == element
                && names.contains(&trajectory.labels[i as usize].name.as_str())
        })
    };
    Some(Residue {
        n: find(&["N"], Element::N)?,
        ca: find(&["CA"], Element::C)?,
        c: find(&["C"], Element::C)?,
        // A chain's last carbonyl is named apart by some programs (CHARMM's OT1, GROMACS' OC1).
        o: find(&["O"], Element::O).or_else(|| find(&["OT1", "OC1", "O1"], Element::O)),
        proline: trajectory.labels[atoms.start as usize].residue == "PRO",
        atoms,
    })
}

/// Whether a residue name is water's, as structure files and simulation programs write it.
pub fn is_water(residue: &str) -> bool {
    matches!(
        residue,
        "HOH"
            | "WAT"
            | "H2O"
            | "DOD"
            | "D2O"
            | "SOL"
            | "TIP"
            | "TIP3"
            | "TIP4"
            | "TIP5"
            | "T3P"
            | "T4P"
            | "SPC"
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats::pdb;

    fn crambin() -> Trajectory {
        pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("crambin reads")
    }

    #[test]
    fn crambin_is_one_backbone_of_46_amino_acids() {
        let t = crambin();
        let polymer = Polymer::of(&t);
        assert_eq!(polymer.backbones.len(), 1);
        assert_eq!(polymer.residue_count(), 46);
        assert!(
            polymer.members.iter().all(|&m| m),
            "every atom is the protein's"
        );
        let first = &polymer.backbones[0].residues[0];
        let name = |i: u32| t.labels[i as usize].name.as_str();
        assert_eq!(
            (
                name(first.n),
                name(first.ca),
                name(first.c),
                first.o.map(name)
            ),
            ("N", "CA", "C", Some("O"))
        );
        assert_eq!(t.labels[first.ca as usize].to_string(), "CA THR 1 A");
        let prolines = polymer.backbones[0]
            .residues
            .iter()
            .filter(|r| r.proline)
            .count();
        assert_eq!(prolines, 5);
    }

    #[test]
    fn a_gap_breaks_the_chain_and_a_lone_amino_acid_is_none() {
        let mut t = crambin();
        let polymer = Polymer::of(&t);
        // Residues 20 to 46 moved 20 Å away: the peptide bond from 19 to 20 is broken.
        let from = polymer.backbones[0].residues[19].atoms.start as usize;
        for p in &mut t.frames[0].positions[from..] {
            p[0] += 20.0;
        }
        let broken = Polymer::of(&t);
        let lengths: Vec<usize> = broken.backbones.iter().map(|b| b.residues.len()).collect();
        assert_eq!(lengths, [19, 27]);
        // The last residue put in a chain of its own: one amino acid is no backbone, and its atoms
        // are not the protein's.
        let last = polymer.backbones[0].residues[45].atoms.clone();
        for i in last.clone() {
            t.labels[i as usize].chain = "B".into();
        }
        let alone = Polymer::of(&t);
        assert_eq!(alone.residue_count(), 45);
        assert!(last.clone().all(|i| !alone.members[i as usize]));
    }

    #[test]
    fn a_calcium_named_ca_is_no_alpha_carbon() {
        let label = |name: &str| AtomLabel {
            name: name.into(),
            residue: "CA".into(),
            number: "1".into(),
            chain: "A".into(),
        };
        let mut t = Trajectory::single(
            "",
            vec![
                Element::N,
                Element::parse("Ca").expect("calcium"),
                Element::C,
            ],
            vec![[0.0; 3], [1.5, 0.0, 0.0], [2.0, 1.0, 0.0]],
        );
        t.labels = vec![label("N"), label("CA"), label("C")];
        assert_eq!(Polymer::of(&t).residue_count(), 0);
        // And a file without labels has no proteins.
        assert_eq!(
            Polymer::of(&crate::samples::benzene()),
            Polymer {
                backbones: vec![],
                members: vec![false; 12]
            }
        );
    }

    #[test]
    fn water_is_named_as_programs_name_it() {
        for name in ["HOH", "WAT", "SOL", "TIP3"] {
            assert!(is_water(name), "{name}");
        }
        assert!(!is_water("HEM"));
    }
}
