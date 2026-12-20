//! The interface of two parts of a complex: how much of each the other keeps water from, and which
//! residues that is. The area water can touch of a part by itself ([`crate::area`]), less what it can still
//! touch of it with the other beside it, is what the other buries; the interface's area is half of what the
//! two bury of one another, as PISA counts it (Krissinel & Henrick, 2007). A residue is at the interface if
//! any of it is buried.
//!
//! Water is of neither part: what lies between two chains in a crystal is not what they are.
//!
//! What holds the two together is what crosses the interface: the contacts ([`crate::contacts`]) between an
//! atom of the one and an atom of the other.

use crate::area::Open;
use crate::contacts::{Chemistry, Contact, Joining, Kind, Which};
use crate::polymer::is_water;
use crate::select;
use crate::tables::field;
use crate::Trajectory;

/// The interface of two parts.
#[derive(Clone, Debug, PartialEq)]
pub struct Interface {
    /// The atoms of each.
    pub sides: [Vec<bool>; 2],
    /// Of each atom of the two, how much water can touch with its own part alone, Å².
    pub alone: Vec<f64>,
    /// How much of that the other part buries.
    pub buried: Vec<f64>,
}

/// A residue at an interface.
#[derive(Clone, Debug, PartialEq)]
pub struct Residue {
    /// Its first atom.
    pub first: u32,
    /// Which of the two parts it is of.
    pub side: usize,
    /// How much of it water can touch with its own part alone, Å².
    pub alone: f64,
    /// How much of that the other part buries.
    pub buried: f64,
}

impl Interface {
    /// That of the atoms `first` marks with those `second` does, in frame `frame`; or why there is none to
    /// ask for.
    pub fn of(
        trajectory: &Trajectory,
        first: &[bool],
        second: &[bool],
        frame: usize,
    ) -> Result<Interface, String> {
        let dry = |i: usize| {
            !trajectory
                .labels
                .get(i)
                .is_some_and(|l| is_water(&l.residue))
        };
        let side = |marked: &[bool]| -> Vec<bool> {
            (0..marked.len()).map(|i| marked[i] && dry(i)).collect()
        };
        let sides = [side(first), side(second)];
        if sides.iter().any(|side| !side.contains(&true)) {
            return Err(
                "an interface is between two parts, and one of these has no atom but water".into(),
            );
        }
        if sides[0].iter().zip(&sides[1]).any(|(a, b)| *a && *b) {
            return Err("an interface is between two parts, and these have atoms in both".into());
        }
        let count = trajectory.elements.len();
        let (mut alone, mut buried) = (vec![0.0; count], vec![0.0; count]);
        for (own, other) in [(0, 1), (1, 0)] {
            let by_itself = Open::new(trajectory, &sides[own], None).of_atoms(trajectory, frame);
            let beside =
                Open::new(trajectory, &sides[own], Some(&sides[other])).of_atoms(trajectory, frame);
            for i in (0..count).filter(|&i| sides[own][i]) {
                alone[i] = by_itself[i];
                buried[i] = (by_itself[i] - beside[i]).max(0.0);
            }
        }
        Ok(Interface {
            sides,
            alone,
            buried,
        })
    }

    /// How much of part `side` the other buries, Å².
    pub fn buried_of(&self, side: usize) -> f64 {
        let atoms = (0..self.buried.len()).filter(|&i| self.sides[side][i]);
        atoms.map(|i| self.buried[i]).sum()
    }

    /// The interface's area, Å²: half of what the two bury of one another.
    pub fn area(&self) -> f64 {
        0.5 * (self.buried_of(0) + self.buried_of(1))
    }

    /// The residues at it, in the file's order: those of which the other part buries something.
    pub fn residues(&self, trajectory: &Trajectory) -> Vec<Residue> {
        let mut found = Vec::new();
        let mut take = |atoms: std::ops::Range<u32>| {
            for side in 0..2 {
                let own = atoms
                    .clone()
                    .map(|i| i as usize)
                    .filter(|&i| self.sides[side][i]);
                let (alone, buried) = own.fold((0.0, 0.0), |(alone, buried), i| {
                    (alone + self.alone[i], buried + self.buried[i])
                });
                if buried > 0.0 {
                    found.push(Residue {
                        first: atoms.start,
                        side,
                        alone,
                        buried,
                    });
                }
            }
        };
        let residues: Vec<_> = trajectory.residues().collect();
        match residues.is_empty() {
            true => (0..self.buried.len() as u32).for_each(|i| take(i..i + 1)),
            false => residues.into_iter().for_each(&mut take),
        }
        found
    }

    /// The atoms of the residues at it, of both parts.
    pub fn atoms(&self, trajectory: &Trajectory) -> Vec<u32> {
        let residues = self.residues(trajectory);
        let firsts: std::collections::HashSet<u32> = residues.iter().map(|r| r.first).collect();
        let all: Vec<_> = trajectory.residues().collect();
        let either = |i: &u32| self.sides[0][*i as usize] || self.sides[1][*i as usize];
        match all.is_empty() {
            true => firsts.into_iter().collect(),
            false => {
                let at = all
                    .into_iter()
                    .filter(|atoms| firsts.contains(&atoms.start));
                at.flat_map(|atoms| atoms.filter(either)).collect()
            }
        }
    }

    /// It in a line: its area, and of each part how much is buried and in how many residues.
    pub fn said(&self, trajectory: &Trajectory) -> String {
        let residues = self.residues(trajectory);
        let count = |side: usize| residues.iter().filter(|r| r.side == side).count();
        let part = |side: usize| match count(side) {
            1 => format!(
                "{:.1} Å² of the {} in 1 residue",
                self.buried_of(side),
                ["first", "second"][side]
            ),
            many => format!(
                "{:.1} Å² of the {} in {many} residues",
                self.buried_of(side),
                ["first", "second"][side]
            ),
        };
        match self.area() > 0.0 {
            true => format!(
                "{:.1} Å²: {} and {} are buried",
                self.area(),
                part(0),
                part(1)
            ),
            false => "they do not touch".into(),
        }
    }

    /// Its residues as a table: which part each is of, how much of it water can touch with its own part
    /// alone, how much of that the other buries, and how much that is of it.
    pub fn table(&self, trajectory: &Trajectory) -> String {
        let named = trajectory.labels.len() == trajectory.elements.len();
        let mut table = String::from(match named {
            true => "part,chain,residue,number,structure,area alone (Å²),buried (Å²),% buried\n",
            false => "part,index,area alone (Å²),buried (Å²),% buried\n",
        });
        for residue in self.residues(trajectory) {
            let first = residue.first as usize;
            table += &format!("{},", residue.side + 1);
            match named {
                true => {
                    let label = &trajectory.labels[first];
                    let structure = trajectory.structures.get(trajectory.structure_of(first));
                    for part in [&label.chain, &label.residue, &label.number] {
                        table += &field(part);
                        table.push(',');
                    }
                    table += &structure.map_or(String::new(), |s| field(&s.name));
                }
                false => table += &trajectory.number_of(first).to_string(),
            }
            let share = 100.0 * residue.buried / residue.alone.max(f64::MIN_POSITIVE);
            table += &format!(",{:.2},{:.2},{share:.1}\n", residue.alone, residue.buried);
        }
        table
    }

    /// What crosses it: the contacts between an atom of the one part and an atom of the other, where the atoms
    /// are at `positions`; of each, the atom of the first part first.
    pub fn crossing(&self, chemistry: &Chemistry, positions: &[[f64; 3]]) -> Vec<Contact> {
        let either = self.sides[0].iter().zip(&self.sides[1]);
        let joining = Joining {
            of: vec![(self.sides[0].clone(), Which::All)],
            hidden: either.map(|(first, second)| !first && !second).collect(),
        };
        let mut contacts = joining.contacts(chemistry, positions);
        for contact in &mut contacts {
            if self.sides[1][contact.atoms[0] as usize] {
                contact.atoms.reverse();
                contact.groups.reverse();
            }
        }
        contacts.sort_by_key(|contact| (contact.kind, contact.atoms));
        contacts
    }

    /// The residues at it as they are selected; none where the two do not touch.
    pub fn selected(&self, trajectory: &Trajectory) -> Option<String> {
        select::of_residues(trajectory, &self.atoms(trajectory))
    }
}

/// How many of each kind `contacts` are, in words: `8 hydrogen bonds, 3 salt bridges`; nothing of none.
pub fn counted(contacts: &[Contact]) -> String {
    let of = |kind: Kind| {
        contacts
            .iter()
            .filter(|contact| contact.kind == kind)
            .count()
    };
    let kinds = Kind::ALL.into_iter().filter(|kind| of(*kind) > 0);
    let said = kinds.map(|kind| format!("{} {}", of(kind), kind.name(of(kind))));
    said.collect::<Vec<_>>().join(", ")
}

/// `contacts`, which cross an interface, as a table: of what kind each is, the atom of the first part and
/// that of the second, and how long it is.
pub fn crossing_table(trajectory: &Trajectory, contacts: &[Contact]) -> String {
    let named = trajectory.labels.len() == trajectory.elements.len();
    let mut table = String::from(match named {
        true => {
            "contact,chain,residue,number,atom,other chain,other residue,other number,other atom,length (Å)\n"
        }
        false => "contact,index,other index,length (Å)\n",
    });
    for contact in contacts {
        table += contact.kind.name(1);
        for atom in contact.atoms {
            let atom = atom as usize;
            table.push(',');
            table += &match named {
                true => {
                    let label = &trajectory.labels[atom];
                    let parts = [&label.chain, &label.residue, &label.number, &label.name];
                    parts.map(|part| field(part)).join(",")
                }
                false => trajectory.number_of(atom).to_string(),
            };
        }
        table += &format!(",{:.2}\n", contact.length);
    }
    table
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats::pdb;

    /// Two chains of three carbons each along x, `apart` Å from one another along y, and a water between
    /// them.
    fn two(apart: f64) -> Trajectory {
        let mut text = String::new();
        let mut number = 0;
        for (chain, y) in [('A', 0.0), ('B', apart)] {
            for k in 0..3 {
                number += 1;
                let x = 4.0 * k as f64;
                text += &format!(
                    "ATOM  {number:5}  CA  ALA {chain}{:4}    {x:8.3}{y:8.3}{:8.3}  1.00  0.00           C\n",
                    k + 1,
                    0.0
                );
            }
        }
        text += &format!(
            "HETATM    7  O   HOH A 100    {:8.3}{:8.3}{:8.3}  1.00  0.00           O\n",
            4.0,
            0.5 * apart,
            0.0
        );
        pdb::parse(&text).expect("it reads")
    }

    fn chains(t: &Trajectory) -> [Vec<bool>; 2] {
        ['A', 'B'].map(|chain| {
            t.labels
                .iter()
                .map(|l| l.chain.starts_with(chain))
                .collect()
        })
    }

    #[test]
    fn what_one_part_buries_of_the_other_is_what_water_cannot_touch_of_it_then() {
        let t = two(4.0);
        let [a, b] = chains(&t);
        let found = Interface::of(&t, &a, &b, 0).expect("an interface");
        // The two are alike, so each buries as much of the other; the water is of neither.
        assert!(found.area() > 10.0);
        let (first, second) = (found.buried_of(0), found.buried_of(1));
        assert!((first / second - 1.0).abs() < 0.02, "{first} {second}");
        assert!((found.area() - 0.5 * (first + second)).abs() < 1e-9);
        assert_eq!(found.buried[6], 0.0);
        assert!(!found.sides[0][6]);
        // Every atom alone has the whole of its ball but what its own chain takes.
        let whole = 4.0 * std::f64::consts::PI * (1.7f64 + 1.4).powi(2);
        assert!(found.alone[..6]
            .iter()
            .all(|area| *area > 0.5 * whole && *area < whole));
        let residues = found.residues(&t);
        assert_eq!(residues.len(), 6);
        assert!(residues
            .iter()
            .all(|r| r.buried > 0.0 && r.buried < r.alone));
        assert_eq!(
            found.selected(&t).as_deref(),
            Some("chain A and 1-3 or chain B and 1-3")
        );
        let table = found.table(&t);
        assert!(table.starts_with(
            "part,chain,residue,number,structure,area alone (Å²),buried (Å²),% buried\n1,A,ALA,1,"
        ));
        assert_eq!(table.lines().count(), 7);
        assert!(found.said(&t).contains(" Å² of the first in 3 residues"));
    }

    #[test]
    fn two_that_are_far_apart_have_none_and_one_part_is_not_both() {
        let t = two(30.0);
        let [a, b] = chains(&t);
        let found = Interface::of(&t, &a, &b, 0).expect("an interface");
        assert_eq!((found.area(), found.residues(&t).len()), (0.0, 0));
        assert_eq!(found.said(&t), "they do not touch");
        assert_eq!(found.selected(&t), None);
        assert!(Interface::of(&t, &a, &a, 0).is_err());
        let water: Vec<bool> = (0..7).map(|i| i == 6).collect();
        assert!(Interface::of(&t, &a, &water, 0).is_err());
    }
}
