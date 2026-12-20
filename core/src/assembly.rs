//! Biological assemblies: the molecule as it works, made from the atoms a file lists. A crystal's
//! file lists what is different in it, which is often a half of a dimer, one protein of a virus's
//! sixty, or two molecules that have nothing to do with each other. Beside the atoms it says how
//! to make the molecule: which of them to copy, and where each copy goes.
//!
//! [`Trajectory::assemblies`] is what the file states; [`Trajectory::assembled`] makes one. Its
//! copies' chains are named in the manner of the wwPDB's assembly files: the first copy of chain
//! `A` is `A`, the second `A-2`, the third `A-3`. (There the number is the operation's, here the
//! copy's: a file can skip some.)

use std::collections::{HashMap, HashSet};
use std::ops::Range;

use crate::bonds::Order;
use crate::model::Stretch;
use crate::secondary::Span;
use crate::{AtomLabel, Filling, Frame, Name, Trajectory, FARTHEST};

/// Where a copy goes: turned, then moved, Å.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Operation {
    /// The rotation's rows.
    pub rotation: [[f64; 3]; 3],
    /// What is added after it.
    pub translation: [f64; 3],
}

impl Operation {
    /// The copy that stays where the file has it.
    pub const IDENTITY: Operation = Operation {
        rotation: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        translation: [0.0; 3],
    };

    /// Where it takes `point`.
    pub fn apply(&self, point: [f64; 3]) -> [f64; 3] {
        let row = |i: usize| (0..3).map(|j| self.rotation[i][j] * point[j]).sum::<f64>();
        [0, 1, 2].map(|i| row(i) + self.translation[i])
    }

    /// Whether it moves a copy without changing it: its rotation's rows are at right angles and of
    /// length 1 (a mirror is one too), and it moves no farther than an atom may be ([`FARTHEST`]).
    /// Files give the rows to six decimals or more, so they are off by 10⁻⁶ at most: 10⁻³ is a
    /// number spoiled.
    pub fn is_rigid(&self) -> bool {
        let r = self.rotation;
        let dot = |i: usize, j: usize| (0..3).map(|k| r[i][k] * r[j][k]).sum::<f64>();
        let square =
            (0..3).all(|i| (0..3).all(|j| (dot(i, j) - f64::from(u8::from(i == j))).abs() < 1e-3));
        let near = self.translation.iter().all(|v| v.abs() <= FARTHEST);
        // (a number that is none fails both)
        square && near
    }

    /// `first`, then this.
    pub fn after(&self, first: &Operation) -> Operation {
        let entry = |i: usize, j: usize| {
            (0..3)
                .map(|k| self.rotation[i][k] * first.rotation[k][j])
                .sum()
        };
        Operation {
            rotation: [0, 1, 2].map(|i| [0, 1, 2].map(|j| entry(i, j))),
            translation: self.apply(first.translation),
        }
    }
}

/// Some of the file's atoms in one place.
#[derive(Clone, Debug, PartialEq)]
pub struct Part {
    /// Where.
    pub operation: Operation,
    /// Which atoms, by their indices in the file: in order, none twice.
    pub atoms: Vec<Range<u32>>,
}

impl Part {
    /// How many atoms it has.
    pub fn count(&self) -> usize {
        self.atoms.iter().map(|range| range.len()).sum()
    }
}

/// An assembly a file states.
#[derive(Clone, Debug, PartialEq)]
pub struct Assembly {
    /// The file's name for it: `1`.
    pub name: String,
    /// What the file says it is: `dimeric`, `complete icosahedral assembly`. Empty if it does not.
    pub details: String,
    /// What it is made of: one for each place atoms are put in.
    pub parts: Vec<Part>,
}

impl Assembly {
    /// One of nothing yet.
    pub fn new(name: impl Into<String>, details: impl Into<String>) -> Assembly {
        Assembly {
            name: name.into(),
            details: details.into(),
            parts: Vec::new(),
        }
    }

    /// Adds the atoms for which `is_in` holds, of a file's `count`, at `operation`.
    pub fn add(&mut self, operation: Operation, count: usize, is_in: impl Fn(usize) -> bool) {
        let at = self.parts.iter().position(|c| c.operation == operation);
        let there = |i: usize| {
            at.is_some_and(|k| {
                let mut atoms = self.parts[k].atoms.iter();
                atoms.any(|r| r.contains(&(i as u32)))
            })
        };
        let mut atoms: Vec<Range<u32>> = Vec::new();
        for i in (0..count).filter(|&i| is_in(i) || there(i)) {
            let i = i as u32;
            match atoms.last_mut() {
                Some(last) if last.end == i => last.end += 1,
                _ => atoms.push(i..i + 1),
            }
        }
        match at {
            Some(k) => self.parts[k].atoms = atoms,
            None if atoms.is_empty() => {}
            None => self.parts.push(Part { operation, atoms }),
        }
    }

    /// How many atoms it has.
    pub fn atom_count(&self) -> usize {
        self.parts.iter().map(Part::count).sum()
    }

    /// Whether it is just what the file lists: every one of its `count` atoms, where they are.
    pub fn is_as_listed(&self, count: usize) -> bool {
        match &self.parts[..] {
            [part] => part.operation == Operation::IDENTITY && self.atom_count() == count,
            _ => false,
        }
    }
}

impl Trajectory {
    /// Assembly `which` of [`assemblies`](Self::assemblies), made: its copies' atoms one copy after
    /// another, in every frame, with their bonds and their helices and strands. It states no
    /// assemblies of its own, and [`copied`](Self::copied) says which of the file's atoms each is.
    ///
    /// # Panics
    ///
    /// If there is no such assembly.
    pub fn assembled(&self, which: usize) -> Trajectory {
        self.made_of(&self.assemblies[which].parts)
    }

    /// The system `parts` are of, made in the same way.
    pub fn made_of(&self, parts: &[Part]) -> Trajectory {
        let named = self.labels.len() == self.elements.len();
        let mut names = Names::new(self);
        let mut copied: Vec<u32> = Vec::new();
        let mut labels: Vec<AtomLabel> = Vec::new();
        let mut secondary: Vec<Span> = Vec::new();
        let mut proteins: Vec<Stretch> = Vec::new();
        let mut bonds: Vec<(u32, u32)> = Vec::new();
        let mut orders = Vec::new();
        // Where each of the file's atoms is in the copy being made.
        const NOWHERE: u32 = u32::MAX;
        let mut place = vec![NOWHERE; self.elements.len()];
        for part in parts {
            let start = copied.len();
            for atom in part.atoms.iter().cloned().flatten() {
                place[atom as usize] = copied.len() as u32;
                copied.push(atom);
            }
            if named {
                let atoms = copied[start..].iter().map(|&a| &self.labels[a as usize]);
                let renamed = names.of_copy(atoms.clone().map(|l| l.chain));
                labels.extend(atoms.map(|label| AtomLabel {
                    chain: renamed[&label.chain],
                    ..*label
                }));
                proteins.extend(self.proteins.iter().filter_map(|stretch| {
                    let chain = *renamed.get(&stretch.chain)?;
                    Some(Stretch {
                        chain,
                        ..stretch.clone()
                    })
                }));
                secondary.extend(self.secondary.iter().filter_map(|span| {
                    let chain = renamed.get(&Name::new(&span.chain))?.to_string();
                    Some(Span {
                        chain,
                        ..span.clone()
                    })
                }));
            }
            let moved = |&(a, b): &(u32, u32)| {
                let (a, b) = (place[a as usize], place[b as usize]);
                (a != NOWHERE && b != NOWHERE).then_some((a, b))
            };
            bonds.extend(self.bonds.iter().filter_map(moved));
            let order = |(bond, &order): (&(u32, u32), &Order)| Some((moved(bond)?, order));
            orders.extend(self.orders.iter().filter_map(order));
            for &atom in &copied[start..] {
                place[atom as usize] = NOWHERE;
            }
        }
        // (a copy keeps the file's order, so each pair still has its lower index first)
        bonds.sort_unstable();
        let parts = parts.to_vec();
        let frames = self.frames.map(move |frame| {
            let of_part = |part: &Part| {
                let Part { operation, atoms } = part.clone();
                let atoms = atoms.into_iter().flatten();
                atoms.map(move |a| operation.apply(frame.positions[a as usize]))
            };
            Frame {
                comment: frame.comment.clone(),
                positions: parts.iter().flat_map(of_part).collect(),
                time: frame.time,
                // (a crystal's stands where it did, beside copies that its symmetry placed; a
                // run's is not the box of a molecule put together)
                cell: frame.cell.filter(|cell| cell.filling == Filling::Crystal),
                unsmoothed: None,
            }
        });
        let values = |of: &[f32]| match of.is_empty() {
            true => Vec::new(),
            false => copied.iter().map(|&a| of[a as usize]).collect(),
        };
        let in_sequence = match self.in_sequence.is_empty() {
            true => Vec::new(),
            false => copied
                .iter()
                .map(|&a| self.in_sequence[a as usize])
                .collect(),
        };
        let made = Trajectory {
            elements: copied.iter().map(|&a| self.elements[a as usize]).collect(),
            labels,
            b_factors: values(&self.b_factors),
            confidence: self.confidence,
            occupancies: values(&self.occupancies),
            alternates: self.alternates,
            charges: values(&self.charges),
            beads: match self.beads.is_empty() {
                true => Vec::new(),
                false => copied.iter().map(|&a| self.beads[a as usize]).collect(),
            },
            frames,
            bonds,
            states_bonds: self.states_bonds,
            orders: orders.into_iter().collect(),
            secondary,
            assemblies: Vec::new(),
            copied: match self.copied.is_empty() {
                true => copied,
                false => copied.iter().map(|&a| self.copied[a as usize]).collect(),
            },
            structures: Vec::new(),
            crystal: None,
            archived: self.archived.clone(),
            in_sequence,
            proteins,
            vibrations: Vec::new(),
            domains: self.domains.clone(),
            known: self.known.clone(),
            neighbours: Vec::new(),
            values: None,
            fit: None,
            displaced: None,
        };
        match self.structures.first() {
            Some(one) => made.named(one.name.clone()),
            None => made,
        }
    }
}

/// The names given to copies of a file's chains.
struct Names {
    /// The file's chains, whose names no copy is given.
    taken: HashSet<Name>,
    /// How many copies each has so far.
    copies: HashMap<Name, usize>,
}

impl Names {
    fn new(file: &Trajectory) -> Names {
        Names {
            taken: file.labels.iter().map(|l| l.chain).collect(),
            copies: HashMap::new(),
        }
    }

    /// The names in the next copy of `chains`, which may repeat.
    fn of_copy(&mut self, chains: impl Iterator<Item = Name>) -> HashMap<Name, Name> {
        let mut names = HashMap::new();
        for chain in chains {
            if names.contains_key(&chain) {
                continue;
            }
            let copy = self.copies.entry(chain).or_default();
            *copy += 1;
            let mut name = chain;
            if *copy > 1 {
                name = format!("{chain}-{copy}").into();
                while self.taken.contains(&name) {
                    *copy += 1;
                    name = format!("{chain}-{copy}").into();
                }
            }
            names.insert(chain, name);
        }
        names
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_copy_is_moved_and_not_changed() {
        let (s, c) = (0.6_f64.sin(), 0.6_f64.cos());
        let moved = |rotation, translation| {
            Operation {
                rotation,
                translation,
            }
            .is_rigid()
        };
        let turned = [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]];
        let mirrored = [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        // (as files write it: six decimals)
        let rounded = turned.map(|row| row.map(|v| (v * 1e6).round() / 1e6));
        for rotation in [turned, mirrored, rounded] {
            assert!(moved(rotation, [120.0, -35.5, 0.0]));
        }
        let stretched = [[2.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let sheared = [[1.0, 0.5, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let spoiled = [[1.0, 0.0, 0.0], [0.0, -1e308, 0.0], [0.0, 0.0, 1.0]];
        let unknown = [[1.0, 0.0, 0.0], [0.0, f64::NAN, 0.0], [0.0, 0.0, 1.0]];
        for rotation in [stretched, sheared, spoiled, unknown] {
            assert!(!moved(rotation, [0.0; 3]), "{rotation:?}");
        }
        assert!(!moved(turned, [0.0, 2e7, 0.0]));
        assert!(!moved(turned, [0.0, f64::NAN, 0.0]));
    }

    use crate::secondary::Secondary;
    use crate::Element;

    /// A half turn about z, then 10 Å along x.
    const HALF_TURN: Operation = Operation {
        rotation: [[-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0]],
        translation: [10.0, 0.0, 0.0],
    };

    /// Chain A's carbon and oxygen, doubly bonded, and chain B's zinc; two frames.
    fn file() -> Trajectory {
        let mut t = Trajectory::single(
            "a file",
            vec![Element::C, Element::O, Element::parse("Zn").expect("zinc")],
            vec![[1.0, 2.0, 3.0], [2.0, 2.0, 3.0], [5.0, 0.0, 0.0]],
        );
        let mut later = (*t.frames.at(0)).clone();
        later.positions[0][2] = 4.0;
        t.frames.push(later);
        t.labels = [("C", "A"), ("O", "A"), ("ZN", "B")]
            .map(|(name, chain)| AtomLabel {
                name: name.into(),
                chain: chain.into(),
                ..AtomLabel::default()
            })
            .to_vec();
        t.b_factors = vec![1.0, 2.0, 3.0];
        t.bonds = vec![(0, 1), (0, 2)];
        t.orders = [((0, 1), Order::Double)].into();
        t.secondary = vec![Span {
            structure: 0,
            kind: Secondary::Helix,
            chain: "A".into(),
            first: "1".into(),
            last: "9".into(),
        }];
        t
    }

    #[test]
    fn operations_turn_then_move_and_follow_one_another() {
        assert_eq!(HALF_TURN.apply([1.0, 2.0, 3.0]), [9.0, -2.0, 3.0]);
        let twice = HALF_TURN.after(&HALF_TURN);
        assert_eq!(twice, Operation::IDENTITY);
        let shift = Operation {
            translation: [0.0, 1.0, 0.0],
            ..Operation::IDENTITY
        };
        let both = HALF_TURN.after(&shift);
        let p = [1.0, 2.0, 3.0];
        assert_eq!(both.apply(p), HALF_TURN.apply(shift.apply(p)));
    }

    #[test]
    fn a_copy_has_its_atoms_bonds_and_structure_under_its_own_chain() {
        let mut t = file();
        let mut dimer = Assembly::new("1", "dimeric");
        dimer.add(Operation::IDENTITY, 3, |i| i < 2);
        // The zinc, stated apart, goes with the atoms already there: its bond to them stays.
        dimer.add(Operation::IDENTITY, 3, |i| i == 2);
        dimer.add(HALF_TURN, 3, |i| i < 2);
        assert_eq!(dimer.parts.len(), 2);
        assert_eq!((dimer.atom_count(), dimer.is_as_listed(3)), (5, false));
        t.assemblies.push(dimer);

        let made = t.assembled(0);
        let chains: Vec<&str> = made.labels.iter().map(|l| l.chain.as_str()).collect();
        assert_eq!(chains, ["A", "A", "B", "A-2", "A-2"]);
        assert_eq!(made.copied, [0, 1, 2, 0, 1]);
        assert_eq!(made.elements[3..], t.elements[..2]);
        assert_eq!(made.b_factors, [1.0, 2.0, 3.0, 1.0, 2.0]);
        assert_eq!(made.bonds, [(0, 1), (0, 2), (3, 4)]);
        let double = Order::Double;
        assert_eq!(made.orders, [((0, 1), double), ((3, 4), double)].into());
        let helices: Vec<&str> = made.secondary.iter().map(|s| s.chain.as_str()).collect();
        assert_eq!(helices, ["A", "A-2"]);
        assert_eq!(made.frames.at(0).positions[3], [9.0, -2.0, 3.0]);
        assert_eq!(made.frames.at(1).positions[3], [9.0, -2.0, 4.0]);
        assert!(made.assemblies.is_empty());
    }

    #[test]
    fn an_assembly_can_be_what_the_file_lists() {
        let mut same = Assembly::new("1", "");
        same.add(Operation::IDENTITY, 3, |_| true);
        assert!(same.is_as_listed(3));
        assert!(!same.is_as_listed(4));
        let mut moved = Assembly::new("2", "");
        moved.add(HALF_TURN, 3, |_| true);
        assert!(!moved.is_as_listed(3));
        // Chains the file does not have add nothing.
        moved.add(Operation::IDENTITY, 3, |_| false);
        assert_eq!(moved.parts.len(), 1);
    }

    #[test]
    fn a_copy_is_not_given_the_name_of_a_chain_of_the_file() {
        let mut t = file();
        t.labels[2].chain = "A-2".into();
        let mut two = Assembly::new("1", "");
        two.add(Operation::IDENTITY, 3, |_| true);
        two.add(HALF_TURN, 3, |i| i < 2);
        t.assemblies.push(two);
        let made = t.assembled(0);
        assert_eq!(made.labels[2].chain, "A-2");
        assert_eq!(made.labels[3].chain, "A-3");
    }
}
