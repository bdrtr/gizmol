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
use crate::cells::Cells;
use crate::contacts::{Chemistry, Contact, Joining, Kind, Which};
use crate::polymer::is_water;
use crate::polymer::Polymer;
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

/// How near an atom of one chain is to one of another at most, where either can keep water from the other, Å:
/// twice the widest atom and the water.
const REACH: f64 = 7.6;

/// A chain of a protein, of DNA or of RNA: what has interfaces with others like it.
#[derive(Clone, Debug, PartialEq)]
pub struct Chain {
    /// What it is called: its chain's name, and before it its structure's where there are several.
    pub name: String,
    /// Its atoms.
    pub atoms: Vec<bool>,
}

/// The chains of `trajectory` that have an atom `marked`, in the file's order: of each, the amino acids and
/// nucleotides that are in `polymer`, and nothing bound to them.
pub fn chains(trajectory: &Trajectory, polymer: &Polymer, marked: &[bool]) -> Vec<Chain> {
    let count = trajectory.elements.len();
    let several = trajectory.structures.len() > 1;
    let mut found: Vec<((usize, String), Vec<bool>)> = Vec::new();
    for (atoms, trace) in polymer.monomers() {
        let (structure, chain) = trajectory.chain_of(trace as usize);
        let key = (structure, chain.to_string());
        let at = match found.iter().position(|(of, _)| *of == key) {
            Some(at) => at,
            None => {
                found.push((key, vec![false; count]));
                found.len() - 1
            }
        };
        atoms.for_each(|atom| found[at].1[atom as usize] = true);
    }
    let is_wanted = |atoms: &Vec<bool>| atoms.iter().zip(marked).any(|(is, marked)| *is && *marked);
    let named = |(structure, chain): (usize, String)| {
        let chain = if chain.is_empty() {
            "—".to_string()
        } else {
            chain
        };
        match trajectory.structures.get(structure).filter(|_| several) {
            Some(of) => format!("{} {chain}", of.name),
            None => chain,
        }
    };
    let wanted = found.into_iter().filter(|(_, atoms)| is_wanted(atoms));
    let chains = wanted.map(|(key, atoms)| Chain {
        name: named(key),
        atoms,
    });
    chains.collect()
}

/// The interface of two chains, in short.
#[derive(Clone, Debug, PartialEq)]
pub struct Between {
    /// Which two, by their places among the chains.
    pub chains: [usize; 2],
    /// Its area, Å², and what is buried of each.
    pub area: f64,
    /// What is buried of each of the two, Å².
    pub buried: [f64; 2],
    /// How many residues of each are at it.
    pub residues: [usize; 2],
    /// The atoms of those residues.
    pub atoms: Vec<u32>,
    /// How many contacts of each kind cross it.
    pub held: Vec<(Kind, usize)>,
}

impl Between {
    /// How many contacts of `kind` cross it.
    pub fn count(&self, kind: Kind) -> usize {
        let found = self.held.iter().find(|(of, _)| *of == kind);
        found.map_or(0, |(_, count)| *count)
    }

    /// It in a line: which two, how large, and what crosses it.
    pub fn said(&self, chains: &[Chain]) -> String {
        let [first, second] = self.chains.map(|k| chains[k].name.as_str());
        let held = self
            .held
            .iter()
            .filter(|(kind, _)| matches!(kind, Kind::Hydrogen | Kind::Salt));
        let held = held.map(|(kind, count)| format!("{count} {}", kind.name(*count)));
        let held = held.collect::<Vec<_>>().join(", ");
        match held.is_empty() {
            true => format!("{first} – {second}: {:.0} Å²", self.area),
            false => format!("{first} – {second}: {:.0} Å² · {held}", self.area),
        }
    }
}

/// The interfaces between every two of `chains` that touch in frame `frame`, the largest first.
pub fn between_all(
    trajectory: &Trajectory,
    chains: &[Chain],
    chemistry: &Chemistry,
    frame: usize,
) -> Vec<Between> {
    let now = trajectory.frames.at(frame);
    let places = now.exact();
    // Which chain each atom is of, and which two have atoms near enough.
    let mut of = vec![usize::MAX; places.len()];
    for (k, chain) in chains.iter().enumerate() {
        let atoms = (0..chain.atoms.len()).filter(|&i| chain.atoms[i]);
        atoms.for_each(|i| of[i] = k);
    }
    let own: Vec<usize> = (0..places.len()).filter(|&i| of[i] != usize::MAX).collect();
    let cells = Cells::new(own.iter().map(|&i| places[i]), REACH);
    let mut near = std::collections::BTreeSet::new();
    for &i in &own {
        for other in cells.near(places[i]).map(|k| own[k as usize]) {
            let is_near =
                of[other] > of[i] && crate::model::distance(places[i], places[other]) < REACH;
            if is_near {
                near.insert([of[i], of[other]]);
            }
        }
    }
    let mut found = Vec::new();
    for pair in near {
        let [first, second] = pair.map(|k| &chains[k].atoms);
        let Ok(interface) = Interface::of(trajectory, first, second, frame) else {
            continue;
        };
        if interface.area() <= 0.0 {
            continue;
        }
        let residues = interface.residues(trajectory);
        let crossing = interface.crossing(chemistry, places);
        let held = Kind::ALL.into_iter().filter_map(|kind| {
            let count = crossing
                .iter()
                .filter(|contact| contact.kind == kind)
                .count();
            (count > 0).then_some((kind, count))
        });
        found.push(Between {
            chains: pair,
            area: interface.area(),
            buried: [interface.buried_of(0), interface.buried_of(1)],
            residues: [0, 1].map(|side| residues.iter().filter(|r| r.side == side).count()),
            atoms: interface.atoms(trajectory),
            held: held.collect(),
        });
    }
    found.sort_by(|a, b| b.area.total_cmp(&a.area));
    found
}

/// `found` between `chains` as a table: which two, how large, what is buried of each and in how many
/// residues, and how many hydrogen bonds, salt bridges and other contacts cross.
pub fn list_table(chains: &[Chain], found: &[Between]) -> String {
    let mut table = String::from(
        "chain,other chain,area (Å²),buried (Å²),other buried (Å²),residues,other residues,hydrogen bonds,salt bridges,other contacts\n",
    );
    for between in found {
        let [first, second] = between.chains.map(|k| field(&chains[k].name));
        let polar = between.count(Kind::Hydrogen) + between.count(Kind::Salt);
        let all: usize = between.held.iter().map(|(_, count)| count).sum();
        table += &format!(
            "{first},{second},{:.1},{:.1},{:.1},{},{},{},{},{}\n",
            between.area,
            between.buried[0],
            between.buried[1],
            between.residues[0],
            between.residues[1],
            between.count(Kind::Hydrogen),
            between.count(Kind::Salt),
            all - polar
        );
    }
    table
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

    fn two_sides(t: &Trajectory) -> [Vec<bool>; 2] {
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
        let [a, b] = two_sides(&t);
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
    fn every_two_chains_that_touch_have_an_interface_and_the_largest_is_first() {
        // Four amino acids as a chain, thrice: the second beside the first, the third far away.
        let residue = |chain: char, number: usize, [x, y, z]: [f64; 3]| {
            let atom = |name: &str, element: &str, [dx, dy, dz]: [f64; 3]| {
                format!(
                    "ATOM      1 {name:<4} GLY {chain}{number:4}    {:8.3}{:8.3}{:8.3}  1.00  0.00          {element:>2}\n",
                    x + dx,
                    y + dy,
                    z + dz
                )
            };
            [
                atom(" N", "N", [0.0, 0.0, 0.0]),
                atom(" CA", "C", [1.46, 0.0, 0.0]),
                atom(" C", "C", [2.0, 1.4, 0.0]),
                atom(" O", "O", [1.3, 2.4, 0.0]),
            ]
            .concat()
        };
        let chain = |chain: char, at: [f64; 3]| -> String {
            (0..4)
                .map(|k| {
                    residue(
                        chain,
                        k + 1,
                        [at[0] + 3.3 * k as f64, at[1] + 1.3 * (k % 2) as f64, at[2]],
                    )
                })
                .collect()
        };
        let text = [
            chain('A', [0.0; 3]),
            chain('B', [0.0, 0.0, 4.5]),
            chain('C', [0.0, 0.0, 60.0]),
        ]
        .concat();
        let t = pdb::parse(&text).expect("it reads");
        let polymer = Polymer::of(&t);
        let found = chains(&t, &polymer, &vec![true; t.elements.len()]);
        let names: Vec<&str> = found.iter().map(|chain| chain.name.as_str()).collect();
        assert_eq!(names, ["A", "B", "C"]);
        assert_eq!(found[0].atoms.iter().filter(|&&is| is).count(), 16);
        let chemistry = Chemistry::of(&t, &polymer, &crate::bonds::of(&t));
        let between = between_all(&t, &found, &chemistry, 0);
        assert_eq!(between.len(), 1);
        assert_eq!(between[0].chains, [0, 1]);
        assert!(between[0].area > 50.0 && between[0].residues == [4, 4]);
        assert!(between[0].said(&found).starts_with("A – B: "));
        let table = list_table(&found, &between);
        assert!(table.starts_with("chain,other chain,area (Å²),"));
        assert!(table
            .lines()
            .nth(1)
            .is_some_and(|row| row.starts_with("A,B,")));
        // Of those marked alone.
        let only_a: Vec<bool> = t.labels.iter().map(|l| l.chain.starts_with('A')).collect();
        assert_eq!(chains(&t, &polymer, &only_a).len(), 1);
    }

    #[test]
    fn two_that_are_far_apart_have_none_and_one_part_is_not_both() {
        let t = two(30.0);
        let [a, b] = two_sides(&t);
        let found = Interface::of(&t, &a, &b, 0).expect("an interface");
        assert_eq!((found.area(), found.residues(&t).len()), (0.0, 0));
        assert_eq!(found.said(&t), "they do not touch");
        assert_eq!(found.selected(&t), None);
        assert!(Interface::of(&t, &a, &a, 0).is_err());
        let water: Vec<bool> = (0..7).map(|i| i == 6).collect();
        assert!(Interface::of(&t, &a, &water, 0).is_err());
    }
}
