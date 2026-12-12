//! Residues in several conformations. A crystal holds a molecule many times over, and where they are
//! not all alike its file has the atoms of a residue once for each way it is found: its alternate
//! locations, each under a letter ([`AtomLabel::alternate`](crate::AtomLabel::alternate)), with how
//! much of the crystal is so ([`Trajectory::occupancies`]).
//!
//! The first listed of each residue's is read, or all are ([`Conformations`]). With all of them, two
//! atoms of different conformations are never there together: nothing joins them, neither a bond nor
//! a contact. What a chain has one of, its cartoon or its surface, is then of the first.

use std::ops::Range;

use crate::Trajectory;

/// Which of a residue's conformations are read.
#[doc(alias("altloc", "alternate location"))]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Conformations {
    /// The first its file lists, so that every atom is there once.
    ///
    /// Of each residue, not of the file: a ligand or a water there part of the time is often
    /// modelled under `B` alone, beside the protein's second conformation, and would be lost (in one
    /// entry of the PDB in twenty something was).
    #[default]
    First,
    /// All of them.
    All,
}

impl Trajectory {
    /// Whether any of its atoms is of one conformation and not in one place alone.
    pub(crate) fn has_letters(&self) -> bool {
        self.labels.iter().any(|label| label.alternate.is_some())
    }

    /// The places its residues are in, each with every conformation found there: most have one
    /// residue; some, where a crystal holds two sequences, have a serine and a proline.
    pub(crate) fn sites(&self) -> Vec<Range<u32>> {
        let mut sites: Vec<Range<u32>> = Vec::new();
        for residue in self.residues() {
            match sites.last_mut() {
                Some(site) if self.is_another(site.start, residue.start) => site.end = residue.end,
                _ => sites.push(residue),
            }
        }
        sites
    }

    /// Whether the residue that begins with atom `b` is another conformation of the one before it,
    /// which begins with `a`.
    pub(crate) fn is_another(&self, a: u32, b: u32) -> bool {
        let (a, b) = (a as usize, b as usize);
        let (one, other) = (&self.labels[a], &self.labels[b]);
        other.alternate.is_some()
            && one.number == other.number
            && one.chain == other.chain
            && self.structure_of(a) == self.structure_of(b)
    }

    /// Whether `residue` is of one atom, as an ion is, in however many places it was found.
    pub(crate) fn is_one_atom(&self, residue: &Range<u32>) -> bool {
        let label = |i: u32| &self.labels[i as usize];
        let is_it =
            |i: u32| label(i).alternate.is_some() && label(i).name == label(residue.start).name;
        residue.len() == 1 || residue.clone().all(is_it)
    }

    /// Of the atoms `marked`, those of one conformation of each residue, and all that are in one
    /// place alone: the first conformation that has something `wanted`, or else the first there is.
    pub(crate) fn one_of_each(&self, mut marked: Vec<bool>, wanted: &[bool]) -> Vec<bool> {
        if !self.has_letters() {
            return marked;
        }
        let letter = |i: u32| self.labels[i as usize].alternate;
        for site in self.sites() {
            let first = |of: &[bool]| {
                let mut letters = site
                    .clone()
                    .filter(|&i| of.get(i as usize) == Some(&true))
                    .map(letter);
                letters.find_map(|l| l)
            };
            let Some(kept) = first(wanted).or_else(|| first(&marked)) else {
                continue;
            };
            for i in site.clone() {
                marked[i as usize] &= letter(i).is_none_or(|l| l == kept);
            }
        }
        marked
    }
}

/// An atom's conformation among those of its residue, each a bit; nothing for one that is in all.
#[derive(Clone, Copy, Debug, Default)]
struct Place {
    own: u64,
    of_residue: u64,
    first: u64,
}

/// Which atoms are there at the same time.
#[derive(Clone, Debug, Default)]
pub(crate) struct Together {
    /// Each atom's place; none where no two are under different letters.
    places: Vec<Place>,
    /// How many letters there are, where a residue has several.
    letters: usize,
}

impl Together {
    pub fn of(trajectory: &Trajectory) -> Together {
        if !trajectory.has_letters() {
            return Together::default();
        }
        let mut places = vec![Place::default(); trajectory.elements.len()];
        let mut letters: Vec<char> = Vec::new();
        let mut has_several = false;
        for site in trajectory.sites() {
            let mut of_residue = Place::default();
            for i in site.clone().map(|i| i as usize) {
                let Some(letter) = trajectory.labels[i].alternate else {
                    continue;
                };
                let k = letters.iter().position(|l| *l == letter);
                let k = k.unwrap_or_else(|| {
                    letters.push(letter);
                    letters.len() - 1
                });
                // (past the 64th, which no file has, they are taken for one)
                places[i].own = 1 << k.min(63);
                of_residue.of_residue |= places[i].own;
                if of_residue.first == 0 {
                    of_residue.first = places[i].own;
                }
            }
            has_several |= of_residue.of_residue.count_ones() > 1;
            for place in &mut places[site.start as usize..site.end as usize] {
                let own = place.own;
                *place = Place { own, ..of_residue };
            }
        }
        if letters.len() < 2 {
            return Together::default();
        }
        Together {
            places,
            letters: if has_several {
                letters.len().min(64)
            } else {
                0
            },
        }
    }

    /// Whether atoms `a` and `b` are ever there together: both under one letter, or one of them in
    /// one place alone. Two residues under two letters are not, though neither has the other's: a
    /// water is modelled under `A` alone where the side chain's `B` is in its way.
    pub fn are(&self, a: u32, b: u32) -> bool {
        let at = |i: u32| self.places.get(i as usize);
        let (Some(a), Some(b)) = (at(a), at(b)) else {
            return true;
        };
        a.own == 0 || b.own == 0 || a.own == b.own
    }

    /// Whether `a` is what there is of its residue when `b` is there, though under another letter:
    /// its residue has none under `b`'s, and `a` is of its first.
    pub fn stands_in(&self, a: u32, b: u32) -> bool {
        let (a, b) = (self.places[a as usize], self.places[b as usize]);
        a.of_residue & b.own == 0 && a.own == a.first
    }

    /// Whether atom `i` is of one of several conformations of its residue, all of them read.
    pub fn is_one_of_several(&self, i: usize) -> bool {
        let place = self.places.get(i);
        place.is_some_and(|p| p.own != 0 && p.own != p.of_residue)
    }

    /// Which atoms are there at a time, once for each letter: those under it and, of a residue that
    /// has none, those of its first conformation. None where every residue is in one.
    pub fn each(&self) -> Vec<Vec<bool>> {
        let of_one = |k: usize| {
            let letter = 1 << k;
            let is_there = |p: &Place| match p.of_residue & letter {
                0 => p.own == p.first,
                _ => p.own == letter,
            };
            let is_there = |p: &Place| p.own == 0 || is_there(p);
            self.places.iter().map(is_there).collect()
        };
        (0..self.letters).map(of_one).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{AtomLabel, Element};

    /// Atoms of chain A, each of a residue's number and name, under a letter.
    fn system(atoms: &[(u32, &str, Option<char>)]) -> Trajectory {
        let count = atoms.len();
        let mut t = Trajectory::single("", vec![Element::C; count], vec![[0.0; 3]; count]);
        let label = |&(number, residue, alternate): &(u32, &str, Option<char>)| AtomLabel {
            number: number.to_string().into(),
            residue: residue.into(),
            chain: "A".into(),
            alternate,
            ..AtomLabel::default()
        };
        t.labels = atoms.iter().map(label).collect();
        t
    }

    #[test]
    fn what_is_there_together_goes_by_the_letters_of_both_residues() {
        let (a, b, c) = (Some('A'), Some('B'), Some('C'));
        let t = system(&[
            (1, "SER", None),
            (1, "SER", a),
            (1, "SER", b),
            (2, "GLY", b),
            (2, "GLY", c),
            (3, "HOH", c),
            (4, "HOH", a),
        ]);
        let together = Together::of(&t);
        let are = |a: u32, b: u32| {
            assert_eq!(together.are(a, b), together.are(b, a));
            together.are(a, b)
        };
        // With what is in one place, everything; not two letters of a residue.
        assert!((1..7).all(|i| are(0, i)));
        assert!(!are(1, 2) && are(2, 3));
        assert!(!are(1, 4) && !are(1, 3) && !are(2, 4));
        assert!(are(4, 5) && are(1, 6) && !are(2, 6) && !are(5, 6));
        // 1 has no C and 2 no A: with C of the one there is A of the other, and with A, B.
        let stands_in = |a: u32, b: u32| together.stands_in(a, b);
        assert!(stands_in(1, 4) && !stands_in(2, 4));
        assert!(stands_in(3, 1) && !stands_in(4, 1) && !stands_in(1, 3));
        // Nor are two of which the first conformation alone was read; but there is one system then.
        let t = system(&[(1, "SER", a), (2, "GLY", b)]);
        assert!(!Together::of(&t).are(0, 1) && Together::of(&t).each().is_empty());
        let t = system(&[(1, "SER", a), (2, "GLY", a)]);
        assert!(Together::of(&t).are(0, 1) && Together::of(&t).places.is_empty());
    }

    #[test]
    fn the_system_is_seen_once_for_each_conformation() {
        let (a, b, c) = (Some('A'), Some('B'), Some('C'));
        let t = system(&[
            (1, "SER", None),
            (1, "SER", a),
            (1, "SER", b),
            (2, "GLY", b),
            (2, "GLY", c),
        ]);
        let seen = Together::of(&t).each().into_iter();
        let seen = seen.map(|there| (0..5).filter(|&i| there[i]).collect::<Vec<usize>>());
        let seen: Vec<Vec<usize>> = seen.collect();
        assert_eq!(seen, [[0, 1, 3], [0, 2, 3], [0, 1, 4]]);
    }

    #[test]
    fn two_residues_under_one_number_are_one_place() {
        let (a, b) = (Some('A'), Some('B'));
        let t = system(&[
            (21, "THR", None),
            (22, "PRO", None),
            (22, "PRO", a),
            (22, "SER", b),
            (23, "GLU", b),
        ]);
        assert_eq!(t.residues().count(), 4);
        assert_eq!(t.sites(), [0..1, 1..4, 4..5]);
        let residues: Vec<Range<u32>> = t.residues().collect();
        assert_eq!(t.residues_owning(&residues), [0, 1, 1, 3]);
        // One of each: the first, or the one that is wanted.
        let one = |wanted: &[usize]| {
            let wanted: Vec<bool> = (0..5).map(|i| wanted.contains(&i)).collect();
            let kept = t.one_of_each(vec![true; 5], &wanted);
            (0..5).filter(|&i| kept[i]).collect::<Vec<usize>>()
        };
        assert_eq!(one(&[]), [0, 1, 2, 4]);
        assert_eq!(one(&[3]), [0, 1, 3, 4]);
        // Without letters two residues under one number are two places.
        let t = system(&[(22, "PRO", None), (22, "SER", None)]);
        assert_eq!(t.sites().len(), 2);
    }
}
