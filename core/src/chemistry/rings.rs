//! The flat rings of a system, of five atoms and of six: benzene's and phenylalanine's, histidine's, the
//! two each of tryptophan and of a purine base. Each atom has a double bond to share or a lone pair that
//! goes with one, so that a pyrimidine base's counts too, aromatic or not by the book: they stack alike.

use super::*;
use crate::contacts::Group;

/// How far an atom may be from a ring's plane, Å, where no bond orders say that the ring is flat:
/// cyclohexane's are 0.25 from it.
const BENT: f64 = 0.2;

impl Reading<'_> {
    /// Every flat ring, its atoms one after another along it, from the one that is listed first.
    pub(super) fn rings(&self) -> Vec<Group> {
        let count = self.trajectory.elements.len() as u32;
        let fits: Vec<bool> = (0..count).map(|atom| self.fits_a_ring(atom)).collect();
        let mut rings = Vec::new();
        let mut path = Vec::with_capacity(6);
        for first in (0..count).filter(|&atom| fits[atom as usize]) {
            path.push(first);
            self.close(&fits, &mut path, &mut rings);
            path.pop();
        }
        rings
    }

    /// Adds to `rings` those that go on from `path`, whose first atom is listed before their others.
    fn close(&self, fits: &[bool], path: &mut Vec<u32>, rings: &mut Vec<Group>) {
        let (first, last) = (path[0], path[path.len() - 1]);
        // (each is found both ways round, and taken one way)
        if path.len() >= 5 && self.near.at(last).contains(&first) && path[1] < last {
            rings.extend(Group::of(path).filter(|ring| self.is_ring(ring)));
        }
        if path.len() == 6 {
            return;
        }
        for &next in self.near.at(last) {
            if next > first && fits[next as usize] && !path.contains(&next) {
                path.push(next);
                self.close(fits, path, rings);
                path.pop();
            }
        }
    }

    /// Whether `atom` may be in one: a carbon with a double bond, or a nitrogen, an oxygen or a sulphur
    /// beside one.
    fn fits_a_ring(&self, atom: u32) -> bool {
        let near = self.near.at(atom);
        if !(2..=3).contains(&near.len()) || self.heavy(atom).count() < 2 {
            return false;
        }
        match self.trajectory.elements[atom as usize].symbol() {
            "C" => self.is_unsaturated(atom),
            "N" | "O" | "S" => self.is_conjugated(atom),
            _ => false,
        }
    }

    /// Whether the atoms of `ring`, each bonded to the next, are one: with no shorter way across, and
    /// flat where that is not known.
    fn is_ring(&self, ring: &Group) -> bool {
        let atoms = ring.atoms();
        let count = atoms.len();
        let has_chord = (0..count).any(|i| {
            let across = (i + 2..count).filter(|&j| j - i != count - 1);
            let mut across = across.map(|j| atoms[j]);
            across.any(|other| self.near.at(atoms[i]).contains(&other))
        });
        let is_known = atoms.iter().all(|&atom| self.known[atom as usize]);
        let is_flat = || {
            let (middle, normal) = (ring.middle(self.positions), ring.normal(self.positions));
            let mut each = atoms.iter().map(|&atom| self.positions[atom as usize]);
            each.all(|p| dot(sub(p, middle), normal).abs() < BENT)
        };
        !has_chord && (is_known || is_flat())
    }
}
