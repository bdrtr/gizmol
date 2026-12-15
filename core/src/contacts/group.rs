//! Several atoms that a contact is with the middle of: a ring's, a charged group's.

use crate::vector::{add, cross, normalised, scale, sub};

/// The most atoms of one.
const MOST: usize = 6;

/// A few atoms and their middle.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Group {
    atoms: [u32; MOST],
    count: u8,
}

impl Group {
    /// The one of `atoms`; none of no atoms, or of more than there are in a ring.
    pub(crate) fn of(atoms: &[u32]) -> Option<Group> {
        let count = u8::try_from(atoms.len()).ok()?;
        let mut kept = [0; MOST];
        kept.get_mut(..atoms.len())?.copy_from_slice(atoms);
        (count > 0).then_some(Group { atoms: kept, count })
    }

    /// Its atoms: a ring's, each beside the next.
    pub fn atoms(&self) -> &[u32] {
        &self.atoms[..usize::from(self.count)]
    }

    /// Its middle, with the atoms at `positions`.
    pub fn middle(&self, positions: &[[f64; 3]]) -> [f64; 3] {
        let atoms = self.atoms().iter().map(|&atom| positions[atom as usize]);
        scale(atoms.fold([0.0; 3], add), 1.0 / f64::from(self.count))
    }

    /// The way that a ring faces.
    pub(crate) fn normal(&self, positions: &[[f64; 3]]) -> [f64; 3] {
        let middle = self.middle(positions);
        let from_middle = |atom: &u32| sub(positions[*atom as usize], middle);
        let ways: Vec<[f64; 3]> = self.atoms().iter().map(from_middle).collect();
        let next = ways.iter().cycle().skip(1);
        let turns = ways.iter().zip(next).map(|(&a, &b)| cross(a, b));
        normalised(turns.fold([0.0; 3], add))
    }
}
