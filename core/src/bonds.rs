//! Bonds from distances: two atoms are bonded when they are closer than the sum of their covalent
//! radii plus [`TOLERANCE`], and farther apart than [`MIN_DISTANCE`] — the criterion Jmol and
//! Open Babel use. A file that states its bonds (PDB's CONECT, a topology) knows better; an XYZ
//! file states none, and this is how every viewer draws one. An atom of no known element, such as
//! the massless site of a water model, is bonded to nothing that way.
//!
//! The search hashes atoms into cubic cells as wide as the longest bond the elements present
//! could make, so each atom is compared only with the 27 cells around it: linear in the atoms,
//! not quadratic.

use crate::cells::Cells;
use crate::conformations::Together;
use crate::parallel::in_parallel;
use crate::polymer::is_water;
use crate::unit_cell::Lattice;
use crate::vector::{length, sub};
use crate::{Element, Filling, Trajectory, UnitCell};

/// What a bond is that is not single.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Order {
    /// Two pairs of electrons.
    Double,
    /// Three.
    Triple,
    /// One of a ring whose file says it is aromatic, and not which of its bonds to write double.
    Aromatic,
}

/// Added to the sum of two covalent radii, Å.
pub const TOLERANCE: f64 = 0.45;
/// Closer than this, Å, two atoms are an error in the file (a duplicate), not a bond.
pub const MIN_DISTANCE: f64 = 0.4;

fn cutoff(a: Element, b: Element) -> f64 {
    a.covalent_radius() + b.covalent_radius() + TOLERANCE
}

fn bonded(a: Element, b: Element, pa: [f64; 3], pb: [f64; 3]) -> bool {
    let d2 = (0..3).map(|i| (pa[i] - pb[i]).powi(2)).sum::<f64>();
    let max = cutoff(a, b);
    let known = a != Element::UNKNOWN && b != Element::UNKNOWN;
    known && d2 > MIN_DISTANCE * MIN_DISTANCE && d2 < max * max
}

/// Every bond, as index pairs `(i, j)` with `i < j`, sorted. Atoms with a non-finite coordinate
/// bond to nothing.
pub fn detect(elements: &[Element], positions: &[[f64; 3]]) -> Vec<(u32, u32)> {
    assert_eq!(elements.len(), positions.len(), "one position per atom");
    among(elements, positions, |i| i)
}

/// The longest a bond between two of `elements` can be, Å.
fn longest(elements: &[Element]) -> f64 {
    let radii = elements.iter().map(|e| e.covalent_radius());
    2.0 * radii.fold(0.0, f64::max) + TOLERANCE
}

/// The bonds of the first of `points`, one per element, to any of them, each the place of the atom
/// `of` says.
fn among(
    elements: &[Element],
    points: &[[f64; 3]],
    of: impl Fn(u32) -> u32 + Sync,
) -> Vec<(u32, u32)> {
    /// How many atoms a thread takes at a time.
    const SOME: usize = 4096;
    let cells = Cells::new(points.iter().copied(), longest(elements));
    let of_some = |part: usize| {
        let mut bonds = Vec::new();
        for i in part * SOME..((part + 1) * SOME).min(elements.len()) {
            for k in cells.near(points[i]) {
                let j = of(k);
                let other = elements[j as usize];
                if j as usize > i && bonded(elements[i], other, points[i], points[k as usize]) {
                    bonds.push((i as u32, j));
                }
            }
        }
        bonds.sort_unstable();
        bonds
    };
    in_parallel(elements.len().div_ceil(SOME), of_some).concat()
}

/// The bonds of `trajectory`'s first frame, those that go from one face of `cell` in at the other
/// too, and the ones its file states.
pub(crate) fn across(trajectory: &Trajectory, cell: &UnitCell) -> Vec<(u32, u32)> {
    let (elements, first) = (&trajectory.elements, trajectory.frames.first());
    let reach = longest(elements);
    let (points, of) = Lattice::of(cell).with_images(&first.positions, reach);
    let mut bonds = among(elements, &points, |k| of[k as usize]);
    bonds.retain(|&(i, _)| !trajectory.states_bonds_of(i as usize));
    keep_apart(trajectory, &mut bonds);
    leave_alone(trajectory, &mut bonds);
    bonds.extend_from_slice(&trajectory.bonds);
    bonds.sort_unstable();
    bonds.dedup();
    bonds
}

/// Takes out of `bonds`, found by distances, those of two atoms that are never there together, of two
/// conformations ([`crate::conformations`]). A chain is not cut where a residue has no conformation
/// under the letter of the next one's: it is in its first then.
fn keep_apart(trajectory: &Trajectory, bonds: &mut Vec<(u32, u32)>) {
    let together = Together::of(trajectory);
    let name = |i: u32| trajectory.labels[i as usize].name.as_str();
    let is_link = |i: u32, j: u32| {
        matches!((name(i), name(j)), ("C", "N") | ("O3'", "P"))
            && (together.stands_in(i, j) || together.stands_in(j, i))
    };
    bonds.retain(|&(i, j)| together.are(i, j) || is_link(i, j) || is_link(j, i));
}

/// Takes out of `bonds`, found by distances in a simulation's first frame, those of a water or of an
/// ion to anything else: water comes as near to sodium as a bond is long, and goes again.
fn leave_alone(trajectory: &Trajectory, bonds: &mut Vec<(u32, u32)>) {
    let mut residue_of = vec![None; trajectory.elements.len()];
    let residues: Vec<_> = trajectory.residues().collect();
    for (k, owner) in trajectory
        .residues_owning(&residues)
        .into_iter()
        .enumerate()
    {
        let name = &trajectory.labels[residues[owner].start as usize].residue;
        let is_alone = trajectory.is_one_atom(&residues[owner]) || is_water(name);
        let atoms = residues[k].clone();
        atoms.for_each(|atom| residue_of[atom as usize] = Some((owner, is_alone)));
    }
    let goes = |of: Option<(usize, bool)>, other: Option<(usize, bool)>| {
        of.is_some_and(|(_, is_alone)| is_alone) && of != other
    };
    bonds.retain(|&(i, j)| {
        let (a, b) = (residue_of[i as usize], residue_of[j as usize]);
        !goes(a, b) && !goes(b, a)
    });
}

/// The bonds to draw for a trajectory: the ones its file states, and the ones the first frame's
/// distances show, sorted, each once; of a file that states all of its bonds
/// ([`Trajectory::states_bonds`]), those alone. Taken from the first frame and kept for the others: a
/// trajectory's topology does not change when an atom strays, and a bond that flickered in and
/// out from frame to frame would hide what the atoms are doing. Atoms of two structures, one laid
/// over the other, are never bonded, nor are two that are never there together, of a residue in
/// several conformations ([`crate::conformations`]); nor, in a simulation's box, is a water or an ion to anything
/// else, nor are two atoms a whole box apart that are beside each other across its faces.
pub fn of(trajectory: &Trajectory) -> Vec<(u32, u32)> {
    let first = trajectory.frames.first();
    let mut bonds = detect(&trajectory.elements, &first.positions);
    bonds.retain(|&(i, j)| {
        [i, j]
            .iter()
            .all(|&k| !trajectory.states_bonds_of(k as usize))
    });
    keep_apart(trajectory, &mut bonds);
    // In a crystal of chemistry's, an oxide or a salt, two metals that lie near are not bonded: each is
    // held by what is between them.
    if trajectory.is_of_atoms_alone() {
        let is_metal = |i: u32| trajectory.elements[i as usize].is_metal();
        bonds.retain(|&(i, j)| !(is_metal(i) && is_metal(j)));
    }
    let cell = first.cell.filter(|cell| cell.filling != Filling::Crystal);
    if cell.is_some() {
        leave_alone(trajectory, &mut bonds);
    }
    if trajectory.structures.len() > 1 {
        let of = |i: u32| trajectory.structure_of(i as usize);
        bonds.retain(|&(i, j)| of(i) == of(j));
    }
    let lattice = cell.map(|cell| Lattice::of(&cell));
    let is_near = |&&(i, j): &&(u32, u32)| {
        let apart = sub(first.positions[j as usize], first.positions[i as usize]);
        let nearest = lattice.as_ref().map(|l| l.nearest(apart));
        nearest.is_none_or(|nearest| length(apart) < length(nearest) + 1e-3)
    };
    bonds.extend(trajectory.bonds.iter().filter(is_near));
    bonds.sort_unstable();
    bonds.dedup();
    bonds
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every pair, the plain way: what the cells must agree with.
    fn brute(elements: &[Element], positions: &[[f64; 3]]) -> Vec<(u32, u32)> {
        let mut bonds = Vec::new();
        for i in 0..elements.len() {
            for j in i + 1..elements.len() {
                let finite = positions[i]
                    .iter()
                    .chain(&positions[j])
                    .all(|v| v.is_finite());
                if finite && bonded(elements[i], elements[j], positions[i], positions[j]) {
                    bonds.push((i as u32, j as u32));
                }
            }
        }
        bonds
    }

    #[test]
    fn the_cells_find_what_every_pair_finds() {
        // A jittered lattice of C, H, O and S at bond-like spacings, from a fixed LCG, with some
        // atoms at negative coordinates so cells on both sides of zero are crossed.
        let mut seed = 0x2545_F491_4F6C_DD1Du64;
        let mut next = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        let kinds = [
            Element::C,
            Element::H,
            Element::O,
            Element::from_number(16).unwrap(),
        ];
        let (mut elements, mut positions) = (Vec::new(), Vec::new());
        for i in 0..12 {
            for j in 0..12 {
                for k in 0..6 {
                    elements.push(kinds[(i + 2 * j + 3 * k) % 4]);
                    positions
                        .push([i, j, k].map(|c| (c as f64 - 5.0) * 1.1 + (next() - 0.5) * 0.6));
                }
            }
        }
        positions[7] = [f64::NAN, 0.0, 0.0];
        let bonds = detect(&elements, &positions);
        assert!(bonds.len() > 500, "the lattice bonds: {}", bonds.len());
        assert_eq!(bonds, brute(&elements, &positions));
        assert!(bonds.iter().all(|&(i, j)| i != 7 && j != 7));
    }

    #[test]
    fn a_duplicate_atom_is_not_a_bond() {
        let bonds = detect(&[Element::C, Element::C], &[[0.0; 3], [0.1, 0.0, 0.0]]);
        assert!(bonds.is_empty());
    }

    #[test]
    fn a_stated_bond_is_added_once() {
        // Fe–O at 3.0 Å: too long for the distances, stated by the file; O–H found by both.
        let mut t = Trajectory::single(
            "",
            vec![Element::from_number(26).unwrap(), Element::O, Element::H],
            vec![[0.0; 3], [3.0, 0.0, 0.0], [3.96, 0.0, 0.0]],
        );
        assert_eq!(of(&t), [(1, 2)]);
        t.bonds = vec![(0, 1), (1, 2)];
        assert_eq!(of(&t), [(0, 1), (1, 2)]);
    }

    #[test]
    fn nothing_to_bond() {
        assert!(detect(&[], &[]).is_empty());
        assert!(detect(&[Element::H], &[[0.0; 3]]).is_empty());
    }
}
