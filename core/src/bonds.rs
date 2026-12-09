//! Bonds from distances: two atoms are bonded when they are closer than the sum of their covalent
//! radii plus [`TOLERANCE`], and farther apart than [`MIN_DISTANCE`] — the criterion Jmol and
//! Open Babel use. A file that states its bonds (PDB's CONECT, a topology) knows better; an XYZ
//! file states none, and this is how every viewer draws one.
//!
//! The search hashes atoms into cubic cells as wide as the longest bond the elements present
//! could make, so each atom is compared only with the 27 cells around it: linear in the atoms,
//! not quadratic.

use std::collections::HashMap;

use crate::{Element, Trajectory};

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
    d2 > MIN_DISTANCE * MIN_DISTANCE && d2 < max * max
}

/// Every bond, as index pairs `(i, j)` with `i < j`, sorted. Atoms with a non-finite coordinate
/// bond to nothing.
pub fn detect(elements: &[Element], positions: &[[f64; 3]]) -> Vec<(u32, u32)> {
    assert_eq!(elements.len(), positions.len(), "one position per atom");
    let finite = |p: &[f64; 3]| p.iter().all(|v| v.is_finite());
    let Some(widest) = elements
        .iter()
        .map(|e| e.covalent_radius())
        .reduce(f64::max)
    else {
        return Vec::new();
    };
    let cell = 2.0 * widest + TOLERANCE;
    let key = |p: &[f64; 3]| p.map(|v| (v / cell).floor() as i64);

    let mut grid: HashMap<[i64; 3], Vec<u32>> = HashMap::new();
    for (i, p) in positions.iter().enumerate() {
        if finite(p) {
            grid.entry(key(p)).or_default().push(i as u32);
        }
    }
    let mut bonds = Vec::new();
    for (i, p) in positions.iter().enumerate() {
        if !finite(p) {
            continue;
        }
        let [x, y, z] = key(p);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let Some(others) = grid.get(&[x + dx, y + dy, z + dz]) else {
                        continue;
                    };
                    for &j in others {
                        let ju = j as usize;
                        if ju > i && bonded(elements[i], elements[ju], *p, positions[ju]) {
                            bonds.push((i as u32, j));
                        }
                    }
                }
            }
        }
    }
    bonds.sort_unstable();
    bonds
}

/// The bonds to draw for a trajectory: the ones its file states, and the ones the first frame's
/// distances show, sorted, each once. Taken from the first frame and kept for the others: a
/// trajectory's topology does not change when an atom strays, and a bond that flickered in and
/// out from frame to frame would hide what the atoms are doing.
pub fn of(trajectory: &Trajectory) -> Vec<(u32, u32)> {
    let mut bonds = detect(&trajectory.elements, &trajectory.frames[0].positions);
    bonds.extend_from_slice(&trajectory.bonds);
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
