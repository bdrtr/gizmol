//! A site: the residues within reach of some atoms' residues — a ligand's binding pocket, or what
//! surrounds an amino acid. What PyMOL writes `byres all within 5 of byres sele`.
//!
//! Whole residues, both ways: picking one atom of a heme takes in the heme, and an amino acid
//! with one atom within reach is shown entire, side chain and backbone, so what holds the ligand
//! reads as residues. Water is taken in too: a water bridging a ligand to its protein is part of
//! the site. An atom the file does not place in a residue (XYZ) is a residue of its own.
//!
//! The site is found in one frame and kept as the trajectory plays, as a selection is.

use std::ops::Range;

use crate::model::distance;
use crate::polymer::residues;
use crate::Trajectory;

/// How near an atom of a residue must come to the atoms a site is around for the residue to be
/// in it, Å: the usual reach of a binding site — contact, hydrogen bonds, the first shell of
/// water.
pub const REACH: f64 = 5.0;

/// The residues within reach of some atoms' residues.
#[derive(Clone, Debug, PartialEq)]
pub struct Site {
    /// Whether each atom is in it.
    pub atoms: Vec<bool>,
    /// How many residues it takes in, those it is around too.
    pub residues: usize,
    /// The centre of the box around its atoms, Å, in the frame it was found in.
    pub centre: [f64; 3],
    /// The radius of the sphere about the centre that holds its atoms, Å.
    pub radius: f64,
}

impl Site {
    /// The residues with an atom within `reach` Å, in frame `frame`, of an atom of the residues
    /// `around` are in, theirs included. None when `around` is empty.
    pub fn around(
        trajectory: &Trajectory,
        around: &[u32],
        frame: usize,
        reach: f64,
    ) -> Option<Site> {
        if around.is_empty() {
            return None;
        }
        let count = trajectory.elements.len();
        let ranges: Vec<Range<u32>> = if trajectory.labels.len() == count {
            residues(&trajectory.labels).collect()
        } else {
            (0..count as u32).map(|i| i..i + 1).collect()
        };
        let mut residue_of = vec![0; count];
        for (r, range) in ranges.iter().enumerate() {
            for atom in range.clone() {
                residue_of[atom as usize] = r;
            }
        }
        let positions = &trajectory.frames[frame].positions;
        let mut taken = vec![false; ranges.len()];
        for &atom in around {
            taken[residue_of[atom as usize]] = true;
        }
        let core: Vec<[f64; 3]> = (0..count)
            .filter(|&i| taken[residue_of[i]])
            .map(|i| positions[i])
            .collect();
        // Only atoms in the box around the core, grown by the reach, can be within it.
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for p in &core {
            for k in 0..3 {
                lo[k] = lo[k].min(p[k] - reach);
                hi[k] = hi[k].max(p[k] + reach);
            }
        }
        let in_box = |p: &[f64; 3]| (0..3).all(|k| (lo[k]..=hi[k]).contains(&p[k]));
        for (i, p) in positions.iter().enumerate() {
            let r = residue_of[i];
            if !taken[r] && in_box(p) && core.iter().any(|c| distance(*c, *p) <= reach) {
                taken[r] = true;
            }
        }
        let atoms: Vec<bool> = (0..count).map(|i| taken[residue_of[i]]).collect();
        let shown: Vec<[f64; 3]> = (0..count)
            .filter(|&i| atoms[i])
            .map(|i| positions[i])
            .collect();
        let (centre, radius) = bounds(&shown);
        Some(Site {
            atoms,
            residues: taken.iter().filter(|&&t| t).count(),
            centre,
            radius,
        })
    }
}

/// The centre of the box around `points`, and the radius about it that holds them.
fn bounds(points: &[[f64; 3]]) -> ([f64; 3], f64) {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in points {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let centre = [0, 1, 2].map(|k| (lo[k] + hi[k]) / 2.0);
    let radius = points
        .iter()
        .map(|p| distance(*p, centre))
        .fold(0.0, f64::max);
    (centre, radius)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats::pdb;

    #[test]
    fn a_site_is_the_residues_within_reach_of_the_picked_ones() {
        let t = pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("crambin reads");
        let ranges: Vec<Range<u32>> = residues(&t.labels).collect();
        // One atom of Tyr 29's side chain: the site is around all of Tyr 29.
        let tyr = &ranges[28];
        assert_eq!(t.labels[tyr.start as usize].residue, "TYR");
        let site = Site::around(&t, &[tyr.start + 8], 0, REACH).expect("a site");
        let positions = &t.frames[0].positions;
        let near = |r: &Range<u32>| {
            r.clone().any(|i| {
                tyr.clone()
                    .any(|j| distance(positions[i as usize], positions[j as usize]) <= REACH)
            })
        };
        // Exactly the residues with an atom within reach, whole.
        let mut inside = 0;
        for r in &ranges {
            let shown: Vec<bool> = r.clone().map(|i| site.atoms[i as usize]).collect();
            assert!(
                shown.iter().all(|&s| s == shown[0]),
                "a residue is taken whole"
            );
            assert_eq!(shown[0], near(r), "residue {}", t.labels[r.start as usize]);
            inside += usize::from(shown[0]);
        }
        assert_eq!(site.residues, inside);
        assert!((5..46).contains(&inside), "{inside} of 46");
        // Its atoms are all within its radius of its centre.
        for (i, p) in positions.iter().enumerate().filter(|(i, _)| site.atoms[*i]) {
            assert!(distance(*p, site.centre) <= site.radius + 1e-9, "atom {i}");
        }
    }

    #[test]
    fn without_residues_each_atom_is_its_own() {
        let t = crate::samples::water_stretch(4);
        // O at the origin, its hydrogens about 1 Å away: within 0.5 Å, the oxygen alone.
        let alone = Site::around(&t, &[0], 0, 0.5).expect("a site");
        assert_eq!((alone.atoms, alone.residues), (vec![true, false, false], 1));
        let all = Site::around(&t, &[0], 0, REACH).expect("a site");
        assert_eq!(all.residues, 3);
        assert!(Site::around(&t, &[], 0, REACH).is_none());
    }
}
