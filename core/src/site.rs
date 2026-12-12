//! A site: the part of a system a view is narrowed to — a ligand's binding pocket, what surrounds
//! an amino acid — and where it is, for the camera to go to.
//!
//! Most are the residues within [`REACH`] of something, which a selection says: `residues within 5
//! of HEM`. Whole residues, so that what holds the ligand reads as residues, and the water that
//! bridges it to its protein with them.

use std::collections::HashSet;
use std::ops::Range;

use crate::model::distance;
use crate::select::Selection;
use crate::Trajectory;

/// How near an atom of a residue must come to the atoms a site is around for the residue to be
/// in it, Å: the usual reach of a binding site — contact, hydrogen bonds, the first shell of
/// water.
pub const REACH: f64 = 5.0;

/// What the site of `of` is: the residues within [`REACH`] of it, its own included.
pub fn around(of: &Selection) -> Selection {
    let text = format!("residues within {REACH} of ({})", of.text());
    Selection::parse(&text).expect("a selection within a selection")
}

/// The atoms a view is narrowed to.
#[doc(alias("binding site", "pocket"))]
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
    /// The site of `atoms`, as they are in frame `frame`. None when there are none in it.
    pub fn of(trajectory: &Trajectory, atoms: Vec<bool>, frame: usize) -> Option<Site> {
        if !atoms.contains(&true) {
            return None;
        }
        let now = trajectory.frames.at(frame);
        let positions = &now.positions;
        let taken = (0..atoms.len()).filter(|&i| atoms[i] && now.has(i));
        let taken: Vec<[f64; 3]> = taken.map(|i| positions[i]).collect();
        if taken.is_empty() {
            return None;
        }
        let (centre, radius) = bounds(&taken);
        let residues = match trajectory.labels.len() == atoms.len() {
            true => {
                let all: Vec<Range<u32>> = trajectory.residues().collect();
                let owners = trajectory.residues_owning(&all).into_iter();
                let is_in =
                    |r: &Range<u32>| atoms[r.start as usize..r.end as usize].contains(&true);
                let owners = owners.zip(&all).filter(|(_, r)| is_in(r));
                owners.map(|(owner, _)| owner).collect::<HashSet<_>>().len()
            }
            false => taken.len(),
        };
        Some(Site {
            atoms,
            residues,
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
    use crate::polymer::Polymer;

    /// The site of what `text` selects in the first frame.
    fn site(t: &Trajectory, text: &str) -> Option<Site> {
        let atoms = Selection::parse(text).and_then(|s| s.atoms(t, &Polymer::of(t), 0));
        Site::of(t, atoms.expect(text), 0)
    }

    #[test]
    fn a_site_is_the_residues_within_reach_of_the_picked_ones() {
        let t = pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("crambin reads");
        let ranges: Vec<Range<u32>> = t.residues().collect();
        let tyr = &ranges[28];
        assert_eq!(t.labels[tyr.start as usize].residue, "TYR");
        let site = site(&t, "residues within 5 of 29").expect("a site");
        let now = t.frames.at(0);
        let positions = &now.positions;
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
        let alone = site(&t, "residues within 0.5 of #1").expect("a site");
        assert_eq!((alone.atoms, alone.residues), (vec![true, false, false], 1));
        let all = site(&t, "residues within 5 of #1").expect("a site");
        assert_eq!(all.residues, 3);
        assert!(Site::of(&t, vec![false; 3], 0).is_none());
    }
}
