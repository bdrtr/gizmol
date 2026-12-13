//! The cartoon: each protein backbone drawn as one smooth band through its alpha carbons — a flat
//! ribbon along a helix, a broad one ending in an arrow along a strand, a thin tube elsewhere —
//! each vertex marked with the amino acid it is drawn for, for a viewer to colour by.
//!
//! The band's path is a Catmull–Rom spline through the alpha carbons, so it passes through each
//! one. Which way its broad side faces comes from the peptide planes (Carson and Bugg, *J. Mol.
//! Graphics* 4, 121, 1986): each carbonyl's C=O, less its part along the chain, flipped where it
//! turned more than a right angle from the last so the band does not twist through itself. Along
//! a helix the carbonyls point along the axis, and the ribbon lies flat on the helix's surface;
//! along a strand they lie in the sheet, and so does the ribbon.
//!
//! A coarse-grained protein has no carbonyls: its band passes through its backbone beads, and its
//! broad side comes from how the trace bends at each bead. A bead stands where its amino acid's
//! backbone is, a little towards its carbonyl, so a strand's beads zigzag in the sheet, towards
//! the strands beside it, and the band's broad side is the bend; a helix's bend is towards its
//! axis, and the band's broad side is across it, along the axis, as the carbonyls point.
//!
//! The band is a tube of rings: each ring a superellipse — round for coil, an oval for a helix, a
//! boxy slab for a strand — and the change between two kinds is drawn over the residue between
//! them. A strand's arrowhead begins at its last amino acid with a step out, and narrows to the
//! coil's width at the next. Each backbone's tube is closed at its ends.
//!
//! DNA and RNA are a round tube through their sugars' C4′ atoms, thicker than a protein's coil,
//! with a rung from each sugar to where its base pairs (a purine's N1, a pyrimidine's N3): two
//! paired bases' rungs meet across the double helix, a hydrogen bond apart. The tube's rings are
//! carried along it without turning about it, so it does not twist.

use std::ops::Range;

use crate::mesh::TriMesh;
use crate::polymer::{Nucleotide, Polymer, Residue};
use crate::secondary::Secondary;
use crate::vector::{across, add, any_across, cross, dot, length, normalised, scale, sub};
use crate::Trajectory;

/// A ring's shape: half-widths along the band's broad side and across it, Å, and how square it is
/// (a superellipse's exponent: 2 an ellipse, larger towards a rectangle).
#[derive(Clone, Copy, Debug, PartialEq)]
struct Profile {
    width: f64,
    thickness: f64,
    square: f64,
}

const COIL: Profile = Profile {
    width: 0.3,
    thickness: 0.3,
    square: 2.0,
};
const HELIX: Profile = Profile {
    width: 1.3,
    thickness: 0.3,
    square: 2.0,
};
const SHEET: Profile = Profile {
    width: 1.1,
    thickness: 0.35,
    square: 6.0,
};
/// A strand's arrowhead where it begins.
const ARROW: Profile = Profile {
    width: 1.8,
    thickness: 0.35,
    square: 6.0,
};
/// DNA's and RNA's backbone.
const NUCLEIC: Profile = Profile {
    width: 0.5,
    thickness: 0.5,
    square: 2.0,
};
/// A nucleotide's rung, out to its base.
const RUNG: Profile = Profile {
    width: 0.3,
    thickness: 0.3,
    square: 2.0,
};

impl Profile {
    fn of(kind: Secondary) -> Profile {
        match kind {
            Secondary::Helix => HELIX,
            Secondary::Sheet => SHEET,
            Secondary::Coil => COIL,
        }
    }

    fn lerp(self, other: Profile, t: f64) -> Profile {
        let mix = |a: f64, b: f64| a + (b - a) * t;
        Profile {
            width: mix(self.width, other.width),
            thickness: mix(self.thickness, other.thickness),
            square: mix(self.square, other.square),
        }
    }

    /// The ring's point at angle `angle` from the broad side, and its outward normal, as
    /// (broad side, across) coordinates.
    fn point(self, angle: f64) -> ([f64; 2], [f64; 2]) {
        let (s, c) = angle.sin_cos();
        let e = self.square;
        let power = |v: f64| v.signum() * v.abs().powf(2.0 / e);
        let (x, y) = (self.width * power(c), self.thickness * power(s));
        // The gradient of |x/a|^e + |y/b|^e.
        let slope = |v: f64, half: f64| v.signum() * (v / half).abs().powf(e - 1.0) / half;
        (
            [x, y],
            normalised2([slope(x, self.width), slope(y, self.thickness)]),
        )
    }
}

/// How finely a cartoon is made: rings per amino acid, and points round each ring.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Resolution {
    /// Rings from one alpha carbon to the next, at least 1.
    pub sections: u32,
    /// Points round a ring, at least 3.
    pub sides: u32,
}

impl Resolution {
    /// About how many triangles a cartoon of `residues` amino acids is at this resolution.
    pub fn triangles(self, residues: usize) -> u64 {
        residues as u64 * u64::from(2 * self.sections * self.sides)
    }
}

/// One ring of the tube, before its points are made.
struct Ring {
    centre: [f64; 3],
    /// Along the chain.
    tangent: [f64; 3],
    /// The band's broad side, across the tangent.
    side: [f64; 3],
    profile: Profile,
    /// The amino acid or nucleotide it is drawn for, by its place in the backbone.
    owner: usize,
}

/// The cartoon of `polymer`'s backbones in frame `frame`, relative to `origin`, each amino acid
/// drawn as `structure` says (as [`crate::secondary::assign`] gives it), then its DNA and RNA —
/// those of them that `drawn` says, in the order of [`Polymer::monomers`] (empty: all). A stretch
/// of a backbone is drawn where it is in the whole, and closed where it ends: halfway to the next
/// residue.
///
/// Each vertex's [`owner`](TriMesh::owner) is the amino acid or nucleotide it is drawn for: its
/// place among all the backbones', backbone after backbone, as
/// [`crate::colour::Colouring::residues`] lists their colours. The band changes from one amino
/// acid's to the next halfway between their alpha carbons; an arrowhead is its strand's last
/// amino acid's.
pub fn ribbons(
    trajectory: &Trajectory,
    polymer: &Polymer,
    structure: &[Vec<Secondary>],
    drawn: &[bool],
    frame: usize,
    origin: [f64; 3],
    resolution: Resolution,
) -> TriMesh {
    let mut out = TriMesh::default();
    let mut first = 0;
    let (sections, sides) = (resolution.sections.max(1), resolution.sides.max(3));
    // Whether each residue of the backbone that begins at `first`, `count` long, is drawn.
    let of_backbone = |first: u32, count: usize| -> Vec<bool> {
        let is_drawn = |i| drawn.get(i).copied().unwrap_or(drawn.is_empty());
        (first as usize..first as usize + count)
            .map(is_drawn)
            .collect()
    };
    let now = trajectory.frames.at(frame);
    for (backbone, kinds) in polymer.backbones.iter().zip(structure) {
        let residues = &backbone.residues;
        let drawn = of_backbone(first, residues.len());
        let here = |r: &Residue| {
            [r.ca, r.c]
                .into_iter()
                .chain(r.o)
                .all(|i| now.has(i as usize))
        };
        for run in runs(residues.iter().map(here)).filter(|_| drawn.contains(&true)) {
            let (points, across) = guide(
                trajectory,
                &residues[run.clone()],
                &kinds[run.clone()],
                frame,
                origin,
            );
            let rings = protein_rings(&points, &across, &kinds[run.clone()], sections);
            for rings in stretches(rings, &drawn[run.clone()]) {
                tube(&rings, sides, first + run.start as u32, &mut out);
            }
        }
        first += residues.len() as u32;
    }
    for backbone in &polymer.nucleic {
        let nucleotides = &backbone.nucleotides;
        let drawn = of_backbone(first, nucleotides.len());
        let here = |n: &Nucleotide| now.has(n.c4 as usize);
        for run in runs(nucleotides.iter().map(here)).filter(|_| drawn.contains(&true)) {
            let at = first + run.start as u32;
            let drawn = &drawn[run.clone()];
            let (points, rungs) = nucleic_guide(trajectory, &nucleotides[run], frame, origin);
            let profiles = vec![NUCLEIC; points.len()];
            let arrows = vec![false; points.len() - 1];
            let rings = rings(&points, &transported(&points), &profiles, &arrows, sections);
            for rings in stretches(rings, drawn) {
                tube(&rings, sides, at, &mut out);
            }
            for (owner, (&from, to)) in points.iter().zip(rungs).enumerate() {
                if !drawn[owner] {
                    continue;
                }
                let Some(to) = to.filter(|&to| length(sub(to, from)) > 1e-3) else {
                    continue;
                };
                let tangent = normalised(sub(to, from));
                let ring = |centre| Ring {
                    centre,
                    tangent,
                    side: any_across(tangent),
                    profile: RUNG,
                    owner,
                };
                tube(&[ring(from), ring(to)], sides, at, &mut out);
            }
        }
        first += nucleotides.len() as u32;
    }
    out
}

/// The runs of two or more of a backbone's monomers that are in the frame drawn, as `here` says of
/// each: all of them, but in a file of several molecules, each of which is in a frame of its own and
/// nowhere in the others.
fn runs(here: impl Iterator<Item = bool>) -> impl Iterator<Item = Range<usize>> {
    let mut runs: Vec<Range<usize>> = Vec::new();
    for (k, is_here) in here.enumerate() {
        match runs.last_mut() {
            Some(run) if is_here && run.end == k => run.end += 1,
            _ if is_here => runs.push(k..k + 1),
            _ => {}
        }
    }
    runs.into_iter().filter(|run| run.len() >= 2)
}

/// A backbone's `rings` in the stretches of it whose residues are `drawn`, each to the first ring
/// of the residue after it: halfway there, or at it where rings are few.
fn stretches(rings: Vec<Ring>, drawn: &[bool]) -> Vec<Vec<Ring>> {
    if drawn.iter().all(|&d| d) {
        return vec![rings];
    }
    let mut found: Vec<Vec<Ring>> = Vec::new();
    // Whether the ring before was of a residue drawn.
    let mut within = false;
    for ring in rings {
        let is_drawn = drawn[ring.owner];
        if is_drawn && !within {
            found.push(Vec::new());
        }
        if let Some(stretch) = found.last_mut().filter(|_| is_drawn || within) {
            // The ring it ends at is its last residue's.
            let owner = match stretch.last() {
                Some(last) if !is_drawn => last.owner,
                _ => ring.owner,
            };
            stretch.push(Ring { owner, ..ring });
        }
        within = is_drawn;
    }
    // A backbone's last residue, with one ring to it: nothing to draw a band between.
    found.retain(|stretch| stretch.len() > 1);
    found
}

/// What a backbone's band is drawn along: its alpha carbons relative to `origin`, and at each the
/// band's broad side, from the peptide planes on either side of it, or, of backbone beads, from
/// the trace's bend where the amino acids are of `kinds`.
fn guide(
    trajectory: &Trajectory,
    residues: &[Residue],
    kinds: &[Secondary],
    frame: usize,
    origin: [f64; 3],
) -> (Vec<[f64; 3]>, Vec<[f64; 3]>) {
    let now = trajectory.frames.at(frame);
    let positions = &now.positions;
    let at = |i: u32| sub(positions[i as usize], origin);
    let points: Vec<[f64; 3]> = residues.iter().map(|r| at(r.ca)).collect();
    // The peptide planes' broad sides, between amino acids `i` and `i + 1`.
    let mut planes: Vec<[f64; 3]> = Vec::with_capacity(points.len() - 1);
    for i in 0..points.len() - 1 {
        let along = sub(points[i + 1], points[i]);
        let carbonyl = residues[i].o.map(|o| sub(at(o), at(residues[i].c)));
        // (of beads: at the first, the bend of the second)
        let bent = || {
            let inward = bend(&points, i.max(1))?;
            match kinds.get(i) {
                Some(Secondary::Sheet) => Some(inward),
                _ => Some(cross(along, inward)),
            }
        };
        let mut side = carbonyl
            .or_else(bent)
            .map(|v| across(v, along))
            .filter(|v| length(*v) > 1e-6)
            .unwrap_or_else(|| any_across(along));
        if planes.last().is_some_and(|last| dot(*last, side) < 0.0) {
            side = scale(side, -1.0);
        }
        planes.push(normalised(side));
    }
    // A trace's bends are less even than carbonyls are: each plane is the mean of it and the
    // planes beside it, so that a strand does not twist where a bead lies off its line.
    if residues[0].o.is_none() && planes.len() > 2 {
        let at = |k: usize| planes[k.min(planes.len() - 1)];
        let mean = |k: usize| {
            normalised(add(
                add(at(k.saturating_sub(1)), scale(at(k), 2.0)),
                at(k + 1),
            ))
        };
        planes = (0..planes.len()).map(mean).collect();
    }
    let sides = (0..points.len())
        .map(
            |i| match (i.checked_sub(1).map(|k| planes[k]), planes.get(i)) {
                (Some(a), Some(&b)) => normalised(add(a, b)),
                (Some(a), None) => a,
                (None, Some(&b)) => b,
                (None, None) => unreachable!("a backbone has two amino acids or more"),
            },
        )
        .collect();
    (points, sides)
}

/// What a DNA or RNA backbone's tube is drawn along: its sugars' C4′ relative to `origin`, and
/// where each nucleotide's rung ends, at its base.
fn nucleic_guide(
    trajectory: &Trajectory,
    nucleotides: &[Nucleotide],
    frame: usize,
    origin: [f64; 3],
) -> (Vec<[f64; 3]>, Vec<Option<[f64; 3]>>) {
    let now = trajectory.frames.at(frame);
    let positions = &now.positions;
    let at = |i: u32| sub(positions[i as usize], origin);
    let points = nucleotides.iter().map(|n| at(n.c4)).collect();
    let rungs = nucleotides.iter().map(|n| n.base.map(at)).collect();
    (points, rungs)
}

/// Which way a trace through `points` bends at point `i`, towards the middle of its neighbours:
/// none at either end, or where it does not bend.
fn bend(points: &[[f64; 3]], i: usize) -> Option<[f64; 3]> {
    let (before, here, after) = (
        points.get(i.checked_sub(1)?)?,
        points[i],
        points.get(i + 1)?,
    );
    Some(sub(add(*before, *after), scale(here, 2.0))).filter(|v| length(*v) > 1e-6)
}

/// A side across the chain at each of `points` that turns as little as the chain lets it: the
/// first any, each next the last carried over to the chain's new direction (a rotation-minimising
/// frame, near enough). What a round tube needs: its rings' points stay in line, the tube untwisted.
fn transported(points: &[[f64; 3]]) -> Vec<[f64; 3]> {
    let n = points.len();
    let direction =
        |i: usize| normalised(sub(points[(i + 1).min(n - 1)], points[i.saturating_sub(1)]));
    let mut sides: Vec<[f64; 3]> = Vec::with_capacity(n);
    for i in 0..n {
        let along = direction(i);
        let carried = sides
            .last()
            .map(|&last| across(last, along))
            .filter(|v| length(*v) > 1e-6);
        sides.push(normalised(carried.unwrap_or_else(|| any_across(along))));
    }
    sides
}

/// The rings along a protein backbone, each amino acid in its structure's shape and each strand
/// ending in an arrow.
fn protein_rings(
    points: &[[f64; 3]],
    sides: &[[f64; 3]],
    kinds: &[Secondary],
    sections: u32,
) -> Vec<Ring> {
    let n = points.len();
    // Each strand's last amino acid, and the segment its arrowhead takes: from it to the next, or,
    // at the chain's end, from the one before.
    let is_sheet = |i: usize| kinds[i] == Secondary::Sheet;
    let arrows: Vec<bool> = (0..n - 1)
        .map(|i| {
            (is_sheet(i) && !is_sheet(i + 1)) || (i + 1 == n - 1 && is_sheet(i) && is_sheet(i + 1))
        })
        .collect();
    let profiles: Vec<Profile> = kinds.iter().map(|&k| Profile::of(k)).collect();
    rings(points, sides, &profiles, &arrows, sections)
}

/// The rings along a backbone through `points`, its broad side turned to `sides` at each, the
/// shape changing from `profiles[i]` to `profiles[i + 1]` between them — or, where `arrows[i]`,
/// an arrowhead from point `i` to `i + 1`, its step doubled: the step's two rings stand at the
/// same place.
fn rings(
    points: &[[f64; 3]],
    sides: &[[f64; 3]],
    profiles: &[Profile],
    arrows: &[bool],
    sections: u32,
) -> Vec<Ring> {
    let n = points.len();
    let mut rings = Vec::new();
    for (segment, &head) in arrows.iter().enumerate().take(n - 1) {
        let (i, j) = (segment, segment + 1);
        let p0 = points[i.saturating_sub(1)];
        let p3 = points[(j + 1).min(n - 1)];
        // At the ends, a point mirrored past them, so the spline leaves straight.
        let p0 = if i == 0 {
            sub(scale(points[0], 2.0), points[1])
        } else {
            p0
        };
        let p3 = if j == n - 1 {
            sub(scale(points[j], 2.0), points[i])
        } else {
            p3
        };
        let (p1, p2) = (points[i], points[j]);
        let last = segment == n - 2;
        let count = if last { sections + 1 } else { sections };
        for k in 0..count {
            let t = f64::from(k) / f64::from(sections);
            let (centre, tangent) = catmull_rom(p0, p1, p2, p3, t);
            // The spline ends on the last point; exactly, not to within rounding.
            let centre = if k == sections { p2 } else { centre };
            let tangent = normalised(tangent);
            let side = normalised(add(scale(sides[i], 1.0 - t), scale(sides[j], t)));
            let side = normalised(across(side, tangent));
            let (profile, owner) = if head {
                (ARROW.lerp(COIL, t), i)
            } else {
                let eased = t * t * (3.0 - 2.0 * t);
                let owner = if t < 0.5 { i } else { j };
                (profiles[i].lerp(profiles[j], eased), owner)
            };
            if head && k == 0 {
                // The step out: the strand's own width first, at the same place.
                rings.push(Ring {
                    centre,
                    tangent,
                    side,
                    profile: profiles[i],
                    owner,
                });
            }
            rings.push(Ring {
                centre,
                tangent,
                side,
                profile,
                owner,
            });
        }
    }
    rings
}

/// Adds the tube through `rings` to `out`: its sides, the flat back of each arrowhead, and a cap at
/// either end. `first` is the backbone's first amino acid's place among all of them.
fn tube(rings: &[Ring], sides: u32, first: u32, out: &mut TriMesh) {
    let sides = sides as usize;
    let angles: Vec<f64> = (0..sides)
        .map(|m| m as f64 / sides as f64 * std::f64::consts::TAU)
        .collect();
    // One ring's points: on its surface, or, for a flat face, with one normal for all.
    let ring = |out: &mut TriMesh, r: &Ring, flat: Option<[f64; 3]>| -> u32 {
        let start = out.positions.len() as u32;
        let across = cross(r.tangent, r.side);
        for &angle in &angles {
            let ([x, y], [nx, ny]) = r.profile.point(angle);
            let position = add(r.centre, add(scale(r.side, x), scale(across, y)));
            let normal =
                flat.unwrap_or_else(|| normalised(add(scale(r.side, nx), scale(across, ny))));
            out.positions.push(position.map(|v| v as f32));
            out.normals.push(normal.map(|v| v as f32));
            out.owner.push(first + r.owner as u32);
        }
        start
    };
    // Quads between two rings of points; counter-clockwise from outside when `b` is further along
    // the chain, or, for a face across the chain, when `b` is the outer ring.
    let join = |out: &mut TriMesh, a: u32, b: u32| {
        for m in 0..sides as u32 {
            let next = (m + 1) % sides as u32;
            out.triangles.push([a + m, a + next, b + next]);
            out.triangles.push([a + m, b + next, b + m]);
        }
    };
    // A cap: a fan from the centre, facing `facing` (−tangent at the start, +tangent at the end).
    let cap = |out: &mut TriMesh, r: &Ring, backwards: bool| {
        let facing = if backwards {
            scale(r.tangent, -1.0)
        } else {
            r.tangent
        };
        let centre = out.positions.len() as u32;
        out.positions.push(r.centre.map(|v| v as f32));
        out.normals.push(facing.map(|v| v as f32));
        out.owner.push(first + r.owner as u32);
        let edge = ring(out, r, Some(facing));
        for m in 0..sides as u32 {
            let next = (m + 1) % sides as u32;
            out.triangles.push(if backwards {
                [centre, edge + next, edge + m]
            } else {
                [centre, edge + m, edge + next]
            });
        }
    };

    cap(out, &rings[0], true);
    let mut previous = ring(out, &rings[0], None);
    for pair in rings.windows(2) {
        let (a, b) = (&pair[0], &pair[1]);
        if a.centre == b.centre {
            // An arrowhead's back: from the strand's ring out to the head's, facing back along the
            // chain; then the head's sides go on from a ring of its own.
            let back = scale(a.tangent, -1.0);
            let inner = ring(out, a, Some(back));
            let outer = ring(out, b, Some(back));
            join(out, inner, outer);
        }
        let next = ring(out, b, None);
        if a.centre != b.centre {
            join(out, previous, next);
        }
        previous = next;
    }
    cap(out, &rings[rings.len() - 1], false);
}

/// The Catmull–Rom spline from `p1` to `p2`, at `t` in 0–1, and its derivative there.
fn catmull_rom(
    p0: [f64; 3],
    p1: [f64; 3],
    p2: [f64; 3],
    p3: [f64; 3],
    t: f64,
) -> ([f64; 3], [f64; 3]) {
    let mut point = [0.0; 3];
    let mut slope = [0.0; 3];
    for k in 0..3 {
        let (a, b, c, d) = (p0[k], p1[k], p2[k], p3[k]);
        let c1 = -a + c;
        let c2 = 2.0 * a - 5.0 * b + 4.0 * c - d;
        let c3 = -a + 3.0 * b - 3.0 * c + d;
        point[k] = 0.5 * (2.0 * b + c1 * t + c2 * t * t + c3 * t * t * t);
        slope[k] = 0.5 * (c1 + 2.0 * c2 * t + 3.0 * c3 * t * t);
    }
    (point, slope)
}

fn normalised2(a: [f64; 2]) -> [f64; 2] {
    let l = (a[0] * a[0] + a[1] * a[1]).sqrt();
    if l > 0.0 {
        [a[0] / l, a[1] / l]
    } else {
        a
    }
}

#[cfg(test)]
mod tests {

    use super::*;
    use crate::formats::pdb;
    use crate::polymer::Backbone;
    use crate::secondary;

    const FINE: Resolution = Resolution {
        sections: 6,
        sides: 10,
    };

    fn crambin() -> (Trajectory, Polymer, Vec<Vec<Secondary>>) {
        let t = pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("crambin reads");
        let polymer = Polymer::of(&t);
        let structure = secondary::assign(&t, &polymer, 0);
        (t, polymer, structure)
    }

    #[test]
    fn the_band_passes_through_each_alpha_carbon_in_its_structure_s_shape() {
        let (t, polymer, structure) = crambin();
        let (points, sides) = guide(&t, &polymer.backbones[0].residues, &[], 0, [0.0; 3]);
        let kinds = &structure[0];
        let rings = protein_rings(&points, &sides, kinds, FINE.sections);
        for (i, point) in points.iter().enumerate() {
            let here: Vec<&Ring> = rings.iter().filter(|r| r.centre == *point).collect();
            assert!(!here.is_empty(), "no ring at alpha carbon {i}");
            // Where it is not an arrowhead's, a ring at an alpha carbon is its structure's shape.
            if here.len() == 1
                && (i == 0 || kinds[i - 1] != Secondary::Sheet || kinds[i] == Secondary::Sheet)
            {
                assert_eq!(here[0].profile, Profile::of(kinds[i]), "alpha carbon {i}");
            }
            // The broad side is across the chain.
            assert!(dot(here[0].side, here[0].tangent).abs() < 1e-9);
        }
    }

    #[test]
    fn a_strand_ends_in_an_arrow_that_steps_out_and_narrows_to_the_coil() {
        let (t, polymer, structure) = crambin();
        let (points, sides) = guide(&t, &polymer.backbones[0].residues, &[], 0, [0.0; 3]);
        let rings = protein_rings(&points, &sides, &structure[0], FINE.sections);
        // Crambin's strands end at its 4th and 35th amino acids: a step at each, from the strand's
        // own width out to the arrow's.
        let steps: Vec<usize> = rings
            .windows(2)
            .enumerate()
            .filter(|(_, w)| w[0].centre == w[1].centre)
            .map(|(k, _)| k)
            .collect();
        assert_eq!(steps.len(), 2);
        for (&k, residue) in steps.iter().zip([3, 34]) {
            assert_eq!(rings[k].centre, points[residue]);
            assert_eq!((rings[k].profile, rings[k + 1].profile), (SHEET, ARROW));
            // Narrowing all the way to the next amino acid, which is coil.
            let next = rings
                .iter()
                .find(|r| r.centre == points[residue + 1])
                .expect("a ring at the next");
            assert_eq!(next.profile, COIL);
            let head = &rings[k + 1..k + 1 + FINE.sections as usize];
            assert!(head
                .windows(2)
                .all(|w| w[1].profile.width < w[0].profile.width));
        }
    }

    /// Every edge is crossed once each way, and the volume the triangles enclose is positive: a
    /// closed surface, facing out.
    fn assert_closed(r: &TriMesh) {
        assert_shared(r);
        assert!(r.volume() > 0.0, "{}", r.volume());
    }

    /// Every edge is crossed once each way: no triangle is missing.
    fn assert_shared(r: &TriMesh) {
        let edges = r.edges();
        for (&(a, b), &n) in &edges {
            assert_eq!(n, 1, "edge {a}–{b} is crossed {n} times one way");
            assert_eq!(
                edges.get(&(b, a)),
                Some(&1),
                "edge {a}–{b} is not crossed back"
            );
        }
    }

    #[test]
    fn the_surface_is_closed_and_faces_out() {
        let (t, polymer, structure) = crambin();
        let r = ribbons(&t, &polymer, &structure, &[], 0, [10.0, 12.0, 4.0], FINE);
        assert_eq!(r.positions.len(), r.normals.len());
        assert_eq!(r.positions.len(), r.owner.len());
        assert!(r
            .normals
            .iter()
            .all(|n| (n.iter().map(|v| v * v).sum::<f32>() - 1.0).abs() < 1e-4));
        assert_closed(&r);
        // About as many triangles as the resolution says.
        let estimate = FINE.triangles(polymer.residue_count()) as f64;
        let made = r.triangles.len() as f64;
        assert!(
            (made / estimate - 1.0).abs() < 0.1,
            "{made} triangles, about {estimate} expected"
        );
    }

    #[test]
    fn each_vertex_is_drawn_for_an_amino_acid() {
        let (t, polymer, structure) = crambin();
        let r = ribbons(&t, &polymer, &structure, &[], 0, [0.0; 3], FINE);
        // Every amino acid has its stretch of the band, in order along it.
        let mut drawn: Vec<u32> = r.owner.clone();
        drawn.dedup();
        assert_eq!(drawn, (0..46).collect::<Vec<u32>>());
        let flat: Vec<Secondary> = structure.concat();
        let count = |k: Secondary| r.owner.iter().filter(|&&q| flat[q as usize] == k).count();
        // Crambin is 21 helix, 8 strand and 17 coil amino acids.
        let (helix, sheet, coil) = (
            count(Secondary::Helix),
            count(Secondary::Sheet),
            count(Secondary::Coil),
        );
        assert!(helix > sheet && helix > coil, "{helix} {sheet} {coil}");
        assert!(sheet > 0 && coil > 0);
        // Two backbones, two closed tubes.
        let mut two = polymer.clone();
        let second = two.backbones[0].residues.split_off(23);
        two.backbones.push(Backbone { residues: second });
        let halves = vec![structure[0][..23].to_vec(), structure[0][23..].to_vec()];
        let split = ribbons(&t, &two, &halves, &[], 0, [0.0; 3], FINE);
        assert_closed(&split);
        assert_eq!(split.owner.iter().max(), Some(&45));
        // One stretch of band fewer between them, two caps more.
        let (sections, sides) = (FINE.sections as usize, FINE.sides as usize);
        assert_eq!(
            r.triangles.len() - split.triangles.len(),
            2 * sections * sides - 2 * sides
        );
    }

    fn dodecamer() -> (Trajectory, Polymer) {
        let t = pdb::parse(include_str!("../tests/data/1bna.pdb")).expect("1BNA reads");
        let polymer = Polymer::of(&t);
        (t, polymer)
    }

    #[test]
    fn dna_is_a_tube_through_its_sugars_with_a_rung_to_each_base() {
        let (t, polymer) = dodecamer();
        let r = ribbons(&t, &polymer, &[], &[], 0, [0.0; 3], FINE);
        assert_closed(&r);
        let drawn: std::collections::BTreeSet<u32> = r.owner.iter().copied().collect();
        assert_eq!(drawn, (0..24).collect());
        // Each rung ends on its base's pairing atom, drawn for its own nucleotide.
        let at = |i: u32| t.frames.at(0).positions[i as usize];
        let nucleotides: Vec<_> = polymer
            .nucleic
            .iter()
            .flat_map(|b| &b.nucleotides)
            .collect();
        for (k, n) in nucleotides.iter().enumerate() {
            let base = at(n.base.expect("each base pairs")).map(|v| v as f32);
            let ends = r
                .positions
                .iter()
                .zip(&r.owner)
                .filter(|&(p, &q)| *p == base && q == k as u32);
            assert_eq!(ends.count(), 1, "nucleotide {k}");
        }
        // Paired bases' rungs meet across the helix, a hydrogen bond apart: C1 of one strand and
        // G24, the other's last; G12 and C13.
        let apart = |a: &crate::polymer::Nucleotide, b: &crate::polymer::Nucleotide| {
            crate::model::distance(at(a.base.unwrap()), at(b.base.unwrap()))
        };
        for (a, b) in [(0, 23), (11, 12)] {
            let d = apart(nucleotides[a], nucleotides[b]);
            assert!((2.6..3.2).contains(&d), "{a}–{b}: {d} Å");
        }
    }

    #[test]
    fn a_strand_not_drawn_is_left_out_and_the_numbering_kept() {
        let (t, polymer) = dodecamer();
        let second: Vec<bool> = (0..24).map(|k| k >= 12).collect();
        let r = ribbons(&t, &polymer, &[], &second, 0, [0.0; 3], FINE);
        assert_closed(&r);
        let drawn: std::collections::BTreeSet<u32> = r.owner.iter().copied().collect();
        assert_eq!(drawn, (12..24).collect());
    }

    #[test]
    fn what_is_not_in_the_frame_drawn_is_left_out_and_the_rest_drawn() {
        // As of a file of several molecules, each in a frame of its own and nowhere in the others.
        let owners = |r: &TriMesh| {
            r.owner
                .iter()
                .copied()
                .collect::<std::collections::BTreeSet<u32>>()
        };
        let (mut t, polymer, structure) = crambin();
        let ca = polymer.backbones[0].residues[20].ca as usize;
        t.frames.edit(0).positions[ca] = crate::model::NOWHERE;
        let r = ribbons(&t, &polymer, &structure, &[], 0, [0.0; 3], FINE);
        assert!(r.positions.iter().flatten().all(|v| v.is_finite()));
        assert_closed(&r);
        assert_eq!(owners(&r), (0..46).filter(|&k| k != 20).collect());
        let (mut t, polymer) = dodecamer();
        let c4 = polymer.nucleic[0].nucleotides[5].c4 as usize;
        t.frames.edit(0).positions[c4] = crate::model::NOWHERE;
        let r = ribbons(&t, &polymer, &[], &[], 0, [0.0; 3], FINE);
        assert!(r.positions.iter().flatten().all(|v| v.is_finite()));
        assert_closed(&r);
        assert_eq!(owners(&r), (0..24).filter(|&k| k != 5).collect());
    }

    #[test]
    fn stretches_of_a_backbone_are_closed_and_where_they_are_in_the_whole() {
        let t = pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("crambin reads");
        let polymer = Polymer::of(&t);
        let structure = secondary::assign(&t, &polymer, 0);
        let coarse = Resolution {
            sections: 1,
            sides: 3,
        };
        for resolution in [FINE, coarse] {
            let whole = ribbons(&t, &polymer, &structure, &[], 0, [0.0; 3], resolution);
            let points: std::collections::HashSet<[u32; 3]> = whole
                .positions
                .iter()
                .map(|p| p.map(f32::to_bits))
                .collect();
            // Crambin's strands are 1–4 and 32–35: an arrowhead cut after, one before, one alone,
            // and either end of the chain.
            for wanted in [
                vec![0, 1, 2],
                vec![3],
                vec![4, 5, 20, 45],
                vec![44, 45],
                (1..45).collect(),
            ] {
                let drawn: Vec<bool> = (0..46).map(|k| wanted.contains(&k)).collect();
                let r = ribbons(&t, &polymer, &structure, &drawn, 0, [0.0; 3], resolution);
                assert_shared(&r);
                // So coarse, a helix's band passes through itself, and has no inside.
                assert!(resolution == coarse || r.volume() > 0.0);
                let owners: std::collections::BTreeSet<u32> = r.owner.iter().copied().collect();
                // At one ring a residue, the chain's last has no band of its own.
                let alone = |k: &u32| resolution == coarse && *k == 45 && !wanted.contains(&44);
                let expected = wanted.iter().copied().filter(|k| !alone(k)).collect();
                assert_eq!(owners, expected, "{wanted:?} at {resolution:?}");
                // But for the middles of the caps where it was cut.
                let moved = |p: &&[f32; 3]| !points.contains(&p.map(f32::to_bits));
                let starts = |k: &&u32| !wanted.contains(&k.wrapping_sub(1));
                let stretches = wanted.iter().filter(starts).count();
                assert!(r.positions.iter().filter(moved).count() <= 2 * stretches);
            }
            let none = ribbons(
                &t,
                &polymer,
                &structure,
                &[false; 46],
                0,
                [0.0; 3],
                resolution,
            );
            assert!(none.is_empty());
        }
    }

    #[test]
    fn the_nucleic_tube_passes_each_sugar_untwisted() {
        let (t, polymer) = dodecamer();
        let (points, _) = nucleic_guide(&t, &polymer.nucleic[0].nucleotides, 0, [0.0; 3]);
        let sides = transported(&points);
        let profiles = vec![NUCLEIC; points.len()];
        let rings = rings(
            &points,
            &sides,
            &profiles,
            &vec![false; points.len() - 1],
            FINE.sections,
        );
        for (i, point) in points.iter().enumerate() {
            let here: Vec<&Ring> = rings.iter().filter(|r| r.centre == *point).collect();
            assert_eq!(here.len(), 1, "C4' {i}");
            assert_eq!(here[0].profile, NUCLEIC);
        }
        // Across the chain at each sugar, and never turned back on itself.
        for (i, side) in sides.iter().enumerate() {
            let along = sub(points[(i + 1).min(11)], points[i.saturating_sub(1)]);
            assert!(dot(*side, normalised(along)).abs() < 1e-9, "C4' {i}");
            assert!((length(*side) - 1.0).abs() < 1e-9);
        }
        assert!(sides.windows(2).all(|w| dot(w[0], w[1]) > 0.5));
    }
}
