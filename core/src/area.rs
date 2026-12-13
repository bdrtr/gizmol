//! How much of a molecule water can touch: its solvent-accessible surface area, as B. Lee and F. M.
//! Richards defined it (*J. Mol. Biol.* 55, 379, 1971) — that of the surface the centre of a water
//! molecule goes over when it is rolled round the atoms, a ball of 1.4 Å ([`PROBE`]).
//!
//! It is found as A. Shrake and J. A. Rupley did (*J. Mol. Biol.* 79, 351, 1973): points spread evenly
//! over each atom's sphere, as wide as its van der Waals radius and the water's together, and those in
//! no other atom's sphere counted.
//!
//! The area depends on the radii. They are the elements' own here ([`crate::element`]), and hydrogens
//! count where the file has them; programs that have a carbon with its hydrogens as one wider ball say
//! somewhat more or less.

use std::f64::consts::TAU;

use crate::cells::Cells;
use crate::parallel::{in_parallel, in_parallel_on, threads};
use crate::surface::{Sphere, PROBE};
use crate::vector::{dot, length, sub};
use crate::{Frame, Trajectory};

/// The points on each atom's sphere. With so many a protein's area is right to about a thousandth,
/// whichever way it is turned.
const POINTS: usize = 1000;

/// Whose area is asked for, and what keeps water from it.
#[derive(Clone, Debug, PartialEq)]
pub struct Open {
    of: Vec<bool>,
    all: Vec<bool>,
}

impl Open {
    /// The area of the atoms that `of` marks, as if there were no others but those of `beside`. Of a
    /// residue in several conformations, one counts.
    pub fn new(trajectory: &Trajectory, of: &[bool], beside: Option<&[bool]>) -> Open {
        let mut all = of.to_vec();
        if let Some(beside) = beside {
            all.iter_mut()
                .zip(beside)
                .for_each(|(all, is_in)| *all |= is_in);
        }
        let all = trajectory.one_of_each(all, of);
        let of = of.iter().zip(&all).map(|(of, all)| *of && *all).collect();
        Open { of, all }
    }

    /// That of each atom in frame `frame`, Å²; nothing for the others and for one the frame has not.
    pub fn of_atoms(&self, trajectory: &Trajectory, frame: usize) -> Vec<f64> {
        let spheres = self.spheres(trajectory, &trajectory.frames.at(frame));
        let around = Around::new(&spheres);
        let of = |k: usize| self.of[spheres[k].atom as usize];
        let area = |k: usize| if of(k) { around.area(k) } else { 0.0 };
        let mut areas = vec![0.0; trajectory.elements.len()];
        for (sphere, area) in spheres.iter().zip(in_parallel(spheres.len(), area)) {
            areas[sphere.atom as usize] = area;
        }
        areas
    }

    /// All that are there in `now`, where its file has them though it be drawn smoothed.
    fn spheres(&self, trajectory: &Trajectory, now: &Frame) -> Vec<Sphere> {
        let here = (0..self.all.len()).filter(|&i| self.all[i] && now.has(i));
        here.map(|i| Sphere {
            atom: i as u32,
            centre: now.exact()[i],
            radius: trajectory.particle(i).radius(),
        })
        .collect()
    }

    /// The whole in frame `frame`, Å².
    pub fn whole(&self, trajectory: &Trajectory, frame: usize) -> f64 {
        self.of_atoms(trajectory, frame).iter().sum()
    }

    /// The whole in each frame, not a number where a frame cannot be read, and when each is where its
    /// file says; on a `share` of the machine's threads.
    pub fn followed(&self, trajectory: &Trajectory, share: f64) -> (Vec<f64>, Vec<Option<f64>>) {
        let all: Vec<usize> = (0..trajectory.frames.count()).collect();
        self.followed_in(trajectory, &all, share)
            .into_iter()
            .unzip()
    }

    /// The same in `frames` alone, in their order: for who measures a run a few frames at a time.
    pub fn followed_in(
        &self,
        trajectory: &Trajectory,
        frames: &[usize],
        share: f64,
    ) -> Vec<(f64, Option<f64>)> {
        let in_frame = |i: usize| {
            let Ok(frame) = trajectory.frames.once(frames[i]) else {
                return (f64::NAN, None);
            };
            let spheres = self.spheres(trajectory, &frame);
            let around = Around::new(&spheres);
            let of = (0..spheres.len()).filter(|&k| self.of[spheres[k].atom as usize]);
            (of.map(|k| around.area(k)).sum(), frame.time)
        };
        let threads = (threads() as f64 * share).round() as usize;
        in_parallel_on(threads, frames.len(), in_frame)
    }
}

/// The area of each of `spheres` a water's centre can be on, Å².
#[doc(alias("sasa", "solvent-accessible surface area"))]
pub fn accessible(spheres: &[Sphere]) -> Vec<f64> {
    let around = Around::new(spheres);
    in_parallel(spheres.len(), |k| around.area(k))
}

/// Spheres, the points on one, and what is near each.
struct Around<'a> {
    spheres: &'a [Sphere],
    cells: Cells,
    points: Vec<[f64; 3]>,
}

impl Around<'_> {
    fn new(spheres: &[Sphere]) -> Around<'_> {
        let widest = spheres.iter().map(|s| s.radius).fold(0.0, f64::max);
        Around {
            spheres,
            cells: Cells::new(spheres.iter().map(|s| s.centre), 2.0 * (widest + PROBE)),
            points: spread(POINTS),
        }
    }

    /// The area of sphere `k` in no other.
    fn area(&self, k: usize) -> f64 {
        let Sphere { centre, radius, .. } = self.spheres[k];
        let radius = radius + PROBE;
        // Another sphere covers what is past a plane of this one: the way to it, and how far along it.
        let mut covers: Vec<([f64; 3], f64)> = Vec::new();
        for j in self.cells.near(centre).map(|j| j as usize) {
            let other = self.spheres[j].radius + PROBE;
            let way = sub(self.spheres[j].centre, centre);
            let far = length(way);
            if j == k || far >= radius + other {
                continue;
            }
            // Of two in one place, the first is there.
            if far == 0.0 {
                if other > radius || (other == radius && j < k) {
                    return 0.0;
                }
                continue;
            }
            let plane = (radius * radius + far * far - other * other) / (2.0 * radius * far);
            if plane <= -1.0 {
                return 0.0;
            }
            if plane < 1.0 {
                covers.push((way.map(|v| v / far), plane));
            }
        }
        // Those that cover most first, and before them the one that covered the point before.
        covers.sort_by(|a, b| a.1.total_cmp(&b.1));
        let mut last = 0;
        let is_covered = |&&point: &&[f64; 3]| {
            let by = |&(way, plane): &([f64; 3], f64)| dot(point, way) > plane;
            if covers.get(last).is_some_and(by) {
                return true;
            }
            let found = covers.iter().position(by);
            last = found.unwrap_or(last);
            found.is_some()
        };
        let covered = self.points.iter().filter(is_covered).count();
        let open = (self.points.len() - covered) as f64 / self.points.len() as f64;
        2.0 * TAU * radius * radius * open
    }
}

/// `count` points spread evenly over a sphere of radius 1: each turned from the last by the golden
/// angle, and as far along the axis as makes their shares of it alike.
fn spread(count: usize) -> Vec<[f64; 3]> {
    let turn = TAU * (2.0 - (1.0 + 5.0_f64.sqrt()) / 2.0);
    let point = |k: usize| {
        let z = 1.0 - (2 * k + 1) as f64 / count as f64;
        let out = (1.0 - z * z).sqrt();
        let (sin, cos) = (turn * k as f64).sin_cos();
        [out * cos, out * sin, z]
    };
    (0..count).map(point).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats;

    fn sphere(x: f64, radius: f64) -> Sphere {
        Sphere {
            atom: 0,
            centre: [x, 0.0, 0.0],
            radius,
        }
    }

    /// The area of a sphere of radius `radius` and a water's, less the cap past `plane` from its middle.
    fn cut(radius: f64, plane: f64) -> f64 {
        let radius = radius + PROBE;
        TAU * radius * (radius + plane)
    }

    fn near(a: f64, b: f64, part: f64) -> bool {
        (a - b).abs() <= part * b
    }

    #[test]
    fn one_alone_is_open_all_round_and_two_hide_a_cap_of_each_other() {
        let alone = accessible(&[sphere(0.0, 1.7)]);
        assert!(near(alone[0], cut(1.7, 3.1), 1e-9), "{alone:?}");
        // Where two spheres meet is a plane, and what each has past it is a cap whose area is known.
        let (a, b, far) = (1.7 + PROBE, 1.2 + PROBE, 2.0);
        let plane = (far * far + a * a - b * b) / (2.0 * far);
        let two = accessible(&[sphere(0.0, 1.7), sphere(far, 1.2)]);
        assert!(near(two[0], cut(1.7, plane), 0.003), "{two:?}");
        assert!(near(two[1], cut(1.2, far - plane), 0.003), "{two:?}");
        // Apart, neither hides anything; one within another is hidden, and of two in one place one is.
        let areas = |of: &[Sphere]| accessible(of);
        assert_eq!(
            areas(&[sphere(0.0, 1.7), sphere(9.0, 1.7)]),
            [alone[0], alone[0]]
        );
        assert_eq!(
            areas(&[sphere(0.0, 1.7), sphere(0.1, 1.0)]),
            [alone[0], 0.0]
        );
        assert_eq!(
            areas(&[sphere(0.0, 1.7), sphere(0.0, 1.7)]),
            [alone[0], 0.0]
        );
        assert!(areas(&[]).is_empty());
        assert_eq!(
            areas(&[sphere(f64::NAN, 1.7), sphere(0.0, 1.7)])[1],
            alone[0]
        );
    }

    #[test]
    fn the_points_are_spread_evenly() {
        let points = spread(POINTS);
        let mean = [0, 1, 2].map(|k| points.iter().map(|p| p[k]).sum::<f64>() / POINTS as f64);
        assert!(length(mean) < 1e-3, "{mean:?}");
        // On either side of any plane as many as its part of the sphere.
        for way in spread(50) {
            for plane in [-0.6, 0.0, 0.3, 0.8] {
                let past = points.iter().filter(|p| dot(**p, way) > plane).count();
                let part = past as f64 / POINTS as f64;
                assert!(
                    (part - (1.0 - plane) / 2.0).abs() < 0.008,
                    "{way:?} {plane}"
                );
            }
        }
    }

    #[test]
    fn crambin_s_area_is_the_same_however_it_lies_and_a_part_s_is_less_beside_the_rest() {
        let crambin = formats::pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("reads");
        let count = crambin.elements.len();
        let all = vec![true; count];
        let whole = Open::new(&crambin, &all, None).whole(&crambin, 0);
        // (DSSP has 3007 Å² with its own radii)
        assert!((2900.0..3100.0).contains(&whole), "{whole}");
        let (sin, cos) = 0.7_f64.sin_cos();
        let turned = |p: &[f64; 3]| [p[0] * cos - p[1] * sin, p[2], -p[0] * sin - p[1] * cos];
        let places = crambin.frames.at(0).positions.iter().map(turned).collect();
        let turned = Trajectory::single("", crambin.elements.clone(), places);
        let other = Open::new(&turned, &all, None).whole(&turned, 0);
        assert!(near(other, whole, 0.002), "{whole} {other}");

        let first: Vec<bool> = (0..count).map(|i| i < 60).collect();
        let alone = Open::new(&crambin, &first, None);
        let beside = Open::new(&crambin, &first, Some(&all));
        let (hidden, open) = (beside.whole(&crambin, 0), alone.whole(&crambin, 0));
        assert!(hidden < 0.8 * open, "{hidden} {open}");
        // What is beside it is not counted, and the parts beside each other are the whole.
        let rest: Vec<bool> = first.iter().map(|is_in| !is_in).collect();
        let rest = Open::new(&crambin, &rest, Some(&all)).whole(&crambin, 0);
        assert!(near(hidden + rest, whole, 1e-9), "{hidden} {rest} {whole}");
        let (each, times) = beside.followed(&crambin, 1.0);
        assert!(near(each[0], hidden, 1e-9), "{each:?}");
        assert_eq!(times, [None]);
    }
}
