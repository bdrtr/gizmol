//! What a run comes down to: its frames in clusters that are alike, and of each the one that stands for it.
//!
//! How far every two frames are apart is their RMSD once one is laid over the other as near as it goes
//! ([`Comparing`]). The frame that has the most others within a distance makes a cluster with them, those are
//! set aside, and so on with the rest until there is none: the method `gromos` of GROMACS's `cluster`. As there, a
//! frame set aside can still be the one that the most of the rest are near. What stands for a cluster is the
//! frame that is nearest to the others in it, its middle.
//!
//! - Daura X. et al. (1999) Peptide folding: when simulation meets experiment. *Angew. Chem. Int. Ed.* 38,
//!   236–240.

use crate::aligned_error::{colour, MOST as DARK};
use crate::colour::CHAINS;
use crate::parallel::{in_parallel_on, threads};
use crate::Trajectory;

/// The most frames that are compared: of a longer run, as many evenly apart.
const FRAMES: usize = 4000;
/// The most work there is, atoms of pairs of frames: of a large system fewer frames are compared.
const WORK: f64 = 1e10;

/// The distance that is found for a run: the smallest at which so many clusters have this share of it.
const FEW: usize = 5;
const NEARLY_ALL: f64 = 0.9;

/// How many atoms' places are beside one another, for the processor to take them at once.
const LANES: usize = 4;

/// The comparing of a run's frames: they are taken first, a few at a time, then compared.
pub struct Comparing {
    trajectory: Trajectory,
    atoms: Vec<u32>,
    /// Those to be taken, from 0.
    chosen: Vec<usize>,
    taken: Vec<Taken>,
    /// How far each two taken are apart, Å, row after row; those above the diagonal last.
    rmsd: Vec<f32>,
    compared: usize,
}

/// A frame, as it is compared.
struct Taken {
    frame: usize,
    time: Option<f64>,
    /// Where the atoms are from their middle: the first coordinate of some, the second, the third, and on.
    places: Vec<[[f64; LANES]; 3]>,
    /// The sum of the squares of those.
    size: f64,
}

impl Comparing {
    /// Of `atoms`, three or more, in the frames of `trajectory`; or why not.
    pub fn new(trajectory: &Trajectory, atoms: &[u32]) -> Result<Comparing, String> {
        if trajectory.is_of_several() {
            return Err("its frames are of different molecules".into());
        }
        if atoms.len() < 3 {
            let count = atoms.len();
            return Err(format!(
                "frames are compared by 3 atoms or more, not {count}"
            ));
        }
        let count = trajectory.frames.count();
        let most = (2.0 * WORK / atoms.len() as f64).sqrt() as usize;
        let most = count.min(FRAMES).min(most.max(2));
        Ok(Comparing {
            trajectory: trajectory.clone(),
            atoms: atoms.to_vec(),
            chosen: (0..most).map(|k| k * count / most).collect(),
            taken: Vec::with_capacity(most),
            rmsd: Vec::new(),
            compared: 0,
        })
    }

    /// The frames that are to be taken, from 0.
    pub fn chosen(&self) -> &[usize] {
        &self.chosen
    }

    /// Takes `frames`, on a `share` of the machine's threads; one that cannot be read is left out.
    pub fn take(&mut self, frames: &[usize], share: f64) {
        let take = |k: usize| {
            let frame = self.trajectory.frames.once(frames[k]).ok()?;
            let positions = &frame.positions;
            let places = |k: usize| {
                let each = self.atoms.iter();
                each.map(move |&atom| positions[atom as usize][k])
            };
            let count = self.atoms.len() as f64;
            let middle = [0, 1, 2].map(|k| places(k).sum::<f64>() / count);
            let mut taken = Taken {
                frame: frames[k],
                time: frame.time,
                places: vec![[[0.0; LANES]; 3]; self.atoms.len().div_ceil(LANES)],
                size: 0.0,
            };
            for (k, middle) in middle.into_iter().enumerate() {
                for (i, at) in places(k).enumerate() {
                    taken.places[i / LANES][k][i % LANES] = at - middle;
                    taken.size += (at - middle).powi(2);
                }
            }
            taken.size.is_finite().then_some(taken)
        };
        let threads = (threads() as f64 * share).round() as usize;
        let taken = in_parallel_on(threads, frames.len(), take);
        self.taken.extend(taken.into_iter().flatten());
    }

    /// Compares the next `few` of the frames taken with those before them, on a `share` of the machine's
    /// threads; how far that has come of all of it, 1 being done.
    pub fn compare(&mut self, few: usize, share: f64) -> f64 {
        let count = self.taken.len();
        self.rmsd.resize(count * count, 0.0);
        let next = self.compared..count.min(self.compared + few.max(1));
        let (taken, atoms) = (&self.taken, self.atoms.len() as f64);
        let row = |k: usize| {
            let a = &taken[next.start + k];
            let before = &taken[..next.start + k];
            let each = before.iter().map(|b| apart(a, b, atoms) as f32);
            each.collect::<Vec<f32>>()
        };
        let threads = (threads() as f64 * share).round() as usize;
        let rows = in_parallel_on(threads, next.len(), row);
        for (k, row) in next.clone().zip(rows) {
            self.rmsd[k * count..][..k].copy_from_slice(&row);
        }
        self.compared = next.end;
        if count == 0 {
            return 1.0;
        }
        (self.compared as f64 / count as f64).powi(2)
    }

    /// How far each two are apart, all of them being compared.
    pub fn done(mut self) -> Distances {
        let count = self.taken.len();
        while self.compared < count {
            self.compare(count, 1.0);
        }
        for a in 0..count {
            for b in 0..a {
                self.rmsd[b * count + a] = self.rmsd[a * count + b];
            }
        }
        Distances {
            frames: self.taken.iter().map(|t| t.frame).collect(),
            times: self.taken.iter().map(|t| t.time).collect(),
            of: self.trajectory.frames.count(),
            most: self.rmsd.iter().copied().fold(0.0, f32::max),
            rmsd: self.rmsd,
        }
    }
}

/// The RMSD of two frames laid over one another, of `atoms` atoms, Å. The turn itself is not asked for, so
/// only the greatest eigenvalue of Horn's matrix is found, by Newton's way down to it (Theobald, *Acta
/// Cryst.* A61, 478, 2005).
fn apart(a: &Taken, b: &Taken, atoms: f64) -> f64 {
    let mut sums = [[[0.0; LANES]; 3]; 3];
    for (p, q) in a.places.iter().zip(&b.places) {
        for (row, p) in sums.iter_mut().zip(p) {
            for (sum, q) in row.iter_mut().zip(q) {
                for ((sum, p), q) in sum.iter_mut().zip(p).zip(q) {
                    *sum += p * q;
                }
            }
        }
    }
    let [[xx, xy, xz], [yx, yy, yz], [zx, zy, zz]] = sums.map(|row| row.map(|s| s.iter().sum()));
    let matrix: [[f64; 4]; 4] = [
        [xx + yy + zz, yz - zy, zx - xz, xy - yx],
        [yz - zy, xx - yy - zz, xy + yx, zx + xz],
        [zx - xz, xy + yx, yy - xx - zz, yz + zy],
        [xy - yx, zx + xz, yz + zy, zz - xx - yy],
    ];
    // Its characteristic polynomial, x⁴ + two x² + one x + none.
    let two = -2.0
        * [xx, xy, xz, yx, yy, yz, zx, zy, zz]
            .map(|s: f64| s * s)
            .iter()
            .sum::<f64>();
    let volume = xx * (yy * zz - yz * zy) - xy * (yx * zz - yz * zx) + xz * (yx * zy - yy * zx);
    let one = -8.0 * volume;
    let none = determinant(&matrix);
    let start = (a.size + b.size) / 2.0;
    let mut greatest = start;
    for _ in 0..100 {
        let square = greatest * greatest;
        let value = (square + two) * square + one * greatest + none;
        let slope = (4.0 * square + 2.0 * two) * greatest + one;
        if slope <= 0.0 {
            break;
        }
        let step = value / slope;
        greatest -= step;
        if step.abs() <= 1e-13 * start {
            break;
        }
    }
    (2.0 * (start - greatest) / atoms).max(0.0).sqrt()
}

/// The determinant of a 4 × 4 matrix, by the 2 × 2 ones of its upper and its lower half.
fn determinant(m: &[[f64; 4]; 4]) -> f64 {
    let of = |rows: [usize; 2], i: usize, j: usize| {
        m[rows[0]][i] * m[rows[1]][j] - m[rows[0]][j] * m[rows[1]][i]
    };
    let (upper, lower) = ([0, 1], [2, 3]);
    of(upper, 0, 1) * of(lower, 2, 3) - of(upper, 0, 2) * of(lower, 1, 3)
        + of(upper, 0, 3) * of(lower, 1, 2)
        + of(upper, 1, 2) * of(lower, 0, 3)
        - of(upper, 1, 3) * of(lower, 0, 2)
        + of(upper, 2, 3) * of(lower, 0, 1)
}

/// How far every two of a run's frames are apart.
pub struct Distances {
    /// The frames compared, from 0: all, or some evenly apart.
    pub frames: Vec<usize>,
    /// When each is, ps, where its file says.
    pub times: Vec<Option<f64>>,
    /// How many the run has.
    pub of: usize,
    /// The RMSD of the two that are farthest apart, Å.
    pub most: f32,
    /// Row after row, a frame each.
    rmsd: Vec<f32>,
}

/// Frames that are alike, by their places among those compared.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Cluster {
    /// The one nearest to the others, which stands for them.
    pub middle: usize,
    /// They, in order, with it.
    pub members: Vec<usize>,
}

/// The clusters of a run, the largest first.
#[derive(Clone, Debug, PartialEq)]
pub struct Clusters {
    /// How near its frames are to one of them, Å.
    pub within: f64,
    /// They.
    pub each: Vec<Cluster>,
    /// Which each frame compared is in.
    pub of: Vec<usize>,
}

impl Distances {
    /// How far the frames at `a` and `b` among those compared are apart, Å.
    pub fn at(&self, a: usize, b: usize) -> f32 {
        self.row(a)[b]
    }

    fn row(&self, a: usize) -> &[f32] {
        let count = self.frames.len();
        &self.rmsd[a * count..][..count]
    }

    /// The place among those compared of the one nearest to `frame` of the run.
    pub fn place_of(&self, frame: usize) -> usize {
        let after = self.frames.partition_point(|&f| f < frame);
        let near = [
            after.saturating_sub(1),
            after.min(self.frames.len().max(1) - 1),
        ];
        let far = |k: usize| self.frames.get(k).map_or(0, |f| f.abs_diff(frame));
        match far(near[0]) <= far(near[1]) {
            true => near[0],
            false => near[1],
        }
    }

    /// The clusters within `within` Å.
    pub fn clusters(&self, within: f64) -> Clusters {
        let groups = self.grouped(within, usize::MAX);
        let mut of = vec![0; self.frames.len()];
        let each = groups.into_iter().enumerate().map(|(k, members)| {
            members.iter().for_each(|&m| of[m] = k);
            let sum = |m: &usize| {
                let row = self.row(*m);
                members
                    .iter()
                    .map(|&other| f64::from(row[other]))
                    .sum::<f64>()
            };
            let sums = members.iter().map(|m| (sum(m), *m));
            let middle = sums.min_by(|a, b| a.0.total_cmp(&b.0));
            Cluster {
                middle: middle.map_or(0, |(_, middle)| middle),
                members,
            }
        });
        Clusters {
            within,
            each: each.collect(),
            of,
        }
    }

    /// The members of the first clusters within `within` Å, no more than `most`.
    fn grouped(&self, within: f64, most: usize) -> Vec<Vec<usize>> {
        // (each frame is near itself, whatever is asked for)
        let within = (within as f32).max(f32::MIN_POSITIVE);
        let count = self.frames.len();
        let mut left: Vec<usize> = (0..count).collect();
        // Of every frame, how many of those left are near it.
        let near = |k: usize| self.row(k).iter().filter(|&&far| far < within).count();
        let mut counts: Vec<usize> = (0..count).map(near).collect();
        let mut groups = Vec::new();
        while !left.is_empty() && groups.len() < most {
            // (of as many, the earliest)
            let centre = (0..count).max_by_key(|&k| (counts[k], count - k));
            let row = self.row(centre.unwrap_or_default());
            let (members, rest): (Vec<usize>, Vec<usize>) =
                left.iter().partition(|&&k| row[k] < within);
            for &member in &members {
                for (count, &far) in counts.iter_mut().zip(self.row(member)) {
                    *count -= usize::from(far < within);
                }
            }
            left = rest;
            groups.push(members);
        }
        groups
    }

    /// The steps that a distance to cluster within is changed by, Å: round ones, some thirty to what is
    /// farthest apart.
    pub fn step(&self) -> f64 {
        let steps = [0.05, 0.1, 0.25, 0.5, 1.0, 2.5];
        let is_few = |step: &f64| f64::from(self.most) / step <= 40.0;
        steps.into_iter().find(is_few).unwrap_or(5.0)
    }

    /// The smallest of those steps at which a few clusters have nearly all of the run.
    pub fn found(&self) -> f64 {
        let all = self.frames.len() as f64;
        let mut steps = (1..).map(|k| f64::from(k) * self.step());
        let is_enough = |within: &f64| {
            let groups = self.grouped(*within, FEW);
            let there: usize = groups.iter().map(Vec::len).sum();
            there as f64 >= NEARLY_ALL * all || *within >= f64::from(self.most)
        };
        steps.find(is_enough).unwrap_or_default()
    }

    /// Both as a picture, `side` pixels wide and high, sRGB with no transparency, the first frame at the
    /// upper left: above the diagonal how far each two are apart, dark where they are alike, and below it
    /// the colour of the cluster that has both, over `ground`.
    pub fn picture(&self, clusters: &Clusters, side: usize, ground: [u8; 3]) -> Vec<u8> {
        let count = self.frames.len();
        let at = |k: usize| (2 * k + 1) * count / (2 * side);
        let mut picture = Vec::with_capacity(side * side * 4);
        for down in 0..side {
            let row = self.row(at(down));
            for along in 0..side {
                let (a, b) = (clusters.of[at(down)], clusters.of[at(along)]);
                let shade = match (along >= down, a == b) {
                    (true, _) => colour(row[at(along)] / self.most.max(1e-6) * DARK),
                    (false, true) => colour_of(a),
                    (false, false) => ground.map(|c| f32::from(c) / 255.0),
                };
                picture.extend(shade.map(|c| (c * 255.0).round() as u8));
                picture.push(255);
            }
        }
        picture
    }
}

impl Clusters {
    /// The share of the frames that are in cluster `k`.
    pub fn share(&self, k: usize) -> f64 {
        self.each[k].members.len() as f64 / self.of.len().max(1) as f64
    }
}

/// The colour of cluster `k`, sRGB 0–1: the largest as chains are; the rest of them, small ones, grey.
pub fn colour_of(k: usize) -> [f32; 3] {
    CHAINS.get(k).copied().unwrap_or([0.45; 3])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vector::{dot, sub};
    use crate::{superpose, Element, Frame};

    /// A run of three shapes of ten atoms, shaken a little and turned: so many frames of each in turn.
    fn run(counts: [usize; 3]) -> Trajectory {
        let mut state = 7u32;
        let mut next = || {
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            f64::from(state >> 8) / f64::from(1 << 24) - 0.5
        };
        let shapes: Vec<Vec<[f64; 3]>> = (0..3)
            .map(|_| (0..10).map(|_| [0; 3].map(|_| next() * 12.0)).collect())
            .collect();
        let mut frames = Vec::new();
        for (shape, count) in shapes.iter().zip(counts) {
            for _ in 0..count {
                let angle = next() * 6.0;
                let (sin, cos) = angle.sin_cos();
                let way = [0; 3].map(|_| next() * 50.0);
                let positions = shape.iter().map(|p| {
                    let [x, y, z] = p.map(|v| v + next() * 0.2);
                    [
                        x * cos - y * sin + way[0],
                        x * sin + y * cos + way[1],
                        z + way[2],
                    ]
                });
                frames.push(Frame {
                    positions: positions.collect(),
                    ..Frame::default()
                });
            }
        }
        let mut run = Trajectory::single("", vec![Element::C; 10], frames[0].positions.clone());
        run.frames = crate::frames::Frames::held(frames);
        run
    }

    fn distances(run: &Trajectory) -> Distances {
        let atoms: Vec<u32> = (0..run.elements.len() as u32).collect();
        let mut comparing = Comparing::new(run, &atoms).expect("comparable");
        let chosen = comparing.chosen().to_vec();
        comparing.take(&chosen, 1.0);
        comparing.compare(3, 1.0);
        comparing.done()
    }

    #[test]
    fn two_frames_are_as_far_apart_as_once_one_is_laid_over_the_other() {
        let run = run([4, 3, 2]);
        let distances = distances(&run);
        for a in 0..9 {
            assert!(distances.at(a, a) == 0.0);
            for b in 0..a {
                let [from, to] = [a, b].map(|k| run.frames.at(k).positions.clone());
                let laid = superpose::fit(&from, &to);
                let ways = from.iter().zip(&to).map(|(p, q)| sub(laid.apply(*p), *q));
                let rmsd = (ways.map(|way| dot(way, way)).sum::<f64>() / 10.0).sqrt();
                assert!((f64::from(distances.at(a, b)) - rmsd).abs() < 1e-5);
                assert_eq!(distances.at(a, b), distances.at(b, a));
            }
        }
        assert!(distances.most > 1.0);
    }

    #[test]
    fn frames_that_are_alike_are_a_cluster_the_largest_first() {
        let run = run([4, 9, 2]);
        let distances = distances(&run);
        let clusters = distances.clusters(distances.found());
        let members: Vec<&[usize]> = clusters.each.iter().map(|c| &c.members[..]).collect();
        let [a, b, c]: [Vec<usize>; 3] = [(4..13), (0..4), (13..15)].map(Iterator::collect);
        assert_eq!(members, [&a[..], &b, &c]);
        assert!(clusters.each.iter().all(|c| c.members.contains(&c.middle)));
        assert_eq!(clusters.of[3..5], [1, 0]);
        assert_eq!(clusters.share(0), 0.6);
        // Every frame is its own where none may be near another, and all are one where all may.
        assert_eq!(distances.clusters(0.0).each.len(), 15);
        assert_eq!(distances.clusters(100.0).each.len(), 1);
    }

    #[test]
    fn of_a_long_run_some_frames_evenly_apart_are_compared() {
        let mut run = run([1, 1, 1]);
        let first = (*run.frames.at(0)).clone();
        run.frames = crate::frames::Frames::held(vec![first; 10_000]);
        let comparing = Comparing::new(&run, &[0, 1, 2]).expect("comparable");
        assert_eq!(comparing.chosen().len(), FRAMES);
        assert_eq!(comparing.chosen()[..3], [0, 2, 5]);
        let distances = Distances {
            frames: vec![0, 5, 10],
            times: vec![None; 3],
            of: 11,
            most: 1.0,
            rmsd: vec![0.0; 9],
        };
        assert_eq!(
            [0, 2, 3, 8, 99].map(|k| distances.place_of(k)),
            [0, 0, 1, 2, 2]
        );
        assert!(Comparing::new(&run, &[0, 1]).is_err());
    }
}
