//! The motions a run mostly makes: the principal components of where some of its atoms are, frame after
//! frame. Each frame is laid over one of them, so that tumbling and drifting are no motion; what is left is
//! how each atom is off its mean place. Of all the ways the atoms can be off at once, the first component is
//! the one along which they are off the most, the second the one of those square to it, and so on: a few of
//! them are most of the motion of a protein.
//!
//! How much a component is of all the motion is its variance over the sum of all the atoms' (Å²), the
//! variance being taken over the frames less one, as numpy and MDAnalysis do; GROMACS's `covar` takes it over
//! the frames, and has all of them smaller by that. Where a frame is along a component, Å, is how far it is
//! off the mean that way.
//!
//! Only the first few are worked out, by going over the frames again and again and not by the square of all
//! the atoms' coordinates, which of a large protein does not fit: a few vectors are put through the frames
//! until they turn no more (subspace iteration, with Rayleigh and Ritz's step in between).

use crate::mesh::TriMesh;
use crate::motion::Fit;
use crate::parallel::{in_parallel_on, threads};
use crate::Trajectory;

/// How many components are worked out.
pub const FIRST: usize = 10;

/// How many more vectors go round with them, so that the last of them settle too.
const SPARE: usize = 8;

/// The most numbers that are held of a run: its frames times three for each atom. Of a longer run, frames
/// evenly apart.
const MOST: usize = 24_000_000;

/// How many times the vectors go through the frames at most, and how little they still turn when they are
/// taken to have settled, of the largest variance.
const ROUNDS: usize = 400;
const SETTLED: f64 = 1e-11;

/// One of the motions.
#[derive(Clone, Debug, PartialEq)]
pub struct Mode {
    /// How much the atoms are off their mean places along it, Å², over the frames.
    pub variance: f64,
    /// Which way each atom goes, all of them together of length one.
    pub way: Vec<[f64; 3]>,
    /// Where each frame gone through is along it, Å.
    pub along: Vec<f64>,
}

/// The motions a run mostly makes.
#[doc(alias("PCA", "principal component analysis", "essential dynamics"))]
#[derive(Clone, Debug, PartialEq)]
pub struct Modes {
    /// The atoms they are of.
    pub atoms: Vec<u32>,
    /// Where each of those is on average, once every frame is laid over the one.
    pub mean: Vec<[f64; 3]>,
    /// The sum of all the atoms' variances, Å²: all the motion there is.
    pub total: f64,
    /// The first of them, the largest first.
    pub each: Vec<Mode>,
    /// The frames gone through.
    pub frames: Vec<usize>,
    /// How many frames the run has.
    pub of: usize,
    /// When each of those frames is, ps, where its file says.
    pub times: Vec<Option<f64>>,
}

impl Modes {
    /// How much of all the motion mode `k` is, from 0 to 1.
    pub fn share(&self, k: usize) -> f64 {
        match self.total > 0.0 {
            true => self.each[k].variance / self.total,
            false => 0.0,
        }
    }

    /// Frames of the run that lie along mode `k` one after another, from where it is least along it to
    /// where it is most, in about `steps` steps, and back: each the one that is nearest its step and the least
    /// off along the other modes. Played in this order, the run makes that motion alone.
    pub fn swing(&self, k: usize, steps: usize) -> Vec<usize> {
        let Some(mode) = self.each.get(k) else {
            return Vec::new();
        };
        let ends = |low: f64, high: f64, v: &f64| (low.min(*v), high.max(*v));
        let (low, high) = mode
            .along
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), v| {
                ends(l, h, v)
            });
        let wide = |k: usize| self.each[k].variance.sqrt().max(1e-9);
        let off = |at: usize, to: f64| {
            let others = (0..self.each.len()).filter(|&j| j != k);
            let beside: f64 = others
                .map(|j| (self.each[j].along[at] / wide(j)).powi(2))
                .sum();
            ((mode.along[at] - to) / wide(k)).powi(2) + 0.05 * beside
        };
        let steps = steps.max(1);
        let mut there: Vec<usize> = Vec::new();
        for step in 0..=steps {
            let to = low + (high - low) * step as f64 / steps as f64;
            let nearest = (0..mode.along.len()).min_by(|&a, &b| off(a, to).total_cmp(&off(b, to)));
            if let Some(at) = nearest.filter(|at| there.last() != Some(at)) {
                there.push(at);
            }
        }
        let back = there.iter().rev().skip(1).copied().collect::<Vec<_>>();
        let back = &back[..back.len().saturating_sub(1)];
        there
            .iter()
            .chain(back)
            .map(|&at| self.frames[at])
            .collect()
    }

    /// Which way each atom goes along mode `k`, Å, as long as arrows are drawn: the longest of them `longest`.
    pub fn arrows(&self, k: usize, longest: f64) -> Vec<[f64; 3]> {
        let Some(mode) = self.each.get(k) else {
            return Vec::new();
        };
        let length = |way: &[f64; 3]| way.iter().map(|v| v * v).sum::<f64>().sqrt();
        let most = mode.way.iter().map(length).fold(0.0, f64::max);
        let by = if most > 0.0 { longest / most } else { 0.0 };
        mode.way.iter().map(|way| way.map(|v| v * by)).collect()
    }

    /// They as a table: how much the atoms move along each, and how much of all the motion that is.
    pub fn table(&self) -> String {
        let mut table = String::from("mode,variance (Å²),% of the motion,% so far\n");
        let mut so_far = 0.0;
        for (k, mode) in self.each.iter().enumerate() {
            so_far += 100.0 * self.share(k);
            let share = 100.0 * self.share(k);
            table += &format!("{},{:.4},{share:.2},{so_far:.2}\n", k + 1, mode.variance);
        }
        table
    }

    /// Where each frame is along the first `count` of them, as a table.
    pub fn followed(&self, count: usize) -> String {
        let count = count.min(self.each.len());
        let timed = self.times.iter().any(Option::is_some);
        let mut table = String::from(if timed { "frame,time (ps)" } else { "frame" });
        (1..=count).for_each(|k| table += &format!(",mode {k} (Å)"));
        table.push('\n');
        for (at, &frame) in self.frames.iter().enumerate() {
            table += &(frame + 1).to_string();
            if timed {
                let time = self.times[at].map_or(String::new(), |time| match time {
                    time if f64::from(time as f32) == time => (time as f32).to_string(),
                    time => time.to_string(),
                });
                table += &format!(",{time}");
            }
            (0..count).for_each(|k| table += &format!(",{:.4}", self.each[k].along[at]));
            table.push('\n');
        }
        table
    }
}

/// The frames of a run, taken in for their motions: in any order, each once.
pub struct Gathering {
    atoms: Vec<u32>,
    fit: Fit,
    /// The frames that are gone through, and how many the run has.
    chosen: Vec<usize>,
    of: usize,
    /// Where the atoms are in each of those, once it is laid over: x, y and z of one after another's.
    rows: Vec<Option<Vec<f64>>>,
    times: Vec<Option<f64>>,
}

impl Gathering {
    /// Of `atoms` in the frames of `trajectory`, each laid over another as `fit` says.
    pub fn new(trajectory: &Trajectory, fit: Fit, atoms: &[u32]) -> Gathering {
        let of = trajectory.frames.count();
        let most = (MOST / (3 * atoms.len()).max(1)).max(2);
        let chosen: Vec<usize> = match of > most {
            true => (0..most).map(|k| k * (of - 1) / (most - 1)).collect(),
            false => (0..of).collect(),
        };
        Gathering {
            atoms: atoms.to_vec(),
            fit,
            rows: vec![None; chosen.len()],
            times: vec![None; chosen.len()],
            chosen,
            of,
        }
    }

    /// The frames that are to be taken in.
    pub fn chosen(&self) -> &[usize] {
        &self.chosen
    }

    /// Takes in `frames`, which are some of those [chosen](Self::chosen), on a `share` of the machine's
    /// threads. One that cannot be read is left out.
    pub fn take(&mut self, trajectory: &Trajectory, frames: &[usize], share: f64) {
        let laid = |k: usize| {
            let frame = trajectory.frames.once(frames[k]).ok()?;
            let operation = self.fit.of(&frame);
            let places = self
                .atoms
                .iter()
                .map(|&atom| operation.apply(frame.positions[atom as usize]));
            let row: Vec<f64> = places.flatten().collect();
            row.iter()
                .all(|v| v.is_finite())
                .then_some((row, frame.time))
        };
        let on = (threads() as f64 * share).round() as usize;
        let laid = in_parallel_on(on, frames.len(), laid);
        for (frame, laid) in frames.iter().zip(laid) {
            let (Ok(at), Some((row, time))) = (self.chosen.binary_search(frame), laid) else {
                continue;
            };
            (self.rows[at], self.times[at]) = (Some(row), time);
        }
    }

    /// The motions of the frames taken in, worked out on a `share` of the machine's threads; or why there are
    /// none.
    pub fn done(self, share: f64) -> Result<Modes, String> {
        let read = self.rows.iter().zip(&self.chosen).zip(&self.times);
        let read = read.filter_map(|((row, frame), time)| Some((row.as_ref()?, *frame, *time)));
        let (rows, frames, times): (Vec<&Vec<f64>>, Vec<usize>, Vec<Option<f64>>) = read.fold(
            (Vec::new(), Vec::new(), Vec::new()),
            |(mut rows, mut frames, mut times), (row, frame, time)| {
                rows.push(row);
                frames.push(frame);
                times.push(time);
                (rows, frames, times)
            },
        );
        let (count, wide) = (rows.len(), 3 * self.atoms.len());
        if count < 3 {
            return Err("a run's motions are of three frames or more".into());
        }
        let mut mean = vec![0.0; wide];
        for row in &rows {
            mean.iter_mut()
                .zip(row.iter())
                .for_each(|(sum, v)| *sum += v);
        }
        mean.iter_mut().for_each(|sum| *sum /= count as f64);
        // Every frame's way off the mean, one after another.
        let mut off = Vec::with_capacity(count * wide);
        for row in &rows {
            off.extend(row.iter().zip(&mean).map(|(v, mean)| v - mean));
        }
        let over = (count - 1) as f64;
        let total = off.iter().map(|v| v * v).sum::<f64>() / over;
        let on = ((threads() as f64 * share).round() as usize).max(1);
        let found = first(&off, wide, FIRST.min(wide).min(count - 1), on);
        let each = found.into_iter().map(|(variance, way)| {
            let along = off.chunks(wide).map(|row| dot(row, &way));
            Mode {
                variance: variance / over,
                along: along.collect(),
                way: way.chunks(3).map(|w| [w[0], w[1], w[2]]).collect(),
            }
        });
        Ok(Modes {
            mean: mean.chunks(3).map(|m| [m[0], m[1], m[2]]).collect(),
            total,
            each: each.collect(),
            frames,
            of: self.of,
            times,
            atoms: self.atoms,
        })
    }
}

/// Arrows as a mesh: one from each of `from`, Å, as far as its one of `ways` goes, about `about` at the
/// origin; each `thick` Å through its shaft, with a head twice as wide. A vertex's owner is its arrow. One
/// shorter than its head is left out.
pub fn arrows(from: &[[f64; 3]], ways: &[[f64; 3]], about: [f64; 3], thick: f64) -> TriMesh {
    use crate::vector::{add, cross, length, scale, sub};
    const SIDES: usize = 10;
    let mut mesh = TriMesh::default();
    let head = 3.0 * thick;
    for (owner, (&from, &way)) in from.iter().zip(ways).enumerate() {
        let long = length(way);
        // (one that is nowhere, or no way, is none either)
        let is_one = long.is_finite() && long > head && from.iter().all(|v| v.is_finite());
        if !is_one {
            continue;
        }
        let along = scale(way, 1.0 / long);
        // Two ways square to it, and to one another.
        let aside = match along[0].abs() < 0.9 {
            true => cross(along, [1.0, 0.0, 0.0]),
            false => cross(along, [0.0, 1.0, 0.0]),
        };
        let aside = scale(aside, 1.0 / length(aside));
        let up = cross(along, aside);
        let from = sub(from, about);
        let neck = add(from, scale(along, long - head));
        let tip = add(from, way);
        let round = |k: usize| {
            let turn = k as f64 * std::f64::consts::TAU / SIDES as f64;
            add(scale(aside, turn.cos()), scale(up, turn.sin()))
        };
        let mut put = |place: [f64; 3], normal: [f64; 3]| {
            mesh.positions.push(place.map(|v| v as f32));
            mesh.normals.push(normal.map(|v| v as f32));
            mesh.owner.push(owner as u32);
            mesh.positions.len() as u32 - 1
        };
        // The shaft: two rings, and what is between them.
        let first = put(from, scale(along, -1.0));
        let rings: Vec<[u32; 2]> = (0..SIDES)
            .map(|k| {
                let out = round(k);
                let half = scale(out, 0.5 * thick);
                [put(add(from, half), out), put(add(neck, half), out)]
            })
            .collect();
        // The head: a ring as wide again, and the tip.
        let slope = |out: [f64; 3]| {
            let lean = add(scale(out, head), scale(along, thick));
            scale(lean, 1.0 / length(lean))
        };
        let brim: Vec<u32> = (0..SIDES)
            .map(|k| put(add(neck, scale(round(k), thick)), slope(round(k))))
            .collect();
        let under = put(neck, scale(along, -1.0));
        let point = put(tip, along);
        for k in 0..SIDES {
            let next = (k + 1) % SIDES;
            let ([a, b], [c, d]) = (rings[k], rings[next]);
            mesh.triangles.push([first, c, a]);
            mesh.triangles.push([a, c, b]);
            mesh.triangles.push([b, c, d]);
            mesh.triangles.push([under, brim[next], brim[k]]);
            mesh.triangles.push([brim[k], brim[next], point]);
        }
    }
    mesh
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

/// The `count` ways along which the rows of `off`, each `wide`, are off the most, and the sum of the squares
/// of how far they are along each, the largest first: the first eigenvectors of the rows' own square.
fn first(off: &[f64], wide: usize, count: usize, on: usize) -> Vec<(f64, Vec<f64>)> {
    let rows = off.len() / wide.max(1);
    let round = (count + SPARE).min(wide).min(rows);
    if count == 0 || round == 0 {
        return Vec::new();
    }
    // What a vector becomes once it is put through every row and back.
    let through = |vector: &[f64]| {
        let mut out = vec![0.0; wide];
        for row in off.chunks(wide) {
            let along = dot(row, vector);
            out.iter_mut()
                .zip(row)
                .for_each(|(out, v)| *out += along * v);
        }
        out
    };
    // Vectors that look like chance, square to one another.
    let mut chance = 0x2545_f491_4f6c_dd1du64;
    let mut vectors: Vec<Vec<f64>> = (0..round)
        .map(|_| {
            let one = (0..wide).map(|_| {
                chance ^= chance << 13;
                chance ^= chance >> 7;
                chance ^= chance << 17;
                (chance >> 11) as f64 / (1u64 << 53) as f64 - 0.5
            });
            one.collect()
        })
        .collect();
    squared(&mut vectors);
    let mut found: Vec<(f64, Vec<f64>)> = Vec::new();
    for _ in 0..ROUNDS {
        let put: Vec<Vec<f64>> = in_parallel_on(on, vectors.len(), |k| through(&vectors[k]));
        // The best there are among these vectors: those of the small square of how they go into one another.
        let size = vectors.len();
        let mut small = vec![0.0; size * size];
        for a in 0..size {
            for b in a..size {
                let v = 0.5 * (dot(&vectors[a], &put[b]) + dot(&vectors[b], &put[a]));
                (small[a * size + b], small[b * size + a]) = (v, v);
            }
        }
        let (values, turns) = turned(small, size);
        let mut order: Vec<usize> = (0..size).collect();
        order.sort_by(|&a, &b| values[b].total_cmp(&values[a]));
        let mixed = |of: &[Vec<f64>], k: usize| {
            let mut out = vec![0.0; wide];
            for (j, one) in of.iter().enumerate() {
                let by = turns[j * size + k];
                out.iter_mut().zip(one).for_each(|(out, v)| *out += by * v);
            }
            out
        };
        let best: Vec<(f64, Vec<f64>, Vec<f64>)> = order
            .iter()
            .map(|&k| (values[k], mixed(&vectors, k), mixed(&put, k)))
            .collect();
        // How far each still is from being put through as itself, a number of times.
        let largest = best[0].0.abs().max(f64::MIN_POSITIVE);
        let still = best.iter().take(count).map(|(value, vector, put)| {
            let off = put.iter().zip(vector).map(|(p, v)| (p - value * v).powi(2));
            off.sum::<f64>().sqrt() / largest
        });
        let still = still.fold(0.0, f64::max);
        found = best
            .iter()
            .take(count)
            .map(|(value, vector, _)| (*value, vector.clone()))
            .collect();
        if still < SETTLED {
            break;
        }
        vectors = best.into_iter().map(|(_, _, put)| put).collect();
        squared(&mut vectors);
    }
    // Each the way round that its largest part is forward, so that it is the same every time.
    for (_, way) in &mut found {
        let largest = way.iter().copied().fold(
            0.0,
            |most: f64, v| if v.abs() > most.abs() { v } else { most },
        );
        if largest < 0.0 {
            way.iter_mut().for_each(|v| *v = -*v);
        }
    }
    found
}

/// Makes `vectors` each of length one and square to those before it; one that is all of those before it is
/// left as nothing.
fn squared(vectors: &mut [Vec<f64>]) {
    for k in 0..vectors.len() {
        // (twice, as once leaves what rounding took)
        for _ in 0..2 {
            let (before, rest) = vectors.split_at_mut(k);
            for other in before.iter() {
                let along = dot(&rest[0], other);
                rest[0]
                    .iter_mut()
                    .zip(other)
                    .for_each(|(v, o)| *v -= along * o);
            }
        }
        let length = dot(&vectors[k], &vectors[k]).sqrt();
        let by = if length > 1e-300 { 1.0 / length } else { 0.0 };
        vectors[k].iter_mut().for_each(|v| *v *= by);
    }
}

/// The numbers and the vectors that a symmetric square of `size` turns into itself times a number
/// (Jacobi's turns): the vectors down the columns of the second.
fn turned(mut square: Vec<f64>, size: usize) -> (Vec<f64>, Vec<f64>) {
    let mut turns = vec![0.0; size * size];
    (0..size).for_each(|k| turns[k * size + k] = 1.0);
    for _ in 0..100 {
        let mut beside = 0.0;
        for a in 0..size {
            for b in a + 1..size {
                beside += square[a * size + b].powi(2);
            }
        }
        if beside < 1e-300 {
            break;
        }
        for p in 0..size {
            for q in p + 1..size {
                let apq = square[p * size + q];
                if apq.abs() < 1e-300 {
                    continue;
                }
                let theta = (square[q * size + q] - square[p * size + p]) / (2.0 * apq);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..size {
                    let (kp, kq) = (square[k * size + p], square[k * size + q]);
                    (square[k * size + p], square[k * size + q]) =
                        (c * kp - s * kq, s * kp + c * kq);
                }
                for k in 0..size {
                    let (pk, qk) = (square[p * size + k], square[q * size + k]);
                    (square[p * size + k], square[q * size + k]) =
                        (c * pk - s * qk, s * pk + c * qk);
                }
                for k in 0..size {
                    let (kp, kq) = (turns[k * size + p], turns[k * size + q]);
                    (turns[k * size + p], turns[k * size + q]) = (c * kp - s * kq, s * kp + c * kq);
                }
            }
        }
    }
    ((0..size).map(|k| square[k * size + k]).collect(), turns)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Rows that are off along three ways square to one another, by 3, 2 and 1 times a wave each, and a
    /// little along all else.
    fn rows(count: usize, wide: usize) -> Vec<f64> {
        let mut ways: Vec<Vec<f64>> = (0..3)
            .map(|k| {
                (0..wide)
                    .map(|j| ((j * (k + 2) + k) as f64 * 0.7).sin())
                    .collect()
            })
            .collect();
        squared(&mut ways);
        let mut rows = Vec::new();
        for frame in 0..count {
            let t = frame as f64;
            let by = [
                3.0 * (0.11 * t).sin(),
                2.0 * (0.23 * t).cos(),
                (0.37 * t).sin(),
            ];
            for j in 0..wide {
                let noise = 1e-3 * ((frame * 31 + j * 17) as f64).sin();
                rows.push(by[0] * ways[0][j] + by[1] * ways[1][j] + by[2] * ways[2][j] + noise);
            }
        }
        // (about their mean)
        let mut mean = vec![0.0; wide];
        rows.chunks(wide)
            .for_each(|row| mean.iter_mut().zip(row).for_each(|(m, v)| *m += v));
        let rows_count = count as f64;
        rows.chunks_mut(wide).for_each(|row| {
            row.iter_mut()
                .zip(&mean)
                .for_each(|(v, m)| *v -= m / rows_count)
        });
        rows
    }

    #[test]
    fn the_first_ways_are_those_the_rows_are_off_the_most_along() {
        let (count, wide) = (400, 60);
        let off = rows(count, wide);
        let found = first(&off, wide, 5, 2);
        assert_eq!(found.len(), 5);
        // Each is put through the rows as itself times its number, and they are square to one another.
        for (k, (value, way)) in found.iter().enumerate() {
            let mut put = vec![0.0; wide];
            for row in off.chunks(wide) {
                let along = dot(row, way);
                put.iter_mut()
                    .zip(row)
                    .for_each(|(out, v)| *out += along * v);
            }
            let far = put
                .iter()
                .zip(way)
                .map(|(p, w)| (p - value * w).powi(2))
                .sum::<f64>()
                .sqrt();
            assert!(far < 1e-7 * found[0].0, "{k}: {far}");
            assert!((dot(way, way) - 1.0).abs() < 1e-9);
            for (_, other) in &found[..k] {
                assert!(dot(way, other).abs() < 1e-8);
            }
        }
        assert!(found.windows(2).all(|two| two[0].0 >= two[1].0));
        // Three of them are all but nothing of what there is.
        let all: f64 = off.iter().map(|v| v * v).sum();
        let three: f64 = found[..3].iter().map(|(value, _)| value).sum();
        assert!(three / all > 0.999_99 && found[3].0 / all < 1e-5);
        // 3, 2 and 1 times a wave: about 9/2, 4/2 and 1/2 a row.
        let per_row = |k: usize| found[k].0 / count as f64;
        assert!(
            (per_row(0) - 4.5).abs() < 0.2
                && (per_row(1) - 2.0).abs() < 0.2
                && (per_row(2) - 0.5).abs() < 0.1
        );
    }

    #[test]
    fn a_swing_goes_from_the_least_along_a_mode_to_the_most_and_back_and_arrows_point_its_way() {
        // Nine frames along the first from −4 to 4, each a little along the second.
        let along: Vec<f64> = (0..9).map(|k| k as f64 - 4.0).collect();
        let beside: Vec<f64> = (0..9).map(|k| 0.1 * ((k * 7) % 3) as f64).collect();
        let mode = |along: Vec<f64>, way: Vec<[f64; 3]>| Mode {
            variance: along.iter().map(|v| v * v).sum::<f64>() / 8.0,
            way,
            along,
        };
        let modes = Modes {
            atoms: vec![0, 1],
            mean: vec![[0.0; 3], [5.0, 0.0, 0.0]],
            total: 10.0,
            each: vec![
                mode(along, vec![[0.0, 0.6, 0.0], [0.0, -0.8, 0.0]]),
                mode(beside, vec![[0.8, 0.0, 0.0], [0.6, 0.0, 0.0]]),
            ],
            // (in an order of their own, as frames taken in any order are not)
            frames: (10..19).collect(),
            of: 30,
            times: vec![None; 9],
        };
        assert_eq!(modes.swing(0, 4), [10, 12, 14, 16, 18, 16, 14, 12]);
        assert_eq!(
            modes.swing(0, 100).len(),
            16,
            "each once there, and once back"
        );
        assert!(modes.swing(7, 4).is_empty());
        let ways = modes.arrows(0, 4.0);
        assert_eq!(ways, [[0.0, 3.0, 0.0], [0.0, -4.0, 0.0]]);
        let mesh = arrows(&modes.mean, &ways, [1.0, 0.0, 0.0], 0.3);
        assert_eq!(
            mesh.owner.iter().filter(|&&owner| owner == 1).count(),
            mesh.owner.len() / 2
        );
        let highest = mesh.positions.iter().map(|p| p[1]).fold(f32::MIN, f32::max);
        let lowest = mesh.positions.iter().map(|p| p[1]).fold(f32::MAX, f32::min);
        assert!((highest - 3.0).abs() < 1e-5 && (lowest + 4.0).abs() < 1e-5);
        assert!(
            mesh.positions.iter().any(|p| (p[0] + 1.0).abs() < 0.31),
            "about what is at the origin"
        );
        // No triangle is flat.
        for [a, b, c] in &mesh.triangles {
            let [a, b, c] = [a, b, c].map(|&k| mesh.positions[k as usize].map(f64::from));
            let facing = crate::vector::cross(crate::vector::sub(b, a), crate::vector::sub(c, a));
            assert!(facing.iter().any(|v| v.abs() > 1e-9), "none is flat");
        }
        // One too short for a head is not drawn.
        assert!(arrows(&modes.mean, &[[0.0, 0.5, 0.0]; 2], [0.0; 3], 0.3).is_empty());
    }

    #[test]
    fn a_small_square_is_turned_into_its_numbers() {
        let (values, turns) = turned(vec![2.0, 1.0, 1.0, 2.0], 2);
        let mut sorted = values.clone();
        sorted.sort_by(f64::total_cmp);
        assert!((sorted[0] - 1.0).abs() < 1e-12 && (sorted[1] - 3.0).abs() < 1e-12);
        for k in 0..2 {
            let (x, y) = (turns[k], turns[2 + k]);
            let (px, py) = (2.0 * x + y, x + 2.0 * y);
            assert!((px - values[k] * x).abs() < 1e-12 && (py - values[k] * y).abs() < 1e-12);
        }
        assert!(first(&[], 3, 2, 1).is_empty());
    }
}
