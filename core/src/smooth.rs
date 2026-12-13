//! A run smoothed: every atom drawn at the mean of where it is in the frames around the one shown, so
//! that the slow motion of a protein is seen through the fast shaking of its atoms.
//!
//! The mean is over as many frames after as before, which leaves an atom that moves evenly where it
//! is. Where a simulation's box brings an atom back at its other side, its way is followed on over the
//! face, from each frame to the next: a fast water goes farther than half the box in a few of them, and
//! would be torn apart if each of its atoms were sought nearest to where it is now. Frames that turn are to be laid over one another first
//! ([`Trajectory::fitted`]): the mean of a thing turning is smaller than it.
//!
//! A mean is no place an atom was at: a methyl's hydrogens that go round have theirs on the axis. So a
//! frame smoothed keeps where its own atoms are ([`Frame::exact`]), and distances, hydrogen bonds and
//! selections are of those.

use std::collections::VecDeque;
use std::ops::{Range, RangeInclusive};
use std::sync::{Arc, Mutex, PoisonError};

use crate::frames::{Frames, Source};
use crate::parallel::{in_parallel_on, threads};
use crate::unit_cell::Lattice;
use crate::vector::{add, scale, sub};
use crate::{Filling, Frame, Trajectory};

/// How many threads work a mean out, at most: what is drawn meanwhile needs some too.
const THREADS: usize = 4;
/// How many atoms one of them takes at a time, or a few more.
const FEW: usize = 8192;

impl Trajectory {
    /// The same with each frame the mean of it and of `beside` frames before it and after; at the ends
    /// of the run, of as many as there are on both sides. One that cannot be read is left out of the
    /// others' means, and so is the one as far on their other side. Frames of several molecules have
    /// no mean, and stay as they are.
    #[doc(alias("running average", "moving average"))]
    pub fn smoothed(&self, beside: usize) -> Trajectory {
        if self.is_of_several() {
            return self.clone();
        }
        let smoothed = Smoothed {
            from: self.frames.clone(),
            beside,
            threads: THREADS.min(threads().div_ceil(2)),
            pieces: self.pieces(),
            kept: Mutex::default(),
        };
        let frames = Frames::read_near(Box::new(smoothed), &self.frames);
        Trajectory {
            // (its first is the first of those it is of, which is at hand)
            frames: frames.unwrap_or_else(|_| self.frames.clone()),
            ..self.clone()
        }
    }
}

impl Trajectory {
    /// The atoms a few at a time, no residue in two; and of those, each residue or, in a file that
    /// names none, each atom.
    fn pieces(&self) -> Vec<Vec<Range<usize>>> {
        let mut residues = self.residues().peekable();
        let each: Vec<Range<usize>> = match residues.peek() {
            Some(_) => residues.map(|r| r.start as usize..r.end as usize).collect(),
            None => (0..self.elements.len()).map(|k| k..k + 1).collect(),
        };
        let mut pieces: Vec<Vec<Range<usize>>> = Vec::new();
        for residue in each {
            match pieces.last_mut() {
                Some(piece) if residue.start - piece[0].start < FEW => piece.push(residue),
                _ => pieces.push(vec![residue]),
            }
        }
        pieces
    }
}

/// The means, worked out as they are asked for.
struct Smoothed {
    from: Frames,
    beside: usize,
    threads: usize,
    /// The atoms, as the threads take them.
    pieces: Vec<Vec<Range<usize>>>,
    /// The frames the last means were of: the next is of nearly the same.
    kept: Mutex<VecDeque<(usize, Arc<Frame>)>>,
}

impl Smoothed {
    /// Frames `span`, for the mean about frame `about`; none for one that cannot be read.
    fn those(&self, span: RangeInclusive<usize>, about: usize) -> Vec<Option<Arc<Frame>>> {
        let first = *span.start();
        let kept = self.kept.lock().unwrap_or_else(PoisonError::into_inner);
        let is_kept = |k: &usize| kept.iter().any(|(of, _)| of == k);
        let missing = span.clone().filter(|k| !is_kept(k)).count();
        drop(kept);
        // (one or two, as of a run that is played, are read sooner than threads are begun)
        let threads = if missing > 2 { self.threads } else { 1 };
        let one = |i: usize| self.one(first + i, about).ok();
        match threads {
            1 => (0..span.count()).map(one).collect(),
            threads => in_parallel_on(threads, span.count(), one),
        }
    }

    /// Frame `k` of those it is of, for the mean about frame `about`.
    fn one(&self, k: usize, about: usize) -> Result<Arc<Frame>, String> {
        let kept = || self.kept.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some((_, frame)) = kept().iter().find(|(of, _)| *of == k) {
            return Ok(frame.clone());
        }
        // Read with the others free to be had: the mean after this one is worked out meanwhile.
        let frame = self.from.once(k)?;
        let mut kept = kept();
        kept.push_back((k, frame.clone()));
        // Those of two means side by side.
        while kept.len() > 2 * self.beside + 2 {
            let far = |at: &usize| kept[*at].0.abs_diff(about);
            let farthest = (0..kept.len()).max_by_key(far);
            kept.remove(farthest.unwrap_or(0));
        }
        Ok(frame)
    }
}

impl Smoothed {
    /// The frames the mean about frame `k` is of.
    fn span(&self, k: usize) -> RangeInclusive<usize> {
        let beside = self.beside.min(k).min(self.count() - 1 - k);
        k - beside..=k + beside
    }

    /// Whether frame `k` of those it is of was kept.
    fn is_kept(&self, k: usize) -> bool {
        let kept = self.kept.lock().unwrap_or_else(PoisonError::into_inner);
        kept.iter().any(|(of, _)| *of == k)
    }
}

impl Source for Smoothed {
    fn count(&self) -> usize {
        self.from.count()
    }

    fn is_there(&self, k: usize) -> bool {
        self.span(k)
            .all(|of| self.is_kept(of) || self.from.is_ready(of))
    }

    fn ask_for(&self, k: usize) {
        let span = self.span(k).filter(|&of| !self.is_kept(of));
        span.for_each(|of| self.from.ask_for(of));
    }

    fn read(&self, k: usize) -> Result<Frame, String> {
        let span = self.span(k);
        let beside = k - span.start();
        let now = self.one(k, k)?;
        let those = self.those(span, k);
        let pair = |away: usize| {
            let [before, after] = [beside - away, beside + away].map(|i| those[i].as_deref());
            let with_box = |frame: &'_ Frame| {
                // (a crystal's cell brings nothing back: its atoms are written where they are)
                let cell = frame.cell.filter(|cell| cell.filling != Filling::Crystal);
                cell.map(|cell| Lattice::of(&cell))
            };
            let (before, after) = (before?, after?);
            Some(((before, with_box(before)), (after, with_box(after))))
        };
        let (before, after): (Vec<_>, Vec<_>) = (1..=beside).filter_map(pair).unzip();
        let share = 1.0 / (before.len() + after.len() + 1) as f64;
        // A few atoms through all the frames, then the next few, which are near one another in memory.
        let means = in_parallel_on(self.threads, self.pieces.len(), |k| {
            let piece = &self.pieces[k];
            let first = piece[0].start;
            let few = first..piece[piece.len() - 1].end;
            let here = &now.positions[few.clone()];
            // Of each atom, the sum of its ways from here to where it is in the others.
            let mut sums = vec![[0.0; 3]; here.len()];
            for side in [&before, &after] {
                let (mut last, mut ways) = (here, vec![[0.0; 3]; here.len()]);
                for (frame, lattice) in side {
                    let there = &frame.positions[few.clone()];
                    for residue in piece {
                        // Its atoms go with its first, whichever way round the box that went.
                        let mut with = [0.0; 3];
                        for i in residue.start - first..residue.end - first {
                            let mut step = sub(there[i], last[i]);
                            if let Some(lattice) = lattice {
                                step = add(with, lattice.nearest(sub(step, with)));
                            }
                            if i + first == residue.start {
                                with = step;
                            }
                            ways[i] = add(ways[i], step);
                            sums[i] = add(sums[i], ways[i]);
                        }
                    }
                    last = there;
                }
            }
            let means = sums.iter().zip(here);
            let means = means.map(|(sum, here)| add(*here, scale(*sum, share)));
            means.collect::<Vec<[f64; 3]>>()
        });
        Ok(Frame {
            comment: now.comment.clone(),
            positions: means.concat(),
            time: now.time,
            cell: now.cell,
            unsmoothed: Some(now.exact().to_vec()),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{samples, UnitCell};

    /// One atom, where `place` has it in each of `count` frames.
    fn run(count: usize, cell: Option<UnitCell>, place: impl Fn(usize) -> [f64; 3]) -> Trajectory {
        let frames = (0..count).map(|k| Frame {
            comment: format!("{k}"),
            positions: vec![place(k)],
            cell,
            ..Frame::default()
        });
        let mut t = samples::water();
        t.elements.truncate(1);
        t.frames = Frames::held(frames.collect());
        t
    }

    fn along(t: &Trajectory) -> Vec<f64> {
        let frames = (0..t.frames.count()).map(|k| t.frames.at(k));
        frames.map(|frame| frame.positions[0][0]).collect()
    }

    fn are_near(found: &[f64], expected: &[f64]) -> bool {
        let mut each = found.iter().zip(expected);
        found.len() == expected.len() && each.all(|(a, b)| (a - b).abs() < 1e-9)
    }

    #[test]
    fn what_shakes_is_stilled_and_what_moves_evenly_goes_on() {
        // A step a frame, and to and fro by three.
        let shaken = run(7, None, |k| [k as f64 + [0.0, 3.0, -3.0][k % 3], 0.0, 0.0]);
        let smoothed = shaken.smoothed(1);
        // The ends have none on one side: they are as they were.
        let expected = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
        assert!(are_near(&along(&smoothed), &expected), "{smoothed:?}");
        let wide = shaken.smoothed(2);
        let mean = |of: &[f64]| of.iter().sum::<f64>() / of.len() as f64;
        let was = along(&shaken);
        let expected = [
            was[0],
            mean(&was[0..3]),
            mean(&was[0..5]),
            mean(&was[1..6]),
            mean(&was[2..7]),
            mean(&was[4..7]),
            was[6],
        ];
        assert!(are_near(&along(&wide), &expected));
        // What it says and where its atoms are by themselves stay.
        let one = smoothed.frames.at(1);
        assert_eq!(
            (one.comment.as_str(), one.exact()),
            ("1", &[[4.0, 0.0, 0.0]][..])
        );
        // As far as the frames it is of reach, for a camera to hold it.
        assert_eq!(smoothed.bounds(), shaken.bounds());
    }

    #[test]
    fn an_atom_the_box_brings_back_is_counted_where_it_went() {
        let cell = UnitCell::new([[10.0, 0.0, 0.0], [0.0, 10.0, 0.0], [0.0, 0.0, 10.0]]);
        let over = run(5, cell, |k| [(8.0 + k as f64) % 10.0, 1.0, 1.0]);
        assert_eq!(along(&over), [8.0, 9.0, 0.0, 1.0, 2.0]);
        assert!(are_near(&along(&over.smoothed(1)), &along(&over)));
        // Over more than half of it, and still on its way.
        let fast = run(7, cell, |k| [(3.0 * k as f64) % 10.0, 1.0, 1.0]);
        assert!(are_near(&along(&fast.smoothed(3)), &along(&fast)));
        // A water that went about half of it stays one, whichever way its atoms are nearer by.
        let mut water = samples::water();
        let atoms = water.frames.first().positions.clone();
        let label = |_| crate::AtomLabel {
            residue: "HOH".into(),
            ..Default::default()
        };
        let frames = (0..3).map(|k| Frame {
            positions: atoms
                .iter()
                .map(|p| [(p[0] + 5.0 * k as f64).rem_euclid(10.0), p[1], p[2]])
                .collect(),
            cell,
            ..Frame::default()
        });
        water.frames = Frames::held(frames.collect());
        let apart = |t: &Trajectory| {
            let at = t.frames.at(1).positions.clone();
            [1, 2].map(|h| crate::model::distance(at[0], at[h]))
        };
        let was = apart(&water);
        assert!(!are_near(&apart(&water.smoothed(1)), &was));
        water.labels = (0..3).map(label).collect();
        assert!(are_near(&apart(&water.smoothed(1)), &was));
        // A crystal's atoms are where they are written.
        let crystal = cell.map(|cell| cell.filled(Filling::Crystal));
        let jump = run(3, crystal, |k| [9.0 * k as f64 / 2.0, 1.0, 1.0]);
        assert!(are_near(&along(&jump.smoothed(1)), &[0.0, 4.5, 9.0]));
    }

    #[test]
    fn a_run_played_is_read_once() {
        struct Counted(Arc<Mutex<Vec<usize>>>);
        impl Source for Counted {
            fn count(&self) -> usize {
                40
            }
            fn read(&self, k: usize) -> Result<Frame, String> {
                self.0.lock().expect("no one died").push(k);
                match k {
                    7 => Err("damaged".into()),
                    _ => Ok(Frame {
                        positions: vec![[k as f64, 0.0, 0.0]],
                        ..Frame::default()
                    }),
                }
            }
        }
        let read = Arc::new(Mutex::new(Vec::new()));
        let mut t = run(1, None, |_| [0.0; 3]);
        t.frames = Frames::read(Box::new(Counted(read.clone()))).expect("its first is read");
        let smoothed = t.smoothed(3);
        for k in 10..36 {
            assert!((smoothed.frames.at(k).positions[0][0] - k as f64).abs() < 1e-9);
        }
        let mut times = read.lock().expect("no one died").clone();
        times.sort_unstable();
        // (the damaged one again for each it is beside)
        times.dedup_by(|a, b| a == b && *a == 7);
        assert_eq!(times, [&[0][..], &(7..39).collect::<Vec<_>>()].concat());
        assert_eq!(smoothed.frames.get(7), Err("damaged".into()));
    }
}
