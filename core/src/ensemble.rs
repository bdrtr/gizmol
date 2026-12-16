//! Several frames of a run drawn at once: the models of an NMR entry, or how far a loop swings.
//!
//! Each is a structure of one system ([`Trajectory::together`]), so that no bond, contact or surface joins
//! two of them, and a selection can tell one from the others: `structure "1d3z frame 3"`, or
//! `structure 1d3z` for all.

use std::fmt;
use std::ops::RangeInclusive;

use crate::assembly::Operation;
use crate::frames::Frames;
use crate::Trajectory;

/// Which frames of a run are drawn at once.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Ensemble {
    /// Those from one to another, counted from 1; with none, all there are.
    ranges: Vec<RangeInclusive<usize>>,
    /// Of each range, only every so manyth, from its first.
    by: usize,
}

impl Ensemble {
    /// Of `count` frames, all if there are no more than `most`, else as many at most, evenly apart.
    pub fn of(count: usize, most: usize) -> Ensemble {
        Ensemble {
            ranges: Vec::new(),
            by: count.div_ceil(most.max(1)).max(1),
        }
    }

    /// `frames`, counted from 0.
    pub fn these(frames: &[usize]) -> Ensemble {
        let mut each: Vec<usize> = frames.iter().map(|k| k + 1).collect();
        each.sort_unstable();
        each.dedup();
        Ensemble {
            ranges: each.into_iter().map(|k| k..=k).collect(),
            by: 1,
        }
    }

    /// `all`, `1-20`, `1, 5, 12`, `1-1000 by 50`, `all by 50`.
    pub fn read(text: &str) -> Result<Ensemble, String> {
        let wrong = || {
            format!(
                "{text}: which frames is `all`, `1-20`, `1, 5, 12`, or with `by 50` every fiftieth"
            )
        };
        let number = |text: &str| text.trim().parse::<usize>().ok().filter(|&n| n > 0);
        let (which, by) = match text.split_once(" by ") {
            Some((which, by)) => (which, number(by).ok_or_else(wrong)?),
            None => (text, 1),
        };
        if which.trim() == "all" {
            let ranges = Vec::new();
            return Ok(Ensemble { ranges, by });
        }
        let range = |text: &str| {
            let (from, to) = text.split_once('-').unwrap_or((text, text));
            let (from, to) = (number(from)?, number(to)?);
            (from <= to).then_some(from..=to)
        };
        let ranges = which.split(',').map(range);
        let ranges = ranges.collect::<Option<Vec<_>>>().ok_or_else(wrong)?;
        Ok(Ensemble { ranges, by })
    }

    /// Which of `count` frames they are, from 0, in their order.
    pub fn frames(&self, count: usize) -> Vec<usize> {
        let all = self.ranges.is_empty().then_some(1..=count);
        let each = self.ranges.iter().chain(&all).flat_map(|range| {
            let there = *range.start()..=(*range.end()).min(count);
            there.step_by(self.by)
        });
        let mut frames: Vec<usize> = each.map(|frame| frame - 1).collect();
        frames.sort_unstable();
        frames.dedup();
        frames
    }
}

impl fmt::Display for Ensemble {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        let range = |range: &RangeInclusive<usize>| match range.start() == range.end() {
            true => range.start().to_string(),
            false => format!("{}-{}", range.start(), range.end()),
        };
        let ranges: Vec<String> = self.ranges.iter().map(range).collect();
        match ranges.is_empty() {
            true => f.write_str("all")?,
            false => f.write_str(&ranges.join(", "))?,
        }
        match self.by {
            1 => Ok(()),
            by => write!(f, " by {by}"),
        }
    }
}

impl Trajectory {
    /// Those of its frames that `which` says, at once: a system of one frame, with a structure for each,
    /// called by this one's name and the frame's number. Or why they cannot be, as where there would be
    /// more atoms than `most`.
    pub fn ensemble(&self, which: &Ensemble, most: usize) -> Result<Trajectory, String> {
        let count = self.frames.count();
        if count < 2 {
            return Err("it has one frame".into());
        }
        if self.is_of_several() {
            return Err("each of its frames is of another molecule".into());
        }
        let kept = which.frames(count);
        if kept.is_empty() {
            return Err(format!("it has {count} frames, and none is of {which}"));
        }
        let atoms = kept.len().saturating_mul(self.elements.len());
        if atoms > most {
            let frames = kept.len();
            return Err(format!(
                "{frames} frames of it have {atoms} atoms, too many to draw: take fewer, as with `all by {}`",
                count.div_ceil((most / self.elements.len().max(1)).max(1))
            ));
        }
        let called = self.structures.first().map_or("", |s| s.name.as_str());
        let each = kept.iter().map(|&k| {
            let name = format!("{called} frame {}", k + 1);
            self.with_frames(&[k]).named(name.trim())
        });
        let each: Vec<Trajectory> = each.collect();
        let each: Vec<_> = each.iter().map(|t| (t, Operation::IDENTITY)).collect();
        let mut made = Trajectory::together(&each);
        for structure in &mut made.structures {
            structure.run = Some(called.into());
        }
        // What is said of every one of them: the title, and not which model it is.
        let comments: Vec<String> =
            (each.iter().map(|(t, _)| t.frames.first().comment.clone())).collect();
        let is_of_all = |said: &&str| {
            comments
                .iter()
                .all(|c| c.split(" · ").any(|one| one == *said))
        };
        let said: Vec<&str> = comments[0].split(" · ").filter(is_of_all).collect();
        let mut frame = (*made.frames.first()).clone();
        frame.comment = said.join(" · ");
        frame.time = None;
        made.frames = Frames::held(vec![frame]);
        Ok(made)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats::{pdb, xyz};
    use crate::polymer::Polymer;
    use crate::select::Selection;
    use crate::{bonds, samples};

    fn read(text: &str) -> Ensemble {
        Ensemble::read(text).expect("it is one")
    }

    /// Crambin in three frames, 0.5 Å apart along x.
    fn crambin() -> Trajectory {
        let t = pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("crambin reads");
        let frames = [0.0, 0.5, 1.0].map(|by| {
            let mut frame = (*t.frames.first()).clone();
            frame.positions.iter_mut().for_each(|p| p[0] += by);
            frame.time = Some(by);
            frame.comment = format!("model {by} · {}", frame.comment);
            frame
        });
        Trajectory {
            frames: Frames::held(frames.to_vec()),
            ..t
        }
        .named("1crn")
    }

    #[test]
    fn which_frames_is_read_as_it_is_written() {
        for (text, of_ten) in [
            ("all", vec![0, 1, 2, 3, 4, 5, 6, 7, 8, 9]),
            ("all by 4", vec![0, 4, 8]),
            ("2-4", vec![1, 2, 3]),
            ("1, 5, 12", vec![0, 4]),
            ("8-100 by 2", vec![7, 9]),
            ("3-5, 4-6", vec![2, 3, 4, 5]),
            ("11-20", vec![]),
        ] {
            assert_eq!(read(text).to_string(), text);
            assert_eq!(read(text).frames(10), of_ten, "{text}");
        }
        for wrong in ["", "0", "5-2", "1-", "all by 0", "x", "1 by", "1,,2", "-1"] {
            assert!(Ensemble::read(wrong).is_err(), "{wrong}");
        }
        assert_eq!(Ensemble::of(20, 50), read("all"));
        assert_eq!(Ensemble::of(1001, 50), read("all by 21"));
        assert!(Ensemble::of(1001, 50).frames(1001).len() <= 50);
    }

    #[test]
    fn frames_found_are_said_as_they_would_be_typed() {
        let these = Ensemble::these(&[11, 0, 4, 4]);
        assert_eq!(these.to_string(), "1, 5, 12");
        assert_eq!(read(&these.to_string()), these);
    }

    #[test]
    fn frames_drawn_at_once_are_structures_that_nothing_joins() {
        let t = crambin();
        let made = t.ensemble(&read("1, 3"), usize::MAX).expect("it has them");
        let n = t.elements.len();
        assert_eq!((made.elements.len(), made.frames.count()), (2 * n, 1));
        let names: Vec<&str> = made.structures.iter().map(|s| s.name.as_str()).collect();
        assert_eq!(names, ["1crn frame 1", "1crn frame 3"]);
        let positions = &made.frames.first().positions;
        assert_eq!(positions[n..], t.frames.at(2).positions);
        assert_eq!(positions[..n], t.frames.at(0).positions);
        // (the title, which is all of theirs, and not `model 0`)
        let said = &made.frames.first().comment;
        assert!(said.starts_with("WATER STRUCTURE"), "{said}");
        // Atoms 1 Å from where they are in the other frame, and no bond to them.
        let alone = bonds::of(&t).len();
        let bonds = bonds::of(&made);
        assert_eq!(bonds.len(), 2 * alone);
        assert!(bonds.iter().all(|&(a, b)| (a < n as u32) == (b < n as u32)));
        // By the run's name all of them are selected, by a frame's that one.
        let count = |text: &str| {
            let of = Selection::parse(text).expect("it reads");
            let atoms = of.atoms(&made, &Polymer::of(&made), 0).expect(text);
            atoms.iter().filter(|&&is| is).count()
        };
        assert_eq!(count("structure 1crn"), 2 * n);
        assert_eq!(count("structure \"1crn frame 3\""), n);
        assert_eq!(count("structure 2"), n);
        assert_eq!(count("structure 1crn and atom CA"), 2 * 46);
    }

    #[test]
    fn why_frames_are_not_drawn_at_once_is_said() {
        let why = |t: &Trajectory, text: &str, most| {
            t.ensemble(&read(text), most).expect_err("it cannot be")
        };
        assert!(why(&samples::methane(), "all", 100).contains("one frame"));
        let t = crambin();
        assert!(why(&t, "4-9", usize::MAX).contains("3 frames, and none is of 4-9"));
        let many = why(&t, "all", 700);
        assert!(
            many.contains("981 atoms") && many.contains("`all by 2`"),
            "{many}"
        );
        assert!(t.ensemble(&read("all by 2"), 700).is_ok());
        let two = xyz::parse("1\n\nHe 0 0 0\n1\n\nHe 1 0 0\n").expect("two frames");
        let made = two.ensemble(&read("all"), 10).expect("it has two");
        assert_eq!(made.structures[1].name, "frame 2");
    }
}
