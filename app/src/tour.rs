//! Views kept, to be gone back to, and the way from one to another: what moves the camera in the
//! window, and what a film is of.
//!
//! A [`Stop`] is a view kept: where it was seen from, the frame of a run, and what was drawn and how.
//! A [`Tour`] is [`Leg`]s one after another, on each of which one thing is drawn while the camera and
//! the frame go from here to there: to a view kept, once about the molecule, or through a run.

use std::f32::consts::TAU;

use crate::orbit::Orbit;
use crate::view::Pose;

/// How long the way to a view kept takes unless it says otherwise, and how long it is looked at,
/// seconds.
pub const WAY: f32 = 2.0;
pub const STAY: f32 = 1.0;

/// How long the way to a view takes when someone at the window asks for it.
const BRISK: f32 = 0.8;

/// How long the ways are that a button steps through, seconds.
const WAYS: [f32; 10] = [0.0, 0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0, 30.0];

/// A view kept.
#[derive(Clone, Debug, PartialEq)]
pub struct Stop {
    /// What it is called.
    pub called: String,
    /// How it was shown, and from where.
    pub pose: Pose,
    /// How long the way to it from the one before takes, seconds.
    pub way: f32,
    /// How long it is looked at.
    pub stay: f32,
}

impl Stop {
    /// `pose` kept, called after its `number`; after one of frame `before`, so long after it that a
    /// run between the two is played at `speed` frames a second, within reason.
    pub fn new(pose: Pose, number: usize, before: Option<usize>, speed: f32) -> Stop {
        let frames = before.map_or(0, |before| before.abs_diff(pose.frame));
        Stop {
            called: format!("view {number}"),
            way: (frames as f32 / speed).clamp(WAY, 20.0).round(),
            stay: STAY,
            pose,
        }
    }

    /// Has the way to it take longer, or less long.
    pub fn change_way(&mut self, longer: bool) {
        let next = match longer {
            true => WAYS.iter().find(|s| **s > self.way),
            false => WAYS.iter().rev().find(|s| **s < self.way),
        };
        self.way = *next.unwrap_or(&self.way);
    }
}

/// Where something is seen from, and which frame of it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Seen {
    pub orbit: Orbit,
    pub centre: [f64; 3],
    pub frame: usize,
}

impl Seen {
    /// Where `pose` is seen from.
    pub fn of(pose: &Pose) -> Seen {
        Seen {
            orbit: pose.orbit,
            centre: pose.centre,
            frame: pose.frame,
        }
    }
}

/// A part of the way, on which one thing is drawn.
#[derive(Clone, Debug)]
struct Leg {
    /// What is drawn, where that changes as it begins.
    drawn: Option<Pose>,
    from: Seen,
    to: Seen,
    seconds: f32,
    /// Whether the camera starts and ends gently.
    gently: bool,
}

/// A way to go.
#[derive(Clone, Debug)]
pub struct Tour {
    legs: Vec<Leg>,
}

impl Tour {
    /// From `here` to the view kept, for someone at the window.
    pub fn to(here: Seen, stop: &Stop) -> Tour {
        let leg = Leg::way(here, &stop.pose, BRISK);
        Tour { legs: vec![leg] }
    }

    /// From one view kept to the next, looking at each.
    pub fn of(stops: &[Stop]) -> Tour {
        let mut legs = Vec::with_capacity(2 * stops.len());
        let mut here = None;
        for stop in stops {
            let there = Seen::of(&stop.pose);
            let way = Leg::way(here.unwrap_or(there), &stop.pose, stop.way);
            legs.push(match here {
                Some(_) => way,
                None => Leg {
                    seconds: 0.0,
                    ..way
                },
            });
            legs.push(Leg {
                drawn: None,
                from: there,
                to: there,
                seconds: stop.stay,
                gently: false,
            });
            here = Some(there);
        }
        Tour { legs }
    }

    /// Once about what is seen from `here`, the way it is turned by a drag to the left.
    pub fn around(here: Seen, seconds: f32) -> Tour {
        let mut there = here;
        there.orbit.yaw += TAU;
        Tour::steadily(here, there, seconds)
    }

    /// Through the first `count` frames of a run, seen from `here`.
    pub fn through(here: Seen, count: usize, seconds: f32) -> Tour {
        let at = |frame| Seen { frame, ..here };
        Tour::steadily(at(0), at(count - 1), seconds)
    }

    fn steadily(from: Seen, to: Seen, seconds: f32) -> Tour {
        let leg = Leg {
            drawn: None,
            from,
            to,
            seconds,
            gently: false,
        };
        Tour { legs: vec![leg] }
    }

    /// How long it takes, seconds.
    pub fn seconds(&self) -> f32 {
        self.legs.iter().map(|leg| leg.seconds).sum()
    }

    /// Which leg it is on after so many `seconds`, and what is seen there: at its end, its last view.
    pub fn at(&self, seconds: f32) -> (usize, Seen) {
        let mut left = seconds.max(0.0);
        for (k, leg) in self.legs.iter().enumerate() {
            if left < leg.seconds || k + 1 == self.legs.len() {
                return (k, leg.at(left));
            }
            left -= leg.seconds;
        }
        unreachable!("a tour has a leg")
    }

    /// What is drawn from leg `k` on: where none of it up to there says, what is drawn already.
    pub fn drawn(&self, k: usize) -> Option<&Pose> {
        let legs = self.legs[..=k].iter().rev();
        legs.filter_map(|leg| leg.drawn.as_ref()).next()
    }

    /// The same at another pace, to take so many `seconds` in all.
    pub fn lasting(mut self, seconds: f32) -> Tour {
        let faster = seconds / self.seconds().max(f32::MIN_POSITIVE);
        self.legs.iter_mut().for_each(|leg| leg.seconds *= faster);
        self
    }
}

/// A tour being gone along.
#[derive(Debug)]
pub struct Trip {
    tour: Tour,
    gone: f32,
    /// The leg it was last on.
    leg: Option<usize>,
}

impl Trip {
    /// One about to begin.
    pub fn new(tour: Tour) -> Trip {
        Trip {
            tour,
            gone: 0.0,
            leg: None,
        }
    }

    /// The way it goes.
    pub fn tour(&self) -> &Tour {
        &self.tour
    }

    /// How long it has been under way, seconds.
    pub fn gone(&self) -> f32 {
        self.gone
    }

    /// Where it is after so many `seconds`; and what is drawn from there on, if that is not what was
    /// drawn where it was before.
    pub fn go(&mut self, seconds: f32) -> (Seen, Option<&Pose>) {
        self.gone = seconds;
        let (leg, seen) = self.tour.at(seconds);
        let is_new = self.leg.replace(leg) != Some(leg);
        (seen, self.tour.drawn(leg).filter(|_| is_new))
    }
}

impl Leg {
    /// From `here` to where `pose` is seen from, with what it has drawn; turning the shorter way.
    fn way(here: Seen, pose: &Pose, seconds: f32) -> Leg {
        let to = Seen::of(pose);
        let mut from = here;
        let turns = ((from.orbit.yaw - to.orbit.yaw) / TAU).round();
        from.orbit.yaw -= turns * TAU;
        Leg {
            drawn: Some(pose.clone()),
            from,
            to,
            seconds,
            gently: true,
        }
    }

    fn at(&self, seconds: f32) -> Seen {
        let (from, to) = (self.from, self.to);
        if seconds >= self.seconds {
            return to;
        }
        let along = seconds / self.seconds;
        let gone = match self.gently {
            true => along * along * (3.0 - 2.0 * along),
            false => along,
        };
        let between = |a: f32, b: f32| a + (b - a) * gone;
        // Nearer by the same part of the distance each moment, as the wheel goes.
        let (near, far) = (from.orbit.distance, to.orbit.distance);
        let distance = near * (far / near).powf(gone);
        // The middle goes as the distance does: what is zoomed in on stays where it is on the
        // screen's way to the middle, and is not passed by and come back to.
        let moved = match (far - near).abs() > 1e-3 * near {
            true => (distance - near) / (far - near),
            false => gone,
        };
        let moved = f64::from(moved);
        Seen {
            orbit: Orbit {
                yaw: between(from.orbit.yaw, to.orbit.yaw),
                pitch: between(from.orbit.pitch, to.orbit.pitch),
                distance,
            },
            centre: [0, 1, 2].map(|k| from.centre[k] + (to.centre[k] - from.centre[k]) * moved),
            frame: frame_along((from.frame, to.frame), along),
        }
    }
}

/// The frame so far `along` from the first to the second, each shown as long as the others.
fn frame_along((from, to): (usize, usize), along: f32) -> usize {
    let apart = from.abs_diff(to);
    let gone = (f64::from(along) * (apart + 1) as f64) as usize;
    let gone = gone.min(apart);
    if to > from {
        from + gone
    } else {
        from - gone
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn seen(yaw: f32, distance: f32, centre: [f64; 3], frame: usize) -> Seen {
        Seen {
            orbit: Orbit {
                yaw,
                pitch: 0.2,
                distance,
            },
            centre,
            frame,
        }
    }

    fn pose(seen: Seen) -> Pose {
        Pose {
            frame: seen.frame,
            orbit: seen.orbit,
            centre: seen.centre,
            ..Pose::default()
        }
    }

    fn stop(seen: Seen, way: f32, stay: f32) -> Stop {
        Stop {
            called: "here".into(),
            pose: pose(seen),
            way,
            stay,
        }
    }

    #[test]
    fn a_tour_goes_from_view_to_view_and_stays_at_each() {
        let views = [
            seen(0.1, 80.0, [0.0; 3], 0),
            seen(6.2, 20.0, [10.0, 0.0, 0.0], 0),
            seen(6.2, 20.0, [0.0, 4.0, 0.0], 60),
        ];
        let stops = [
            // (there is no way to the first)
            stop(views[0], 9.0, 1.0),
            stop(views[1], 2.0, 0.5),
            stop(views[2], 2.0, 1.5),
        ];
        let tour = Tour::of(&stops);
        assert_eq!(tour.seconds(), 7.0);
        for (seconds, view) in [
            (0.0, 0),
            (0.99, 0),
            (3.01, 1),
            (3.49, 1),
            (5.51, 2),
            (9.0, 2),
        ] {
            assert_eq!(tour.at(seconds).1, views[view], "after {seconds} s");
        }
        // What is drawn changes as the way to it begins.
        let drawn = |seconds| tour.drawn(tour.at(seconds).0).expect("a view's").orbit;
        assert_eq!(drawn(0.5), views[0].orbit);
        assert_eq!(drawn(1.1), views[1].orbit);
        assert_eq!(drawn(3.2), views[1].orbit);
        // The shorter way round, over north: 6.2 is 0.18 before 0.1 and a turn.
        for step in 0..=20 {
            let (_, at) = tour.at(1.0 + step as f32 / 10.0);
            let off = (at.orbit.yaw - 0.1).rem_euclid(TAU);
            assert!(!(0.01..6.09).contains(&off), "{}", at.orbit.yaw);
        }
        // A way over frames passes them all, steadily.
        let frames: Vec<usize> = (0..60)
            .map(|k| tour.at(3.5 + k as f32 / 30.0).1.frame)
            .collect();
        assert!(
            frames.windows(2).all(|w| (1..=2).contains(&(w[1] - w[0]))),
            "{frames:?}"
        );
    }

    #[test]
    fn what_is_zoomed_in_on_is_not_passed_by() {
        let (far, near) = (
            seen(0.0, 100.0, [0.0; 3], 0),
            seen(0.0, 5.0, [30.0, 0.0, 0.0], 0),
        );
        for (from, to) in [(far, near), (near, far)] {
            let leg = Leg::way(from, &pose(to), 2.0);
            // Where the near view's middle is seen, of the distance: it only comes nearer to the
            // middle, or goes from it.
            let off = |at: Seen| (30.0 - at.centre[0]) as f32 / at.orbit.distance;
            let offs: Vec<f32> = (0..=40).map(|k| off(leg.at(k as f32 / 20.0))).collect();
            let (first, last) = (offs[0], offs[40]);
            for pair in offs.windows(2) {
                assert!((pair[1] - pair[0]) * (last - first) >= -1e-6, "{offs:?}");
            }
        }
    }

    #[test]
    fn a_turn_comes_back_and_a_run_shows_every_frame_once() {
        let here = seen(0.6, 50.0, [1.0, 2.0, 3.0], 4);
        let turn = Tour::around(here, 12.0);
        let pictures = 360;
        let at = |k: usize| turn.at((k as f32 + 0.5) / 30.0).1.orbit.yaw;
        let step = TAU / pictures as f32;
        assert!((1..pictures).all(|k| (at(k) - at(k - 1) - step).abs() < 1e-4));
        // From the last to the first is a step too.
        assert!((at(0) + TAU - at(pictures - 1) - step).abs() < 1e-4);

        for count in [2, 7, 98, 1001, 4187] {
            let run = Tour::through(here, count, count as f32 / 30.0);
            let frames = (0..count).map(|k| run.at((k as f32 + 0.5) / 30.0).1.frame);
            assert!(frames.eq(0..count), "{count}");
        }
        // Faster, some are left out, and the same time goes by between those shown.
        let run = Tour::through(here, 1000, 1.0).lasting(5.0);
        assert_eq!(run.seconds(), 5.0);
        let frames: Vec<usize> = (0..150)
            .map(|k| run.at((k as f32 + 0.5) / 30.0).1.frame)
            .collect();
        assert!(
            frames.windows(2).all(|w| (6..=7).contains(&(w[1] - w[0]))),
            "{frames:?}"
        );
        assert_eq!(frame_along((9, 2), 0.0), 9);
        assert_eq!(frame_along((9, 2), 0.999), 2);
    }

    #[test]
    fn a_view_kept_further_on_in_a_run_is_as_long_a_way_off() {
        let at = |frame| pose(seen(0.0, 10.0, [0.0; 3], frame));
        let way = |frame, before| Stop::new(at(frame), 2, before, 30.0).way;
        assert_eq!(way(0, None), WAY);
        assert_eq!(way(10, Some(0)), WAY);
        assert_eq!(way(300, Some(0)), 10.0);
        assert_eq!(way(0, Some(300)), 10.0);
        assert_eq!(way(100_000, Some(0)), 20.0);
        let mut stop = Stop::new(at(0), 1, None, 30.0);
        assert_eq!(stop.called, "view 1");
        stop.change_way(true);
        assert_eq!(stop.way, 3.0);
        (0..20).for_each(|_| stop.change_way(false));
        assert_eq!(stop.way, 0.0);
        (0..20).for_each(|_| stop.change_way(true));
        assert_eq!(stop.way, 30.0);
    }
}
