//! A run played: the frame shown, whether the frames go on by themselves, how fast, and which will be
//! next, to be read meanwhile.

use gizmol_core::frames::Frames;

/// The paces there are, in frames of the run a second. Faster than the window draws, some are passed
/// over: a hundred thousand are gone through in twenty seconds.
pub const PACES: [f32; 13] = [
    1.0, 2.0, 5.0, 10.0, 20.0, 30.0, 60.0, 100.0, 200.0, 500.0, 1000.0, 2000.0, 5000.0,
];

/// A run being played.
#[derive(Clone, Copy, Debug)]
pub struct Pace {
    /// Frames of the run a second.
    speed: f32,
    /// How many frames it is since the one shown.
    since: f32,
    /// How many frames after the one shown the next is likely to be.
    next: usize,
}

impl Default for Pace {
    fn default() -> Pace {
        Pace {
            speed: 30.0,
            since: 0.0,
            next: 1,
        }
    }
}

impl Pace {
    /// Frames of the run a second.
    pub fn speed(&self) -> f32 {
        self.speed
    }

    /// The next faster of the [`PACES`], or the next slower; the last stays.
    pub fn change(&mut self, faster: bool) {
        let next = match faster {
            true => PACES.iter().find(|p| **p > self.speed),
            false => PACES.iter().rev().find(|p| **p < self.speed),
        };
        self.speed = *next.unwrap_or(&self.speed);
    }

    /// So many frames a second, one of the [`PACES`] or not.
    pub fn set(&mut self, speed: f32) {
        self.speed = speed;
    }

    /// Begins at the frame shown.
    pub fn begin(&mut self) {
        (self.since, self.next) = (0.0, 1);
    }

    /// Lets `seconds` pass. With `drawn`, how many frames on the one to be shown is; while the last
    /// is not drawn yet none, and those that pass meanwhile are left out.
    pub fn pass(&mut self, seconds: f32, drawn: bool) -> usize {
        let passed = seconds * self.speed;
        self.since += passed;
        let due = self.since as usize;
        if !drawn || due == 0 {
            return 0;
        }
        // The one read ahead if it is off by one alone, which the next makes up for.
        let steps = match due.abs_diff(self.next) {
            0 | 1 => self.next,
            _ => due,
        };
        self.since -= steps as f32;
        self.next = ((self.since + passed) as usize).max(1);
        steps
    }

    /// How many frames after the one shown the next is likely to be.
    pub fn next(&self) -> usize {
        self.next
    }
}

/// Where a run is, and whether it goes on by itself. The frame changes only here, so that it is
/// always one the run has, and one that can be had: a frame another program reads (a page's worker)
/// is shown once it is there, and a run that plays waits for it.
#[derive(Clone, Copy, Debug, Default)]
pub struct Playback {
    /// The frame shown, from 0.
    frame: usize,
    /// The frame asked to be shown, while it cannot be had yet.
    asked: Option<usize>,
    /// Whether the frames advance by themselves.
    playing: bool,
    /// How fast they do.
    pub pace: Pace,
}

impl Playback {
    /// The frame shown, from 0.
    pub fn frame(&self) -> usize {
        self.frame
    }

    /// Whether the frames advance by themselves.
    pub fn is_playing(&self) -> bool {
        self.playing
    }

    /// Shows frame `k` of `frames`, or their last: now, or once it can be had
    /// ([`Frames::is_ready`]), the one shown meanwhile staying if they have it.
    pub fn show(&mut self, k: usize, frames: &Frames) {
        let last = frames.count() - 1;
        let k = k.min(last);
        if frames.is_ready(k) {
            (self.frame, self.asked) = (k, None);
            return;
        }
        frames.ahead(k);
        self.asked = Some(k);
        if self.frame > last || !frames.is_ready(self.frame) {
            self.frame = 0;
        }
    }

    /// The frame asked to be shown, while it cannot be had yet.
    pub fn asked(&self) -> Option<usize> {
        self.asked
    }

    /// Back to the first frame, and stopped there: for another run.
    pub fn rewind(&mut self) {
        (self.frame, self.asked, self.playing) = (0, None, false);
    }

    /// Starts the frames going by themselves, from the one shown, or stops them.
    pub fn set_playing(&mut self, playing: bool) {
        if playing && !self.playing {
            self.pace.begin();
        }
        self.playing = playing;
    }

    /// Lets `seconds` pass while playing, and reads ahead the frame likely to be next. With `drawn`
    /// false the last is not drawn yet, and the frames that pass meanwhile are left out: played at
    /// its pace, and none drawn half, where a frame takes longer to draw than it lasts.
    ///
    /// The frame asked to be shown is, once it can be had. Until the next can, a run waits for it, the
    /// time passing as if it were stopped; and where the frame due is not the one read ahead and cannot
    /// be had, that one is shown.
    pub fn advance(&mut self, seconds: f32, drawn: bool, frames: &Frames) {
        let count = frames.count();
        if let Some(k) = self.asked {
            match k < count && frames.is_ready(k) {
                true => (self.frame, self.asked) = (k, None),
                false => return,
            }
        }
        if !self.playing {
            return;
        }
        let ahead = self.pace.next();
        let next = (self.frame + ahead) % count;
        if !frames.is_ready(next) {
            frames.ahead(next);
            return;
        }
        let mut steps = self.pace.pass(seconds, drawn);
        if !frames.is_ready((self.frame + steps) % count) {
            steps = ahead;
        }
        self.frame = (self.frame + steps) % count;
        frames.ahead((self.frame + self.pace.next()) % count);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gizmol_core::frames::Source;
    use gizmol_core::Frame;
    use std::collections::HashSet;
    use std::sync::{Arc, Mutex};

    /// The frames shown in `seconds` at `pace`, drawn `rate` times a second, and how many of them
    /// were not the one that was to be read ahead.
    fn played(pace: &mut Pace, seconds: f32, rate: f32) -> (Vec<usize>, usize) {
        let (mut shown, mut missed) = (vec![0], 0);
        for _ in 0..(seconds * rate) as usize {
            let next = pace.next();
            let steps = pace.pass(1.0 / rate, true);
            if steps > 0 {
                missed += usize::from(steps != next);
                shown.push(shown[shown.len() - 1] + steps);
            }
        }
        (shown, missed)
    }

    #[test]
    fn a_run_goes_on_at_its_pace_however_often_it_is_drawn() {
        for speed in PACES {
            for rate in [60.0, 75.0, 144.0] {
                let mut pace = Pace {
                    speed,
                    ..Pace::default()
                };
                let (shown, missed) = played(&mut pace, 10.0, rate);
                let last = shown[shown.len() - 1] as f32;
                let off = (last - 10.0 * speed).abs();
                assert!(off <= 1.0 + speed / rate, "{speed} at {rate}: {last}");
                // Slower than it is drawn, every frame is shown.
                if speed <= rate {
                    assert_eq!(shown.len(), shown[shown.len() - 1] + 1);
                }
                assert!(missed <= 2, "{speed} at {rate}: {missed} not foreseen");
            }
        }
    }

    #[test]
    fn what_passes_before_a_frame_is_drawn_is_left_out() {
        let mut pace = Pace::default();
        assert_eq!(pace.pass(0.5, false), 0);
        assert_eq!(pace.pass(0.1, true), 18);
        pace.begin();
        assert_eq!(pace.pass(0.02, true), 0);
    }

    /// Frames of a run another program reads, as a page's worker does: the first, and those it sent.
    struct Elsewhere(Arc<Mutex<HashSet<usize>>>);

    impl Source for Elsewhere {
        fn count(&self) -> usize {
            10
        }

        fn read(&self, k: usize) -> Result<Frame, String> {
            match self.is_there(k) {
                true => Ok(Frame {
                    positions: vec![[k as f64, 0.0, 0.0]],
                    ..Frame::default()
                }),
                false => Err("not sent yet".into()),
            }
        }

        fn is_there(&self, k: usize) -> bool {
            k == 0 || self.0.lock().expect("sent").contains(&k)
        }
    }

    #[test]
    fn a_frame_read_elsewhere_is_shown_once_it_is_there_and_waited_for_while_it_plays() {
        let sent = Arc::new(Mutex::new(HashSet::new()));
        let frames = Frames::read(Box::new(Elsewhere(sent.clone()))).expect("the first");
        let mut playback = Playback::default();
        playback.show(4, &frames);
        assert_eq!((playback.frame(), playback.asked()), (0, Some(4)));
        playback.advance(0.1, true, &frames);
        assert_eq!(playback.frame(), 0);
        sent.lock().expect("sent").insert(4);
        playback.advance(0.1, true, &frames);
        assert_eq!((playback.frame(), playback.asked()), (4, None));
        // Played, it stays until the next is there, and then goes on at its pace.
        playback.set_playing(true);
        (0..30).for_each(|_| playback.advance(1.0 / 60.0, true, &frames));
        assert_eq!(playback.frame(), 4);
        sent.lock().expect("sent").insert(5);
        (0..3).for_each(|_| playback.advance(1.0 / 60.0, true, &frames));
        assert_eq!(playback.frame(), 5);
    }

    #[test]
    fn the_paces_have_ends() {
        let mut pace = Pace::default();
        pace.change(true);
        assert_eq!(pace.speed(), 60.0);
        (0..20).for_each(|_| pace.change(true));
        assert_eq!(pace.speed(), 5000.0);
        (0..20).for_each(|_| pace.change(false));
        assert_eq!(pace.speed(), 1.0);
    }
}
