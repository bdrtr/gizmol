//! The views kept ([`Stop`]), going along a [`Tour`] in the window, and starting films.

use std::sync::Arc;

use crate::command::{Change, Command};
use crate::film::{self, Of};
use crate::tour::{Seen, Stop, Tour, Trip};
use crate::video::RATE;

use super::*;

/// How long a film of a full turn takes unless it says otherwise, seconds.
const TURN: f32 = 12.0;

/// How high the pictures of a window's film are, pixels, where they have no size in print.
const FILM_HEIGHT: f32 = 1080.0;

impl View {
    /// The views kept, in their order.
    pub fn stops(&self) -> &[Stop] {
        &self.stops
    }

    /// The one last gone to or kept, as long as nothing else was done.
    pub fn chosen_stop(&self) -> Option<usize> {
        self.stop.filter(|&k| k < self.stops.len())
    }

    /// Keeps what is shown, and from where, after the view last gone to or kept; or `in_place` of it.
    pub(super) fn keep(&mut self, in_place: bool) {
        if let Some(k) = self.chosen_stop().filter(|_| in_place) {
            let pose = self.pose();
            let stop = &mut Arc::make_mut(&mut self.stops)[k];
            stop.pose = pose;
            let said = format!("{} is as it is shown now", stop.called);
            return self.say(said);
        }
        // The first number none is called after.
        let mut names = (1..).map(|n| format!("view {n}"));
        let name = names.find(|name| !self.is_kept(name));
        self.add_stop(name.expect("a number, of them all"));
    }

    /// Keeps it under `name`, unless there is one of that name.
    pub(super) fn keep_as(&mut self, name: &str) -> Result<(), String> {
        if self.is_kept(name) {
            return Err(format!("a view is kept as {name} already"));
        }
        self.add_stop(name.into());
        Ok(())
    }

    fn is_kept(&self, name: &str) -> bool {
        self.stops.iter().any(|stop| stop.called == name)
    }

    fn add_stop(&mut self, name: String) {
        let k = self.chosen_stop().map_or(self.stops.len(), |at| at + 1);
        let before = k.checked_sub(1).map(|before| self.stops[before].pose.frame);
        let stop = Stop::new(self.pose(), name, before, self.playback.pace.speed());
        let said = format!("{} is kept · Tab: from one to the next", stop.called);
        Arc::make_mut(&mut self.stops).insert(k, stop);
        self.stop = Some(k);
        self.say(said);
    }

    /// Does `change` to view `k`.
    pub(super) fn change_stop(&mut self, k: usize, change: &Change) -> Result<(), String> {
        match change {
            Change::Up if k > 0 => self.raise_stop(k),
            Change::Down if k + 1 < self.stops.len() => self.raise_stop(k + 1),
            Change::Remove => self.remove_stop(k),
            Change::Way(seconds) => Arc::make_mut(&mut self.stops)[k].way = *seconds,
            Change::Stay(seconds) => Arc::make_mut(&mut self.stops)[k].stay = *seconds,
            Change::Called(name) if self.is_kept(name) && self.stops[k].called != *name => {
                return Err(format!("a view is kept as {name} already"));
            }
            Change::Called(name) => Arc::make_mut(&mut self.stops)[k].called = name.clone(),
            _ => return Err(format!("view {} has none on that side", k + 1)),
        }
        Ok(())
    }

    /// Goes to view `k` of those kept.
    pub fn go_to_stop(&mut self, k: usize) {
        if let Some(stop) = self.stops.get(k) {
            self.trip = Some(Trip::new(Tour::to(self.seen(), stop)));
            self.playback.set_playing(false);
            self.stop = Some(k);
        }
    }

    /// Goes to the next of the views kept, the first after the last.
    pub(super) fn go_to_next_stop(&mut self) -> Result<(), String> {
        match self.stops.len() {
            0 => return Err("no view is kept: Ctrl+D keeps one".into()),
            count => self.go_to_stop(self.chosen_stop().map_or(0, |k| (k + 1) % count)),
        }
        Ok(())
    }

    /// Goes from view to view as their film would.
    pub(super) fn play_stops(&mut self) -> Result<(), String> {
        self.trip = Some(Trip::new(self.tour(Of::Views, None)?));
        self.playback.set_playing(false);
        self.stop = None;
        Ok(())
    }

    /// Has view `k` a place further up, in that of the one before.
    pub fn raise_stop(&mut self, k: usize) {
        if (1..self.stops.len()).contains(&k) {
            Arc::make_mut(&mut self.stops).swap(k - 1, k);
            self.stop = self.stop.map(|chosen| match chosen {
                chosen if chosen == k => k - 1,
                chosen if chosen == k - 1 => k,
                chosen => chosen,
            });
        }
    }

    /// Keeps view `k` no more.
    pub fn remove_stop(&mut self, k: usize) {
        if k < self.stops.len() {
            Arc::make_mut(&mut self.stops).remove(k);
            self.stop = self.stop.filter(|&chosen| chosen != k);
            self.stop = self.stop.map(|chosen| chosen - usize::from(chosen > k));
        }
    }

    /// Has the way to view `k` take longer, or less long.
    pub fn change_way(&mut self, k: usize, longer: bool) {
        if k < self.stops.len() {
            Arc::make_mut(&mut self.stops)[k].change_way(longer);
        }
    }

    /// Where it is seen from, and which frame.
    fn seen(&self) -> Seen {
        Seen {
            orbit: self.eye.orbit,
            centre: self.eye.centre,
            frame: self.frame(),
        }
    }

    /// Goes on along the way someone at the window asked for, if one is; `dt` is how long the last
    /// frame was.
    pub(super) fn travel(&mut self, dt: f32) {
        let Some(mut trip) = self.trip.take() else {
            return;
        };
        let gone = trip.gone() + dt;
        match self.go_along(&mut trip, gone) {
            Ok(()) if gone < trip.tour().seconds() => self.trip = Some(trip),
            Ok(()) => {}
            Err(why) => self.say(why),
        }
    }

    /// Is where `trip` is after so many `seconds`, and draws what is drawn there. An error says which
    /// of its maps cannot be read.
    pub fn go_along(&mut self, trip: &mut Trip, seconds: f32) -> Result<(), String> {
        let (seen, drawn) = trip.go(seconds);
        if let Some(pose) = drawn {
            self.mapped.files_of(&pose.maps)?;
            self.mapped.restore(&pose.maps);
            (self.background, self.finish) = (pose.background, pose.finish);
            // A picture's size is the film's, whatever it was when the view was kept.
            self.page.keyed = pose.page.keyed;
            self.boxed = pose.boxed;
            if self.scene != pose.scene {
                self.scene = pose.scene.clone();
                self.selected.move_part(|_| None);
                self.replan();
            }
        }
        (self.eye.orbit, self.eye.centre) = (seen.orbit, seen.centre);
        self.playback
            .show(seen.frame, self.trajectory.frames.count());
        Ok(())
    }

    /// What a film is of where that was not said: the views kept, else the run, else a turn.
    pub fn usual_film(&self) -> Of {
        match (self.stops.len(), self.trajectory.frames.count()) {
            (2.., _) => Of::Views,
            (_, 2..) => Of::Run,
            _ => Of::Turn,
        }
    }

    /// The way a film of `what` goes, in so many `seconds` if that is said; or why there is none.
    pub fn tour(&self, what: Of, seconds: Option<f32>) -> Result<Tour, String> {
        let frames = self.trajectory.frames.count();
        let tour = match what {
            Of::Views if self.stops.len() < 2 => {
                return Err("a film of the views kept is of two or more: Ctrl+D keeps one".into())
            }
            Of::Run if frames < 2 => {
                return Err("there is no run here to make a film of: it is one frame".into())
            }
            Of::Views => Tour::of(&self.stops),
            // A picture each, or as many as its pace leaves.
            Of::Run => Tour::through(
                self.seen(),
                frames,
                frames as f32 / self.playback.pace.speed(),
            ),
            Of::Turn => Tour::around(self.seen(), TURN),
        };
        match seconds {
            Some(seconds) => Ok(tour.lasting(seconds)),
            None => Ok(tour),
        }
    }

    /// Starts a film of `what`, unless one is being drawn.
    pub fn start_film(&mut self, world: &World, what: Of) -> Result<(), String> {
        let [wide, high] = widgets::window(world);
        let shaped = (
            (FILM_HEIGHT * wide / high.max(1.0)) as u32,
            FILM_HEIGHT as u32,
        );
        let paper = self.page.paper;
        let sheet = film::sheet(paper.is_none().then_some(shaped), paper);
        let out = still::free_path(&self.folder, &self.models.names(), "mp4");
        self.draw_film(out, (what, None), sheet, page::USUAL / high.max(1.0))?;
        // (how far it is, in place of what was said before)
        self.notice = None;
        Ok(())
    }

    /// Stops the film being drawn.
    pub(super) fn stop_film(&mut self) -> Result<(), String> {
        let film = self.film.as_ref().ok_or("no film is being drawn")?;
        film.stop();
        Ok(())
    }

    /// Takes in a film that is done.
    pub(super) fn follow_film(&mut self) {
        let Some(film) = self.film.take_if(|film| film.is_done()) else {
            return;
        };
        let drawn = film.finish();
        if drawn.is_err() {
            (self.record).let_go(|done| matches!(done, Command::Film { .. }));
        }
        let drawn = drawn.map(|path| Said::Note(format!("film: {}", path.display())));
        self.end(drawn.map_err(|e| format!("film: not drawn: {e}")));
    }
}

// A run at its usual pace is a film of every frame once.
const _: () = assert!(RATE == 30);
