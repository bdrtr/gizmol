//! Undo and redo. What is shown is looked at once a frame ([`History::follow`]): where what is drawn
//! is no longer what it was, that was a step, whatever made it, so nothing that changes the drawing
//! has to say so here.

use std::sync::Arc;

use gizmol_core::scene::{Role, Scene};

use crate::models::Arranged;
use crate::selected::Chosen;
use crate::tour::Stop;
use crate::view::Pose;

/// The most steps kept.
const MOST: usize = 200;

/// What is shown, as it can be shown again.
#[derive(Clone)]
pub struct State {
    /// The structures.
    pub arranged: Arranged,
    /// How they are drawn, and from where they are seen.
    pub pose: Pose,
    /// What is selected.
    pub chosen: Chosen,
    /// The views kept.
    pub stops: Arc<Vec<Stop>>,
    /// Which of the things opened one in place of another it is ([`crate::view::View::session`]).
    pub document: u64,
}

impl State {
    /// Whether the same is drawn, and the same views are kept. Another place to see it from or
    /// something else selected is no step: going through those would be in the way of what someone
    /// wants undone.
    fn draws_as(&self, other: &State) -> bool {
        self.arranged == other.arranged
            && self.stops == other.stops
            && self.pose.scene == other.pose.scene
            && self.pose.background == other.pose.background
            && self.pose.finish == other.pose.finish
            && self.pose.page == other.pose.page
            && self.pose.boxed == other.pose.boxed
            && self.pose.maps == other.pose.maps
    }

    /// Whether the same maps are drawn at other levels, or their colours go further, and nothing
    /// else is another.
    fn differs_in_levels(&self, other: &State) -> bool {
        let levelled = |state: &State| {
            let mut state = state.clone();
            let maps = state.pose.maps.iter_mut();
            maps.for_each(|shown| (shown.contour.level, shown.contour.scale) = (0.0, None));
            state
        };
        !self.draws_as(other) && levelled(self).draws_as(&levelled(other))
    }

    /// Whether the step between this and `other` moved the camera by itself: other atoms came, or
    /// the drawing was narrowed to a site or widened again.
    pub fn is_seen_apart(&self, other: &State) -> bool {
        let sites = |scene: &Scene| scene.of_role(Role::Site).cloned().collect::<Vec<_>>();
        self.arranged != other.arranged || sites(&self.pose.scene) != sites(&other.pose.scene)
    }
}

/// Which way to go through the steps.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Way {
    /// Undo.
    Back,
    /// Redo.
    On,
}

/// The steps made, and those undone.
#[derive(Default)]
pub struct History {
    /// What was shown last; none before the first frame.
    now: Option<State>,
    before: Vec<State>,
    after: Vec<State>,
    /// Whether the last step was of a map's level alone: one dragged further is the same step.
    of_levels: bool,
}

impl History {
    /// Takes in what is shown now. If it is drawn another way that was a step, and what was undone
    /// before it is gone.
    pub fn follow(&mut self, state: State) {
        if let Some(now) = self.now.take().filter(|now| !now.draws_as(&state)) {
            let of_levels = now.differs_in_levels(&state);
            if !(of_levels && self.of_levels) {
                if self.before.len() == MOST {
                    self.before.remove(0);
                }
                self.before.push(now);
            }
            self.after.clear();
            self.of_levels = of_levels;
        }
        self.now = Some(state);
    }

    /// Takes in what is shown now where no one asked for the change, as when a file was read again:
    /// no step.
    pub fn take_in(&mut self, state: State) {
        self.now = Some(state);
    }

    /// What was shown a step `way`, if there is one.
    pub fn next(&self, way: Way) -> Option<&State> {
        match way {
            Way::Back => self.before.last(),
            Way::On => self.after.last(),
        }
    }

    /// Takes in that [`next`](Self::next) is shown again, as `state`.
    pub fn went(&mut self, way: Way, state: State) {
        let (from, to) = match way {
            Way::Back => (&mut self.before, &mut self.after),
            Way::On => (&mut self.after, &mut self.before),
        };
        from.pop();
        to.extend(self.now.replace(state));
        self.of_levels = false;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::background::Background;
    use crate::finish::Finish;
    use crate::maps::{Shown, Which};
    use crate::orbit::Orbit;
    use crate::page::Page;
    use gizmol_core::contour::{Contour, Shape};

    fn state(background: Background, distance: f32) -> State {
        let pose = Pose {
            scene: Scene::default(),
            background,
            finish: Finish::default(),
            page: Page::default(),
            boxed: false,
            maps: Vec::new(),
            frame: 0,
            orbit: Orbit {
                distance,
                ..Orbit::framing(1.0)
            },
            centre: [0.0; 3],
        };
        State {
            arranged: Arranged::default(),
            pose,
            chosen: Chosen::default(),
            stops: Arc::default(),
            document: 0,
        }
    }

    fn go(history: &mut History, way: Way) -> Option<(Background, f32)> {
        let state = history.next(way)?.clone();
        history.went(way, state.clone());
        Some((state.pose.background, state.pose.orbit.distance))
    }

    #[test]
    fn a_step_goes_back_to_how_it_was_seen_last_and_on_again() {
        use Background::{Black, Grey, White};
        let mut history = History::default();
        assert!(history.next(Way::Back).is_none());
        history.follow(state(Grey, 1.0));
        // Turned: no step.
        history.follow(state(Grey, 2.0));
        assert!(history.next(Way::Back).is_none());
        history.follow(state(White, 2.0));
        history.follow(state(Black, 3.0));
        assert_eq!(go(&mut history, Way::Back), Some((White, 2.0)));
        assert_eq!(go(&mut history, Way::Back), Some((Grey, 2.0)));
        assert_eq!(go(&mut history, Way::Back), None);
        assert_eq!(go(&mut history, Way::On), Some((White, 2.0)));
        // Something else done there: what was undone is gone.
        history.follow(state(Grey, 5.0));
        assert_eq!(go(&mut history, Way::On), None);
        assert_eq!(go(&mut history, Way::Back), Some((White, 2.0)));
    }

    #[test]
    fn a_level_dragged_is_one_step() {
        let at = |level: f64, background| {
            let mut state = state(background, 1.0);
            state.pose.maps.push(Shown {
                which: Which {
                    file: "a.ccp4".into(),
                    number: 0,
                },
                contour: Contour {
                    level,
                    both: false,
                    shape: Shape::Lines,
                    near: None,
                    scale: None,
                    on: true,
                },
            });
            state
        };
        let mut history = History::default();
        for level in [1.5, 1.6, 1.8, 2.2] {
            history.follow(at(level, Background::Grey));
        }
        history.follow(at(2.2, Background::White));
        history.follow(at(2.3, Background::White));
        let mut levels = Vec::new();
        while let Some(state) = history.next(Way::Back).cloned() {
            levels.push(state.pose.maps[0].contour.level);
            history.went(Way::Back, state);
        }
        assert_eq!(levels, [2.2, 2.2, 1.5]);
    }

    #[test]
    fn what_no_one_asked_for_is_no_step_and_the_oldest_steps_go() {
        let mut history = History::default();
        history.follow(state(Background::Grey, 1.0));
        history.take_in(state(Background::White, 1.0));
        assert!(history.next(Way::Back).is_none());
        for k in 0..MOST + 5 {
            let background = match k % 2 {
                0 => Background::Grey,
                _ => Background::White,
            };
            history.follow(state(background, 1.0));
        }
        let back = std::iter::from_fn(|| go(&mut history, Way::Back));
        assert_eq!(back.count(), MOST);
    }
}
