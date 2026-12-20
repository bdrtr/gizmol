//! The motions a run mostly makes (`pca`): the principal components of its alpha carbons, as a square at the
//! foot of the window with the first few listed under it.
//!
//! In the square every frame is a dot: across, how far it is along the first motion, and up, along the
//! second, both to one scale; early frames are dark blue and late ones yellow. A press goes to the frame
//! nearest. Under it each motion says how much of all the motion it is; a click on one draws it on the
//! molecule as arrows, and *play it* shows the frames of the run that lie along it, one after another.
//!
//! The frames are gone through on a thread of their own ([`crate::measuring`]); the square is one of
//! [`crate::square`]'s.

use std::sync::Arc;

use gizmo::core::HierarchyExt;
use gizmo::prelude::*;
use gizmo::renderer::components::TextAnchor;
use gizmo::renderer::text::FontId;
use gizmo::ui::{FlexDirection, Style as Layout, Val};
use gizmol_core::modes::Modes;
use gizmol_core::plot;

use crate::measuring::{Course, Motions, Moved, Of};
use crate::models::said_of;
use crate::square::{self, a_button, is_clicked, put, GUTTER, LINE, MARK, POINTER_LAYER};
use crate::view::{Arrows, Swayed, View};
use crate::widgets::{self, label, plain, write, Pointer, CLEAR, LABEL, LIT, QUIET};

/// How many of the motions are listed.
const LISTED: usize = 5;
/// The room for what is under the square: the motions, and the button that plays one.
const ROUND: f32 = (LISTED + 1) as f32 * (LINE + 4.0);
/// The width of a line of the list, and of the button.
const WIDE: f32 = 340.0;
const PLAY: f32 = 110.0;

/// Behind the dots, the lines through nothing, and a frame early and late, sRGB 0–255.
const BEHIND: [u8; 3] = [16, 18, 24];
const AXES: [u8; 3] = [52, 56, 68];
const EARLY: [f32; 3] = [60.0, 100.0, 210.0];
const LATE: [f32; 3] = [250.0, 205.0, 80.0];
const BUTTON: [f32; 4] = [0.2, 0.22, 0.27, 1.0];
const WRONG: [f32; 4] = [1.0, 0.55, 0.45, 1.0];
/// The lines at the frame shown.
const HERE: [f32; 4] = [1.0, 1.0, 1.0, 0.7];
/// About how far apart the numbers along the square are, and how near a dot the pointer is to be on it,
/// pixels.
const NUMBERS: f32 = 75.0;
const NEAR: f32 = 12.0;

/// The panel: its nodes, and what they show.
pub struct Panel {
    panel: square::Panel,
    lines: [Entity; LISTED],
    play: Entity,
    /// The lines at the frame shown.
    here: [Entity; 2],
    /// What the view asked for last, and the count of loads then.
    asked: Option<(u64, (gizmol_core::select::Selection, usize))>,
    course: Option<Course<Moved>>,
    /// The structure it is of, by its place among those shown.
    model: usize,
    found: Option<Arc<Motions>>,
    wrong: Option<String>,
    /// What is drawn.
    drawn: Option<Arc<Modes>>,
    /// The frame the pointer is on, among those gone through.
    over: Option<usize>,
    /// Whether the press that is held began on the square.
    is_held: bool,
}

/// Makes the panel, for [`update`] to show.
pub fn setup(world: &mut World, font: FontId) {
    let panel = square::Panel::new(world, font, "motions of the run");
    let list = world.spawn_bundle(plain(
        Layout {
            flex_direction: FlexDirection::Column,
            row_gap: Val::Px(4.0),
            height: Val::Px(ROUND - LINE - 4.0),
            ..Default::default()
        },
        CLEAR,
    ));
    let lines = [0; LISTED].map(|_| {
        let node = a_button(world, font, "", WIDE);
        world.add_component(node, label("", font, TextAnchor::CenterLeft, LABEL));
        world.add_child(list, node);
        node
    });
    world.add_child(panel.root, list);
    let play = a_button(world, font, "play it", PLAY);
    world.add_child(panel.root, play);
    let here = [HERE; 2].map(|colour| panel.a_box(world, colour, POINTER_LAYER));
    world.insert_resource(Panel {
        panel,
        lines,
        play,
        here,
        asked: None,
        course: None,
        model: 0,
        found: None,
        wrong: None,
        drawn: None,
        over: None,
        is_held: false,
    });
}

/// The panel's own node, if there is one.
pub fn root(world: &World) -> Option<Entity> {
    world.get_resource::<Panel>().map(|p| p.panel.root)
}

/// Whether window point `at` (pixels) is on the panel: a press there is the panel's.
pub fn covers(world: &World, at: (f32, f32)) -> bool {
    root(world).is_some_and(|root| widgets::covers(world, root, at))
}

/// Whether the frames are still being gone through: a picture waits for it.
pub fn is_measuring(world: &World) -> bool {
    let panel = world.get_resource::<Panel>();
    panel.is_some_and(|p| p.course.as_ref().is_some_and(|c| !c.is_over()))
}

/// What the panel shows, for the self-test to read and click.
pub struct Shown {
    /// The panel's own node.
    pub root: Entity,
    /// Where the square is, window pixels: its upper left corner and its size.
    pub square: (Vec2, Vec2),
    /// What is said over it, the motions listed, and the button that plays one.
    pub said: Entity,
    pub lines: [Entity; LISTED],
    pub play: Entity,
    /// They.
    pub modes: Option<Arc<Modes>>,
}

/// What the panel shows, if there is one.
pub fn shown(world: &World) -> Option<Shown> {
    let panel = world.get_resource::<Panel>()?;
    Some(Shown {
        root: panel.panel.root,
        square: widgets::place(world, panel.panel.square).unwrap_or_default(),
        said: panel.panel.said,
        lines: panel.lines,
        play: panel.play,
        modes: panel.modes().cloned(),
    })
}

/// One frame: the going through followed, the pointer's doings, and the panel brought up to both and to the
/// view.
pub fn update(world: &mut World, view: &mut View, pointer: Pointer) {
    let Some(mut panel) = world.remove_resource::<Panel>() else {
        return;
    };
    if panel.panel.is_closed(world) {
        view.moved = None;
    }
    panel.take_clicks(world, view);
    panel.follow(view);
    let is_shown = panel.asked.is_some();
    if is_shown {
        panel.point(world, view, pointer);
        panel.show(world, view);
    }
    // The motion that is drawn on the molecule, once it is found.
    let arrows = view.moved.as_ref().and_then(|swayed| {
        let (modes, mode) = (panel.modes()?, swayed.mode?);
        let start = view.models().start_of(panel.model);
        (mode < modes.each.len()).then(|| Arrows::of(modes, mode, start))
    });
    view.set_arrows(arrows);
    widgets::display(world, panel.panel.root, is_shown);
    world.insert_resource(panel);
}

/// Where the frames of `modes` are in a square, each from 0 to 1 across and down: along the first motion
/// and the second, to one scale, with room round them.
fn places(modes: &Modes) -> Vec<[f32; 2]> {
    let along = |k: usize, at: usize| modes.each.get(k).map_or(0.0, |mode| mode.along[at]);
    let count = modes.frames.len();
    let ends = |k: usize| {
        let all = (0..count).map(|at| along(k, at));
        all.fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), v| {
            (low.min(v), high.max(v))
        })
    };
    let (across, up) = (ends(0), ends(1));
    let span = (across.1 - across.0).max(up.1 - up.0).max(1e-6) * 1.1;
    let middle = [0.5 * (across.0 + across.1), 0.5 * (up.0 + up.1)];
    let place = |at: usize| {
        let x = 0.5 + (along(0, at) - middle[0]) / span;
        let y = 0.5 - (along(1, at) - middle[1]) / span;
        [x as f32, y as f32]
    };
    (0..count).map(place).collect()
}

/// How far along the first motion the left and the right of the square are, Å.
fn across(modes: &Modes) -> [f64; 2] {
    let all = modes.each.first().map_or(&[][..], |mode| &mode.along[..]);
    let (low, high) = all
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), v| {
            (l.min(*v), h.max(*v))
        });
    let up = modes.each.get(1).map_or(&[][..], |mode| &mode.along[..]);
    let (down, top) = up
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), v| {
            (l.min(*v), h.max(*v))
        });
    let span = (high - low).max(top - down).max(1e-6) * 1.1;
    let middle = 0.5 * (low + high);
    [middle - 0.5 * span, middle + 0.5 * span]
}

/// A picture of the frames of `modes`, `pixels` wide and high, sRGB with an alpha.
fn picture(modes: &Modes, pixels: usize) -> Vec<u8> {
    let mut picture: Vec<u8> = (0..pixels * pixels)
        .flat_map(|_| [BEHIND[0], BEHIND[1], BEHIND[2], 255])
        .collect();
    let mut dot = |x: i64, y: i64, colour: [u8; 3]| {
        if (0..pixels as i64).contains(&x) && (0..pixels as i64).contains(&y) {
            let at = (y as usize * pixels + x as usize) * 4;
            picture[at..at + 3].copy_from_slice(&colour);
        }
    };
    // The lines through where nothing is off: the mean.
    let places = places(modes);
    let [left, right] = across(modes);
    let zero = ((0.0 - left) / (right - left) * pixels as f64) as i64;
    let level = places.first().zip(modes.each.get(1)).map(|(place, mode)| {
        let span = right - left;
        ((f64::from(place[1]) + mode.along[0] / span) * pixels as f64) as i64
    });
    for k in 0..pixels as i64 {
        dot(zero, k, AXES);
        level.into_iter().for_each(|level| dot(k, level, AXES));
    }
    let size = (pixels as i64 / 150).max(1);
    let last = (places.len().max(2) - 1) as f32;
    for (at, place) in places.iter().enumerate() {
        let late = at as f32 / last;
        let colour: [u8; 3] =
            std::array::from_fn(|c| (EARLY[c] + (LATE[c] - EARLY[c]) * late) as u8);
        let (x, y) = (
            (place[0] * pixels as f32) as i64,
            (place[1] * pixels as f32) as i64,
        );
        for dy in -size..=size {
            for dx in -size..=size {
                dot(x + dx, y + dy, colour);
            }
        }
    }
    picture
}

impl Panel {
    /// The motions, once they are found.
    fn modes(&self) -> Option<&Arc<Modes>> {
        self.found.as_ref()?.modes.as_ref()
    }

    /// The buttons: a motion drawn as arrows, or no more; and one played.
    fn take_clicks(&mut self, world: &World, view: &mut View) {
        let count = self.modes().map_or(0, |modes| modes.each.len());
        let pressed = self.lines.iter().position(|line| is_clicked(world, *line));
        if let (Some(k), Some(swayed)) = (pressed.filter(|k| *k < count), view.moved.as_mut()) {
            swayed.mode = (swayed.mode != Some(k)).then_some(k);
        }
        if count > 0 && is_clicked(world, self.play) {
            if let Err(why) = view.show_swing() {
                view.say(why);
            }
        }
    }

    /// Goes through the frames the view asks for, where they are not gone through already.
    fn follow(&mut self, view: &View) {
        let Some(Swayed { what, .. }) = &view.moved else {
            (self.asked, self.course, self.found, self.wrong) = (None, None, None, None);
            return;
        };
        let of = (view.loaded, what.clone());
        if self.asked.as_ref() != Some(&of) {
            (self.found, self.wrong) = (None, None);
            let model = view.run_with_some_of(what);
            self.model = model.unwrap_or(0);
            let model = model.map(|k| &view.models().each()[k]);
            self.course = model.map(|model| Course::start(Moved(Of::new(model, what.clone()))));
            if self.course.is_none() {
                self.wrong = Some("there is no run of it".into());
            }
            self.asked = Some(of);
        }
        if let Some(course) = &self.course {
            course.make_room(view.playback.is_playing());
        }
        match self.course.as_ref().and_then(Course::latest) {
            Some(Ok(found)) => (self.found, self.wrong) = (Some(found), None),
            Some(Err(why)) => (self.found, self.wrong) = (None, Some(why)),
            None => {}
        }
    }

    /// Finds the frame the pointer is on, and goes to it while it is held there.
    fn point(&mut self, world: &World, view: &mut View, pointer: Pointer) {
        self.over = None;
        let is_over = widgets::covers(world, self.panel.square, pointer.at);
        self.is_held = match pointer.pressed {
            true => is_over,
            false => self.is_held && pointer.held,
        };
        let place = widgets::place(world, self.panel.square);
        let (Some(modes), Some((corner, size))) = (self.modes().cloned(), place) else {
            return;
        };
        if !is_over && !self.is_held {
            return;
        }
        let far = |place: &[f32; 2]| {
            let (x, y) = (corner.x + place[0] * size.x, corner.y + place[1] * size.y);
            let (dx, dy) = (x - pointer.at.0, y - pointer.at.1);
            (dx * dx + dy * dy).sqrt()
        };
        let places = places(&modes);
        let nearest =
            (0..places.len()).min_by(|&a, &b| far(&places[a]).total_cmp(&far(&places[b])));
        self.over = nearest.filter(|&at| far(&places[at]) < NEAR);
        let frame = self.over.map(|at| modes.frames[at]);
        if let Some(frame) =
            frame.filter(|&frame| self.is_held && (pointer.pressed || view.frame() != frame))
        {
            match view.one_at_a_time() {
                Ok(()) => view.go_to(frame),
                Err(why) => view.say(why),
            }
        }
    }

    /// Brings the nodes up to what is found, to the frame shown and to where the pointer is.
    fn show(&mut self, world: &mut World, view: &View) {
        let mut is_new = self.panel.fit(world, ROUND);
        is_new |= match (&self.drawn, self.modes()) {
            (Some(drawn), Some(now)) => !Arc::ptr_eq(drawn, now),
            (None, None) => false,
            _ => true,
        };
        if is_new {
            self.draw(world);
        }
        let (said, ink) = self.said(view);
        write(world, self.panel.said, &said, ink);
        let chosen = view.moved.as_ref().and_then(|swayed| swayed.mode);
        let modes = self.modes().cloned();
        let mut so_far = 0.0;
        for (k, &line) in self.lines.iter().enumerate() {
            let mode = modes.as_ref().filter(|modes| k < modes.each.len());
            widgets::display(world, line, mode.is_some());
            let Some(modes) = mode else {
                continue;
            };
            let lit = widgets::is_over(world, line) || chosen == Some(k);
            widgets::fill(world, line, if lit { LIT } else { CLEAR });
            let share = 100.0 * modes.share(k);
            so_far += share;
            let arrows = if chosen == Some(k) { " · arrows" } else { "" };
            let said = format!(
                "  {} · {share:.1} % of the motion, {so_far:.1} % so far{arrows}",
                k + 1
            );
            write(world, line, &said, LABEL);
        }
        let lit = widgets::is_over(world, self.play);
        widgets::fill(world, self.play, if lit { LIT } else { BUTTON });
        widgets::display(world, self.play, modes.is_some());
        let side = self.panel.side;
        let lines = modes
            .filter(|_| !view.models().has_ensemble())
            .and_then(|modes| {
                let at = modes
                    .frames
                    .iter()
                    .position(|&frame| frame >= view.frame())?;
                let [x, y] = places(&modes)[at].map(|v| (v * side).floor().clamp(0.0, side - 1.0));
                Some([[GUTTER, MARK + y, side, 1.0], [GUTTER + x, MARK, 1.0, side]])
            });
        for (k, node) in self.here.into_iter().enumerate() {
            put(world, node, lines.map(|lines| lines[k]));
        }
    }

    /// Draws the square, and how far along the first motion it goes under it.
    fn draw(&mut self, world: &mut World) {
        self.drawn = self.modes().cloned();
        let (side, pixels) = (self.panel.side, self.panel.pixels);
        let Some(modes) = self.modes().cloned() else {
            self.panel.number(world, &[]);
            self.panel.paint(world, &vec![0; pixels * pixels * 4]);
            return;
        };
        self.panel.paint(world, &picture(&modes, pixels));
        let [left, right] = across(&modes);
        let numbers = plot::round_numbers(left, right, (side / NUMBERS) as usize);
        let written = plot::written(&numbers);
        let numbers: Vec<(f32, Option<f32>, String)> = numbers
            .iter()
            .zip(written)
            .map(|(n, text)| (((n - left) / (right - left)) as f32 * side, None, text))
            .collect();
        self.panel.number(world, &numbers);
    }

    /// What is said over the square.
    fn said(&self, view: &View) -> (String, [f32; 4]) {
        if let Some(why) = &self.wrong {
            return (why.clone(), WRONG);
        }
        let (Some(found), Some(Swayed { what, .. })) = (&self.found, &view.moved) else {
            return ("going through the frames…".into(), QUIET);
        };
        let Some(modes) = &found.modes else {
            let part = (found.done * 100.0) as u32;
            return (format!("going through the frames, {part} %"), QUIET);
        };
        let said = match self.over {
            Some(at) => {
                let along = |k: usize| modes.each.get(k).map_or(0.0, |mode| mode.along[at]);
                format!(
                    "frame {}: {:.2} Å along the first, {:.2} Å along the second",
                    modes.frames[at] + 1,
                    along(0),
                    along(1)
                )
            }
            None => {
                let some = match modes.frames.len() {
                    some if some < modes.of => format!(", {some} of {} frames", modes.of),
                    _ => String::new(),
                };
                format!(
                    "of {}{some}, over frame {}",
                    said_of(&found.atoms, &what.0),
                    found.over + 1
                )
            }
        };
        (said, QUIET)
    }
}
