//! The timeline: a run from its first frame to its last along the foot of the window, under the
//! sequence, with the frame shown marked on it. A click goes to the frame there, and a drag through
//! those along it. Beside it are what plays it, how fast, and over how many frames it is smoothed.
//!
//! It is there while what is shown has several frames.

use gizmo::core::HierarchyExt;
use gizmo::prelude::*;
use gizmo::renderer::components::TextAnchor;
use gizmo::renderer::text::FontId;
use gizmo::ui::{
    AlignItems, BorderRadius, Clicked, Display, Node, PositionType, Style as Layout, UiRect, Val,
    ZIndex,
};

use crate::controls::Action;
use crate::hud::when;
use crate::view::View;
use crate::widgets::{self, button, label, placed, plain, Pointer, CLEAR, LABEL, LIT, QUIET};

/// The bar's height, and that of what is in it, pixels.
const HEIGHT: f32 = 36.0;
const LINE: f32 = 22.0;
/// The room at its ends and between what is in it.
const PADDING: f32 = 10.0;
const GAP: f32 = 10.0;
/// How thick the line is, and how large the knob on it.
const THICK: f32 = 4.0;
const KNOB: f32 = 14.0;
/// The widths of what stands beside it.
const PLAY: f32 = 58.0;
const SAID: f32 = 226.0;
const STEP: f32 = 22.0;
const SPEED: f32 = 66.0;
const SMOOTH: f32 = 82.0;

const PANEL: [f32; 4] = [0.08, 0.09, 0.12, 0.92];
const RAIL: [f32; 4] = [1.0, 1.0, 1.0, 0.16];
const PASSED: [f32; 4] = [0.224, 0.529, 0.898, 1.0];
const BUTTON: [f32; 4] = [0.2, 0.22, 0.27, 1.0];

/// The bar: its nodes, and what the pointer does on it.
pub struct Bar {
    root: Entity,
    play: Entity,
    /// What the line is in, the part of it passed, and the frame shown on it.
    track: Entity,
    passed: Entity,
    knob: Entity,
    /// Which frame that is, or the pointer is over.
    said: Entity,
    speed: Entity,
    smooth: Entity,
    /// The buttons beside them, and what each does.
    steps: [(Entity, Action); 4],
    /// Whether the last press was on the line, and is down.
    dragged: bool,
}

/// Makes the bar, for [`update`] to show.
pub fn setup(world: &mut World, font: FontId) {
    let root = world.spawn_bundle(plain(
        Layout {
            display: Display::None,
            position_type: PositionType::Absolute,
            inset: UiRect {
                left: Val::Px(0.0),
                right: Val::Px(0.0),
                top: Val::Auto,
                bottom: Val::Px(0.0),
            },
            height: Val::Px(HEIGHT),
            align_items: Some(AlignItems::Center),
            column_gap: Val::Px(GAP),
            padding: UiRect {
                left: Val::Px(PADDING),
                right: Val::Px(PADDING),
                ..UiRect::ZERO
            },
            ..Default::default()
        },
        PANEL,
    ));
    let sized = |width: f32| Layout {
        width: Val::Px(width),
        height: Val::Px(LINE),
        ..Default::default()
    };
    let make_button = |world: &mut World, text: &str, width: f32| {
        let node = world.spawn_bundle(button(sized(width), BUTTON));
        world.add_component(node, BorderRadius::all(4.0));
        world.add_component(node, label(text, font, TextAnchor::Center, LABEL));
        node
    };
    let make_text = |world: &mut World, width: f32, anchor| {
        let node = world.spawn_bundle(plain(sized(width), CLEAR));
        world.add_component(node, label("", font, anchor, LABEL));
        node
    };
    let play = make_button(world, "Play", PLAY);
    let track = world.spawn_bundle(plain(
        Layout {
            width: Val::Px(0.0),
            flex_grow: 1.0,
            height: Val::Px(HEIGHT),
            ..Default::default()
        },
        CLEAR,
    ));
    let mut on_track = |width: Val, height: f32, colour, round: f32, layer| {
        let layout = Layout {
            width,
            ..placed(0.0, (HEIGHT - height) / 2.0, 0.0, height)
        };
        let node = world.spawn_bundle(plain(layout, colour));
        world.add_component(node, BorderRadius::all(round));
        world.add_component(node, ZIndex(layer));
        world.add_child(track, node);
        node
    };
    on_track(Val::Percent(100.0), THICK, RAIL, THICK / 2.0, 1);
    let passed = on_track(Val::Px(0.0), THICK, PASSED, THICK / 2.0, 2);
    let knob = on_track(Val::Px(KNOB), KNOB, LABEL, KNOB / 2.0, 3);
    let said = make_text(world, SAID, TextAnchor::CenterLeft);
    // Two that belong together stand nearer.
    let mut stepped = |width: f32, less: Action, more: Action| {
        let own = world.spawn_bundle(plain(
            Layout {
                align_items: Some(AlignItems::Center),
                margin: UiRect {
                    left: Val::Px(GAP),
                    ..UiRect::ZERO
                },
                ..Default::default()
            },
            CLEAR,
        ));
        let fewer = make_button(world, "−", STEP);
        let text = make_text(world, width, TextAnchor::Center);
        let further = make_button(world, "+", STEP);
        for node in [fewer, text, further] {
            world.add_child(own, node);
        }
        (own, text, [(fewer, less), (further, more)])
    };
    let (pace, speed, [slower, faster]) = stepped(SPEED, Action::Slower, Action::Faster);
    let (smoothing, smooth, [less, more]) = stepped(SMOOTH, Action::LessSmooth, Action::Smoother);
    for node in [play, track, said, pace, smoothing] {
        world.add_child(root, node);
    }
    world.insert_resource(Bar {
        root,
        play,
        track,
        passed,
        knob,
        said,
        speed,
        smooth,
        steps: [slower, faster, less, more],
        dragged: false,
    });
}

/// Whether window point `at` (pixels) is on the bar: a press there is the bar's.
pub fn covers(world: &World, at: (f32, f32)) -> bool {
    let root = world.get_resource::<Bar>().map(|bar| bar.root);
    root.is_some_and(|root| widgets::covers(world, root, at))
}

/// How high the bar is, pixels: nothing, while it is hidden.
pub fn height(world: &World) -> f32 {
    let root = world.get_resource::<Bar>().map(|bar| bar.root);
    root.map_or(0.0, |root| widgets::height(world, root))
}

/// What the bar shows, for the self-test to read and click.
pub struct Shown {
    /// The bar's own node.
    pub root: Entity,
    /// What plays and pauses.
    pub play: Entity,
    /// Where the line is, window pixels: its left end and its length.
    pub line: (Vec2, f32),
    /// The frame shown on it.
    pub knob: Entity,
    /// Which frame that is, the pace and the smoothing, in words.
    pub said: [Entity; 3],
    /// Slower, faster, less smooth, smoother.
    pub steps: [Entity; 4],
}

/// What the bar shows, if there is one.
pub fn shown(world: &World) -> Option<Shown> {
    let bar = world.get_resource::<Bar>()?;
    Some(Shown {
        root: bar.root,
        play: bar.play,
        line: bar.line(world).unwrap_or_default(),
        knob: bar.knob,
        said: [bar.said, bar.speed, bar.smooth],
        steps: bar.steps.map(|(node, _)| node),
    })
}

/// One frame: what was clicked done, the pointer followed along the line, and the bar brought up to
/// the view.
pub fn update(world: &mut World, view: &mut View, pointer: Pointer) {
    let Some(mut bar) = world.remove_resource::<Bar>() else {
        return;
    };
    let count = view.trajectory.frames.count();
    if count > 1 {
        bar.take_clicks(world, view);
        let over = bar.point(world, view, pointer);
        bar.show(world, view, over);
    } else {
        bar.dragged = false;
    }
    widgets::display(world, bar.root, count > 1);
    world.insert_resource(bar);
}

impl Bar {
    /// Where the line is: its left end and its length, pixels; none before it is laid out, and where
    /// the window leaves it no room.
    fn line(&self, world: &World) -> Option<(Vec2, f32)> {
        let nodes = world.query::<&Node>();
        let node = nodes.get(self.track).filter(|n| n.visible)?;
        let middle = node.position + Vec2::new(0.0, node.size.y / 2.0);
        (node.size.x > KNOB).then_some((middle, node.size.x))
    }

    fn take_clicks(&self, world: &World, view: &mut View) {
        let clicks = world.query::<&Clicked>();
        let clicked = |node: Entity| clicks.get(node).is_some_and(|c| c.0);
        if clicked(self.play) {
            view.act(Action::TogglePlay);
        }
        for (node, action) in self.steps {
            if clicked(node) {
                view.act(action);
            }
        }
    }

    /// Follows the pointer along the line, with its button down to the frames there; says which it
    /// is over.
    fn point(&mut self, world: &World, view: &mut View, pointer: Pointer) -> Option<usize> {
        let (from, length) = self.line(world)?;
        let over = widgets::covers(world, self.track, pointer.at);
        if pointer.pressed {
            self.dragged = over;
        }
        // (a press and its release may be in one frame)
        let dragged = self.dragged && (pointer.held || pointer.pressed);
        self.dragged &= pointer.held;
        if !over && !dragged {
            return None;
        }
        // The knob's middle goes from half of it in to half of it before the end.
        let along = (pointer.at.0 - from.x - KNOB / 2.0) / (length - KNOB).max(1.0);
        let last = view.trajectory.frames.count() - 1;
        let there = (f64::from(along.clamp(0.0, 1.0)) * last as f64).round() as usize;
        if dragged {
            view.go_to(there);
        }
        Some(there)
    }

    /// Brings the nodes up to the view, with the pointer over frame `over`.
    fn show(&self, world: &mut World, view: &View, over: Option<usize>) {
        let count = view.trajectory.frames.count();
        if let Some((_, length)) = self.line(world) {
            let along = view.frame as f64 / (count - 1) as f64;
            let left = (along * f64::from(length - KNOB)).round() as f32;
            let mut layouts = world.query_mut::<&mut Layout>();
            let is_at = |l: &Layout| l.inset.left == Val::Px(left);
            if let Some(mut knob) = layouts.get_mut(self.knob).filter(|l| !is_at(l)) {
                knob.inset.left = Val::Px(left);
            }
            let wide = Val::Px(left + KNOB / 2.0);
            if let Some(mut passed) = layouts.get_mut(self.passed).filter(|l| l.width != wide) {
                passed.width = wide;
            }
        }
        for node in [self.play]
            .into_iter()
            .chain(self.steps.map(|(node, _)| node))
        {
            let lit = widgets::is_over(world, node);
            widgets::fill(world, node, if lit { LIT } else { BUTTON });
        }
        let write = widgets::write;
        let playing = if view.playing { "Pause" } else { "Play" };
        write(world, self.play, playing, LABEL);
        // (when another frame is, its file would have to say)
        let (frame, ink, time) = match over.filter(|&k| k != view.frame) {
            Some(k) => (k, QUIET, None),
            None => {
                let now = view.trajectory.frames.at(view.frame);
                (view.frame, LABEL, now.time.map(when))
            }
        };
        let time = time.map_or(String::new(), |time| format!(" · {time}"));
        let said = format!("{}/{count}{time}", frame + 1);
        write(world, self.said, &said, ink);
        write(
            world,
            self.speed,
            &format!("{} fps", view.pace.speed()),
            LABEL,
        );
        let (smooth, ink) = match view.models().beside() {
            0 => ("not smooth".into(), QUIET),
            beside => (format!("smooth {}", 2 * beside + 1), LABEL),
        };
        write(world, self.smooth, &smooth, ink);
    }
}
