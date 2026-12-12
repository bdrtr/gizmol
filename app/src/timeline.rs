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
    AlignItems, BorderRadius, Clicked, Display, FlexWrap, PositionType, Style as Layout, UiRect,
    Val,
};

use crate::controls::Action;
use crate::hud::when;
use crate::slider::Slider;
use crate::view::View;
use crate::widgets::{self, button, label, plain, Pointer, CLEAR, LABEL, LIT, QUIET};

/// The height of a line of the bar, of which it has two where the window is narrow for one, and that of
/// what is in it, pixels.
const HEIGHT: f32 = 36.0;
const LINE: f32 = 22.0;
/// The room at its ends and between what is in it.
const PADDING: f32 = 10.0;
const GAP: f32 = 10.0;
/// The widths of what stands beside it.
const PLAY: f32 = 58.0;
const SAID: f32 = 226.0;
/// The least the run is long.
const LEAST: f32 = 200.0;
const STEP: f32 = 22.0;
const SPEED: f32 = 66.0;
const SMOOTH: f32 = 82.0;

const PANEL: [f32; 4] = [0.08, 0.09, 0.12, 0.92];
const BUTTON: [f32; 4] = [0.2, 0.22, 0.27, 1.0];

/// The bar: its nodes, and what the pointer does on it.
pub struct Bar {
    root: Entity,
    play: Entity,
    /// The run, and the frame shown on it.
    line: Slider,
    /// Which frame that is, or the pointer is over.
    said: Entity,
    speed: Entity,
    smooth: Entity,
    /// The buttons beside them, and what each does.
    steps: [(Entity, Action); 4],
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
            flex_wrap: FlexWrap::Wrap,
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
    let line = Slider::new(world, HEIGHT, LEAST);
    let said = make_text(world, SAID, TextAnchor::CenterLeft);
    // Two that belong together stand nearer.
    let mut stepped = |width: f32, less: Action, more: Action| {
        let own = world.spawn_bundle(plain(
            Layout {
                height: Val::Px(HEIGHT),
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
    for node in [play, line.track, said, pace, smoothing] {
        world.add_child(root, node);
    }
    world.insert_resource(Bar {
        root,
        play,
        line,
        said,
        speed,
        smooth,
        steps: [slower, faster, less, more],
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
        line: bar.line.line(world).unwrap_or_default(),
        knob: bar.line.knob,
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
        bar.line.let_go();
    }
    widgets::display(world, bar.root, count > 1);
    world.insert_resource(bar);
}

impl Bar {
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
        let (along, dragged) = self.line.point(world, pointer)?;
        let last = view.trajectory.frames.count() - 1;
        let there = (along * last as f64).round() as usize;
        if dragged {
            view.go_to(there);
        }
        Some(there)
    }

    /// Brings the nodes up to the view, with the pointer over frame `over`.
    fn show(&self, world: &mut World, view: &View, over: Option<usize>) {
        let count = view.trajectory.frames.count();
        self.line
            .show(world, view.frame() as f64 / (count - 1) as f64);
        for node in [self.play]
            .into_iter()
            .chain(self.steps.map(|(node, _)| node))
        {
            let lit = widgets::is_over(world, node);
            widgets::fill(world, node, if lit { LIT } else { BUTTON });
        }
        let write = widgets::write;
        let playing = if view.playback.is_playing() {
            "Pause"
        } else {
            "Play"
        };
        write(world, self.play, playing, LABEL);
        // (when another frame is, its file would have to say)
        let (frame, ink, time) = match over.filter(|&k| k != view.frame()) {
            Some(k) => (k, QUIET, None),
            None => {
                let now = view.trajectory.frames.at(view.frame());
                (view.frame(), LABEL, now.time.map(when))
            }
        };
        let time = time.map_or(String::new(), |time| format!(" · {time}"));
        let said = format!("{}/{count}{time}", frame + 1);
        write(world, self.said, &said, ink);
        write(
            world,
            self.speed,
            &format!("{} fps", view.playback.pace.speed()),
            LABEL,
        );
        let (smooth, ink) = match view.models().beside() {
            0 => ("not smooth".into(), QUIET),
            beside => (format!("smooth {}", 2 * beside + 1), LABEL),
        };
        write(world, self.smooth, &smooth, ink);
    }
}
