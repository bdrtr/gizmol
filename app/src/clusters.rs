//! The clusters of a run (`clusters`): which of its frames are alike, and the few that stand for all.
//!
//! In the square every frame is against every other, the first at the upper left: above the diagonal the
//! darker the more alike two are, below it in the colour of the cluster that has both. Under it are the
//! distance that a cluster is within, and the largest clusters with their shares; a click on one, or in the
//! square, goes to a frame, and what stands for them can be drawn at once.
//!
//! The frames are compared on a thread of their own ([`crate::measuring`]); the square is one of
//! [`crate::square`]'s.

use std::sync::Arc;

use gizmo::core::HierarchyExt;
use gizmo::prelude::*;
use gizmo::renderer::components::TextAnchor;
use gizmo::renderer::text::FontId;
use gizmo::ui::{AlignItems, FlexDirection, Style as Layout, Val};
use gizmol_core::clusters::{colour_of, Clusters, Distances};
use gizmol_core::plot;

use crate::measuring::{Alike, Course, Likeness, Of};
use crate::models::said_of;
use crate::square::{self, a_button, is_clicked, put, GUTTER, LINE, MARK, POINTER_LAYER};
use crate::view::{Clustered, View};
use crate::widgets::{self, label, plain, write, Pointer, CLEAR, LABEL, LIT, QUIET};

/// How many of the clusters are listed.
const LISTED: usize = 5;
/// The room for what is under the square: the line with the distance, the clusters, the rest.
const ROUND: f32 = (LISTED + 2) as f32 * (LINE + 4.0);
/// The widths of the buttons that make the distance smaller and larger, of what it is, and of the one that
/// draws what stands for the clusters.
const STEP: f32 = 24.0;
const WITHIN: f32 = 110.0;
const AT_ONCE: f32 = 150.0;
/// The width of a line of the list, and of the colour at its start.
const WIDE: f32 = 340.0;
const SWATCH: f32 = 12.0;

/// Under the diagonal, where two frames are in no cluster together, sRGB 0–255.
const APART: [u8; 3] = [22, 25, 33];
const BUTTON: [f32; 4] = [0.2, 0.22, 0.27, 1.0];
const WRONG: [f32; 4] = [1.0, 0.55, 0.45, 1.0];
/// The lines at the frame shown.
const HERE: [f32; 4] = [1.0, 1.0, 1.0, 0.7];
/// About how far apart the numbers along the square are, pixels.
const NUMBERS: f32 = 75.0;

/// The panel: its nodes, and what they show.
pub struct Panel {
    panel: square::Panel,
    less: Entity,
    within: Entity,
    more: Entity,
    at_once: Entity,
    lines: [Line; LISTED],
    rest: Entity,
    /// The lines at the frame shown.
    here: [Entity; 2],
    /// What the view asked for last, and the count of loads then.
    asked: Option<(u64, Clustered)>,
    course: Option<Course<Alike>>,
    found: Option<Arc<Likeness>>,
    wrong: Option<String>,
    /// The clusters, within the distance asked for or found.
    clusters: Option<Arc<Clusters>>,
    /// What is drawn.
    drawn: Option<Arc<Clusters>>,
    /// The frames the pointer is over, down the square and along it, among those compared.
    over: Option<[usize; 2]>,
    /// Whether the press that is held began on the square.
    is_held: bool,
}

/// A cluster in the list.
#[derive(Clone, Copy)]
struct Line {
    node: Entity,
    swatch: Entity,
    said: Entity,
}

/// Makes the panel, for [`update`] to show.
pub fn setup(world: &mut World, font: FontId) {
    let panel = square::Panel::new(world, font, "clusters of the run");
    let row = |world: &mut World| {
        let layout = Layout {
            align_items: Some(AlignItems::Center),
            column_gap: Val::Px(6.0),
            height: Val::Px(LINE),
            width: Val::Px(WIDE),
            ..Default::default()
        };
        world.spawn_bundle(plain(layout, CLEAR))
    };
    let text = |world: &mut World, width: f32, anchor: TextAnchor| {
        let layout = Layout {
            width: Val::Px(width),
            height: Val::Px(LINE),
            ..Default::default()
        };
        let node = world.spawn_bundle(plain(layout, CLEAR));
        world.add_component(node, label("", font, anchor, LABEL));
        node
    };
    let distance = row(world);
    let less = a_button(world, font, "−", STEP);
    let within = text(world, WITHIN, TextAnchor::Center);
    let more = a_button(world, font, "+", STEP);
    let at_once = a_button(world, font, "draw them at once", AT_ONCE);
    for node in [less, within, more, at_once] {
        world.add_child(distance, node);
    }
    world.add_child(panel.root, distance);
    let list = world.spawn_bundle(plain(
        Layout {
            flex_direction: FlexDirection::Column,
            row_gap: Val::Px(4.0),
            height: Val::Px(ROUND - 2.0 * (LINE + 4.0)),
            ..Default::default()
        },
        CLEAR,
    ));
    let lines = [0; LISTED].map(|_| {
        let node = a_button(world, font, "", WIDE);
        let swatch = world.spawn_bundle(plain(widgets::placed(4.0, 4.0, SWATCH, SWATCH), CLEAR));
        let place = widgets::placed(SWATCH + 12.0, 0.0, WIDE - SWATCH - 12.0, LINE);
        let said = world.spawn_bundle(plain(place, CLEAR));
        world.add_component(said, label("", font, TextAnchor::CenterLeft, LABEL));
        world.add_child(node, swatch);
        world.add_child(node, said);
        world.add_child(list, node);
        Line { node, swatch, said }
    });
    world.add_child(panel.root, list);
    let rest = text(world, WIDE, TextAnchor::CenterLeft);
    world.add_child(panel.root, rest);
    let here = [HERE; 2].map(|colour| panel.a_box(world, colour, POINTER_LAYER));
    world.insert_resource(Panel {
        panel,
        less,
        within,
        more,
        at_once,
        lines,
        rest,
        here,
        asked: None,
        course: None,
        found: None,
        wrong: None,
        clusters: None,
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

/// Whether the frames are still being compared: a picture waits for it.
pub fn is_measuring(world: &World) -> bool {
    let panel = world.get_resource::<Panel>();
    panel.is_some_and(|p| p.course.as_ref().is_some_and(|c| !c.is_over()))
}

/// What the panel shows, for the self-test to read and click.
pub struct Shown {
    /// The panel's own node, and what closes it.
    pub root: Entity,
    pub close: Entity,
    /// Where the square is, window pixels: its upper left corner and its size.
    pub square: (Vec2, Vec2),
    /// What makes the distance larger, what says it, and what draws what stands for the clusters.
    pub more: Entity,
    pub within: Entity,
    pub at_once: Entity,
    /// The clusters listed, and what is said of each.
    pub lines: [Entity; LISTED],
    pub said: [Entity; LISTED],
    /// They.
    pub clusters: Option<Arc<Clusters>>,
}

/// What the panel shows, if there is one.
pub fn shown(world: &World) -> Option<Shown> {
    let panel = world.get_resource::<Panel>()?;
    Some(Shown {
        root: panel.panel.root,
        close: panel.panel.close(),
        square: widgets::place(world, panel.panel.square).unwrap_or_default(),
        more: panel.more,
        within: panel.within,
        at_once: panel.at_once,
        lines: panel.lines.map(|line| line.node),
        said: panel.lines.map(|line| line.said),
        clusters: panel.clusters.clone(),
    })
}

/// One frame: the comparing followed, the pointer's doings, and the panel brought up to both and to the
/// view.
pub fn update(world: &mut World, view: &mut View, pointer: Pointer) {
    let Some(mut panel) = world.remove_resource::<Panel>() else {
        return;
    };
    if panel.panel.is_closed(world) {
        view.clustered = None;
    }
    panel.take_clicks(world, view);
    panel.follow(view);
    let is_shown = panel.asked.is_some();
    if is_shown {
        panel.point(world, view, pointer);
        panel.show(world, view);
    }
    widgets::display(world, panel.panel.root, is_shown);
    world.insert_resource(panel);
}

impl Panel {
    /// How far the frames are apart, once they are compared.
    fn distances(&self) -> Option<&Arc<Distances>> {
        self.found.as_ref()?.distances.as_ref()
    }

    /// The buttons: another distance, the middle of a cluster, all of them drawn at once.
    fn take_clicks(&mut self, world: &World, view: &mut View) {
        let (Some(distances), Some(clusters)) = (self.distances(), &self.clusters) else {
            return;
        };
        let way = match () {
            () if is_clicked(world, self.more) => 1.0,
            () if is_clicked(world, self.less) => -1.0,
            () => 0.0,
        };
        if let Some(clustered) = view.clustered.as_mut().filter(|_| way != 0.0) {
            let step = distances.step();
            let next = (clusters.within / step + way * 0.999).round() * step;
            clustered.within = Some((next.max(step) * 1e6).round() / 1e6);
        }
        let middles = clusters.each.iter().take(LISTED).map(|c| c.middle);
        let middles: Vec<usize> = middles.map(|k| distances.frames[k]).collect();
        let pressed = self.lines.iter().position(|l| is_clicked(world, l.node));
        let done = match pressed.and_then(|k| middles.get(k)) {
            Some(&frame) => view.one_at_a_time().map(|()| view.go_to(frame)),
            None if is_clicked(world, self.at_once) => view.toggle_at_once(&middles),
            None => Ok(()),
        };
        if let Err(why) = done {
            view.say(why);
        }
    }

    /// Compares the frames the view asks for, where they are not compared already.
    fn follow(&mut self, view: &View) {
        let Some(asked) = &view.clustered else {
            (self.asked, self.course, self.found, self.clusters) = (None, None, None, None);
            self.wrong = None;
            return;
        };
        // (while some of its frames are drawn at once, it is still the run that this is of)
        let is_at_once = view.models().has_ensemble() && self.found.is_some();
        let before = self.asked.as_ref();
        let is_compared = before.is_some_and(|(loaded, before)| {
            before.what == asked.what && (*loaded == view.loaded || is_at_once)
        });
        if !is_compared {
            let model = view.run_with_some_of(&asked.what);
            let model = model.map(|k| &view.models().each()[k]);
            let of = model.map(|model| Alike(Of::new(model, asked.what.clone())));
            if self.course.as_ref().map(|course| &course.of) != of.as_ref() {
                (self.found, self.wrong, self.clusters) = (None, None, None);
                self.course = of.map(Course::start);
            }
        }
        let is_another = before.is_none_or(|(_, before)| before.within != asked.within);
        self.asked = Some((view.loaded, asked.clone()));
        if let Some(course) = &self.course {
            course.make_room(view.playback.is_playing());
        }
        match self.course.as_ref().and_then(Course::latest) {
            Some(Ok(found)) => (self.found, self.wrong) = (Some(found), None),
            Some(Err(why)) => (self.found, self.wrong) = (None, Some(why)),
            None => {}
        }
        if is_another || self.clusters.is_none() {
            let found = self.found.as_ref();
            self.clusters = found.and_then(|found| found.clusters(asked.within).map(Arc::new));
        }
    }

    /// Finds the frames the pointer is over, and goes to the one along the square while it is held there.
    fn point(&mut self, world: &World, view: &mut View, pointer: Pointer) {
        self.over = None;
        let is_over = widgets::covers(world, self.panel.square, pointer.at);
        self.is_held = match pointer.pressed {
            true => is_over,
            false => self.is_held && pointer.held,
        };
        let place = widgets::place(world, self.panel.square);
        let (Some(distances), Some((corner, size))) = (self.distances().cloned(), place) else {
            return;
        };
        if !is_over && !self.is_held {
            return;
        }
        let count = distances.frames.len();
        let along = |at: f32, from: f32, side: f32| {
            let k = (at - from) / side.max(1.0) * count as f32;
            (k.max(0.0) as usize).min(count - 1)
        };
        let here = [
            along(pointer.at.1, corner.y, size.y),
            along(pointer.at.0, corner.x, size.x),
        ];
        self.over = Some(here);
        let frame = distances.frames[here[1]];
        if self.is_held && (pointer.pressed || view.frame() != frame) {
            match view.one_at_a_time() {
                Ok(()) => view.go_to(frame),
                Err(why) => view.say(why),
            }
        }
    }

    /// Brings the nodes up to what is found, to the frame shown and to where the pointer is.
    fn show(&mut self, world: &mut World, view: &View) {
        let mut is_new = self.panel.fit(world, ROUND);
        let is_drawn = match (&self.drawn, &self.clusters) {
            (Some(drawn), Some(now)) => Arc::ptr_eq(drawn, now),
            (None, None) => true,
            _ => false,
        };
        is_new |= !is_drawn;
        if is_new {
            self.draw(world);
        }
        for node in [self.less, self.more, self.at_once] {
            let lit = widgets::is_over(world, node);
            widgets::fill(world, node, if lit { LIT } else { BUTTON });
            widgets::display(world, node, self.clusters.is_some());
        }
        let is_at_once = view.models().has_ensemble();
        let said = match is_at_once {
            true => "one frame at a time",
            false => "draw them at once",
        };
        write(world, self.at_once, said, LABEL);
        let within = self.clusters.as_ref().map(|c| c.within);
        let within = within.map_or(String::new(), |within| format!("within {within} Å"));
        write(world, self.within, &within, LABEL);
        let (said, ink) = self.said();
        write(world, self.panel.said, &said, ink);
        self.list(world, view, is_at_once);
        let (side, distances) = (self.panel.side, self.distances());
        let lines = distances.filter(|_| !is_at_once).map(|distances| {
            let each = side / distances.frames.len() as f32;
            let at = (distances.place_of(view.frame()) as f32 + 0.5) * each;
            [
                [GUTTER, MARK + at.floor(), side, 1.0],
                [GUTTER + at.floor(), MARK, 1.0, side],
            ]
        });
        for (k, node) in self.here.into_iter().enumerate() {
            put(world, node, lines.map(|lines| lines[k]));
        }
    }

    /// Draws the square, and the numbers of the frames beside it.
    fn draw(&mut self, world: &mut World) {
        self.drawn = self.clusters.clone();
        let (side, pixels) = (self.panel.side, self.panel.pixels);
        let Some((distances, clusters)) = self.distances().zip(self.clusters.as_ref()) else {
            self.panel.number(world, &[]);
            self.panel.paint(world, &vec![0; pixels * pixels * 4]);
            return;
        };
        let picture = distances.picture(clusters, pixels, APART);
        let last = distances.of as f64;
        let most = (side / NUMBERS) as usize;
        let numbers = plot::round_numbers(1.0, last, most);
        let whole = numbers.iter().filter(|n| **n >= 1.0 && n.fract() == 0.0);
        let numbers: Vec<(f32, Option<f32>, String)> = whole
            .map(|n| {
                let at = ((n - 0.5) / last) as f32 * side;
                (at, Some(at), n.to_string())
            })
            .collect();
        self.panel.number(world, &numbers);
        self.panel.paint(world, &picture);
    }

    /// What is said over the square.
    fn said(&self) -> (String, [f32; 4]) {
        if let Some(why) = &self.wrong {
            return (why.clone(), WRONG);
        }
        let (Some(found), Some((_, asked))) = (&self.found, &self.asked) else {
            return ("comparing…".into(), QUIET);
        };
        let Some((distances, clusters)) = found.distances.as_ref().zip(self.clusters.as_ref())
        else {
            let part = (found.done * 100.0) as u32;
            return (format!("comparing every two frames, {part} %"), QUIET);
        };
        let said = match self.over {
            Some([a, b]) => {
                let [x, y] = [a, b].map(|k| distances.frames[k] + 1);
                let far = distances.at(a, b);
                match clusters.of[a] == clusters.of[b] {
                    true => format!(
                        "frames {x} and {y}: {far:.2} Å, in cluster {}",
                        clusters.of[a] + 1
                    ),
                    false => format!("frames {x} and {y}: {far:.2} Å"),
                }
            }
            None => {
                let some = match distances.frames.len() {
                    some if some < distances.of => format!(", {some} of {} frames", distances.of),
                    _ => String::new(),
                };
                format!("by {}{some}", said_of(&found.atoms, &asked.what.0))
            }
        };
        (said, QUIET)
    }

    /// Writes the list of the clusters.
    fn list(&self, world: &mut World, view: &View, is_at_once: bool) {
        let found = self.distances().zip(self.clusters.as_ref());
        let here = found.filter(|_| !is_at_once).map(|(distances, clusters)| {
            clusters.of.get(distances.place_of(view.frame())).copied()
        });
        for (k, line) in self.lines.iter().enumerate() {
            let cluster = found.and_then(|(d, c)| Some((d, c, c.each.get(k)?)));
            widgets::display(world, line.node, cluster.is_some());
            let Some((distances, clusters, cluster)) = cluster else {
                continue;
            };
            let lit = widgets::is_over(world, line.node) || here == Some(Some(k));
            widgets::fill(world, line.node, if lit { LIT } else { CLEAR });
            let [r, g, b] = colour_of(k);
            widgets::fill(world, line.swatch, [r, g, b, 1.0]);
            let said = format!(
                "{:.1} %, {} · frame {} stands for {}",
                clusters.share(k) * 100.0,
                counted(cluster.members.len()),
                distances.frames[cluster.middle] + 1,
                if cluster.members.len() == 1 {
                    "itself"
                } else {
                    "them"
                }
            );
            write(world, line.said, &said, LABEL);
        }
        let said = found.map_or(String::new(), |(_, clusters)| {
            let rest = clusters.each.iter().skip(LISTED);
            let (count, frames) = rest.fold((0, 0), |(n, f), c| (n + 1, f + c.members.len()));
            let share = frames as f64 / clusters.of.len().max(1) as f64 * 100.0;
            match count {
                0 => String::new(),
                1 => format!("1 more cluster, {share:.1} %"),
                _ => format!("{count} more clusters, {share:.1} %"),
            }
        });
        write(world, self.rest, &said, QUIET);
    }
}

/// `1 frame`, `20 frames`.
fn counted(frames: usize) -> String {
    match frames {
        1 => "1 frame".into(),
        _ => format!("{frames} frames"),
    }
}
