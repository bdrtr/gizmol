//! The helices and strands of a run (`secondary`): which amino acid is in which in every frame, as a square
//! at the foot of the window. Along it are the frames, the first at the left, and down it the amino acids,
//! the first at the top, each place in the colour of a helix or of a strand, or dark where it is neither.
//!
//! What the pointer is over is written over it; a press, or a drag along, goes to the frame there. Where the
//! run has more frames than the square has columns, a column is as much of each colour as its frames are.
//!
//! The frames are gone through on a thread of their own ([`crate::measuring`]); the square is one of
//! [`crate::square`]'s.

use std::sync::Arc;

use gizmo::core::HierarchyExt;
use gizmo::prelude::*;
use gizmo::renderer::components::TextAnchor;
use gizmo::renderer::text::FontId;
use gizmo::ui::{AlignItems, Style as Layout, Val};
use gizmol_core::plot;
use gizmol_core::secondary::Secondary;

use crate::measuring::{Course, Folded, Folds};
use crate::square::{self, put, GUTTER, LINE, MARK, POINTER_LAYER};
use crate::view::View;
use crate::widgets::{self, label, plain, write, Pointer, CLEAR, LABEL, QUIET};

/// The room for what is under the square: what the colours are.
const ROUND: f32 = LINE + 4.0;
/// The width of that line, of a colour in it, and of its name.
const WIDE: f32 = 340.0;
const SWATCH: f32 = 12.0;
const NAME: f32 = 70.0;

/// What is neither helix nor strand, and a frame not gone through yet, sRGB 0–255.
const NEITHER: [u8; 3] = [38, 42, 52];
const UNKNOWN: [u8; 3] = [16, 18, 24];
const WRONG: [f32; 4] = [1.0, 0.55, 0.45, 1.0];
/// The line at the frame shown.
const HERE: [f32; 4] = [1.0, 1.0, 1.0, 0.7];
/// About how far apart the numbers along the square are, pixels.
const NUMBERS: f32 = 75.0;

/// The panel: its nodes, and what they show.
pub struct Panel {
    panel: square::Panel,
    /// The line at the frame shown.
    here: Entity,
    /// What the view asked for last, and the count of loads then.
    asked: Option<(u64, (gizmol_core::select::Selection, usize))>,
    course: Option<Course<Folded>>,
    found: Option<Arc<Folds>>,
    wrong: Option<String>,
    /// What is drawn.
    drawn: Option<Arc<Folds>>,
    /// The frame and the amino acid the pointer is over, among those shown.
    over: Option<[usize; 2]>,
    /// Whether the press that is held began on the square.
    is_held: bool,
}

/// Makes the panel, for [`update`] to show.
pub fn setup(world: &mut World, font: FontId) {
    let panel = square::Panel::new(world, font, "helices and strands of the run");
    let row = world.spawn_bundle(plain(
        Layout {
            align_items: Some(AlignItems::Center),
            column_gap: Val::Px(6.0),
            height: Val::Px(LINE),
            width: Val::Px(WIDE),
            ..Default::default()
        },
        CLEAR,
    ));
    for kind in [Secondary::Helix, Secondary::Sheet] {
        let sized = |width: f32, height: f32| Layout {
            width: Val::Px(width),
            height: Val::Px(height),
            ..Default::default()
        };
        let [r, g, b] = kind.colour();
        let swatch = world.spawn_bundle(plain(sized(SWATCH, SWATCH), [r, g, b, 1.0]));
        let name = world.spawn_bundle(plain(sized(NAME, LINE), CLEAR));
        let said = match kind {
            Secondary::Sheet => "strand",
            kind => kind.name(),
        };
        world.add_component(name, label(said, font, TextAnchor::CenterLeft, LABEL));
        world.add_child(row, swatch);
        world.add_child(row, name);
    }
    world.add_child(panel.root, row);
    let here = panel.a_box(world, HERE, POINTER_LAYER);
    world.insert_resource(Panel {
        panel,
        here,
        asked: None,
        course: None,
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
    /// What is said over it.
    pub said: Entity,
    /// What was found.
    pub found: Option<Arc<Folds>>,
}

/// What the panel shows, if there is one.
pub fn shown(world: &World) -> Option<Shown> {
    let panel = world.get_resource::<Panel>()?;
    Some(Shown {
        root: panel.panel.root,
        square: widgets::place(world, panel.panel.square).unwrap_or_default(),
        said: panel.panel.said,
        found: panel.found.clone(),
    })
}

/// One frame: the going through followed, the pointer's doings, and the panel brought up to both and to the
/// view.
pub fn update(world: &mut World, view: &mut View, pointer: Pointer) {
    let Some(mut panel) = world.remove_resource::<Panel>() else {
        return;
    };
    if panel.panel.is_closed(world) {
        view.folded = None;
    }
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
    /// Goes through the frames the view asks for, where they are not gone through already.
    fn follow(&mut self, view: &View) {
        let Some(asked) = &view.folded else {
            (self.asked, self.course, self.found, self.wrong) = (None, None, None, None);
            return;
        };
        let of = (view.loaded, asked.clone());
        if self.asked.as_ref() != Some(&of) {
            (self.found, self.wrong) = (None, None);
            self.course = match view.folded_of(asked) {
                Ok(of) => Some(Course::start(of)),
                Err(why) => {
                    self.wrong = Some(why);
                    None
                }
            };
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

    /// Finds what the pointer is over, and goes to the frame there while it is held.
    fn point(&mut self, world: &World, view: &mut View, pointer: Pointer) {
        self.over = None;
        let is_over = widgets::covers(world, self.panel.square, pointer.at);
        self.is_held = match pointer.pressed {
            true => is_over,
            false => self.is_held && pointer.held,
        };
        let place = widgets::place(world, self.panel.square);
        let (Some(found), Some((corner, size))) = (self.found.clone(), place) else {
            return;
        };
        if (!is_over && !self.is_held) || found.amino.is_empty() || found.each.is_empty() {
            return;
        }
        let among = |at: f32, from: f32, side: f32, count: usize| {
            let k = (at - from) / side.max(1.0) * count as f32;
            (k.max(0.0) as usize).min(count - 1)
        };
        let frame = among(pointer.at.0, corner.x, size.x, found.each.len());
        let amino = among(pointer.at.1, corner.y, size.y, found.amino.len());
        self.over = Some([frame, amino]);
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
        is_new |= match (&self.drawn, &self.found) {
            (Some(drawn), Some(now)) => !Arc::ptr_eq(drawn, now),
            (None, None) => false,
            _ => true,
        };
        if is_new {
            self.draw(world);
        }
        let (said, ink) = self.said(view);
        write(world, self.panel.said, &said, ink);
        let side = self.panel.side;
        let frames = self.found.as_ref().map_or(0, |found| found.each.len());
        let line = (frames > 0 && !view.models().has_ensemble()).then(|| {
            let at = (view.frame() as f32 + 0.5) / frames as f32 * side;
            [GUTTER + at.floor().min(side - 1.0), MARK, 1.0, side]
        });
        put(world, self.here, line);
    }

    /// Draws the square, and the numbers of the frames under it.
    fn draw(&mut self, world: &mut World) {
        self.drawn = self.found.clone();
        let (side, pixels) = (self.panel.side, self.panel.pixels);
        let Some(found) = self.found.as_ref().filter(|found| !found.amino.is_empty()) else {
            self.panel.number(world, &[]);
            self.panel.paint(world, &vec![0; pixels * pixels * 4]);
            return;
        };
        self.panel
            .paint(world, &found.picture(pixels, NEITHER, UNKNOWN));
        let last = found.each.len() as f64;
        let most = (side / NUMBERS) as usize;
        let numbers = plot::round_numbers(1.0, last, most);
        let whole = numbers.iter().filter(|n| **n >= 1.0 && n.fract() == 0.0);
        let numbers: Vec<(f32, Option<f32>, String)> = whole
            .map(|n| (((n - 0.5) / last) as f32 * side, None, n.to_string()))
            .collect();
        self.panel.number(world, &numbers);
    }

    /// What is said over the square.
    fn said(&self, view: &View) -> (String, [f32; 4]) {
        if let Some(why) = &self.wrong {
            return (why.clone(), WRONG);
        }
        let Some(found) = &self.found else {
            return ("going through the frames…".into(), QUIET);
        };
        let said = match self.over {
            Some([frame, amino]) => {
                let name = crate::plots::residue_at(&view.trajectory, found.amino[amino]);
                let kind = match found.each[frame].as_ref().map(|each| each[amino]) {
                    Some(Secondary::Helix) => "in a helix",
                    Some(Secondary::Sheet) => "in a strand",
                    Some(Secondary::Coil) => "in neither",
                    None => "not gone through yet",
                };
                format!("frame {} · {name}: {kind}", frame + 1)
            }
            None => {
                let [helix, strand] = found.shares().map(|share| 100.0 * share);
                let count = found.amino.len();
                let still = match found.through < found.each.len() {
                    true => format!(
                        " · {} % gone through",
                        100 * found.through / found.each.len()
                    ),
                    false => String::new(),
                };
                format!("of {count} amino acids, {helix:.0} % in a helix and {strand:.0} % in a strand on average{still}")
            }
        };
        (said, QUIET)
    }
}
