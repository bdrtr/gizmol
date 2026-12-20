//! The plots (V): how far each frame of a run is from the one the others are laid over (RMSD), and
//! how much each residue moves about its mean place (RMSF), side by side along the bottom of the
//! window, over the sequence.
//!
//! They are of what was selected when they were opened; a button measures what is selected now
//! instead, and one by each plot writes its numbers as a table. The frame shown is marked on the
//! first, and a click or a drag along it goes to the frame there. The residue picked last is marked
//! on the second, and a click picks the residue there. What the pointer is over, or else what is
//! marked, is written over the plot.
//!
//! The run is measured by [`crate::measuring`], on a thread of its own, and its plots fill in
//! meanwhile. Gizmo's UI has boxes and text, and no lines: the line is a box in every column of
//! pixels, from the lowest to the highest it is there ([`gizmol_core::plot`]). Where there are more
//! frames than columns, what they reach is drawn fainter, and the line is of their means.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use gizmo::core::HierarchyExt;
use gizmo::prelude::*;
use gizmo::renderer::components::TextAnchor;
use gizmo::renderer::text::FontId;
use gizmo::ui::{
    AlignItems, BorderRadius, Clicked, Display, FlexDirection, PositionType, Style as Layout,
    UiRect, Val, ZIndex,
};
use gizmol_core::motion::{evenly_apart, Kind};
use gizmol_core::plot::{columns, means, round_numbers, written};
use gizmol_core::select::Selection;
use gizmol_core::{AtomLabel, Trajectory};

use crate::hud::when;
use crate::measuring::{Course, Motion, Of};
use crate::models::said_of;
use crate::sequence;
use crate::timeline;
use crate::view::View;
use crate::widgets::{
    self, button, label, placed, plain, write, Pointer, CLEAR, LABEL, LIT, QUIET,
};

/// A line of text's height, pixels.
const LINE: f32 = 20.0;
/// A plot's height, the room for the numbers left of it and for those under it, pixels.
const TALL: f32 = 92.0;
const GUTTER: f32 = 38.0;
const FOOT: f32 = 18.0;
/// The room between the two, and round them.
const BETWEEN: f32 = 28.0;
const PADDING: f32 = 10.0;
/// The width of a number under a plot, and how far apart two are or so.
const NUMBER: f32 = 90.0;
const APART: f32 = 108.0;
/// The least there is between two residues' numbers.
const ROOM: f32 = 52.0;
/// How thick the line is, and how large the dot where it is marked.
const THICK: f32 = 2.0;
const DOT: f32 = 8.0;

const PANEL: [f32; 4] = [0.08, 0.09, 0.12, 0.92];
/// The line: 4.6 to 1 against the panel.
const INK: [f32; 4] = [0.224, 0.529, 0.898, 1.0];
/// What the frames in a column reach, under the line of their means.
const REACH: [f32; 4] = [0.224, 0.529, 0.898, 0.38];
/// The lines across, at the round numbers, and between two chains.
const GRID: [f32; 4] = [1.0, 1.0, 1.0, 0.09];
/// Where the frame shown is, and where the pointer is.
const CURSOR: [f32; 4] = [1.0, 1.0, 1.0, 0.75];
const POINTER: [f32; 4] = [1.0, 1.0, 1.0, 0.35];
const WRONG: [f32; 4] = [1.0, 0.55, 0.45, 1.0];
const BUTTON: [f32; 4] = [0.2, 0.22, 0.27, 1.0];

/// Over the panel: what the frames reach, the line, and what marks it.
const REACH_LAYER: i32 = 1;
const LINE_LAYER: i32 = 2;
const MARK_LAYER: i32 = 3;

/// Which of the two.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Which {
    /// The frames' RMSD.
    Frames,
    /// The residues' RMSF.
    Residues,
}

/// The panel: its nodes, and what they show.
pub struct Panel {
    root: Entity,
    /// What is measured, and the buttons after it.
    said: Entity,
    again: Entity,
    close: Entity,
    plots: [Plot; 2],
    /// The count of loads and what was asked for that `course` was chosen at.
    asked: Option<(u64, (Selection, usize))>,
    course: Option<Course<Of>>,
    /// The structure it is of, by its place among those shown.
    model: usize,
    /// What is drawn.
    motion: Option<Arc<Motion>>,
    wrong: Option<String>,
    /// The plot the last press was on, if it was on one.
    press: Option<Which>,
    /// Where the pointer is, if that is on a plot: which, and its frame or residue.
    over: Option<(Which, usize)>,
}

/// One plot.
struct Plot {
    which: Which,
    font: FontId,
    title: Entity,
    table: Entity,
    area: Entity,
    /// The line, a box in every column; and what the frames there reach, where there are several.
    columns: Vec<Entity>,
    reaches: Vec<Entity>,
    /// The numbers and the lines across.
    marks: Vec<Entity>,
    /// The frame shown, or the residue picked last; where the line is there; and the pointer.
    cursor: Entity,
    dot: Entity,
    pointer: Entity,
    /// What it was drawn for, how wide.
    drawn: Option<(Arc<Motion>, usize)>,
    /// The lowest and the highest there is room for, Å.
    floor: f64,
    top: f64,
    /// The button that has the frames' plot of the other of its two, if it is that plot; and whether it is
    /// of each frame's radius of gyration, not of its RMSD.
    other: Option<Entity>,
    compact: bool,
}

/// Makes the panel, for [`update`] to show.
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
            flex_direction: FlexDirection::Column,
            padding: UiRect::all(Val::Px(PADDING)),
            row_gap: Val::Px(6.0),
            ..Default::default()
        },
        PANEL,
    ));
    let row = |gap: f32| Layout {
        align_items: Some(AlignItems::Center),
        column_gap: Val::Px(gap),
        ..Default::default()
    };
    let filling = Layout {
        flex_grow: 1.0,
        height: Val::Px(LINE),
        ..Default::default()
    };
    let make_button = |world: &mut World, text: &str, width: f32| {
        let layout = Layout {
            width: Val::Px(width),
            height: Val::Px(LINE),
            ..Default::default()
        };
        let node = world.spawn_bundle(button(layout, BUTTON));
        world.add_component(node, BorderRadius::all(4.0));
        world.add_component(node, label(text, font, TextAnchor::Center, LABEL));
        node
    };
    let head = world.spawn_bundle(plain(row(8.0), CLEAR));
    let said = world.spawn_bundle(plain(filling, CLEAR));
    world.add_component(said, label("", font, TextAnchor::CenterLeft, QUIET));
    let again = make_button(world, "measure what is selected", 190.0);
    let close = make_button(world, "×", 24.0);
    for node in [said, again, close] {
        world.add_child(head, node);
    }
    let both = world.spawn_bundle(plain(
        Layout {
            column_gap: Val::Px(BETWEEN),
            ..Default::default()
        },
        CLEAR,
    ));
    world.add_child(root, head);
    world.add_child(root, both);
    let plots = [Which::Frames, Which::Residues].map(|which| {
        let own = world.spawn_bundle(plain(
            Layout {
                flex_direction: FlexDirection::Column,
                flex_grow: 1.0,
                flex_basis: Val::Px(0.0),
                row_gap: Val::Px(6.0),
                ..Default::default()
            },
            CLEAR,
        ));
        let head = world.spawn_bundle(plain(row(8.0), CLEAR));
        let title = world.spawn_bundle(plain(filling, CLEAR));
        world.add_component(title, label("", font, TextAnchor::CenterLeft, LABEL));
        let table = make_button(world, "CSV", 44.0);
        let other = (which == Which::Frames).then(|| make_button(world, OTHERS[0], 150.0));
        world.add_child(head, title);
        other
            .into_iter()
            .for_each(|other| world.add_child(head, other));
        world.add_child(head, table);
        let area = world.spawn_bundle(plain(
            Layout {
                height: Val::Px(TALL + FOOT),
                ..Default::default()
            },
            CLEAR,
        ));
        let mut mark = |layout: Layout, colour| {
            let layout = Layout {
                display: Display::None,
                ..layout
            };
            let node = world.spawn_bundle(plain(layout, colour));
            world.add_component(node, ZIndex(MARK_LAYER));
            world.add_child(area, node);
            node
        };
        let pointer = mark(placed(0.0, 0.0, 1.0, TALL), POINTER);
        let cursor = mark(placed(0.0, 0.0, 1.0, TALL), CURSOR);
        let dot = mark(placed(0.0, 0.0, DOT, DOT), LABEL);
        world.add_component(dot, BorderRadius::all(DOT / 2.0));
        world.add_child(own, head);
        world.add_child(own, area);
        world.add_child(both, own);
        Plot {
            which,
            font,
            title,
            table,
            area,
            columns: Vec::new(),
            reaches: Vec::new(),
            marks: Vec::new(),
            cursor,
            dot,
            pointer,
            drawn: None,
            floor: 0.0,
            top: 1.0,
            other,
            compact: false,
        }
    });
    world.insert_resource(Panel {
        root,
        said,
        again,
        close,
        plots,
        asked: None,
        course: None,
        model: 0,
        motion: None,
        wrong: None,
        press: None,
        over: None,
    });
}

/// Whether window point `at` (pixels) is on the panel: a press there is the panel's.
pub fn covers(world: &World, at: (f32, f32)) -> bool {
    let root = world.get_resource::<Panel>().map(|p| p.root);
    root.is_some_and(|root| widgets::covers(world, root, at))
}

/// How high the panel is, pixels: none of it, while it is hidden.
pub fn height(world: &World) -> f32 {
    let root = world.get_resource::<Panel>().map(|p| p.root);
    root.map_or(0.0, |root| widgets::height(world, root))
}

/// Whether what the plots are asked to show is still being measured: a picture waits for it.
pub fn is_measuring(world: &World) -> bool {
    let panel = world.get_resource::<Panel>();
    panel.is_some_and(|p| p.course.as_ref().is_some_and(|c| !c.is_over()))
}

/// What the panel shows, for the self-test to read and click.
pub struct Shown {
    /// What is measured, if something is.
    pub motion: Option<Arc<Motion>>,
    /// The panel's own node.
    pub root: Entity,
    /// What is said over the plots, and over each.
    pub said: [Entity; 3],
    /// Where each plot is, window pixels: its left and upper corner, and its size.
    pub areas: [(Vec2, Vec2); 2],
    /// The boxes the lines are of.
    pub columns: [Vec<Entity>; 2],
    /// The button that measures what is selected, and those that write the tables.
    pub again: Entity,
    /// See above.
    pub tables: [Entity; 2],
    /// The button that has the frames' plot of the radius of gyration, or of the RMSD again.
    pub other: Entity,
}

/// What the panel shows, if there is one.
pub fn shown(world: &World) -> Option<Shown> {
    let panel = world.get_resource::<Panel>()?;
    let [frames, residues] = &panel.plots;
    Some(Shown {
        motion: panel.motion.clone(),
        root: panel.root,
        said: [panel.said, frames.title, residues.title],
        areas: [frames, residues].map(|plot| plot.place(world).unwrap_or_default()),
        columns: [frames, residues].map(|plot| plot.columns.clone()),
        again: panel.again,
        tables: [frames.table, residues.table],
        other: frames.other.unwrap_or(frames.table),
    })
}

/// One frame: what is measured followed, the pointer's doings on the plots, and they brought up to
/// both and to the view.
pub fn update(world: &mut World, view: &mut View, pointer: Pointer) {
    let Some(mut panel) = world.remove_resource::<Panel>() else {
        return;
    };
    panel.take_clicks(world, view);
    panel.follow(view);
    let shown = panel.asked.is_some();
    if shown {
        panel.point(world, view, pointer);
        panel.show(world, view);
    }
    widgets::display(world, panel.root, shown);
    world.insert_resource(panel);
}

impl Panel {
    fn take_clicks(&mut self, world: &mut World, view: &mut View) {
        let clicked = |world: &World, node: Entity| {
            let clicks = world.query::<&Clicked>();
            clicks.get(node).is_some_and(|c| c.0)
        };
        if clicked(world, self.close) {
            view.plotted = None;
        }
        if clicked(world, self.again) {
            view.plotted = Some(view.said_or_all());
        }
        for plot in &mut self.plots {
            if plot.other.is_some_and(|other| clicked(world, other)) {
                (plot.compact, plot.drawn) = (!plot.compact, None);
            }
        }
        for plot in &self.plots {
            if clicked(world, plot.table) {
                self.write(plot, view);
            }
        }
    }

    /// Writes the numbers of a plot as a table beside the file they are of.
    fn write(&self, plot: &Plot, view: &mut View) {
        let (Some(motion), Some(model)) = (&self.motion, view.models().each().get(self.model))
        else {
            return;
        };
        let (what, table) = match plot.which {
            Which::Frames if plot.compact => ("gyration", motion.gyration_table()),
            Which::Frames => ("rmsd", motion.rmsd_table()),
            Which::Residues => ("rmsf", motion.rmsf_table(model.moving())),
        };
        let out = free_path(view.folder(), &model.called, what);
        let still = match motion.is_done() {
            true => "",
            false => ", of the frames measured so far",
        };
        view.say(match crate::host::write(&out, table.as_bytes()) {
            Ok(()) => format!("table: {}{still}", out.display()),
            Err(e) => format!("no table: {e}"),
        });
    }

    /// Measures what the view asks for, where that is not what is measured already.
    fn follow(&mut self, view: &View) {
        let several = view.trajectory.frames.count() > 1;
        let Some(what) = view.plotted.as_ref().filter(|_| several) else {
            (self.asked, self.course, self.motion) = (None, None, None);
            return;
        };
        let is_this =
            |asked: &(u64, (Selection, usize))| asked.0 == view.loaded && asked.1 == *what;
        if !self.asked.as_ref().is_some_and(is_this) {
            self.asked = Some((view.loaded, what.clone()));
            self.ask(view, what);
        }
        if let Some(course) = &self.course {
            course.make_room(view.playback.is_playing());
        }
        match self.course.as_ref().and_then(Course::latest) {
            Some(Ok(motion)) => (self.motion, self.wrong) = (Some(motion), None),
            Some(Err(why)) => (self.motion, self.wrong) = (None, Some(why)),
            None => {}
        }
    }

    /// Starts to measure `what` of the first run that has some of it, unless that is under way.
    fn ask(&mut self, view: &View, what: &(Selection, usize)) {
        let models = view.models().each();
        let Some(k) = view.run_with_some_of(what) else {
            (self.course, self.motion) = (None, None);
            return;
        };
        self.model = k;
        let of = Of::new(&models[k], what.clone());
        let before = self.course.as_ref().map(|course| &course.of);
        if before.is_some_and(|before| *before == of) {
            return;
        }
        // What is drawn of a run that has only gone on stays until there is more.
        if !before.is_some_and(|before| before.is_of_the_atoms_of(&of)) {
            (self.motion, self.wrong) = (None, None);
        }
        self.course = Some(Course::start(of));
    }

    /// Follows the pointer over the plots: along the first with its button down, to the frames
    /// there; a press on the second picks the residue.
    fn point(&mut self, world: &World, view: &mut View, pointer: Pointer) {
        self.over = None;
        let Some(motion) = self.motion.clone() else {
            self.press = None;
            return;
        };
        if pointer.pressed {
            self.press = None;
        }
        if !pointer.held {
            self.press = self.press.filter(|_| pointer.pressed);
        }
        for plot in &self.plots {
            let Some((corner, size)) = plot.place(world) else {
                continue;
            };
            let count = plot.count(&motion);
            let along = (pointer.at.0 - corner.x) / (size.x - 1.0).max(1.0);
            let on = (along * (count.max(1) - 1) as f32).round().max(0.0) as usize;
            let on = on.min(count.max(1) - 1);
            // As far over and under the line as there is panel, and a little past its ends.
            let over = widgets::covers(world, plot.area, pointer.at)
                && pointer.at.0 > corner.x - GUTTER / 2.0;
            if over && pointer.pressed {
                self.press = Some(plot.which);
            }
            // While one is dragged along, the pointer is on it wherever it is.
            if self.press.map_or(over, |which| which == plot.which) {
                self.over = Some((plot.which, on));
            }
        }
        match (self.press, self.over) {
            (Some(Which::Frames), Some((Which::Frames, k))) => view.go_to(k),
            (Some(Which::Residues), Some((Which::Residues, k))) if pointer.pressed => {
                let atom = motion.atoms.atoms[k] + view.models().start_of(self.model);
                match pointer.adding {
                    true => view.gather(atom),
                    false => view.click(Some(atom)),
                }
            }
            _ => {}
        }
    }

    /// Brings the nodes up to what is measured, what is marked and where the pointer is.
    fn show(&mut self, world: &mut World, view: &View) {
        let under = timeline::height(world) + sequence::height(world);
        widgets::raise(world, self.root, under);
        for (node, idle) in [(self.again, BUTTON), (self.close, CLEAR)] {
            let lit = widgets::is_over(world, node);
            widgets::fill(world, node, if lit { LIT } else { idle });
        }
        // There to be pressed where it would measure something else.
        let another = view.selected().is_some_and(|found| {
            let asked = self.asked.as_ref().map(|(_, what)| &what.0);
            asked != Some(&found.of)
        });
        widgets::display(world, self.again, another);
        let (said, ink) = match (&self.motion, &self.wrong, &self.asked) {
            (_, Some(why), _) => (why.clone(), WRONG),
            (Some(motion), _, Some((_, (what, _)))) => (describe(motion, what), QUIET),
            _ => ("measuring…".into(), QUIET),
        };
        write(world, self.said, &said, ink);
        let system = &view.trajectory;
        let start = view.models().start_of(self.model);
        let frame = view.frame();
        for plot in &mut self.plots {
            let over = self.over.filter(|(which, _)| *which == plot.which);
            let over = over.map(|(_, k)| k);
            let lit = widgets::is_over(world, plot.table);
            widgets::fill(world, plot.table, if lit { LIT } else { BUTTON });
            widgets::display(world, plot.table, self.motion.is_some());
            if let Some(other) = plot.other {
                let lit = widgets::is_over(world, other);
                widgets::fill(world, other, if lit { LIT } else { BUTTON });
                widgets::display(world, other, self.motion.is_some());
                write(world, other, OTHERS[usize::from(plot.compact)], LABEL);
            }
            let Some(motion) = &self.motion else {
                plot.clear(world);
                continue;
            };
            plot.draw(world, motion, system, start);
            let marked = match plot.which {
                Which::Frames => Some(frame).filter(|&k| k < motion.rmsd.len()),
                Which::Residues => {
                    let picked = view.picks().atoms().last();
                    picked.and_then(|&atom| place_of(atom, motion, system, start))
                }
            };
            plot.mark(world, motion, marked, over);
            let title = plot.title_of(motion, over.or(marked), system, start);
            write(world, plot.title, &title, LABEL);
        }
    }
}

impl Plot {
    /// Where its line may be, pixels of the layout: the corner and the size; none before it is laid
    /// out.
    fn place(&self, world: &World) -> Option<(Vec2, Vec2)> {
        let (corner, size) = widgets::place(world, self.area)?;
        let size = Vec2::new(size.x - GUTTER, TALL);
        (size.x >= 2.0).then_some((corner + Vec2::new(GUTTER, 0.0), size))
    }

    /// How many places there are along it.
    fn count(&self, motion: &Motion) -> usize {
        self.values(motion).len()
    }

    fn values<'a>(&self, motion: &'a Motion) -> &'a [f64] {
        match self.which {
            Which::Frames if self.compact => &motion.gyration,
            Which::Frames => &motion.rmsd,
            Which::Residues => &motion.rmsf,
        }
    }

    /// How far down `value` is, pixels.
    fn down(&self, value: f64) -> f32 {
        down(value, self.floor, self.top)
    }

    /// Draws the line and the numbers, unless they are for this.
    fn draw(&mut self, world: &mut World, motion: &Arc<Motion>, system: &Trajectory, start: u32) {
        let Some((_, size)) = self.place(world) else {
            return;
        };
        let width = size.x as usize;
        let same = |(m, w): &(Arc<Motion>, usize)| Arc::ptr_eq(m, motion) && *w == width;
        if self.drawn.as_ref().is_some_and(same) {
            return;
        }
        self.drawn = Some((motion.clone(), width));
        let values = self.values(motion);
        let highest = values.iter().copied().fold(0.0, f64::max);
        (self.floor, self.top) = match self.compact {
            true => about(values),
            false => (0.0, if highest > 0.0 { highest * 1.08 } else { 1.0 }),
        };
        let at = |k: f64| k * (width as f64 - 1.0) / (values.len().max(2) - 1) as f64;
        // What is not measured yet is passed over, what could not be read is a gap; so is the step
        // from one chain to the next.
        let mut points = Vec::with_capacity(values.len());
        let mut bounds = Vec::new();
        for (k, &value) in values.iter().enumerate() {
            let ends = self.which == Which::Residues
                && k > 0
                && are_apart(
                    system,
                    start + motion.atoms.atoms[k - 1],
                    start + motion.atoms.atoms[k],
                );
            if ends {
                bounds.push(at(k as f64 - 0.5));
                points.push((at(k as f64), f64::NAN));
            }
            if !value.is_nan() || motion.is_done() {
                points.push((at(k as f64), value));
            }
        }
        // Over what the frames in a column reach, where there are several, the line of their means.
        let crowded = values.len() > 2 * width;
        let reach = match crowded {
            true => columns(points.iter().copied(), width),
            false => Vec::new(),
        };
        let line = match crowded {
            true => columns(means(points, width), width),
            false => columns(points, width),
        };
        let (area, lowest, highest) = (self.area, self.floor, self.top);
        let mut lay = |boxes: &mut Vec<Entity>, line: &[Option<[f64; 2]>], ink, layer| {
            while boxes.len() < line.len() {
                let x = GUTTER + boxes.len() as f32;
                // (as wide as it is thick, so that it is where it is steep too)
                let wide = if layer == LINE_LAYER { THICK } else { 1.0 };
                let node = world.spawn_bundle(plain(placed(x, 0.0, wide, THICK), ink));
                world.add_component(node, ZIndex(layer));
                world.add_child(area, node);
                boxes.push(node);
            }
            let mut layouts = world.query_mut::<&mut Layout>();
            for (&node, column) in boxes
                .iter()
                .zip(line.iter().chain(std::iter::repeat(&None)))
            {
                let Some(mut layout) = layouts.get_mut(node) else {
                    continue;
                };
                let Some([low, high]) = *column else {
                    if layout.display != Display::None {
                        layout.display = Display::None;
                    }
                    continue;
                };
                let top = down(high, lowest, highest).round();
                let bottom = down(low, lowest, highest).round();
                let tall = (bottom - top + THICK / 2.0).max(THICK);
                let (top, tall) = (Val::Px(top - THICK / 2.0), Val::Px(tall));
                if (layout.display, layout.inset.top, layout.height) != (Display::Flex, top, tall) {
                    (layout.display, layout.inset.top, layout.height) = (Display::Flex, top, tall);
                }
            }
        };
        lay(&mut self.reaches, &reach, REACH, REACH_LAYER);
        lay(&mut self.columns, &line, INK, LINE_LAYER);
        self.draw_marks(world, motion, width as f32, &bounds, system, start);
    }

    /// The round numbers up its side and along its foot, the lines across, and those between two
    /// chains.
    fn draw_marks(
        &mut self,
        world: &mut World,
        motion: &Motion,
        width: f32,
        bounds: &[f64],
        system: &Trajectory,
        start: u32,
    ) {
        for node in self.marks.drain(..) {
            world.despawn_recursive(node);
        }
        let (font, area) = (self.font, self.area);
        let mut marks = Vec::new();
        let mut add = |layout: Layout, colour, text: Option<(&str, TextAnchor)>| {
            let node = world.spawn_bundle(plain(layout, colour));
            if let Some((text, anchor)) = text {
                world.add_component(node, label(text, font, anchor, QUIET));
            }
            world.add_child(area, node);
            marks.push(node);
        };
        let up = round_numbers(self.floor, self.top, 4);
        for (value, text) in up.iter().zip(written(&up)) {
            let y = self.down(*value).round();
            add(placed(GUTTER, y, width, 1.0), GRID, None);
            let beside = placed(0.0, y - LINE / 2.0, GUTTER - 6.0, LINE);
            add(beside, CLEAR, Some((&text, TextAnchor::CenterRight)));
        }
        for &x in bounds {
            add(placed(GUTTER + x as f32, 0.0, 1.0, TALL), GRID, None);
        }
        let along = match self.which {
            Which::Frames => times_along(motion, width),
            Which::Residues => residues_along(motion, width, system, start),
        };
        for (x, text) in along {
            add(
                placed(GUTTER + x.round(), TALL - 1.0, 1.0, 4.0),
                QUIET,
                None,
            );
            // Under its place; the last ends where the plot does.
            let left = x - NUMBER / 2.0;
            let (left, anchor) = match left + NUMBER > width && x + 24.0 > width {
                true => (width - NUMBER, TextAnchor::CenterRight),
                false => (left, TextAnchor::Center),
            };
            let under = placed(GUTTER + left, TALL + 3.0, NUMBER, FOOT);
            add(under, CLEAR, Some((&text, anchor)));
        }
        self.marks = marks;
    }

    /// Marks the place `marked`, the line there, and where the pointer is.
    fn mark(&self, world: &mut World, motion: &Motion, marked: Option<usize>, over: Option<usize>) {
        let values = self.values(motion);
        let width = self.drawn.as_ref().map_or(0, |d| d.1) as f32;
        let at = |k: usize| GUTTER + k as f32 * (width - 1.0) / (values.len().max(2) - 1) as f32;
        let value = |k: usize| values.get(k).copied().filter(|v| !v.is_nan());
        // The dot is where the pointer is while it is on the plot.
        let on = over.or(marked);
        let dot = on.and_then(|k| Some((at(k) - DOT / 2.0, self.down(value(k)?) - DOT / 2.0)));
        let marks = [
            (self.cursor, marked.map(|k| (at(k).round(), 0.0))),
            (self.pointer, over.map(|k| (at(k).round(), 0.0))),
            (self.dot, dot),
        ];
        let mut layouts = world.query_mut::<&mut Layout>();
        for (node, place) in marks {
            let Some(mut layout) = layouts.get_mut(node) else {
                continue;
            };
            let display = match place {
                Some(_) => Display::Flex,
                None => Display::None,
            };
            let (left, top) = place.unwrap_or_default();
            let (left, top) = (Val::Px(left), Val::Px(top));
            if (layout.display, layout.inset.left, layout.inset.top) != (display, left, top) {
                (layout.display, layout.inset.left, layout.inset.top) = (display, left, top);
            }
        }
    }

    /// What is written over it: what it is of, and its value at `k`.
    fn title_of(
        &self,
        motion: &Motion,
        k: Option<usize>,
        system: &Trajectory,
        start: u32,
    ) -> String {
        let what = match self.which {
            Which::Frames if self.compact => "radius of gyration",
            Which::Frames => "RMSD",
            Which::Residues => "RMSF",
        };
        let values = self.values(motion);
        let value = k.and_then(|k| Some((k, *values.get(k)?)));
        let Some((k, value)) = value.filter(|(_, v)| !v.is_nan()) else {
            return format!("{what}, Å");
        };
        let place = match self.which {
            Which::Frames => {
                let time = motion.times[k].map(|ps| format!(" · {}", when(ps)));
                format!("frame {}{}", k + 1, time.unwrap_or_default())
            }
            Which::Residues => name(system, start + motion.atoms.atoms[k]),
        };
        format!("{what} {value:.2} Å · {place}")
    }

    /// Takes all of it away.
    fn clear(&mut self, world: &mut World) {
        self.drawn = None;
        for node in self.marks.drain(..) {
            world.despawn_recursive(node);
        }
        let marks = [self.cursor, self.pointer, self.dot];
        for &node in self.columns.iter().chain(&self.reaches).chain(&marks) {
            widgets::display(world, node, false);
        }
        write(world, self.title, "", LABEL);
    }
}

/// How far down `value` is in a plot up to `top`, pixels.
fn down(value: f64, floor: f64, top: f64) -> f32 {
    (TALL - 1.0) * (1.0 - (value - floor) / (top - floor)) as f32
}

/// What the button says that has the frames' plot of the other of its two: while it is of the RMSD, and
/// while of the radius of gyration.
const OTHERS: [&str; 2] = ["radius of gyration", "RMSD"];

/// The lowest and the highest that a plot of `values` has room for, where they are far from nothing and
/// what counts is how they differ: a little past both, and a twentieth of them apart at least.
fn about(values: &[f64]) -> (f64, f64) {
    let known = values.iter().copied().filter(|v| v.is_finite());
    let (low, high) = known.fold((f64::INFINITY, 0.0), |(low, high), v| {
        (low.min(v), f64::max(high, v))
    });
    if low > high {
        return (0.0, 1.0);
    }
    let room = (high - low).max(0.05 * high).max(1e-3);
    let middle = 0.5 * (low + high);
    ((middle - 0.6 * room).max(0.0), middle + 0.6 * room)
}

fn label_of(system: &Trajectory, atom: u32) -> Option<&AtomLabel> {
    let label = system.labels.get(atom as usize);
    label.filter(|label| !label.is_blank())
}

/// Whether atom `b`, measured next after `a`, is in another chain: by its name or, in a file that has
/// none for them, as GRO, because its residues are counted anew.
fn are_apart(system: &Trajectory, a: u32, b: u32) -> bool {
    let of = |atom| {
        let label = label_of(system, atom)?;
        Some((&label.chain, label.number.parse::<i64>().ok()))
    };
    match (of(a), of(b)) {
        (Some((chain, number)), Some((other, next))) => chain != other || next < number,
        _ => false,
    }
}

/// What an atom measured is called: `THR 30 CA, chain A`, or `#7`.
fn name(system: &Trajectory, atom: u32) -> String {
    let Some(label) = label_of(system, atom) else {
        return format!("#{}", system.number_of(atom as usize));
    };
    let said = format!("{} {} {}", label.residue, label.number, label.name);
    match label.chain.is_empty() {
        true => said,
        false => format!("{said}, chain {}", label.chain),
    }
}

/// What the residue that `atom` stands for is called, shorter: `THR 30`, or `A THR 30` where its chain has a
/// name and is not the only one.
pub fn residue_at(system: &Trajectory, atom: u32) -> String {
    let Some(label) = label_of(system, atom) else {
        return unnamed(system, atom);
    };
    let said = format!("{} {}", label.residue, label.number);
    let is_alone = || (system.labels.iter()).all(|other| other.chain == label.chain);
    match label.chain.is_empty() || is_alone() {
        true => said,
        false => format!("{} {said}", label.chain),
    }
}

/// Which of the atoms measured stands for the residue of `atom`, or is it.
fn place_of(atom: u32, motion: &Motion, system: &Trajectory, start: u32) -> Option<usize> {
    let atoms = &motion.atoms.atoms;
    if let Some(k) = atom
        .checked_sub(start)
        .and_then(|own| atoms.iter().position(|&a| a == own))
    {
        return Some(k);
    }
    if motion.atoms.kind == Kind::Atoms {
        return None;
    }
    let residue = |atom: u32| {
        let label = label_of(system, atom)?;
        let of = system.structure_of(atom as usize);
        Some((of, &label.chain, &label.number, &label.residue))
    };
    let own = residue(atom)?;
    atoms.iter().position(|&a| residue(a + start) == Some(own))
}

/// The round numbers along the foot of the RMSD: times, where the frames are evenly apart, else the
/// frames' numbers; and how far along each is, pixels.
fn times_along(motion: &Motion, width: f32) -> Vec<(f32, String)> {
    let last = (motion.rmsd.len().max(2) - 1) as f64;
    let most = (width / APART) as usize;
    let place = |k: f64| (k / last) as f32 * (width - 1.0);
    let Some((from, each)) = evenly_apart(&motion.times) else {
        let frames = round_numbers(1.0, last + 1.0, most);
        let texts = written(&frames).into_iter().map(|n| format!("frame {n}"));
        return frames.iter().map(|k| place(k - 1.0)).zip(texts).collect();
    };
    let to = from + each * last;
    let units = [(1e6, "µs"), (1e3, "ns"), (1.0, "ps"), (1e-3, "fs")];
    // In a unit the last is ten of, or some: `0 ps`, `500 ps`, not `0.5 ns`.
    let fits = |&&(size, _): &&(f64, &str)| to >= 2.0 * size;
    let (size, unit) = *units.iter().find(fits).unwrap_or(&units[3]);
    let times = round_numbers(from / size, to / size, most);
    let texts = written(&times).into_iter().map(|t| format!("{t} {unit}"));
    let places = times.iter().map(|t| place((t * size - from) / each));
    places.zip(texts).collect()
}

/// The numbers of residues along the foot of the RMSF, round ones, with their chains where there are
/// several; of atoms measured each, their names.
fn residues_along(
    motion: &Motion,
    width: f32,
    system: &Trajectory,
    start: u32,
) -> Vec<(f32, String)> {
    let atoms: Vec<u32> = motion.atoms.atoms.iter().map(|a| start + a).collect();
    match motion.atoms.kind {
        Kind::Atoms => atoms_along(&atoms, width, system),
        _ => numbers_along(&atoms, width, system),
    }
}

/// The names of `atoms` along a `width`, of those that have room there, and how far along each is.
fn atoms_along(atoms: &[u32], width: f32, system: &Trajectory) -> Vec<(f32, String)> {
    let each = (width - 1.0) / (atoms.len().max(2) - 1) as f32;
    let mut marks: Vec<(f32, String)> = Vec::new();
    for (k, &atom) in atoms.iter().enumerate() {
        let x = k as f32 * each;
        if marks.last().is_none_or(|(before, _)| x - before >= ROOM) {
            let name = label_of(system, atom).map(|label| label.name.to_string());
            marks.push((x, name.unwrap_or_else(|| unnamed(system, atom))));
        }
    }
    marks
}

/// What an atom that has no name is called.
fn unnamed(system: &Trajectory, atom: u32) -> String {
    format!("#{}", system.number_of(atom as usize))
}

/// The round numbers of the residues that `atoms` of `system` stand for along a `width`, with their chains
/// where there are several, and how far along each is, pixels.
pub fn numbers_along(atoms: &[u32], width: f32, system: &Trajectory) -> Vec<(f32, String)> {
    let each = (width - 1.0) / (atoms.len().max(2) - 1) as f32;
    // One, two or five times a power of ten residues are at least this far apart.
    let tens = (0..).flat_map(|k| [1, 2, 5].map(|m| m * 10_i64.pow(k)));
    let step = tens.take(18).find(|step| *step as f32 * each >= ROOM);
    let step = step.unwrap_or(i64::MAX);
    let several = (1..atoms.len()).any(|k| are_apart(system, atoms[k - 1], atoms[k]));
    let (mut marks, mut last): (Vec<(f32, String)>, _) = (Vec::new(), None);
    for (k, &atom) in atoms.iter().enumerate() {
        let x = k as f32 * each;
        if marks.last().is_some_and(|(before, _)| x - before < ROOM) {
            continue;
        }
        let Some(label) = label_of(system, atom) else {
            marks.push((x, unnamed(system, atom)));
            continue;
        };
        let number = label.number.parse::<i64>().ok();
        if number.is_none_or(|number| number % step != 0) {
            continue;
        }
        let of = Some(&label.chain).filter(|of| several && last != Some(*of));
        last = Some(&label.chain);
        marks.push((
            x,
            match of {
                Some(chain) => format!("{chain} {}", label.number),
                None => label.number.to_string(),
            },
        ));
    }
    marks
}

/// What is measured, of the `what` asked for, in a line.
fn describe(motion: &Motion, what: &Selection) -> String {
    let mut said = format!(
        "{} · every frame laid over frame {} by {}",
        said_of(&motion.atoms, what),
        motion.over + 1,
        motion.by.as_deref().unwrap_or("them"),
    );
    if !motion.is_done() {
        let part = 100 * motion.through / motion.rmsd.len();
        said += &format!(" · measuring, {part} %");
    }
    said
}

/// The first `NAME-WHAT.csv`, `NAME-WHAT-2.csv`… in `folder` not yet there.
fn free_path(folder: &Path, name: &str, what: &str) -> PathBuf {
    let numbered = (2..).map(|k| format!("-{k}"));
    let ends = std::iter::once(String::new()).chain(numbered);
    let mut paths = ends.map(|end| folder.join(format!("{name}-{what}{end}.csv")));
    let free = paths.find(|path| !crate::host::is_there(path));
    free.expect("a free name, short of every number")
}

#[cfg(test)]
mod tests {
    use super::*;
    use gizmol_core::formats;
    use gizmol_core::motion::representatives;
    use gizmol_core::polymer::Polymer;

    /// A run of `count` frames measured, `each` ps apart from `from`.
    fn run(count: usize, from: f64, each: f64) -> Motion {
        let times = (0..count).map(|k| Some(from + each * k as f64));
        Motion {
            atoms: representatives(
                &gizmol_core::samples::benzene(),
                &Polymer::default(),
                |_| true,
            ),
            over: 0,
            by: None,
            rmsd: vec![1.0; count],
            times: times.collect(),
            rmsf: vec![1.0; 6],
            gyration: vec![9.0; count],
            through: count,
        }
    }

    fn texts(marks: &[(f32, String)]) -> Vec<&str> {
        marks.iter().map(|(_, text)| text.as_str()).collect()
    }

    #[test]
    fn the_foot_of_the_rmsd_is_in_the_unit_its_run_is_read_best_in() {
        // Fifty nanoseconds, a frame every ten picoseconds.
        let marks = times_along(&run(5001, 0.0, 10.0), 701.0);
        let expected = ["0 ns", "10 ns", "20 ns", "30 ns", "40 ns", "50 ns"];
        assert_eq!(texts(&marks), expected);
        for (k, (x, _)) in marks.iter().enumerate() {
            assert!((x - 140.0 * k as f32).abs() < 1e-3, "{x}");
        }
        // One that begins late, and one of a nanosecond.
        let marks = times_along(&run(101, 200_000.0, 1000.0), 341.0);
        assert_eq!(texts(&marks), ["200 ns", "250 ns", "300 ns"]);
        let marks = times_along(&run(11, 0.0, 100.0), 341.0);
        assert_eq!(texts(&marks), ["0 ps", "500 ps", "1000 ps"]);
        // Parts that each begin at nought, and a file that has no times: frames.
        let mut parts = run(100, 0.0, 1.0);
        parts.times = (0..100).map(|k| Some(f64::from(k % 50))).collect();
        let marks = times_along(&parts, 271.0);
        assert_eq!(texts(&marks), ["frame 50", "frame 100"]);
        assert_eq!(marks[1].0, 270.0);
        parts.times = vec![None; 100];
        assert_eq!(texts(&times_along(&parts, 271.0)).len(), 2);
    }

    #[test]
    fn the_foot_of_the_rmsf_has_round_residues_and_where_a_chain_begins() {
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../core/tests/data/1bna.pdb");
        let dna = formats::read(Path::new(path)).expect("it is read");
        let mut motion = run(2, 0.0, 1.0);
        motion.atoms = representatives(&dna, &Polymer::of(&dna), |_| true);
        motion.rmsf = vec![1.0; motion.atoms.atoms.len()];
        let marks = residues_along(&motion, 600.0, &dna, 0);
        assert_eq!(
            texts(&marks),
            ["A 2", "4", "6", "8", "10", "12", "B 14", "16", "18", "20", "22", "24"]
        );
        assert!(marks.windows(2).all(|two| two[1].0 - two[0].0 >= 52.0));
        // Picked by another atom of its residue: the same place.
        let fifth = motion.atoms.atoms[4];
        assert_eq!(place_of(fifth, &motion, &dna, 0), Some(4));
        assert_eq!(place_of(fifth + 1, &motion, &dna, 0), Some(4));
        assert_eq!(name(&dna, fifth), "DA 5 C4', chain A");
        // Of atoms that are named by nothing, their numbers.
        let benzene = gizmol_core::samples::benzene();
        let marks = residues_along(&run(2, 0.0, 1.0), 600.0, &benzene, 0);
        assert_eq!(texts(&marks)[..2], ["#1", "#2"]);
        assert_eq!(place_of(0, &run(2, 0.0, 1.0), &benzene, 0), Some(0));
    }

    #[test]
    fn a_table_takes_the_first_free_name() {
        let folder = std::env::temp_dir().join(format!("gizmol-tables-{}", std::process::id()));
        std::fs::create_dir_all(&folder).expect("a folder");
        let free = || free_path(&folder, "md", "rmsd");
        assert_eq!(free(), folder.join("md-rmsd.csv"));
        std::fs::write(free(), "").expect("written");
        assert_eq!(free(), folder.join("md-rmsd-2.csv"));
        std::fs::remove_dir_all(&folder).ok();
    }
}
