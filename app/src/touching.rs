//! The contact map (`contact-map`): which residues of a structure touch which, as a square at the foot of the
//! window; and, of two structures that are alike, what of that differs.
//!
//! What touches in both is grey, in the first alone blue, and in the second alone orange. The colours and how
//! many there are of each stand under the square, with a button that selects the residues of what differs.
//!
//! The square is one of [`crate::pairs`]'.

use std::sync::Arc;

use gizmo::core::HierarchyExt;
use gizmo::prelude::*;
use gizmo::renderer::components::TextAnchor;
use gizmo::renderer::text::FontId;
use gizmo::ui::{Style as Layout, Val};
use gizmol_core::contact_map::{ContactMap, Row, Where};
use gizmol_core::measure::Measure;
use gizmol_core::Trajectory;

use crate::pairs::{Inks, Pairs, Residues, Said};
use crate::square::{a_button, is_clicked, LINE};
use crate::view::View;
use crate::widgets::{self, label, placed, plain, write, Pointer, CLEAR, LABEL, LIT, QUIET};

/// The square where none touch, and where they do: in both, in the first and in the second structure alone.
const GROUND: [u8; 3] = [22, 25, 33];
const COLOURS: [[u8; 3]; 3] = [[154, 163, 178], [74, 158, 255], [255, 150, 46]];

/// What is drawn over the square.
const INKS: Inks = Inks {
    marked: [0.25, 1.0, 0.63, 1.0],
    cross: [0.25, 1.0, 0.63, 0.45],
    bound: [0.34, 0.38, 0.45, 1.0],
};

/// The width of what is said of each colour, and of the box with it.
const SAID: f32 = 118.0;
const SWATCH: f32 = 10.0;

/// The panel, and what it shows.
pub struct Panel {
    pairs: Pairs,
    /// What is said of the colours: the row, and of each its box and its text. Under it what selects the
    /// residues of what differs.
    legend: Entity,
    said: [Entity; 3],
    differing: Entity,
    residues: Residues,
    /// The map, and what it is of besides its rows: the frame, and the count of loads.
    map: Option<(ContactMap, usize, u64)>,
    /// How many of it touch in both, in the first structure alone, and in the second alone.
    counts: [usize; 3],
}

/// Makes the panel, for [`update`] to show.
pub fn setup(world: &mut World, font: FontId) {
    let pairs = Pairs::new(world, font, "contact map", INKS);
    let row = |height: f32| Layout {
        height: Val::Px(height),
        ..Default::default()
    };
    let legend = world.spawn_bundle(plain(row(LINE), CLEAR));
    let said = [0, 1, 2].map(|k| {
        let left = k as f32 * SAID;
        let [r, g, b] = COLOURS[k].map(|c| f32::from(c) / 255.0);
        let swatch = placed(left, (LINE - SWATCH) / 2.0, SWATCH, SWATCH);
        let swatch = world.spawn_bundle(plain(swatch, [r, g, b, 1.0]));
        let beside = placed(left + SWATCH + 6.0, 0.0, SAID - SWATCH - 10.0, LINE);
        let text = world.spawn_bundle(plain(beside, CLEAR));
        world.add_component(text, label("", font, TextAnchor::CenterLeft, QUIET));
        world.add_child(legend, swatch);
        world.add_child(legend, text);
        text
    });
    let differing = a_button(world, font, "select what differs", 160.0);
    for node in [legend, differing] {
        world.add_child(pairs.panel.root, node);
    }
    world.insert_resource(Panel {
        pairs,
        legend,
        said,
        differing,
        residues: Residues::default(),
        map: None,
        counts: [0; 3],
    });
}

/// The panel's own node, if there is one.
pub fn root(world: &World) -> Option<Entity> {
    world.get_resource::<Panel>().map(|p| p.pairs.panel.root)
}

/// Whether window point `at` (pixels) is on the panel: a press there is the panel's.
pub fn covers(world: &World, at: (f32, f32)) -> bool {
    root(world).is_some_and(|root| widgets::covers(world, root, at))
}

/// What the panel shows, for the self-test to read and click.
pub struct Shown {
    /// The panel's own node, what is said over the square, and what closes it.
    pub root: Entity,
    pub said: Entity,
    pub close: Entity,
    /// Where the square is, window pixels: its upper left corner and its size.
    pub square: (Vec2, Vec2),
    /// What is said of the three colours, and what selects the residues of what differs.
    pub legend: [Entity; 3],
    pub differing: Entity,
    /// How many touch in both, in the first alone, and in the second alone.
    pub counts: [usize; 3],
}

/// What the panel shows, if there is one.
pub fn shown(world: &World) -> Option<Shown> {
    let panel = world.get_resource::<Panel>()?;
    let square = &panel.pairs.panel;
    Some(Shown {
        root: square.root,
        said: square.said,
        close: square.close(),
        square: widgets::place(world, square.square).unwrap_or_default(),
        legend: panel.said,
        differing: panel.differing,
        counts: panel.counts,
    })
}

/// One frame: the map measured where it was not, the pointer's doings, and the panel brought up to both and
/// to the view.
pub fn update(world: &mut World, view: &mut View, pointer: Pointer) {
    let Some(mut panel) = world.remove_resource::<Panel>() else {
        return;
    };
    if panel.pairs.panel.is_closed(world) {
        view.touching = None;
    }
    let rows = view.rows_shown();
    widgets::display(world, panel.pairs.panel.root, rows.is_some());
    match rows {
        Some(rows) => {
            let is_another = panel.measure(view, rows);
            panel.take_clicks(world, view);
            panel.pairs.point(world, view, &panel.residues, pointer);
            panel.show(world, view, is_another);
        }
        None => {
            panel.pairs.let_go();
            panel.map = None;
        }
    }
    world.insert_resource(panel);
}

impl Panel {
    /// Measures which of `rows` touch in the frame shown, unless that is done; whether it was not.
    fn measure(&mut self, view: &View, rows: Arc<Vec<Row>>) -> bool {
        let (frame, loaded) = (view.frame(), view.loaded);
        let is_it = |(map, of, at): &(ContactMap, usize, u64)| {
            Arc::ptr_eq(&map.rows, &rows) && (*of, *at) == (frame, loaded)
        };
        if self.map.as_ref().is_some_and(is_it) {
            return false;
        }
        if !(self.map.as_ref()).is_some_and(|(map, ..)| Arc::ptr_eq(&map.rows, &rows)) {
            self.residues = Residues {
                atoms: rows.iter().map(|row| row.trace).collect(),
                likes: (rows.iter().filter_map(|row| row.like.as_ref()))
                    .map(|(_, trace)| *trace)
                    .collect(),
            };
            self.pairs.let_go();
        }
        let map = view.contact_map(rows);
        let all = 0..map.rows.len();
        self.counts = map.counts(all.clone(), all);
        self.map = Some((map, frame, loaded));
        true
    }

    /// The button: the residues of every two that touch in one structure alone.
    fn take_clicks(&self, world: &World, view: &mut View) {
        let Some((map, ..)) = self.map.as_ref() else {
            return;
        };
        if !is_clicked(world, self.differing) {
            return;
        }
        let differing = map.touches.iter().filter(|touch| touch.at != Where::Both);
        let mut rows: Vec<usize> = differing.flat_map(|touch| touch.rows).collect();
        rows.sort_unstable();
        rows.dedup();
        let of = |k: usize| [self.residues.atoms.get(k), self.residues.likes.get(k)];
        let mut atoms: Vec<u32> = (rows.into_iter().flat_map(of)).flatten().copied().collect();
        atoms.sort_unstable();
        if !atoms.is_empty() {
            view.select_with(None, &atoms);
        }
    }

    /// Brings the nodes up to the map, to what is selected and to where the pointer is.
    fn show(&mut self, world: &mut World, view: &View, is_another: bool) {
        let Some((map, ..)) = self.map.as_ref() else {
            return;
        };
        let system = &view.trajectory;
        let is_of_two = map.is_of_two();
        let below = if is_of_two { 2.0 * (LINE + 4.0) } else { 0.0 };
        if self.pairs.show(world, view, &self.residues, below) || is_another {
            let picture = map.picture(self.pairs.panel.pixels, GROUND, COLOURS);
            self.pairs.panel.paint(world, &picture);
        }
        for node in [self.legend, self.differing] {
            widgets::display(world, node, is_of_two);
        }
        if is_of_two {
            let names = names_of(map, system);
            for ((node, name), count) in self.said.into_iter().zip(names).zip(self.counts) {
                write(world, node, &format!("{name}: {count}"), QUIET);
            }
            let lit = widgets::is_over(world, self.differing);
            widgets::fill(world, self.differing, if lit { LIT } else { CLEAR });
            write(world, self.differing, "select what differs", LABEL);
        }
        let of = &self.residues;
        let said = match self.pairs.said() {
            Said::Marked([down, across]) => {
                let counts = map.counts(down.clone(), across.clone());
                let (down, across) = (of.names(&down, system), of.names(&across, system));
                match (is_of_two, counts) {
                    (false, [count, ..]) => format!("{count} touch: {down} and {across}"),
                    (true, [both, first, second]) => {
                        format!("{both}, {first} and {second} touch: {down} and {across}")
                    }
                }
            }
            Said::Over([down, across]) if down == across => of.name(down, system),
            Said::Over([down, across]) => {
                let now = system.frames.at(view.frame());
                let (first, second) = map.apart(system, down, across, now.exact());
                let apart = |apart: f64| Measure::Distance(apart).value();
                let apart = match second {
                    Some(second) => format!("{first:.2} and {}", apart(second)),
                    None => apart(first),
                };
                let (down, across) = (of.name(down, system), of.name(across, system));
                format!("{apart}: {down} and {across}")
            }
            Said::All if is_of_two => "which residues touch in both, or in one alone".into(),
            Said::All => format!("{} pairs of residues touch", self.counts[0]),
        };
        write(world, self.pairs.panel.said, &said, QUIET);
    }
}

/// What the three colours of a map of two structures are for.
fn names_of(map: &ContactMap, system: &Trajectory) -> [String; 3] {
    let name = |atom: u32| {
        let of = system.structure_of(atom as usize);
        system.structures.get(of).map(|s| s.name.clone())
    };
    let row = map.rows.first();
    let first = row.and_then(|row| name(row.trace));
    let second = row.and_then(|row| name(row.like.as_ref()?.1));
    let only = |name: Option<String>| format!("only {}", name.unwrap_or_default());
    ["both".into(), only(first), only(second)]
}
