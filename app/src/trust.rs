//! The predicted aligned error of a prediction (`pae`): how far it expects each residue to be off, once
//! it is laid on the truth by each other one, as a square at the foot of the window, dark where it is sure.
//!
//! Along the square is the residue that may be off, and down it the one that it is laid by, as in
//! AlphaFold's database. What the pointer is over is written over it. A click selects the two residues, and
//! a drag those along both sides of what it marks, whose mean error is written then: along the diagonal a
//! domain, and away from it two, with how far to trust how they lie. What is selected is marked along the
//! sides.
//!
//! The square is one of [`crate::square`]'s.

use std::ops::Range;
use std::sync::Arc;

use gizmo::core::HierarchyExt;
use gizmo::prelude::*;
use gizmo::renderer::components::TextAnchor;
use gizmo::renderer::text::FontId;
use gizmo::ui::{Style as Layout, Val};
use gizmol_core::aligned_error::{colour, AlignedError, MOST};

use crate::plots::{self, numbers_along};
use crate::selected::Found;
use crate::square::{self, put, GUTTER, LINE, MARK, MARK_LAYER, POINTER_LAYER};
use crate::view::{Trust, View};
use crate::widgets::{self, label, placed, plain, write, Pointer, CLEAR, QUIET};

/// The most marks there are of what is selected, on each side.
const MARKS: usize = 200;
/// The width of the scale of its colours, and the boxes that is of.
const SCALE: f32 = 120.0;
const STEPS: usize = 30;

/// What the pointer has marked, over both ends of the scale; and where it is.
const MARKED: [f32; 4] = [0.95, 0.35, 0.10, 1.0];
const CROSS: [f32; 4] = [0.95, 0.35, 0.10, 0.55];
/// The marks of what is selected.
const SELECTED: [f32; 4] = [1.0, 0.82, 0.25, 1.0];
/// The lines between two chains.
const BOUND: [f32; 4] = [0.10, 0.12, 0.16, 0.9];

/// The panel: its nodes, and what they show.
pub struct Panel {
    panel: square::Panel,
    /// The lines between chains.
    bounds: Vec<Entity>,
    /// The marks of what is selected, along the top and the left.
    marks: [Vec<Entity>; 2],
    /// The four sides of what is marked; and the lines through where the pointer is.
    sides: [Entity; 4],
    cross: [Entity; 2],
    /// What is drawn.
    drawn: Option<Arc<AlignedError>>,
    /// What the numbers are for: the atoms of the residues.
    numbered: Option<Vec<u32>>,
    /// What the marks are for: the counts of selections and of loads.
    marked: Option<(u64, u64)>,
    /// The press on the square that is held, or was the last: what it marks.
    press: Option<Press>,
    /// The residues the pointer is over: the one down the square, and the one along it.
    over: Option<[usize; 2]>,
}

/// A press on the square.
struct Press {
    /// Where it began and where it has come to, each the residue down the square and the one along it.
    from: [usize; 2],
    to: [usize; 2],
    /// What was selected before, where that is added to.
    before: Option<Found>,
    is_held: bool,
    /// The mean error of what it marks.
    mean: f64,
    /// The selection it made: when there is another, it marks nothing.
    made: u64,
}

impl Press {
    /// What it marks, down the square and along it.
    fn ranges(&self) -> [Range<usize>; 2] {
        [0, 1].map(|k| {
            let (a, b) = (self.from[k], self.to[k]);
            a.min(b)..a.max(b) + 1
        })
    }
}

/// Makes the panel, for [`update`] to show.
pub fn setup(world: &mut World, font: FontId) {
    let panel = square::Panel::new(world, font, "predicted aligned error");
    let cross = [CROSS; 2].map(|colour| panel.a_box(world, colour, POINTER_LAYER));
    let sides = [MARKED; 4].map(|colour| panel.a_box(world, colour, POINTER_LAYER));
    let scale = make_scale(world, font);
    world.add_child(panel.root, scale);
    world.insert_resource(Panel {
        panel,
        bounds: Vec::new(),
        marks: [Vec::new(), Vec::new()],
        sides,
        cross,
        drawn: None,
        numbered: None,
        marked: None,
        press: None,
        over: None,
    });
}

/// The scale of the colours, with what its ends are for.
fn make_scale(world: &mut World, font: FontId) -> Entity {
    let row = world.spawn_bundle(plain(
        Layout {
            height: Val::Px(LINE),
            ..Default::default()
        },
        CLEAR,
    ));
    let mut add = |layout: Layout, colour: [f32; 4], text: Option<(&str, TextAnchor)>| {
        let node = world.spawn_bundle(plain(layout, colour));
        if let Some((text, anchor)) = text {
            world.add_component(node, label(text, font, anchor, QUIET));
        }
        world.add_child(row, node);
    };
    let beside = placed(0.0, 0.0, GUTTER - 8.0, LINE);
    add(beside, CLEAR, Some(("0 Å", TextAnchor::CenterRight)));
    let each = SCALE / STEPS as f32;
    for k in 0..STEPS {
        let [r, g, b] = colour((k as f32 + 0.5) / STEPS as f32 * MOST);
        let place = placed(GUTTER + k as f32 * each, 5.0, each, LINE - 10.0);
        add(place, [r, g, b, 1.0], None);
    }
    let after = placed(GUTTER + SCALE + 8.0, 0.0, 150.0, LINE);
    let most = format!("{MOST:.0} Å");
    add(after, CLEAR, Some((&most, TextAnchor::CenterLeft)));
    row
}

/// The panel's own node, if there is one.
pub fn root(world: &World) -> Option<Entity> {
    world.get_resource::<Panel>().map(|p| p.panel.root)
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
}

/// What the panel shows, if there is one.
pub fn shown(world: &World) -> Option<Shown> {
    let panel = world.get_resource::<Panel>()?;
    Some(Shown {
        root: panel.panel.root,
        said: panel.panel.said,
        close: panel.panel.close(),
        square: widgets::place(world, panel.panel.square).unwrap_or_default(),
    })
}

/// One frame: the pointer's doings on the square, and the panel brought up to them and to the view.
pub fn update(world: &mut World, view: &mut View, pointer: Pointer) {
    let Some(mut panel) = world.remove_resource::<Panel>() else {
        return;
    };
    if panel.panel.is_closed(world) {
        view.trust = None;
    }
    // (taken for as long, for the panel to change the view)
    let trust = view.trust.take();
    match &trust {
        Some(trust) => {
            panel.point(world, view, trust, pointer);
            panel.show(world, view, trust);
        }
        None => (panel.press, panel.over) = (None, None),
    }
    widgets::display(world, panel.panel.root, trust.is_some());
    view.trust = trust;
    world.insert_resource(panel);
}

impl Panel {
    /// Follows the pointer over the square: what it is over, and what a press there marks and selects.
    fn point(&mut self, world: &World, view: &mut View, trust: &Trust, pointer: Pointer) {
        self.over = None;
        if let Some(press) = &mut self.press {
            press.is_held &= pointer.held;
        }
        let is_left = |p: &Press| !p.is_held && p.made != view.selection_version();
        if self.press.as_ref().is_some_and(is_left) {
            self.press = None;
        }
        let Some((corner, size)) = widgets::place(world, self.panel.square) else {
            return;
        };
        let count = trust.error.count();
        let along = |at: f32, from: f32, side: f32| {
            let k = (at - from) / side.max(1.0) * count as f32;
            (k.max(0.0) as usize).min(count - 1)
        };
        let here = [
            along(pointer.at.1, corner.y, size.y),
            along(pointer.at.0, corner.x, size.x),
        ];
        let is_over = widgets::covers(world, self.panel.square, pointer.at);
        if is_over && pointer.pressed {
            let before = view.selected().filter(|_| pointer.adding).cloned();
            self.press = Some(Press {
                from: here,
                to: here,
                before,
                is_held: true,
                mean: 0.0,
                made: 0,
            });
        }
        let press = self.press.as_mut().filter(|press| press.is_held);
        // While one is dragged, the pointer is on it wherever it is.
        if is_over || press.is_some() {
            self.over = Some(here);
        }
        let Some(press) = press.filter(|press| pointer.pressed || press.to != here) else {
            return;
        };
        press.to = here;
        let [by, of] = press.ranges();
        press.mean = (trust.error)
            .mean(by.clone(), of.clone())
            .unwrap_or_default();
        let residues = by.chain(of).filter(|&k| k < trust.atoms.len());
        let mut atoms: Vec<u32> = residues.map(|k| trust.atoms[k]).collect();
        atoms.sort_unstable();
        atoms.dedup();
        view.select_with(press.before.as_ref(), &atoms);
        press.made = view.selection_version();
    }

    /// Brings the nodes up to the error, to what is selected and to where the pointer is.
    fn show(&mut self, world: &mut World, view: &View, trust: &Trust) {
        if self.panel.fit(world, LINE + 4.0) {
            (self.drawn, self.numbered, self.marked) = (None, None, None);
        }
        let is_it = |drawn: &Arc<AlignedError>| Arc::ptr_eq(drawn, &trust.error);
        if !self.drawn.as_ref().is_some_and(is_it) {
            self.drawn = Some(trust.error.clone());
            let picture = trust.error.picture(self.panel.pixels);
            self.panel.paint(world, &picture);
        }
        self.number(world, view, trust);
        self.mark(world, view, trust);
        self.follow(world, trust);
        let name = |k: usize| plots::residue_at(&view.trajectory, trust.atoms[k]);
        let several = |range: &Range<usize>| match range.len() {
            1 => name(range.start),
            _ => {
                // (the chain once, where both are of one)
                let (first, last) = (name(range.start), name(range.end - 1));
                let chain = |name: &str| name.rsplitn(3, ' ').nth(2).map(str::to_string);
                let last = match chain(&first) {
                    Some(of) if chain(&last).as_ref() == Some(&of) => last[of.len() + 1..].into(),
                    _ => last,
                };
                format!("{first}–{last}")
            }
        };
        let is_wide = |press: &&Press| press.from != press.to;
        let pressed = self.press.as_ref().filter(is_wide);
        let said = match (pressed, self.over) {
            (Some(press), over) if press.is_held || over.is_none() => {
                let [by, of] = press.ranges();
                format!("{:.1} Å: {} by {}", press.mean, several(&of), several(&by))
            }
            (_, Some([by, of])) => {
                format!(
                    "{:.1} Å: {} by {}",
                    trust.error.at(by, of),
                    name(of),
                    name(by)
                )
            }
            _ => "how far each residue is off, laid by another".into(),
        };
        write(world, self.panel.said, &said, QUIET);
    }

    /// The numbers of the residues along the foot and down the side, and the lines between chains.
    fn number(&mut self, world: &mut World, view: &View, trust: &Trust) {
        if self.numbered.as_ref() == Some(&trust.atoms) {
            return;
        }
        self.numbered = Some(trust.atoms.clone());
        let side = self.panel.side;
        let numbers = numbers_along(&trust.atoms, side, &view.trajectory);
        let numbers = numbers.into_iter().map(|(at, text)| (at, Some(at), text));
        self.panel.number(world, &numbers.collect::<Vec<_>>());
        for node in self.bounds.drain(..) {
            world.despawn_recursive(node);
        }
        let each = side / trust.atoms.len() as f32;
        for k in AlignedError::bounds(&view.trajectory, &trust.atoms) {
            let at = (k as f32 * each).round();
            for place in [
                [GUTTER + at, MARK, 1.0, side],
                [GUTTER, MARK + at, side, 1.0],
            ] {
                let node = self.panel.a_box(world, BOUND, MARK_LAYER);
                put(world, node, Some(place));
                self.bounds.push(node);
            }
        }
    }

    /// Marks the residues that are selected along the top and the left.
    fn mark(&mut self, world: &mut World, view: &View, trust: &Trust) {
        let now = (view.selection_version(), view.loaded);
        if self.marked == Some(now) {
            return;
        }
        self.marked = Some(now);
        let selected = view.selected();
        let is_in = |k: usize| selected.is_some_and(|f| f.set.atoms[trust.atoms[k] as usize]);
        let mut runs: Vec<Range<usize>> = Vec::new();
        for k in (0..trust.atoms.len()).filter(|&k| is_in(k)) {
            let is_full = runs.len() == MARKS;
            match runs.last_mut().filter(|run| run.end == k) {
                Some(run) => run.end = k + 1,
                None if is_full => break,
                None => runs.push(k..k + 1),
            }
        }
        let each = self.panel.side / trust.atoms.len() as f32;
        for (is_down, nodes) in self.marks.iter_mut().enumerate() {
            while nodes.len() < runs.len() {
                let node = self.panel.a_box(world, SELECTED, MARK_LAYER);
                nodes.push(node);
            }
            let places = runs.iter().map(|run| {
                let (from, long) = (run.start as f32 * each, (run.len() as f32 * each).max(1.0));
                match is_down == 1 {
                    true => [GUTTER - MARK, MARK + from, MARK, long],
                    false => [GUTTER + from, 0.0, long, MARK],
                }
            });
            let places: Vec<[f32; 4]> = places.collect();
            for (k, &node) in nodes.iter().enumerate() {
                put(world, node, places.get(k).copied());
            }
        }
    }

    /// Puts the lines through where the pointer is, and those round what is marked.
    fn follow(&self, world: &mut World, trust: &Trust) {
        let side = self.panel.side;
        let each = side / trust.error.count() as f32;
        let middle = |k: usize| ((k as f32 + 0.5) * each).floor();
        let is_held = self.press.as_ref().is_some_and(|press| press.is_held);
        let over = self.over.filter(|_| !is_held);
        let lines = over.map(|[down, along]| {
            [
                [GUTTER, MARK + middle(down), side, 1.0],
                [GUTTER + middle(along), MARK, 1.0, side],
            ]
        });
        for (k, node) in self.cross.into_iter().enumerate() {
            put(world, node, lines.map(|lines| lines[k]));
        }
        let round = self.press.as_ref().map(|press| {
            let [down, along] = press.ranges().map(|range| {
                let (from, to) = (range.start as f32 * each, range.end as f32 * each);
                (from.floor(), (to - from).ceil().max(3.0))
            });
            let (left, top) = (GUTTER + along.0, MARK + down.0);
            let (wide, tall) = (along.1, down.1);
            [
                [left, top, wide, 1.5],
                [left, top + tall - 1.5, wide, 1.5],
                [left, top, 1.5, tall],
                [left + wide - 1.5, top, 1.5, tall],
            ]
        });
        for (k, node) in self.sides.into_iter().enumerate() {
            put(world, node, round.map(|round| round[k]));
        }
    }
}
