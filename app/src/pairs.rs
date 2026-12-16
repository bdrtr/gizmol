//! A square of every two residues: what the predicted aligned error ([`crate::trust`]) and the contact map
//! ([`crate::touching`]) have in common, besides what every square has ([`crate::square`]).
//!
//! The first residue is at the top and at the left. The residues are numbered along the foot and down the
//! side, with lines between two chains. A click selects the two that the pointer is over, and a drag those
//! along both sides of what it marks; what is selected, here or elsewhere, is marked along the top and the
//! left.

use std::ops::Range;

use gizmo::core::HierarchyExt;
use gizmo::prelude::*;
use gizmo::renderer::text::FontId;
use gizmol_core::Trajectory;

use crate::plots::{self, numbers_along};
use crate::selected::Found;
use crate::square::{self, put, GUTTER, MARK, MARK_LAYER, POINTER_LAYER};
use crate::view::View;
use crate::widgets::{self, Pointer};

/// The most marks there are of what is selected, on each side.
const MARKS: usize = 200;

/// The marks of what is selected.
const SELECTED: [f32; 4] = [1.0, 0.82, 0.25, 1.0];

/// The colours of what is drawn over a square, to be seen on what it is of.
pub struct Inks {
    /// What the pointer has marked, and where it is.
    pub marked: [f32; 4],
    pub cross: [f32; 4],
    /// The lines between two chains.
    pub bound: [f32; 4],
}

/// The residues of a square, in their order.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Residues {
    /// The atom that stands for each.
    pub atoms: Vec<u32>,
    /// That of the one like it in another structure, for each, if the square is of two.
    pub likes: Vec<u32>,
}

impl Residues {
    /// The atoms that stand for residue `k`.
    fn of(&self, k: usize) -> impl Iterator<Item = u32> + '_ {
        [self.atoms.get(k), self.likes.get(k)]
            .into_iter()
            .flatten()
            .copied()
    }

    /// The name of residue `k`.
    pub fn name(&self, k: usize, system: &Trajectory) -> String {
        plots::residue_at(system, self.atoms[k])
    }

    /// The names of the residues of `range`: of the first and the last, the chain once where both are of
    /// one.
    pub fn names(&self, range: &Range<usize>, system: &Trajectory) -> String {
        let name = |k: usize| self.name(k, system);
        if range.len() == 1 {
            return name(range.start);
        }
        let (first, last) = (name(range.start), name(range.end - 1));
        let chain = |name: &str| name.rsplitn(3, ' ').nth(2).map(str::to_string);
        let last = match chain(&first) {
            Some(of) if chain(&last).as_ref() == Some(&of) => last[of.len() + 1..].into(),
            _ => last,
        };
        format!("{first}–{last}")
    }
}

/// A panel with such a square: its nodes, and what they show.
pub struct Pairs {
    pub panel: square::Panel,
    /// The lines between chains, and their colour.
    bounds: Vec<Entity>,
    bound: [f32; 4],
    /// The marks of what is selected, along the top and the left.
    marks: [Vec<Entity>; 2],
    /// The four sides of what is marked; and the lines through where the pointer is.
    sides: [Entity; 4],
    cross: [Entity; 2],
    /// What the numbers are for.
    numbered: Option<Residues>,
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

/// What there is to be said of, over a square.
pub enum Said {
    /// What is marked, down the square and along it.
    Marked([Range<usize>; 2]),
    /// The two that the pointer is over, the one down the square and the one along it.
    Over([usize; 2]),
    /// All of it.
    All,
}

impl Pairs {
    /// Makes one called `title`, hidden, for what is under the square to be added to its panel.
    pub fn new(world: &mut World, font: FontId, title: &str, inks: Inks) -> Pairs {
        let panel = square::Panel::new(world, font, title);
        let cross = [inks.cross; 2].map(|colour| panel.a_box(world, colour, POINTER_LAYER));
        let sides = [inks.marked; 4].map(|colour| panel.a_box(world, colour, POINTER_LAYER));
        Pairs {
            panel,
            bounds: Vec::new(),
            bound: inks.bound,
            marks: [Vec::new(), Vec::new()],
            sides,
            cross,
            numbered: None,
            marked: None,
            press: None,
            over: None,
        }
    }

    /// Has nothing marked, and the pointer over nothing.
    pub fn let_go(&mut self) {
        (self.press, self.over) = (None, None);
    }

    /// What is to be said over it.
    pub fn said(&self) -> Said {
        let is_wide = |press: &&Press| press.from != press.to;
        match (self.press.as_ref().filter(is_wide), self.over) {
            (Some(press), over) if press.is_held || over.is_none() => Said::Marked(press.ranges()),
            (_, Some(over)) => Said::Over(over),
            _ => Said::All,
        }
    }

    /// Follows the pointer over the square: what it is over, and what a press there marks and selects.
    pub fn point(&mut self, world: &World, view: &mut View, of: &Residues, pointer: Pointer) {
        self.over = None;
        if let Some(press) = &mut self.press {
            press.is_held &= pointer.held;
        }
        let count = of.atoms.len();
        let is_left = |p: &Press| !p.is_held && p.made != view.selection_version();
        let is_beyond = |p: &Press| p.ranges().iter().any(|range| range.end > count);
        if (self.press.as_ref()).is_some_and(|press| is_left(press) || is_beyond(press)) {
            self.press = None;
        }
        let square = widgets::place(world, self.panel.square);
        let Some((corner, size)) = square.filter(|_| count > 0) else {
            return;
        };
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
        let [down, across] = press.ranges();
        let mut atoms: Vec<u32> = down.chain(across).flat_map(|k| of.of(k)).collect();
        atoms.sort_unstable();
        atoms.dedup();
        view.select_with(press.before.as_ref(), &atoms);
        press.made = view.selection_version();
    }

    /// Brings the nodes up to the residues, to what is selected and to where the pointer is, with room for
    /// what is `below` the square; whether the square is to be painted again.
    pub fn show(&mut self, world: &mut World, view: &View, of: &Residues, below: f32) -> bool {
        let is_another = self.panel.fit(world, below);
        if is_another {
            (self.numbered, self.marked) = (None, None);
        }
        self.number(world, view, of);
        self.mark(world, view, of);
        self.follow(world, of.atoms.len());
        is_another
    }

    /// The numbers of the residues along the foot and down the side, and the lines between chains.
    fn number(&mut self, world: &mut World, view: &View, of: &Residues) {
        if self.numbered.as_ref() == Some(of) {
            return;
        }
        (self.numbered, self.marked) = (Some(of.clone()), None);
        let side = self.panel.side;
        let numbers = numbers_along(&of.atoms, side, &view.trajectory);
        let numbers = numbers.into_iter().map(|(at, text)| (at, Some(at), text));
        self.panel.number(world, &numbers.collect::<Vec<_>>());
        for node in self.bounds.drain(..) {
            world.despawn_recursive(node);
        }
        let each = side / of.atoms.len().max(1) as f32;
        let chain = |k: usize| view.trajectory.chain_of(of.atoms[k] as usize);
        for k in (1..of.atoms.len()).filter(|&k| chain(k - 1) != chain(k)) {
            let at = (k as f32 * each).round();
            for place in [
                [GUTTER + at, MARK, 1.0, side],
                [GUTTER, MARK + at, side, 1.0],
            ] {
                let node = self.panel.a_box(world, self.bound, MARK_LAYER);
                put(world, node, Some(place));
                self.bounds.push(node);
            }
        }
    }

    /// Marks the residues that are selected along the top and the left.
    fn mark(&mut self, world: &mut World, view: &View, of: &Residues) {
        let now = (view.selection_version(), view.loaded);
        if self.marked == Some(now) {
            return;
        }
        self.marked = Some(now);
        let selected = view.selected();
        let is_in = |k: usize| {
            let atoms = selected.map(|found| &found.set.atoms);
            atoms.is_some_and(|atoms| of.of(k).any(|atom| atoms[atom as usize]))
        };
        let mut runs: Vec<Range<usize>> = Vec::new();
        for k in (0..of.atoms.len()).filter(|&k| is_in(k)) {
            let is_full = runs.len() == MARKS;
            match runs.last_mut().filter(|run| run.end == k) {
                Some(run) => run.end = k + 1,
                None if is_full => break,
                None => runs.push(k..k + 1),
            }
        }
        let each = self.panel.side / of.atoms.len().max(1) as f32;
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

    /// Puts the lines through where the pointer is, and those round what is marked, of `count` residues.
    fn follow(&self, world: &mut World, count: usize) {
        let side = self.panel.side;
        let each = side / count.max(1) as f32;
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
