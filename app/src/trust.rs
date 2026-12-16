//! The predicted aligned error of a prediction (`pae`): how far it expects each residue to be off, once
//! it is laid on the truth by each other one, as a square at the foot of the window, dark where it is sure.
//!
//! Along the square is the residue that may be off, and down it the one that it is laid by, as in
//! AlphaFold's database. What the pointer is over is written over it. A click selects the two residues, and
//! a drag those along both sides of what it marks, whose mean error is written then: along the diagonal a
//! domain, and away from it two, with how far to trust how they lie. What is selected is marked along the
//! sides.
//!
//! The square is a picture drawn by the engine, a pixel of it to each of the window's.

use std::ops::Range;
use std::sync::Arc;

use gizmo::core::HierarchyExt;
use gizmo::prelude::*;
use gizmo::renderer::components::{Sprite, TextAnchor};
use gizmo::renderer::sprite::{SpriteFilter, SpriteImageId};
use gizmo::renderer::sprite_sync::SpriteImageWrites;
use gizmo::renderer::text::FontId;
use gizmo::renderer::Renderer;
use gizmo::ui::{
    AlignItems, BorderRadius, Clicked, Display, FlexDirection, PositionType, Style as Layout,
    UiRect, Val, ZIndex,
};
use gizmol_core::aligned_error::{colour, AlignedError, MOST};

use crate::plots::{self, numbers_along};
use crate::selected::Found;
use crate::view::{Trust, View};
use crate::widgets::{
    self, button, label, placed, plain, write, Pointer, CLEAR, LABEL, LIT, QUIET,
};
use crate::{prompt, sequence, timeline};

/// The square's width and height, and the least of them in a low window, pixels.
const SIDE: f32 = 300.0;
const LEAST: f32 = 120.0;
/// How much of the window's height it takes at most.
const SHARE: f32 = 0.42;
/// The room for the numbers at its left and under it, and round all of it.
const GUTTER: f32 = 48.0;
const FOOT: f32 = 22.0;
const PADDING: f32 = 10.0;
/// A line of text's height, and the width of a number under the square.
const LINE: f32 = 20.0;
const NUMBER: f32 = 70.0;
/// The width of the marks of what is selected, along the sides; and the most there are on each.
const MARK: f32 = 4.0;
const MARKS: usize = 200;
/// The width of the scale of its colours, and the boxes that is of.
const SCALE: f32 = 120.0;
const STEPS: usize = 30;

/// The most pixels the picture has a side: on a screen where the square is of more, it is stretched.
const PIXELS: usize = 1024;

const PANEL: [f32; 4] = [0.08, 0.09, 0.12, 0.92];
/// What the pointer has marked, over both ends of the scale; and where it is.
const MARKED: [f32; 4] = [0.95, 0.35, 0.10, 1.0];
const CROSS: [f32; 4] = [0.95, 0.35, 0.10, 0.55];
/// The marks of what is selected.
const SELECTED: [f32; 4] = [1.0, 0.82, 0.25, 1.0];
/// The lines between two chains.
const BOUND: [f32; 4] = [0.10, 0.12, 0.16, 0.9];

/// The picture the square is drawn from, which the renderer has.
struct Canvas(SpriteImageId);

/// Has `renderer` ready a picture for the panel that [`setup`] makes next. With none, as in the self-test,
/// nothing is drawn in the square.
pub fn ready(world: &mut World, renderer: &mut Renderer) {
    let empty = vec![0; PIXELS * PIXELS * 4];
    let side = PIXELS as u32;
    match renderer.load_sprite_rgba(&empty, side, side, SpriteFilter::Nearest) {
        Ok(image) => world.insert_resource(Canvas(image)),
        Err(e) => eprintln!("gizmol: no predicted aligned error can be drawn here: {e}"),
    }
}

/// The panel: its nodes, and what they show.
pub struct Panel {
    root: Entity,
    font: FontId,
    title: Entity,
    close: Entity,
    /// What is said over the square.
    said: Entity,
    area: Entity,
    square: Entity,
    image: SpriteImageId,
    /// The numbers along two sides, and the lines between chains.
    numbers: Vec<Entity>,
    /// The marks of what is selected, along the top and the left.
    marks: [Vec<Entity>; 2],
    /// The four sides of what is marked; and the lines through where the pointer is.
    sides: [Entity; 4],
    cross: [Entity; 2],
    /// What the picture is of: the error, the pixels it has a side, and the square's side.
    drawn: Option<(Arc<AlignedError>, usize, f32)>,
    /// What the numbers are for: the atoms of the residues, and the square's side.
    numbered: Option<(Vec<u32>, f32)>,
    /// What the marks are for.
    marked: Option<(u64, u64, f32)>,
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
    let canvas = world.get_resource::<Canvas>().map(|canvas| canvas.0);
    let image = canvas.unwrap_or(SpriteImageId::placeholder(0));
    let root = world.spawn_bundle(plain(
        Layout {
            display: Display::None,
            position_type: PositionType::Absolute,
            inset: UiRect {
                left: Val::Px(0.0),
                right: Val::Auto,
                top: Val::Auto,
                bottom: Val::Px(0.0),
            },
            flex_direction: FlexDirection::Column,
            padding: UiRect::all(Val::Px(PADDING)),
            row_gap: Val::Px(4.0),
            ..Default::default()
        },
        PANEL,
    ));
    let head = world.spawn_bundle(plain(
        Layout {
            align_items: Some(AlignItems::Center),
            column_gap: Val::Px(8.0),
            ..Default::default()
        },
        CLEAR,
    ));
    let line = || Layout {
        flex_grow: 1.0,
        height: Val::Px(LINE),
        ..Default::default()
    };
    let title = world.spawn_bundle(plain(line(), CLEAR));
    world.add_component(title, label("", font, TextAnchor::CenterLeft, LABEL));
    let close = world.spawn_bundle(button(
        Layout {
            width: Val::Px(24.0),
            height: Val::Px(LINE),
            ..Default::default()
        },
        CLEAR,
    ));
    world.add_component(close, BorderRadius::all(4.0));
    world.add_component(close, label("×", font, TextAnchor::Center, LABEL));
    world.add_child(head, title);
    world.add_child(head, close);
    let said = world.spawn_bundle(plain(line(), CLEAR));
    world.add_component(said, label("", font, TextAnchor::CenterLeft, QUIET));
    let area = world.spawn_bundle(plain(Layout::default(), CLEAR));
    let square = world.spawn_bundle(plain(placed(GUTTER, MARK, SIDE, SIDE), CLEAR));
    world.add_component(square, Sprite::screen(image, Vec2::splat(SIDE), Vec2::ZERO));
    world.add_component(square, ZIndex(1));
    world.add_child(area, square);
    let mut lay = |colour| {
        let layout = Layout {
            display: Display::None,
            ..placed(0.0, 0.0, 1.0, 1.0)
        };
        let node = world.spawn_bundle(plain(layout, colour));
        world.add_component(node, ZIndex(3));
        world.add_child(area, node);
        node
    };
    let cross = [CROSS; 2].map(&mut lay);
    let sides = [MARKED; 4].map(&mut lay);
    let scale = make_scale(world, font);
    for node in [head, said, area, scale] {
        world.add_child(root, node);
    }
    world.insert_resource(Panel {
        root,
        font,
        title,
        close,
        said,
        area,
        square,
        image,
        numbers: Vec::new(),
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

/// Whether window point `at` (pixels) is on the panel: a press there is the panel's.
pub fn covers(world: &World, at: (f32, f32)) -> bool {
    let root = world.get_resource::<Panel>().map(|p| p.root);
    root.is_some_and(|root| widgets::covers(world, root, at))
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
        root: panel.root,
        said: panel.said,
        close: panel.close,
        square: widgets::place(world, panel.square).unwrap_or_default(),
    })
}

/// One frame: the pointer's doings on the square, and the panel brought up to them and to the view.
pub fn update(world: &mut World, view: &mut View, pointer: Pointer) {
    let Some(mut panel) = world.remove_resource::<Panel>() else {
        return;
    };
    let is_closed = {
        let clicks = world.query::<&Clicked>();
        clicks.get(panel.close).is_some_and(|click| click.0)
    };
    if is_closed {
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
    widgets::display(world, panel.root, trust.is_some());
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
        let Some((corner, size)) = widgets::place(world, self.square) else {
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
        let is_over = widgets::covers(world, self.square, pointer.at);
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
        let under = timeline::height(world)
            + sequence::height(world)
            + plots::height(world)
            + prompt::height(world);
        widgets::raise(world, self.root, under);
        let lit = widgets::is_over(world, self.close);
        widgets::fill(world, self.close, if lit { LIT } else { CLEAR });
        let high = widgets::window(world)[1];
        let free = high - under - menu_height(world) - 4.0 * LINE - FOOT - 2.0 * PADDING;
        let side = SIDE.min(high * SHARE).min(free).max(LEAST).round();
        self.draw(world, &trust.error, side);
        self.number(world, view, trust, side);
        self.mark(world, view, trust, side);
        self.follow(world, trust, side);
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
        write(world, self.title, "predicted aligned error", LABEL);
        write(world, self.said, &said, QUIET);
    }

    /// Draws the square, unless it is drawn.
    fn draw(&mut self, world: &mut World, error: &Arc<AlignedError>, side: f32) {
        let pixels = ((side * widgets::scale(world)).round() as usize).clamp(1, PIXELS);
        let same = |(e, p, s): &(Arc<AlignedError>, usize, f32)| {
            Arc::ptr_eq(e, error) && (*p, *s) == (pixels, side)
        };
        if self.drawn.as_ref().is_some_and(same) {
            return;
        }
        self.drawn = Some((error.clone(), pixels, side));
        // In the picture's corner, the rest of which is not drawn.
        let picture = error.picture(pixels);
        let mut whole = vec![0; PIXELS * PIXELS * 4];
        for (to, from) in whole.chunks_mut(PIXELS * 4).zip(picture.chunks(pixels * 4)) {
            to[..from.len()].copy_from_slice(from);
        }
        if world.get_resource::<SpriteImageWrites>().is_none() {
            world.insert_resource(SpriteImageWrites::default());
        }
        if world.get_resource::<Canvas>().is_some() {
            if let Some(mut writes) = world.get_resource_mut::<SpriteImageWrites>() {
                writes.0.push((self.image, whole));
            }
        }
        let part = pixels as f32 / PIXELS as f32;
        if let Some(mut sprite) = world.query_mut::<&mut Sprite>().get_mut(self.square) {
            sprite.uv_rect = [0.0, 0.0, part, part];
        }
        let sizes = [
            (self.area, [GUTTER + side + MARK, MARK + side + FOOT]),
            (self.square, [side, side]),
        ];
        let mut layouts = world.query_mut::<&mut Layout>();
        for (node, [width, height]) in sizes {
            if let Some(mut layout) = layouts.get_mut(node) {
                (layout.width, layout.height) = (Val::Px(width), Val::Px(height));
            }
        }
    }

    /// The numbers of the residues along the foot and down the side, and the lines between chains.
    fn number(&mut self, world: &mut World, view: &View, trust: &Trust, side: f32) {
        let now = (trust.atoms.as_slice(), side);
        if (self.numbered.as_ref()).is_some_and(|(atoms, side)| (atoms.as_slice(), *side) == now) {
            return;
        }
        self.numbered = Some((trust.atoms.clone(), side));
        for node in self.numbers.drain(..) {
            world.despawn_recursive(node);
        }
        let (font, area, numbers) = (self.font, self.area, &mut self.numbers);
        let mut add = |layout: Layout, colour, layer, text: Option<(&str, TextAnchor)>| {
            let node = world.spawn_bundle(plain(layout, colour));
            world.add_component(node, ZIndex(layer));
            if let Some((text, anchor)) = text {
                world.add_component(node, label(text, font, anchor, QUIET));
            }
            world.add_child(area, node);
            numbers.push(node);
        };
        for (at, text) in numbers_along(&trust.atoms, side, &view.trajectory) {
            let at = at.round();
            add(placed(GUTTER + at, MARK + side, 1.0, 4.0), QUIET, 1, None);
            let (left, anchor) = match at + NUMBER / 2.0 > side {
                true => (side - NUMBER, TextAnchor::CenterRight),
                false => (at - NUMBER / 2.0, TextAnchor::Center),
            };
            let under = placed(GUTTER + left, MARK + side + 4.0, NUMBER, FOOT - 4.0);
            add(under, CLEAR, 1, Some((&text, anchor)));
            let top = (MARK + at - LINE / 2.0).clamp(0.0, MARK + side - LINE);
            let beside = placed(0.0, top, GUTTER - 8.0, LINE);
            add(beside, CLEAR, 1, Some((&text, TextAnchor::CenterRight)));
        }
        let each = side / trust.atoms.len() as f32;
        for k in AlignedError::bounds(&view.trajectory, &trust.atoms) {
            let at = (k as f32 * each).round();
            add(placed(GUTTER + at, MARK, 1.0, side), BOUND, 2, None);
            add(placed(GUTTER, MARK + at, side, 1.0), BOUND, 2, None);
        }
    }

    /// Marks the residues that are selected along the top and the left.
    fn mark(&mut self, world: &mut World, view: &View, trust: &Trust, side: f32) {
        let now = (view.selection_version(), view.loaded, side);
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
        let each = side / trust.atoms.len() as f32;
        for (is_down, nodes) in self.marks.iter_mut().enumerate() {
            while nodes.len() < runs.len() {
                let node = world.spawn_bundle(plain(Layout::default(), SELECTED));
                world.add_component(node, ZIndex(2));
                world.add_child(self.area, node);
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
    fn follow(&self, world: &mut World, trust: &Trust, side: f32) {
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

/// How high the menu's bar is, pixels: none of it, where there is none.
fn menu_height(world: &World) -> f32 {
    crate::page::menu_height(world).unwrap_or(0.0)
}

/// Has `node` be at `place` in what it is in, its left, top, width and height; or nowhere.
fn put(world: &mut World, node: Entity, place: Option<[f32; 4]>) {
    let layout = match place {
        Some([left, top, width, height]) => placed(left, top, width, height),
        None => Layout {
            display: Display::None,
            ..placed(0.0, 0.0, 1.0, 1.0)
        },
    };
    let mut layouts = world.query_mut::<&mut Layout>();
    let is_same = |now: &Layout| {
        (now.display, now.inset, now.width, now.height)
            == (layout.display, layout.inset, layout.width, layout.height)
    };
    if let Some(mut now) = layouts.get_mut(node).filter(|now| !is_same(now)) {
        *now = layout;
    }
}
