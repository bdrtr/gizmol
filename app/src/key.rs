//! The key to the drawing's colours ([`gizmol_core::key`]), in the lower left corner of the window
//! and of a picture: a swatch and what has that colour, a scale and its ends. It is laid out by
//! Gizmo's UI and takes no clicks. What is drawn makes room for it ([`crate::page::Room`]).

use gizmo::core::HierarchyExt;
use gizmo::prelude::*;
use gizmo::renderer::components::{Text, TextAnchor};
use gizmo::renderer::text::FontId;
use gizmo::ui::{
    AlignItems, BorderRadius, FlexDirection, PositionType, Style as Layout, UiRect, Val,
};
use gizmol_core::key::{self, Entry};

use crate::background;
use crate::notes::{LETTERS, ROOM};
use crate::view::View;
use crate::widgets::{plain, shortened, CLEAR};

// Sizes, in those of its letters.

/// How far it is from the corner, and what is drawn from it.
const MARGIN: f32 = 0.9;
/// A line's height.
const LINE: f32 = 1.25;
/// A swatch's side, and the room after it.
const SWATCH: (f32, f32) = (0.75, 0.4);
/// A scale's bar, about.
const BAR: (f32, f32) = (10.0, 0.65);
/// The width of an element's symbol and what is between it and the next swatch.
const SYMBOL: f32 = 1.75;

/// So many elements stand in a line.
const ABREAST: usize = 4;
/// The most characters of a line's beginning and of its end.
const LONGEST: (usize, usize) = (28, 8);

/// The key, as it is laid out.
pub struct Key {
    root: Entity,
    font: FontId,
    /// What is laid out; its ink, and how large its letters are, pixels.
    shown: Vec<Entry>,
    written: (Vec4, f32),
    /// Its nodes, the root's children.
    lines: Vec<Entity>,
}

/// Makes it, with nothing in it.
pub fn setup(world: &mut World, font: FontId) {
    let root = world.spawn_bundle(plain(
        Layout {
            position_type: PositionType::Absolute,
            flex_direction: FlexDirection::Column,
            ..Default::default()
        },
        CLEAR,
    ));
    world.insert_resource(Key {
        root,
        font,
        shown: Vec::new(),
        written: (Vec4::ZERO, 0.0),
        lines: Vec::new(),
    });
}

/// What the key says now, for the self-test.
pub fn shown(world: &World) -> Vec<Entry> {
    let key = world.get_resource::<Key>();
    key.map_or(Vec::new(), |key| key.shown.clone())
}

/// One frame: the key brought up to `view`, or taken away, in the corner of its picture's room.
pub fn update(world: &mut World, view: &View) {
    let Some(mut key) = world.remove_resource::<Key>() else {
        return;
    };
    let wanted = entries(view);
    let ink = view.inked_for.unwrap_or(view.background).ink();
    let written = (ink, LETTERS * view.room.scale);
    if key.shown != wanted || key.written != written {
        for line in key.lines.drain(..) {
            world.despawn_recursive(line);
        }
        key.written = written;
        key.fill(world, &wanted);
        key.shown = wanted;
    }
    let [left, bottom] = view
        .room
        .corner
        .map(|side| (side + MARGIN * key.written.1).round());
    let inset = UiRect {
        left: Val::Px(left),
        right: Val::Auto,
        top: Val::Auto,
        bottom: Val::Px(bottom),
    };
    let mut layouts = world.query_mut::<&mut Layout>();
    if let Some(mut layout) = layouts.get_mut(key.root).filter(|l| l.inset != inset) {
        layout.inset = inset;
    }
    drop(layouts);
    world.insert_resource(key);
}

/// How wide and high the key to `view` is from the corner, in its letters: nothing, where there is
/// none.
pub fn size(view: &View) -> [f32; 2] {
    let entries = entries(view);
    let (mut wide, mut high) = (0.0, 0.0);
    for line in lines(&entries) {
        let (width, height) = match line {
            [Entry::Scale { .. }, ..] => (BAR.0, 2.0 * LINE + BAR.1),
            [Entry::Colour(_, of)] => (SWATCH.0 + SWATCH.1 + width_of(of), LINE),
            several => {
                let each = SWATCH.0 + SWATCH.1 + SYMBOL;
                (each * several.len() as f32, LINE)
            }
        };
        wide = f32::max(wide, width);
        high += height;
    }
    match entries.is_empty() {
        true => [0.0; 2],
        false => [wide, high].map(|side| side + 2.0 * MARGIN),
    }
}

/// How wide `text` is about, in letters, as a line of the key has it.
fn width_of(text: &str) -> f32 {
    ROOM.0 * shortened(text, LONGEST).chars().count() as f32
}

/// `entries` as they are in lines: one in each, but for elements.
fn lines(entries: &[Entry]) -> Vec<&[Entry]> {
    let (mut lines, mut rest) = (Vec::new(), entries);
    while !rest.is_empty() {
        let short = rest
            .iter()
            .take(ABREAST)
            .take_while(|entry| is_short(entry));
        let (line, after) = rest.split_at(short.count().max(1));
        lines.push(line);
        rest = after;
    }
    lines
}

/// What is in it: what is drawn of the molecule, its contacts, and the maps.
fn entries(view: &View) -> Vec<Entry> {
    if !view.page.keyed {
        return Vec::new();
    }
    let mut entries = view.key.clone();
    entries.extend(key::of_contacts(&view.contacts));
    entries.extend(view.maps_keyed());
    entries
}

/// Whether it is an element's, which stands beside others in a line.
fn is_short(entry: &Entry) -> bool {
    matches!(entry, Entry::Colour(_, of) if of.chars().count() <= 2)
}

impl Key {
    /// Lays out a line for each of `entries`, and several elements in one.
    fn fill(&mut self, world: &mut World, entries: &[Entry]) {
        for line in lines(entries) {
            match line {
                [Entry::Scale { of, colours, ends }, ..] => {
                    self.add_scale(world, of, colours, ends)
                }
                several => self.add_swatches(world, several),
            }
        }
    }

    fn add_swatches(&mut self, world: &mut World, entries: &[Entry]) {
        let line = self.add_line(world, LINE);
        for entry in entries {
            let Entry::Colour([r, g, b], of) = entry else {
                continue;
            };
            let (side, gap) = SWATCH;
            let mut layout = self.sized(side, side);
            layout.margin.right = Val::Px(gap * self.written.1);
            let swatch = world.spawn_bundle(plain(layout, [*r, *g, *b, 1.0]));
            world.add_component(swatch, BorderRadius::all(0.12 * self.written.1));
            world.add_child(line, swatch);
            let wide = match entries.len() {
                1 => width_of(of),
                _ => SYMBOL,
            };
            self.add_text(world, line, of, wide, TextAnchor::CenterLeft);
        }
    }

    fn add_scale(&mut self, world: &mut World, of: &str, colours: &[[f32; 3]], ends: &[String; 2]) {
        // Each colour whole pixels wide, so that none shows a seam to the next.
        let letters = self.written.1;
        let cell = (BAR.0 * letters / colours.len() as f32).round().max(1.0);
        let (wide, high) = (cell * colours.len() as f32 / letters, BAR.1);
        let line = self.add_line(world, LINE);
        self.add_text(world, line, of, wide, TextAnchor::CenterLeft);
        let line = self.add_line(world, high);
        for [r, g, b] in colours {
            let cell = self.sized(cell / letters, high);
            let cell = world.spawn_bundle(plain(cell, [*r, *g, *b, 1.0]));
            world.add_child(line, cell);
        }
        let line = self.add_line(world, LINE);
        let anchors = [TextAnchor::CenterLeft, TextAnchor::CenterRight];
        for (end, anchor) in ends.iter().zip(anchors) {
            self.add_text(world, line, end, wide / 2.0, anchor);
        }
    }

    /// A row, so many letters high.
    fn add_line(&mut self, world: &mut World, high: f32) -> Entity {
        let line = world.spawn_bundle(plain(
            Layout {
                align_items: Some(AlignItems::Center),
                height: Val::Px(high * self.written.1),
                ..Default::default()
            },
            CLEAR,
        ));
        world.add_child(self.root, line);
        self.lines.push(line);
        line
    }

    /// `text` in `line`, with room for so many letters: what is longer goes over it.
    fn add_text(&self, world: &mut World, line: Entity, text: &str, wide: f32, anchor: TextAnchor) {
        let (ink, letters) = self.written;
        let node = world.spawn_bundle(plain(self.sized(wide, LINE), CLEAR));
        let text = shortened(text, LONGEST);
        let mut text = Text::screen(&text, self.font, letters, Vec2::ZERO)
            .with_anchor(anchor)
            .with_color(ink);
        text.shadows = background::halo(ink);
        let scale = letters / LETTERS;
        text.shadows.iter_mut().for_each(|s| s.blur *= scale);
        world.add_component(node, text);
        world.add_child(line, node);
    }

    /// A box so many letters wide and high.
    fn sized(&self, wide: f32, high: f32) -> Layout {
        let [width, height] = [wide, high].map(|side| Val::Px(side * self.written.1));
        Layout {
            width,
            height,
            ..Default::default()
        }
    }
}
