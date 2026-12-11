//! The maps' rows in the list: which each is, how it is drawn, and its level, or how far the colours
//! of a potential go, on a line to be dragged along.

use gizmo::core::HierarchyExt;
use gizmo::prelude::*;
use gizmo::renderer::components::TextAnchor;
use gizmo::renderer::text::FontId;
use gizmo::ui::{AlignItems, FlexDirection, Style as Layout, UiRect, Val};
use gizmol_core::contour::{Contour, Dial};
use gizmol_core::map::Map;

use super::{add_buttons, make_mark, make_row};
use crate::slider::Slider;
use crate::widgets::{self, label, plain, shortened, Pointer, CLEAR, LABEL, QUIET};

/// The level's line's height, pixels.
const LINE: f32 = 18.0;
/// How much there is room for of what a map is near, characters of its beginning and its end.
const LONGEST: (usize, usize) = (8, 10);

/// A map's nodes.
pub struct MapRow {
    /// All of it.
    pub whole: Entity,
    /// What is clicked to choose it.
    pub row: Entity,
    /// What turns it off and on, and what takes it away.
    pub on: Entity,
    pub remove: Entity,
    /// What of it there is to set, in their order: each with the text that says it.
    pub dials: Vec<(Dial, Entity, Slider)>,
}

impl MapRow {
    /// Makes the row of a map called `name`, with a line for each of `dials`.
    pub fn new(
        world: &mut World,
        font: FontId,
        (name, is_on, dials): (&str, bool, &[Dial]),
    ) -> MapRow {
        let whole = world.spawn_bundle(plain(
            Layout {
                flex_direction: FlexDirection::Column,
                ..Default::default()
            },
            CLEAR,
        ));
        let on = make_mark(world, font, is_on);
        let ink = if is_on { LABEL } else { QUIET };
        let (row, said) = make_row(world, font, Some(on), [(name, ink), ("", QUIET)]);
        let [remove] = add_buttons(world, font, row, ["×"]);
        world.add_child(whole, row);
        let mut made = Vec::with_capacity(dials.len());
        for (k, dial) in dials.iter().enumerate() {
            // The first is said on the row's own second line.
            let text = match k {
                0 => said,
                _ => {
                    let text = world.spawn_bundle(plain(
                        Layout {
                            height: Val::Px(super::LINE),
                            flex_grow: 1.0,
                            ..Default::default()
                        },
                        CLEAR,
                    ));
                    world.add_component(text, label("", font, TextAnchor::CenterLeft, QUIET));
                    put_under(world, whole, text);
                    text
                }
            };
            let line = Slider::new(world, LINE, 0.0);
            put_under(world, whole, line.track);
            made.push((*dial, text, line));
        }
        MapRow {
            whole,
            row,
            on,
            remove,
            dials: made,
        }
    }

    /// Follows the pointer on its lines: which is dragged, and how far along.
    pub fn dragged(&mut self, world: &World, pointer: Pointer) -> Option<(Dial, f64)> {
        self.dials.iter_mut().find_map(|(dial, _, line)| {
            let (along, dragged) = line.point(world, pointer)?;
            dragged.then_some((*dial, along))
        })
    }

    /// Brings it up to how `map` is drawn.
    pub fn show(&self, world: &mut World, map: &Map, contour: &Contour) {
        for (dial, text, line) in &self.dials {
            let said = match dial {
                Dial::Level => {
                    let near = contour.near.as_ref();
                    let near =
                        near.map(|(of, _)| format!(", near {}", shortened(of.text(), LONGEST)));
                    let (level, shape) = (contour.written(map), contour.shape.name());
                    format!("{level} · {shape}{}", near.unwrap_or_default())
                }
                Dial::Scale => {
                    let scale = contour.scale_written(map).unwrap_or_default();
                    format!("colours the surface, to {scale}")
                }
            };
            widgets::write(world, *text, &said, QUIET);
            line.show(world, contour.along(map, *dial));
        }
    }
}

/// Puts `node` at the foot of `whole`, as wide as the text of its row: the buttons beside that are as
/// wide as this is in.
fn put_under(world: &mut World, whole: Entity, node: Entity) {
    let aside = super::BUTTON + 6.0;
    let line = world.spawn_bundle(plain(
        Layout {
            align_items: Some(AlignItems::Center),
            padding: UiRect {
                left: Val::Px(aside),
                right: Val::Px(aside),
                ..UiRect::ZERO
            },
            ..Default::default()
        },
        CLEAR,
    ));
    world.add_child(line, node);
    world.add_child(whole, line);
}
