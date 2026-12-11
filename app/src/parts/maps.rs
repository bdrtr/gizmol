//! The maps' rows in the list: which each is, how it is drawn, and its level on a line to be dragged
//! along.

use gizmo::core::HierarchyExt;
use gizmo::prelude::*;
use gizmo::renderer::text::FontId;
use gizmo::ui::{AlignItems, FlexDirection, Style as Layout, UiRect, Val};
use gizmol_core::contour::Contour;
use gizmol_core::map::Map;

use super::{add_buttons, make_mark, make_row};
use crate::slider::Slider;
use crate::widgets::{self, plain, shortened, Pointer, CLEAR, LABEL, QUIET};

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
    /// The line that says how it is drawn.
    pub said: Entity,
    /// Its level.
    pub level: Slider,
}

impl MapRow {
    /// Makes the row of a map called `name`.
    pub fn new(world: &mut World, font: FontId, name: &str, is_on: bool) -> MapRow {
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
        // As wide as the text over it: the buttons beside that are as wide as this is in.
        let aside = super::BUTTON + 6.0;
        let under = world.spawn_bundle(plain(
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
        let level = Slider::new(world, LINE);
        world.add_child(under, level.track);
        world.add_child(whole, row);
        world.add_child(whole, under);
        MapRow {
            whole,
            row,
            on,
            remove,
            said,
            level,
        }
    }

    /// Follows the pointer on its level's line: how far along it the level is to be, if it is
    /// dragged there.
    pub fn dragged(&mut self, world: &World, pointer: Pointer) -> Option<f64> {
        let (along, dragged) = self.level.point(world, pointer)?;
        dragged.then_some(along)
    }

    /// Brings it up to how `map` is drawn.
    pub fn show(&self, world: &mut World, map: &Map, contour: &Contour) {
        let near = contour.near.as_ref();
        let near = near.map(|(of, _)| format!(", near {}", shortened(of.text(), LONGEST)));
        let said = format!(
            "{} · {}{}",
            contour.written(map),
            contour.shape.name(),
            near.unwrap_or_default()
        );
        widgets::write(world, self.said, &said, QUIET);
        self.level.show(world, contour.along(map));
    }
}
