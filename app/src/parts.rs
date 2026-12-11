//! The list of what is drawn (L), on the right: a row for each part of the scene, saying what it is
//! of and how it is drawn, in the order they lie over one another.
//!
//! A click on a row selects what it is of, and the keys and menus of styles and colours are then
//! for that part, where it is in the list. The mark before it turns it off and on; the buttons
//! after it move it and take it away. It comes up by itself once there is more than one part to
//! list, until L has said otherwise.

use gizmo::core::HierarchyExt;
use gizmo::prelude::*;
use gizmo::renderer::components::TextAnchor;
use gizmo::renderer::text::FontId;
use gizmo::ui::{
    AlignItems, Clicked, ClipContent, FlexDirection, PositionType, Scroll, Style as Layout, UiRect,
    Val,
};
use gizmol_core::scene::{Part, Role};

use crate::menu;
use crate::view::View;
use crate::widgets::{self, button, label, plain, shortened, CLEAR, LABEL, LIT, QUIET};

/// The panel's width, pixels.
pub const WIDTH: f32 = 330.0;
/// A line's height in a row, which has two, and the width of its buttons, pixels.
const LINE: f32 = 20.0;
const BUTTON: f32 = 24.0;
/// The most of the window's height the rows take; the rest are scrolled to.
const TALLEST: f32 = 0.6;
/// How much there is room for of a line too long, characters of its beginning and its end: what
/// tells `residues within 4 of ligand` from `within 6` is there.
const LONGEST: (usize, usize) = (12, 14);

const PANEL: [f32; 4] = [0.08, 0.09, 0.12, 0.88];
/// The row whose part the keys are for: as what is selected is marked elsewhere.
const CHOSEN: [f32; 4] = [0.04, 0.36, 0.2, 1.0];
/// Why a part is of nothing here.
const WRONG: [f32; 4] = [1.0, 0.55, 0.45, 1.0];

/// The panel: its nodes, and what they show.
pub struct Panel {
    font: FontId,
    root: Entity,
    list: Entity,
    rows: Vec<Row>,
    /// Whether L has it shown; none, as long as it was not asked.
    wanted: Option<bool>,
    /// What the rows were made for: the parts, and what is wrong with each.
    made_for: Vec<(Part, Option<String>)>,
}

/// A part's nodes.
struct Row {
    row: Entity,
    on: Entity,
    up: Entity,
    down: Entity,
    remove: Entity,
}

/// What a row's nodes do, for the self-test to find and click.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Does {
    /// Selects the part.
    Choose,
    /// Turns it off or on.
    Toggle,
    /// Moves it under the one before.
    Up,
    /// Moves it over the one after.
    Down,
    /// Takes it away.
    Remove,
}

impl Row {
    /// Its nodes that are clicked, and what each does. The row itself is last: its own click is
    /// the one on none of the others, which lie on it.
    fn buttons(&self) -> [(Entity, Does); 5] {
        [
            (self.on, Does::Toggle),
            (self.up, Does::Up),
            (self.down, Does::Down),
            (self.remove, Does::Remove),
            (self.row, Does::Choose),
        ]
    }
}

/// Makes the panel, empty, for [`update`] to fill and show.
pub fn setup(world: &mut World, font: FontId) {
    let root = world.spawn_bundle(plain(
        Layout {
            position_type: PositionType::Absolute,
            inset: UiRect {
                left: Val::Auto,
                right: Val::Px(0.0),
                top: Val::Px(menu::HEIGHT + 8.0),
                bottom: Val::Auto,
            },
            width: Val::Px(WIDTH),
            flex_direction: FlexDirection::Column,
            padding: UiRect::all(Val::Px(6.0)),
            row_gap: Val::Px(4.0),
            ..Default::default()
        },
        PANEL,
    ));
    let title = world.spawn_bundle(plain(
        Layout {
            height: Val::Px(LINE),
            padding: UiRect {
                left: Val::Px(6.0),
                ..UiRect::ZERO
            },
            ..Default::default()
        },
        CLEAR,
    ));
    let text = "What is drawn, later over earlier";
    world.add_component(title, label(text, font, TextAnchor::CenterLeft, QUIET));
    world.add_child(root, title);
    let list = world.spawn_bundle(plain(
        Layout {
            flex_direction: FlexDirection::Column,
            row_gap: Val::Px(2.0),
            ..Default::default()
        },
        CLEAR,
    ));
    world.add_component(list, ClipContent);
    world.add_component(list, Scroll::default());
    world.add_child(root, list);
    world.insert_resource(Panel {
        font,
        root,
        list,
        rows: Vec::new(),
        wanted: None,
        made_for: Vec::new(),
    });
}

/// Shows the panel, or hides it (L).
pub fn toggle(world: &mut World) {
    if let Some(mut panel) = world.get_resource_mut::<Panel>() {
        panel.wanted = Some(!panel.is_shown());
    }
}

/// Whether the panel is shown.
pub fn is_shown(world: &World) -> bool {
    world.get_resource::<Panel>().is_some_and(|p| p.is_shown())
}

/// Whether window point `at` (pixels) is on the panel: a press there is the panel's.
pub fn covers(world: &World, at: (f32, f32)) -> bool {
    let root = world.get_resource::<Panel>().map(|p| p.root);
    root.is_some_and(|root| widgets::covers(world, root, at))
}

/// The node of part `k`'s row that `does` something, for the self-test to click.
pub fn node(world: &World, k: usize, does: Does) -> Option<Entity> {
    let panel = world.get_resource::<Panel>()?;
    let buttons = panel.rows.get(k)?.buttons();
    buttons.into_iter().find(|b| b.1 == does).map(|b| b.0)
}

/// One frame: what was clicked done, and the rows brought up to the scene.
pub fn update(world: &mut World, view: &mut View) {
    let Some(mut panel) = world.remove_resource::<Panel>() else {
        return;
    };
    panel.take_clicks(world, view);
    let parts = view.scene.parts.iter().zip(&view.plan.found);
    let parts: Vec<(Part, Option<String>)> = parts
        .map(|(part, found)| {
            let none = || Some("there is none of it here".to_string());
            let amiss = match found {
                Ok(atoms) if atoms.contains(&true) => None,
                Ok(_) => none(),
                Err(error) => Some(error.to_string()),
            };
            (part.clone(), amiss)
        })
        .collect();
    if parts != panel.made_for {
        panel.made_for = parts;
        panel.make_rows(world);
    }
    let chosen = view.chosen_part();
    for (k, row) in panel.rows.iter().enumerate() {
        let colour = match chosen == Some(k) {
            true => CHOSEN,
            false if widgets::is_over(world, row.row) => [LIT[0], LIT[1], LIT[2], 0.4],
            false => CLEAR,
        };
        widgets::fill(world, row.row, colour);
        for node in [row.on, row.up, row.down, row.remove] {
            let lit = widgets::is_over(world, node);
            widgets::fill(world, node, if lit { LIT } else { CLEAR });
        }
    }
    widgets::display(world, panel.root, panel.is_shown());
    let window = world.get_resource::<gizmo::core::window::WindowInfo>();
    let tallest = window.map_or(Val::Auto, |w| Val::Px((w.height * TALLEST).round()));
    let mut layouts = world.query_mut::<&mut Layout>();
    let list = layouts.get_mut(panel.list);
    if let Some(mut list) = list.filter(|l| l.max_height != tallest) {
        list.max_height = tallest;
    }
    drop(layouts);
    world.insert_resource(panel);
}

impl Panel {
    fn is_shown(&self) -> bool {
        self.wanted.unwrap_or(self.made_for.len() > 1)
    }

    fn take_clicks(&self, world: &World, view: &mut View) {
        let clicks = world.query::<&Clicked>();
        let clicked = |node: Entity| clicks.get(node).is_some_and(|c| c.0);
        let buttons = self.rows.iter().enumerate();
        let mut buttons = buttons.flat_map(|(k, row)| row.buttons().map(|(n, does)| (k, n, does)));
        let Some((k, _, does)) = buttons.find(|(_, node, _)| clicked(*node)) else {
            return;
        };
        match does {
            Does::Choose => view.choose_part(k),
            Does::Toggle => view.toggle_part(k),
            Does::Up if k > 0 => view.swap_parts(k - 1),
            Does::Down if k + 1 < self.rows.len() => view.swap_parts(k),
            Does::Up | Does::Down => {}
            Does::Remove => view.remove_part(k),
        }
    }

    /// A row for each part.
    fn make_rows(&mut self, world: &mut World) {
        for row in self.rows.drain(..) {
            world.despawn(row.row);
        }
        for (part, amiss) in &self.made_for {
            let row = make_row(world, self.font, part, amiss.as_deref());
            world.add_child(self.list, row.row);
            self.rows.push(row);
        }
    }
}

fn make_row(world: &mut World, font: FontId, part: &Part, amiss: Option<&str>) -> Row {
    let row = world.spawn_bundle(button(
        Layout {
            height: Val::Px(2.0 * LINE + 4.0),
            align_items: Some(AlignItems::Center),
            padding: UiRect {
                left: Val::Px(2.0),
                right: Val::Px(2.0),
                ..UiRect::ZERO
            },
            ..Default::default()
        },
        CLEAR,
    ));
    let small = |world: &mut World, text: &str, colour| {
        let node = world.spawn_bundle(button(
            Layout {
                width: Val::Px(BUTTON),
                height: Val::Px(BUTTON),
                ..Default::default()
            },
            CLEAR,
        ));
        world.add_component(node, label(text, font, TextAnchor::Center, colour));
        world.add_child(row, node);
        node
    };
    let on = small(world, if part.on { "●" } else { "○" }, LABEL);
    let lines = world.spawn_bundle(plain(
        Layout {
            flex_direction: FlexDirection::Column,
            flex_grow: 1.0,
            ..Default::default()
        },
        CLEAR,
    ));
    world.add_child(row, lines);
    let of = match part.of.is_all() {
        true => "everything",
        false => part.of.text(),
    };
    let how = match part.role {
        Role::Drawn(style, colouring) => format!("{}, {}", style.name(), colouring.name()),
        Role::Hidden => "hidden".into(),
        Role::Site => "nothing but this, in the cartoon".into(),
    };
    let (how, colour) = match amiss {
        Some(amiss) => (amiss, WRONG),
        None => (how.as_str(), QUIET),
    };
    let name = if part.on { LABEL } else { QUIET };
    for (text, colour) in [(of, name), (how, colour)] {
        let line = world.spawn_bundle(plain(
            Layout {
                height: Val::Px(LINE),
                padding: UiRect {
                    left: Val::Px(4.0),
                    ..UiRect::ZERO
                },
                ..Default::default()
            },
            CLEAR,
        ));
        let text = shortened(text, LONGEST);
        world.add_component(line, label(&text, font, TextAnchor::CenterLeft, colour));
        world.add_child(lines, line);
    }
    let [up, down, remove] = ["↑", "↓", "×"].map(|sign| small(world, sign, QUIET));
    Row {
        row,
        on,
        up,
        down,
        remove,
    }
}
