//! The list of what is drawn (L), on the right: a row for each structure, if there are several, then
//! one for each part of the scene, saying what it is of and how it is drawn, in the order they lie
//! over one another, one for each map, with its level to be dragged ([`maps`]), one for each
//! measurement kept, with its value in the frame shown, and one for each view kept ([`views`]).
//!
//! A click on a structure's row selects it, and the button after it closes it. A click on a
//! measurement's selects its atoms; one on a map's has the menu and the keys of maps be for it; and
//! one on a view's goes there.
//!
//! A click on a row selects what it is of, and the keys and menus of styles and colours are then
//! for that part, where it is in the list. The mark before it turns it off and on; the buttons
//! after it move it and take it away. It comes up by itself once there is more than one structure or
//! part to list, until L has said otherwise.

mod maps;
mod views;

use gizmo::core::HierarchyExt;
use gizmo::prelude::*;
use gizmo::renderer::components::{Text, TextAnchor};
use gizmo::renderer::text::FontId;
use gizmo::ui::{
    AlignItems, Clicked, ClipContent, FlexDirection, PositionType, Scroll, Style as Layout, UiRect,
    Val,
};
use gizmol_core::contour::Dial;
use gizmol_core::measure::Measure;
use gizmol_core::notes::between;
use gizmol_core::scene::{Part, Role};

use crate::menu;
use crate::view::View;
use crate::widgets::{self, button, label, plain, shortened, Pointer, CLEAR, LABEL, LIT, QUIET};

pub use maps::MapRow;
pub use views::{DoesToView, ViewRow};

/// The panel's width, pixels.
pub const WIDTH: f32 = 330.0;
/// A line's height in a row, which has two, and the width of its buttons, pixels.
const LINE: f32 = 20.0;
const BUTTON: f32 = 24.0;
/// Between rows, pixels.
const GAP: f32 = 2.0;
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
    /// The structures' list in it, and a row for each.
    above: Entity,
    structures: Vec<StructureRow>,
    /// The parts', and a row for each.
    below: Entity,
    rows: Vec<Row>,
    /// The maps', and a row for each.
    middle: Entity,
    maps: Vec<MapRow>,
    /// The measurements', and a row for each.
    last: Entity,
    measures: Vec<MeasureRow>,
    /// The views', and a row for each.
    kept: Entity,
    views: Vec<ViewRow>,
    /// Whether L has it shown; none, as long as it was not asked.
    wanted: Option<bool>,
    /// What the rows were made for.
    made_for: Listed,
}

/// What the rows say.
#[derive(Clone, Debug, Default, PartialEq)]
struct Listed {
    /// The structures, if there are several: what each is called, and what is to be said of it.
    structures: Vec<(String, Second)>,
    /// The parts, and what is wrong with each.
    parts: Vec<(Part, Option<String>)>,
    /// The maps: what each is called, whether it is on, and what of it there is to set.
    maps: Vec<(String, bool, Vec<Dial>)>,
    /// The measurements: what each is between, or what is wrong with it, and whether it is on.
    measures: Vec<(Result<String, String>, bool)>,
    /// The views kept: the two lines of each.
    views: Vec<[String; 2]>,
}

/// A row's second line, and whether it tells of something wrong.
type Second = (String, bool);

impl Listed {
    /// What there is of `view` to list.
    fn of(view: &View) -> Listed {
        let models = view.models().each();
        let structures = models.iter().filter(|_| models.len() > 1).map(|model| {
            let second = match (&model.laid, model.error()) {
                (_, Some(_)) => ("its file was refused".into(), true),
                (Some(Err(_)), _) => ("nothing to lay it by".into(), true),
                (Some(Ok(laid)), _) => (format!("RMSD {:.2} Å", laid.rmsd), false),
                _ => (format!("{} atoms", model.atom_count()), false),
            };
            (model.called.clone(), second)
        });
        // (of a map by itself, what there is to say of atoms is that there are none)
        let has_atoms = !view.trajectory.elements.is_empty();
        let parts = view.scene.parts.iter().zip(&view.plan.found);
        let parts = parts.filter(|_| has_atoms).map(|(part, found)| {
            let amiss = match found {
                Ok(atoms) if atoms.contains(&true) => None,
                Ok(_) => Some("there is none of it here".to_string()),
                Err(error) => Some(error.to_string()),
            };
            (part.clone(), amiss)
        });
        let measures = view.scene.measures.iter().zip(&view.plan.measures);
        let measures = measures.map(|(measure, atoms)| {
            let atoms = atoms.as_ref().map_err(Clone::clone);
            (
                atoms.map(|a| between(&view.trajectory, &view.polymer, a)),
                measure.on,
            )
        });
        let maps = view.maps().shown().iter().enumerate().map(|(k, shown)| {
            let map = view.maps().map(shown);
            let name = map.map_or("a map its file has no more".into(), |m| m.name.clone());
            (name, shown.contour.on, view.dials(k))
        });
        Listed {
            structures: structures.collect(),
            parts: parts.collect(),
            maps: maps.collect(),
            measures: measures.collect(),
            views: {
                let stops = view.stops().iter().enumerate();
                stops.map(|(k, stop)| views::said(stop, k == 0)).collect()
            },
        }
    }
}

/// A structure's nodes.
struct StructureRow {
    row: Entity,
    close: Entity,
}

/// A measurement's nodes.
struct MeasureRow {
    row: Entity,
    on: Entity,
    /// The line its value is in.
    value: Entity,
    remove: Entity,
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
                top: Val::Auto,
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
    let [list, above, below, middle, last, kept] =
        [2.0 * GAP, GAP, GAP, GAP, GAP, GAP].map(|gap| {
            world.spawn_bundle(plain(
                Layout {
                    flex_direction: FlexDirection::Column,
                    row_gap: Val::Px(gap),
                    ..Default::default()
                },
                CLEAR,
            ))
        });
    world.add_component(list, ClipContent);
    world.add_component(list, Scroll::default());
    world.add_child(root, list);
    let lists = [
        (above, "Structures"),
        (below, "What is drawn, later over earlier"),
        (middle, "Maps"),
        (last, "Measurements"),
        (kept, "Views"),
    ];
    for (column, text) in lists {
        let title = title(world, font, text);
        world.add_child(column, title);
        world.add_child(list, column);
    }
    world.insert_resource(Panel {
        font,
        root,
        list,
        above,
        structures: Vec::new(),
        below,
        rows: Vec::new(),
        middle,
        maps: Vec::new(),
        last,
        measures: Vec::new(),
        kept,
        views: Vec::new(),
        wanted: None,
        made_for: Listed::default(),
    });
}

/// A line over rows.
fn title(world: &mut World, font: FontId, text: &str) -> Entity {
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
    world.add_component(title, label(text, font, TextAnchor::CenterLeft, QUIET));
    title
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

/// The nodes of structure `k`'s row, and of the button on it that closes it, for the self-test.
pub fn structure(world: &World, k: usize) -> Option<(Entity, Entity)> {
    let panel = world.get_resource::<Panel>()?;
    panel.structures.get(k).map(|row| (row.row, row.close))
}

/// The nodes of measurement `k`'s row — itself, the mark that turns it off and on, the line with its
/// value and the button that takes it away — for the self-test.
pub fn measure(world: &World, k: usize) -> Option<[Entity; 4]> {
    let panel = world.get_resource::<Panel>()?;
    let row = panel.measures.get(k)?;
    Some([row.row, row.on, row.value, row.remove])
}

/// The node of view `k`'s row, or that of its button that `does` something, for the self-test.
pub fn view_node(world: &World, k: usize, does: Option<DoesToView>) -> Option<Entity> {
    let panel = world.get_resource::<Panel>()?;
    let row = panel.views.get(k)?;
    let Some(does) = does else {
        return Some(row.row);
    };
    let button = row.buttons.iter().find(|(_, d)| *d == does);
    button.map(|(node, _)| *node)
}

/// What map `k`'s row is made of, for the self-test: the row, the mark that turns it off and on, the
/// text that says how it is drawn, the button that takes it away, and where its first line is.
pub fn map(world: &World, k: usize) -> Option<([Entity; 4], (Vec2, f32))> {
    let panel = world.get_resource::<Panel>()?;
    let row = panel.maps.get(k)?;
    let (_, said, line) = row.dials.first()?;
    Some(([row.row, row.on, *said, row.remove], line.line(world)?))
}

/// One frame: what was clicked done, the pointer followed along a map's level, and the rows brought
/// up to the scene.
pub fn update(world: &mut World, view: &mut View, pointer: Pointer) {
    let Some(mut panel) = world.remove_resource::<Panel>() else {
        return;
    };
    panel.take_clicks(world, view);
    for (k, row) in panel.maps.iter_mut().enumerate() {
        if let Some((dial, along)) = row.dragged(world, pointer) {
            view.set_dial(k, dial, along);
        }
    }
    let listed = Listed::of(view);
    if listed != panel.made_for {
        panel.made_for = listed;
        panel.make_rows(world);
    }
    let (part, structure) = (view.chosen_part(), view.chosen_structure());
    let rows = panel.rows.iter().enumerate();
    let rows = rows.map(|(k, row)| {
        let buttons = vec![row.on, row.up, row.down, row.remove];
        (row.row, part == Some(k), buttons)
    });
    let structures = panel.structures.iter().enumerate();
    let structures = structures.map(|(k, row)| (row.row, structure == Some(k), vec![row.close]));
    let measure = view.chosen_measure();
    let measures = panel.measures.iter().enumerate();
    let measures = measures.map(|(k, m)| (m.row, measure == Some(k), vec![m.on, m.remove]));
    let map = view.chosen_map();
    let maps = panel.maps.iter().enumerate();
    let maps = maps.map(|(k, m)| (m.row, map == Some(k), vec![m.on, m.remove]));
    let stop = view.chosen_stop();
    let views = panel.views.iter().enumerate();
    let views = views.map(|(k, v)| {
        let buttons = v.buttons.iter().map(|(node, _)| *node);
        (v.row, stop == Some(k), buttons.collect())
    });
    let rows = structures.chain(rows).chain(maps);
    for (row, chosen, buttons) in rows.chain(measures).chain(views) {
        let colour = match chosen {
            true => CHOSEN,
            false if widgets::is_over(world, row) => [LIT[0], LIT[1], LIT[2], 0.4],
            false => CLEAR,
        };
        widgets::fill(world, row, colour);
        for node in buttons {
            let lit = widgets::is_over(world, node);
            widgets::fill(world, node, if lit { LIT } else { CLEAR });
        }
    }
    widgets::display(world, panel.root, panel.is_shown());
    widgets::display(world, panel.above, !panel.structures.is_empty());
    widgets::display(world, panel.below, !panel.rows.is_empty());
    widgets::display(world, panel.middle, !panel.maps.is_empty());
    widgets::display(world, panel.last, !panel.measures.is_empty());
    widgets::display(world, panel.kept, !panel.views.is_empty());
    for (row, shown) in panel.maps.iter().zip(view.maps().shown()) {
        if let Some(map) = view.maps().map(shown) {
            row.show(world, map, &shown.contour);
        }
    }
    let now = view.trajectory.frames.at(view.frame());
    let positions = now.exact();
    let mut texts = world.query_mut::<&mut Text>();
    for (row, atoms) in panel.measures.iter().zip(&view.plan.measures) {
        let Ok(atoms) = atoms else {
            continue;
        };
        let points: Vec<[f64; 3]> = atoms.iter().map(|&a| positions[a as usize]).collect();
        let value = Measure::of(&points).map_or("it has no value here".into(), |m| m.value());
        if let Some(mut text) = texts.get_mut(row.value).filter(|t| t.content != value) {
            text.content = value;
        }
    }
    drop(texts);
    let top = Val::Px(menu::height(world) + 8.0);
    let [_, high] = widgets::window(world);
    let tallest = Val::Px((high * TALLEST).round());
    let mut layouts = world.query_mut::<&mut Layout>();
    let list = layouts.get_mut(panel.list);
    if let Some(mut list) = list.filter(|l| l.max_height != tallest) {
        list.max_height = tallest;
    }
    let root = layouts.get_mut(panel.root);
    if let Some(mut root) = root.filter(|l| l.inset.top != top) {
        root.inset.top = top;
    }
    drop(layouts);
    world.insert_resource(panel);
}

impl Panel {
    fn is_shown(&self) -> bool {
        let listed = &self.made_for;
        let several = listed.parts.len() > 1 || listed.structures.len() > 1;
        let several = several || !listed.measures.is_empty() || !listed.maps.is_empty();
        let several = several || !listed.views.is_empty();
        self.wanted.unwrap_or(several)
    }

    fn take_clicks(&self, world: &World, view: &mut View) {
        let clicks = world.query::<&Clicked>();
        let clicked = |node: Entity| clicks.get(node).is_some_and(|c| c.0);
        for (k, row) in self.structures.iter().enumerate() {
            if clicked(row.close) {
                return view.close(k).unwrap_or_else(|why| view.say(why));
            }
            if clicked(row.row) {
                return view.choose_structure(k);
            }
        }
        for (k, row) in self.maps.iter().enumerate() {
            if clicked(row.remove) {
                return view.remove_map(k);
            }
            if clicked(row.on) {
                return view.toggle_map(k);
            }
            if clicked(row.row) {
                return view.choose_map(k);
            }
        }
        for (k, row) in self.measures.iter().enumerate() {
            if clicked(row.remove) {
                return view.remove_measure(k);
            }
            if clicked(row.on) {
                return view.toggle_measure(k);
            }
            if clicked(row.row) {
                return view.choose_measure(k);
            }
        }
        for (k, row) in self.views.iter().enumerate() {
            let button = row.buttons.iter().find(|(node, _)| clicked(*node));
            match button.map(|(_, does)| does) {
                Some(DoesToView::Sooner) => return view.change_way(k, false),
                Some(DoesToView::Later) => return view.change_way(k, true),
                Some(DoesToView::Up) => return view.raise_stop(k),
                Some(DoesToView::Remove) => return view.remove_stop(k),
                None if clicked(row.row) => return view.go_to_stop(k),
                None => {}
            }
        }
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

    /// A row for each structure, each part, each map, each measurement and each view kept.
    fn make_rows(&mut self, world: &mut World) {
        let old = self.structures.drain(..).map(|row| row.row);
        let old = old.chain(self.rows.drain(..).map(|row| row.row));
        let old = old.chain(self.maps.drain(..).map(|row| row.whole));
        let old = old.chain(self.views.drain(..).map(|row| row.row));
        for row in old.chain(self.measures.drain(..).map(|row| row.row)) {
            world.despawn_recursive(row);
        }
        for (called, (said, wrong)) in &self.made_for.structures {
            let second = (said.as_str(), if *wrong { WRONG } else { QUIET });
            let (row, _) = make_row(world, self.font, None, [(called, LABEL), second]);
            let [close] = add_buttons(world, self.font, row, ["×"]);
            world.add_child(self.above, row);
            self.structures.push(StructureRow { row, close });
        }
        for (part, amiss) in &self.made_for.parts {
            let row = make_part_row(world, self.font, part, amiss.as_deref());
            world.add_child(self.below, row.row);
            self.rows.push(row);
        }
        for (name, is_on, dials) in &self.made_for.maps {
            let row = MapRow::new(world, self.font, (name, *is_on, dials));
            world.add_child(self.middle, row.whole);
            self.maps.push(row);
        }
        for (between, is_on) in &self.made_for.measures {
            let name = if *is_on { LABEL } else { QUIET };
            let lines = match between {
                Ok(between) => [(between.as_str(), name), ("", QUIET)],
                Err(amiss) => [("a measurement", name), (amiss.as_str(), WRONG)],
            };
            let on = make_mark(world, self.font, *is_on);
            let (row, value) = make_row(world, self.font, Some(on), lines);
            let [remove] = add_buttons(world, self.font, row, ["×"]);
            world.add_child(self.last, row);
            self.measures.push(MeasureRow {
                row,
                on,
                value,
                remove,
            });
        }
        for lines in &self.made_for.views {
            let row = ViewRow::new(world, self.font, lines);
            world.add_child(self.kept, row.row);
            self.views.push(row);
        }
    }
}

/// A row of two lines, each a text and its colour, after the button `first` if there is one; and its
/// second line.
fn make_row(
    world: &mut World,
    font: FontId,
    first: Option<Entity>,
    lines: [(&str, [f32; 4]); 2],
) -> (Entity, Entity) {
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
    if let Some(first) = first {
        world.add_child(row, first);
    }
    let column = world.spawn_bundle(plain(
        Layout {
            flex_direction: FlexDirection::Column,
            flex_grow: 1.0,
            ..Default::default()
        },
        CLEAR,
    ));
    world.add_child(row, column);
    let [_, second] = lines.map(|(text, colour)| {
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
        world.add_child(column, line);
        line
    });
    (row, second)
}

/// The button that turns something off and on, marked as it is.
fn make_mark(world: &mut World, font: FontId, on: bool) -> Entity {
    make_button(world, font, if on { "●" } else { "○" }, LABEL)
}

/// A small button with `sign` on it.
fn make_button(world: &mut World, font: FontId, sign: &str, colour: [f32; 4]) -> Entity {
    let node = world.spawn_bundle(button(
        Layout {
            width: Val::Px(BUTTON),
            height: Val::Px(BUTTON),
            ..Default::default()
        },
        CLEAR,
    ));
    world.add_component(node, label(sign, font, TextAnchor::Center, colour));
    node
}

/// A button for each of `signs`, at the end of `row`.
fn add_buttons<const N: usize>(
    world: &mut World,
    font: FontId,
    row: Entity,
    signs: [&str; N],
) -> [Entity; N] {
    signs.map(|sign| {
        let node = make_button(world, font, sign, QUIET);
        world.add_child(row, node);
        node
    })
}

fn make_part_row(world: &mut World, font: FontId, part: &Part, amiss: Option<&str>) -> Row {
    let of = match part.of.is_all() {
        true => "everything",
        false => part.of.text(),
    };
    let how = match part.role {
        Role::Drawn(style, colouring) => format!("{}, {}", style.name(), colouring.name()),
        Role::Hidden => "hidden".into(),
        Role::Site => "nothing but this, in the cartoon".into(),
        Role::Named(naming) => naming.name().into(),
        role @ (Role::Joined(..)
        | Role::Pockets
        | Role::Paired
        | Role::Polyhedra
        | Role::Vibration(_)) => role.text(),
    };
    let second = match amiss {
        Some(amiss) => (amiss, WRONG),
        None => (how.as_str(), QUIET),
    };
    let first = (of, if part.on { LABEL } else { QUIET });
    let on = make_mark(world, font, part.on);
    let (row, _) = make_row(world, font, Some(on), [first, second]);
    let [up, down, remove] = add_buttons(world, font, row, ["↑", "↓", "×"]);
    Row {
        row,
        on,
        up,
        down,
        remove,
    }
}
