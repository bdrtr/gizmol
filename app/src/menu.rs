//! The bar along the top: a menu for each kind of thing the viewer does, listing it with its key
//! ([`controls::menus`]), a field for an identifier — the first thing someone who has never
//! seen gizmol can do, and everything else within reach of the mouse — and one for a selection,
//! which shows what is selected.

use gizmo::core::HierarchyExt;
use gizmo::prelude::*;
use gizmo::renderer::components::{Text, TextAnchor};
use gizmo::renderer::text::FontId;
use gizmo::ui::{
    AlignItems, BackgroundColor, ButtonBundle, Clicked, Display, FlexDirection, Interaction, Node,
    NodeBundle, PositionType, Style as Layout, TextInput, UiRect, Val, ZIndex,
};

use crate::controls::{self, Action};
use crate::draw::translucent;
use crate::fetch::Entry;

/// The bar's height, pixels: what else is at the top of the window starts below it.
pub const HEIGHT: f32 = 30.0;
/// The text's size, pixels.
const TEXT_PX: f32 = 15.0;
/// A title's width: this, and this for each of its characters.
const TITLE: (f32, f32) = (20.0, 8.5);
/// An open menu's width and an item's height, pixels.
const WIDTH: f32 = 330.0;
const ITEM: f32 = 26.0;
/// The room before an item, for the mark of what is on.
const INDENT: f32 = 24.0;
/// The identifier field's width, pixels; the selection's has the rest of the bar.
const FIELD: f32 = 210.0;
/// The layer the open menu is on: over the sequence panel and the picked atoms' numbers.
const LAYER: i32 = 10;

// Colours, sRGB with an alpha.
const BAR: [f32; 4] = [0.08, 0.09, 0.12, 0.94];
const MENU: [f32; 4] = [0.12, 0.13, 0.17, 1.0];
const CLEAR: [f32; 4] = [0.0; 4];
const LIT: [f32; 4] = [0.32, 0.38, 0.5, 1.0];
const TYPED: [f32; 4] = [0.2, 0.22, 0.27, 1.0];
const LABEL: [f32; 4] = [0.94, 0.95, 0.97, 1.0];
const QUIET: [f32; 4] = [0.62, 0.66, 0.74, 1.0];

/// What the fields say while they are empty.
const IDENTIFIER: &str = "PDB or UniProt identifier";
const SELECTION: &str = "select: chain A and 40-60, ligand, within 5 of HEM…";

/// The bar: its nodes, and which menu is open.
pub struct Bar {
    root: Entity,
    menus: Vec<Dropped>,
    /// Where an identifier is typed.
    identifier: Entity,
    /// Where a selection is.
    selection: Entity,
    /// The menu open, if one is.
    open: Option<usize>,
    /// Whether a field had the keyboard in the last frame.
    typing: bool,
    /// Whether the last is for this trajectory: it has several frames.
    frames: bool,
}

/// A menu's nodes.
struct Dropped {
    title: Entity,
    list: Entity,
    items: Vec<Item>,
}

struct Item {
    action: Action,
    row: Entity,
    /// Where what is on is marked.
    mark: Entity,
}

/// Something asked of the bar in a frame.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Asked {
    /// An item clicked.
    Do(Action),
    /// An identifier typed, and Enter.
    Fetch(Entry),
    /// Something typed that is none, and Enter.
    Unknown(String),
    /// A selection typed, and Enter; nothing, for what is selected to be let go.
    Select(String),
}

/// Text in a node.
fn label(text: &str, font: FontId, anchor: TextAnchor, colour: [f32; 4]) -> Text {
    Text::screen(text, font, TEXT_PX, Vec2::ZERO)
        .with_anchor(anchor)
        .with_color(translucent(colour))
}

/// A box that only holds others, or a text.
fn plain(style: Layout, colour: [f32; 4]) -> NodeBundle {
    NodeBundle {
        style,
        background_color: BackgroundColor(translucent(colour)),
        ..Default::default()
    }
}

fn button(style: Layout, colour: [f32; 4]) -> ButtonBundle {
    ButtonBundle {
        style,
        background_color: BackgroundColor(translucent(colour)),
        ..Default::default()
    }
}

/// Makes the bar, its menus closed.
pub fn setup(world: &mut World, font: FontId) {
    let root = world.spawn_bundle(plain(
        Layout {
            position_type: PositionType::Absolute,
            inset: UiRect {
                left: Val::Px(0.0),
                right: Val::Px(0.0),
                top: Val::Px(0.0),
                bottom: Val::Auto,
            },
            height: Val::Px(HEIGHT),
            align_items: Some(AlignItems::Center),
            padding: UiRect {
                left: Val::Px(6.0),
                right: Val::Px(6.0),
                ..UiRect::ZERO
            },
            ..Default::default()
        },
        BAR,
    ));
    let mut menus = Vec::new();
    let mut left = 6.0;
    for menu in controls::menus() {
        let width = TITLE.0 + TITLE.1 * menu.title.chars().count() as f32;
        let sized = Layout {
            width: Val::Px(width),
            height: Val::Px(HEIGHT - 4.0),
            ..Default::default()
        };
        let title = world.spawn_bundle(button(sized, CLEAR));
        world.add_component(title, label(menu.title, font, TextAnchor::Center, LABEL));
        world.add_child(root, title);
        menus.push(drop_list(world, font, title, left, menu.actions));
        left += width;
    }
    let mut field = |width: Val, grow: f32, placeholder: &str, longest: usize| {
        let layout = Layout {
            width,
            flex_grow: grow,
            height: Val::Px(HEIGHT - 8.0),
            margin: UiRect {
                left: Val::Px(14.0),
                ..UiRect::ZERO
            },
            padding: UiRect {
                left: Val::Px(8.0),
                right: Val::Px(8.0),
                ..UiRect::ZERO
            },
            ..Default::default()
        };
        let field = world.spawn_bundle(button(layout, TYPED));
        world.add_component(
            field,
            label(placeholder, font, TextAnchor::CenterLeft, QUIET),
        );
        world.add_component(field, TextInput::new(longest));
        world.add_child(root, field);
        field
    };
    // As long as the longest there is: `AF-A0A024R161-F1`.
    let identifier = field(Val::Px(FIELD), 0.0, IDENTIFIER, 16);
    let selection = field(Val::Px(0.0), 1.0, SELECTION, 0);
    world.insert_resource(Bar {
        root,
        menus,
        identifier,
        selection,
        open: None,
        typing: false,
        frames: false,
    });
}

/// The list under `title`, `left` pixels from the window's edge: closed.
fn drop_list(
    world: &mut World,
    font: FontId,
    title: Entity,
    left: f32,
    actions: Vec<Action>,
) -> Dropped {
    let list = world.spawn_bundle(plain(
        Layout {
            display: Display::None,
            position_type: PositionType::Absolute,
            inset: UiRect {
                left: Val::Px(left),
                top: Val::Px(HEIGHT),
                right: Val::Auto,
                bottom: Val::Auto,
            },
            width: Val::Px(WIDTH),
            flex_direction: FlexDirection::Column,
            padding: UiRect::all(Val::Px(4.0)),
            ..Default::default()
        },
        MENU,
    ));
    world.add_component(list, ZIndex(LAYER));
    let items = actions.into_iter().map(|action| {
        let row = world.spawn_bundle(button(
            Layout {
                height: Val::Px(ITEM),
                align_items: Some(AlignItems::Center),
                ..Default::default()
            },
            CLEAR,
        ));
        let mut part = |width: Val, grow: f32, text: &str, anchor, colour| {
            let part = world.spawn_bundle(plain(
                Layout {
                    width,
                    height: Val::Px(ITEM),
                    flex_grow: grow,
                    ..Default::default()
                },
                CLEAR,
            ));
            world.add_component(part, label(text, font, anchor, colour));
            world.add_child(row, part);
            part
        };
        let mark = part(Val::Px(INDENT), 0.0, "", TextAnchor::Center, LABEL);
        part(
            Val::Auto,
            1.0,
            &action.label(),
            TextAnchor::CenterLeft,
            LABEL,
        );
        let key = action.key().unwrap_or("");
        part(Val::Px(54.0), 0.0, key, TextAnchor::Center, QUIET);
        world.add_child(list, row);
        Item { action, row, mark }
    });
    let items = items.collect();
    Dropped { title, list, items }
}

/// Whether window point `at` (pixels) is on the bar or the open menu: a press there is theirs.
pub fn covers(world: &World, at: (f32, f32)) -> bool {
    let Some(bar) = world.get_resource::<Bar>() else {
        return false;
    };
    let open = bar.open.map(|k| bar.menus[k].list);
    let nodes = world.query::<&Node>();
    [Some(bar.root), open].into_iter().flatten().any(|node| {
        nodes.get(node).is_some_and(|n| {
            let (min, max) = (n.position, n.position + n.size);
            at.0 >= min.x && at.0 < max.x && at.1 >= min.y && at.1 < max.y
        })
    })
}

/// Whether an identifier or a selection is being typed: the keys are the field's then.
pub fn is_typing(world: &World) -> bool {
    let Some(bar) = world.get_resource::<Bar>() else {
        return false;
    };
    // Enter and Escape take a field's focus away in the frame they are pressed in, and are its.
    bar.typing || bar.has_keyboard(world)
}

/// Whether a menu is open.
pub fn is_open(world: &World) -> bool {
    world
        .get_resource::<Bar>()
        .is_some_and(|b| b.open.is_some())
}

/// Closes the open menu, if one is.
pub fn close(world: &mut World) {
    if let Some(mut bar) = world.get_resource_mut::<Bar>() {
        bar.open = None;
    }
}

/// Goes to the field (F): what is typed next is an identifier.
pub fn type_identifier(world: &mut World) {
    let field = world.get_resource::<Bar>().map(|b| b.identifier);
    type_into(world, field, Some(String::new()));
}

/// Goes to the field for a selection (W): what is selected is there to change; or `text`, which
/// was typed there and was none.
pub fn type_selection(world: &mut World, text: Option<String>) {
    let field = world.get_resource::<Bar>().map(|b| b.selection);
    type_into(world, field, text);
}

/// Gives `field` the keyboard, and `text` if there is some to put in it.
fn type_into(world: &mut World, field: Option<Entity>, text: Option<String>) {
    let mut fields = world.query_mut::<&mut TextInput>();
    if let Some(mut field) = field.and_then(|f| fields.get_mut(f)) {
        if let Some(text) = text {
            field.value = text;
        }
        field.set_focused(true);
    }
}

/// What the field for a selection says, for the self-test to read.
pub fn selection_shown(world: &World) -> Option<String> {
    let field = world.get_resource::<Bar>()?.selection;
    Some(world.query::<&TextInput>().get(field)?.value.clone())
}

/// The nodes, for the self-test to click: a menu's title, and an action's row.
pub fn title_node(world: &World, title: &str) -> Option<Entity> {
    let at = controls::menus().iter().position(|m| m.title == title)?;
    Some(world.get_resource::<Bar>()?.menus[at].title)
}

/// See [`title_node`].
pub fn item_node(world: &World, action: Action) -> Option<Entity> {
    let bar = world.get_resource::<Bar>()?;
    let mut items = bar.menus.iter().flat_map(|m| &m.items);
    items.find(|i| i.action == action).map(|i| i.row)
}

/// One frame: what was asked of the bar, and its nodes brought up to what is open, what the
/// pointer is over, what is `selected` and what `is_on`; `frames`, whether there are several to
/// step through.
pub fn update(
    world: &mut World,
    frames: bool,
    selected: &str,
    is_on: impl Fn(Action) -> bool,
) -> Option<Asked> {
    let mut bar = world.remove_resource::<Bar>()?;
    let asked = bar.take_clicks(world).or_else(|| bar.take_typed(world));
    bar.frames = frames;
    bar.typing = bar.has_keyboard(world);
    bar.show(world, is_on);
    let mut fields = world.query_mut::<&mut TextInput>();
    let idle = |f: &TextInput| !f.is_focused() && f.value != selected;
    if let Some(mut field) = fields.get_mut(bar.selection).filter(|f| idle(f)) {
        field.value = selected.into();
    }
    drop(fields);
    let fields = world.query::<&TextInput>();
    let written = [bar.identifier, bar.selection].map(|field| {
        let empty = fields.get(field).is_none_or(|f| f.value.is_empty());
        (field, if empty { QUIET } else { LABEL })
    });
    drop(fields);
    let mut texts = world.query_mut::<&mut Text>();
    for (field, colour) in written {
        if let Some(mut text) = texts.get_mut(field) {
            text.color = translucent(colour);
        }
    }
    drop(texts);
    world.insert_resource(bar);
    asked
}

impl Bar {
    fn has_keyboard(&self, world: &World) -> bool {
        let fields = world.query::<&TextInput>();
        let focused = |field| fields.get(field).is_some_and(|f| f.is_focused());
        focused(self.identifier) || focused(self.selection)
    }

    fn take_clicks(&mut self, world: &World) -> Option<Asked> {
        let clicks = world.query::<&Clicked>();
        let clicked = |node: Entity| clicks.get(node).is_some_and(|c| c.0);
        let states = world.query::<&Interaction>();
        let over = |node: Entity| states.get(node).is_some_and(|s| *s != Interaction::None);
        if let Some(k) = self.menus.iter().position(|m| clicked(m.title)) {
            self.open = (self.open != Some(k)).then_some(k);
            return None;
        }
        // With one open, the pointer passing over another's title opens that.
        if self.open.is_some() {
            if let Some(k) = self.menus.iter().position(|m| over(m.title)) {
                self.open = Some(k);
            }
        }
        let open = &self.menus[self.open?];
        let item = open.items.iter().find(|i| clicked(i.row))?;
        self.open = None;
        Some(Asked::Do(item.action))
    }

    fn take_typed(&mut self, world: &mut World) -> Option<Asked> {
        let mut fields = world.query_mut::<&mut TextInput>();
        if let Some(field) = fields.get_mut(self.selection).filter(|f| f.is_submitted()) {
            return Some(Asked::Select(field.value.trim().into()));
        }
        let mut field = fields.get_mut(self.identifier)?;
        if !field.is_submitted() || field.value.trim().is_empty() {
            return None;
        }
        let typed = std::mem::take(&mut field.value);
        Some(match Entry::parse(&typed) {
            Some(entry) => Asked::Fetch(entry),
            None => Asked::Unknown(typed),
        })
    }

    fn show(&self, world: &mut World, is_on: impl Fn(Action) -> bool) {
        let states = world.query::<&Interaction>();
        let over = |node: Entity| states.get(node).is_some_and(|s| *s != Interaction::None);
        let mut fills = Vec::new();
        let mut marks = Vec::new();
        for (k, menu) in self.menus.iter().enumerate() {
            let lit = self.open == Some(k) || over(menu.title);
            fills.push((menu.title, if lit { LIT } else { CLEAR }));
            for item in &menu.items {
                fills.push((item.row, if over(item.row) { LIT } else { CLEAR }));
                marks.push((item.mark, if is_on(item.action) { "✓" } else { "" }));
            }
        }
        drop(states);
        {
            let mut colours = world.query_mut::<&mut BackgroundColor>();
            for (node, colour) in fills {
                if let Some(mut fill) = colours.get_mut(node) {
                    fill.0 = translucent(colour);
                }
            }
        }
        {
            let mut texts = world.query_mut::<&mut Text>();
            for (node, mark) in marks {
                if let Some(mut text) = texts.get_mut(node).filter(|t| t.content != mark) {
                    text.content = mark.into();
                }
            }
        }
        let mut layouts = world.query_mut::<&mut Layout>();
        let mut display = |node: Entity, shown: bool| {
            let display = if shown { Display::Flex } else { Display::None };
            if let Some(mut layout) = layouts.get_mut(node).filter(|l| l.display != display) {
                layout.display = display;
            }
        };
        for (k, menu) in self.menus.iter().enumerate() {
            let there = self.frames || k + 1 < self.menus.len();
            display(menu.title, there);
            display(menu.list, there && self.open == Some(k));
        }
    }
}
