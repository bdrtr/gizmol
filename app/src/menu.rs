//! The bar along the top: a menu for each kind of thing the viewer does, listing it with its key
//! ([`controls::menus`]), a field for an identifier — the first thing someone who has never
//! seen gizmol can do, and everything else within reach of the mouse — and one for a selection,
//! which shows what is selected.

use gizmo::core::input::Input;
use gizmo::core::HierarchyExt;
use gizmo::prelude::*;
use gizmo::renderer::components::{Text, TextAnchor};
use gizmo::renderer::text::FontId;
use gizmo::ui::{
    AlignItems, Clicked, ClipContent, Display, FlexDirection, FlexWrap, Interaction, PositionType,
    Scroll, Style as Layout, TextInput, UiRect, Val, ZIndex,
};

use crate::controls::{self, Action};
use crate::draw::translucent;
use crate::fetch::Entry;
use crate::widgets::{self, button, label, plain, CLEAR, LABEL, LIT, QUIET};

/// The height of a line of the bar, pixels: of more than one where the window has no room for all that
/// is on it.
const HEIGHT: f32 = 30.0;
/// A title's width: this, and this for each of its characters.
const TITLE: (f32, f32) = (20.0, 8.5);
/// An open menu's width and an item's height, pixels.
const WIDTH: f32 = 330.0;
const ITEM: f32 = 26.0;
/// The room before an item, for the mark of what is on.
const INDENT: f32 = 24.0;
/// The identifier field's width, pixels; the selection's has the rest of its line, and at least this.
const FIELD: f32 = 210.0;
const LEAST: f32 = 220.0;
/// The layer the open menu is on: over the sequence panel and the picked atoms' numbers.
const LAYER: i32 = 10;

// Colours, sRGB with an alpha.
const BAR: [f32; 4] = [0.08, 0.09, 0.12, 0.94];
const MENU: [f32; 4] = [0.12, 0.13, 0.17, 1.0];
const TYPED: [f32; 4] = [0.2, 0.22, 0.27, 1.0];

/// What the fields say while they are empty.
const IDENTIFIER: &str = "PDB or UniProt identifier";
const PAPER: &str = "85 x 60 mm 300 dpi; nothing: as the window";
const COLOUR: &str = "a colour: orange, dark green, #ff8c00…";
const SELECTION: &str = "select: chain A and 40-60, ligand, within 5 of HEM…";

/// The bar: its nodes, and which menu is open.
pub struct Bar {
    root: Entity,
    menus: Vec<Dropped>,
    /// Where an identifier is typed.
    identifier: Entity,
    /// Where a picture's size on paper is, while it is.
    paper: Entity,
    /// Where a colour of one's own is, while it is.
    colour: Entity,
    /// Where a selection is.
    selection: Entity,
    /// The menu open, if one is.
    open: Option<usize>,
    /// Which of its items the pointer or the keys are at.
    at: Option<usize>,
    /// Whether the keys have just gone to that, and it is to be brought into view.
    reveal: bool,
    /// The menu and the item the pointer was over in the last frame: what the keys have gone to stays,
    /// until it is over something else.
    over: [Option<usize>; 2],
    /// Whether a field had the keyboard in the last frame.
    typing: bool,
}

/// A menu's nodes.
struct Dropped {
    title: Entity,
    list: Entity,
    items: Vec<Item>,
    /// Whether there is what it is for.
    there: bool,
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
    /// Identifiers typed, and Enter; after a `+`, for what is shown to stay beside them.
    Fetch { entries: Vec<Entry>, beside: bool },
    /// Something typed that is none, and Enter.
    Unknown(String),
    /// A picture's size typed, and Enter; nothing, for it to be as the window.
    Paper(String),
    /// A colour typed, and Enter; nothing, for what there is to stay.
    Colour(String),
    /// A selection typed, and Enter; nothing, for what is selected to be let go.
    Select(String),
}

/// What a key is to the menus.
pub enum Key {
    /// None of theirs.
    Free,
    /// Theirs alone.
    Taken,
    /// It does the item it was at.
    Does(Action),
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
            flex_wrap: FlexWrap::Wrap,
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
    for menu in controls::menus() {
        let width = TITLE.0 + TITLE.1 * menu.title.chars().count() as f32;
        let sized = Layout {
            width: Val::Px(width),
            height: Val::Px(HEIGHT - 4.0),
            margin: UiRect {
                top: Val::Px(2.0),
                bottom: Val::Px(2.0),
                ..UiRect::ZERO
            },
            flex_shrink: 0.0,
            ..Default::default()
        };
        let title = world.spawn_bundle(button(sized, CLEAR));
        world.add_component(title, label(menu.title, font, TextAnchor::Center, LABEL));
        world.add_child(root, title);
        menus.push(drop_list(world, font, title, menu.actions));
    }
    let mut field = |least: f32, grow: f32, placeholder: &str, longest: usize| {
        let layout = Layout {
            width: Val::Px(least),
            flex_grow: grow,
            height: Val::Px(HEIGHT - 8.0),
            margin: UiRect {
                left: Val::Px(14.0),
                top: Val::Px(4.0),
                bottom: Val::Px(4.0),
                right: Val::Px(0.0),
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
    let identifier = field(FIELD, 0.0, IDENTIFIER, 0);
    let paper = field(LEAST, 1.0, PAPER, 0);
    let colour = field(LEAST, 1.0, COLOUR, 0);
    let selection = field(LEAST, 1.0, SELECTION, 0);
    widgets::display(world, paper, false);
    widgets::display(world, colour, false);
    world.insert_resource(Bar {
        root,
        menus,
        identifier,
        paper,
        colour,
        selection,
        open: None,
        at: None,
        reveal: false,
        over: [None; 2],
        typing: false,
    });
}

/// The list of `title`, closed.
fn drop_list(world: &mut World, font: FontId, title: Entity, actions: Vec<Action>) -> Dropped {
    let list = world.spawn_bundle(plain(
        Layout {
            display: Display::None,
            position_type: PositionType::Absolute,
            width: Val::Px(WIDTH),
            flex_direction: FlexDirection::Column,
            padding: UiRect::all(Val::Px(4.0)),
            ..Default::default()
        },
        MENU,
    ));
    world.add_component(list, ZIndex(LAYER));
    // Where the window has no room for all of it.
    world.add_component(list, ClipContent);
    world.add_component(list, Scroll::default());
    let items = actions.into_iter().map(|action| {
        let row = world.spawn_bundle(button(
            Layout {
                height: Val::Px(ITEM),
                flex_shrink: 0.0,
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
    Dropped {
        title,
        list,
        items,
        there: true,
    }
}

/// Whether window point `at` (pixels) is on the bar or the open menu: a press there is theirs.
pub fn covers(world: &World, at: (f32, f32)) -> bool {
    let Some(bar) = world.get_resource::<Bar>() else {
        return false;
    };
    let open = bar.open.map(|k| bar.menus[k].list);
    let mut nodes = [Some(bar.root), open].into_iter().flatten();
    nodes.any(|node| widgets::covers(world, node, at))
}

/// Whether an identifier or a selection is being typed: the keys are the field's then.
pub fn is_typing(world: &World) -> bool {
    let Some(bar) = world.get_resource::<Bar>() else {
        return false;
    };
    // Enter and Escape take a field's focus away in the frame they are pressed in, and are its.
    bar.typing || bar.has_keyboard(world)
}

/// Whether there are menus: not in a picture.
pub fn is_there(world: &World) -> bool {
    world.get_resource::<Bar>().is_some()
}

/// How high the bar is, pixels: what else is at the top of the window starts below it.
pub fn height(world: &World) -> f32 {
    let root = world.get_resource::<Bar>().map(|bar| bar.root);
    let laid_out = root.map(|root| widgets::height(world, root));
    laid_out.filter(|&high| high > 0.0).unwrap_or(HEIGHT)
}

/// What the keys pressed do among the menus: F10 opens them and closes them; the arrows go to the items
/// of the one open, and to the menus beside it; and Enter does the item gone to.
pub fn steer(world: &mut World, input: &Input) -> Key {
    let Some(mut bar) = world.get_resource_mut::<Bar>() else {
        return Key::Free;
    };
    let keys = [
        KeyCode::F10,
        KeyCode::ArrowLeft,
        KeyCode::ArrowRight,
        KeyCode::ArrowUp,
        KeyCode::ArrowDown,
        KeyCode::Enter,
    ];
    let pressed = |key: &KeyCode| input.is_key_just_pressed(*key as u32);
    let Some(key) = keys.into_iter().find(pressed) else {
        return Key::Free;
    };
    let Some(open) = bar.open else {
        if key != KeyCode::F10 {
            return Key::Free;
        }
        (bar.open, bar.at, bar.reveal) = (Some(0), Some(0), true);
        return Key::Taken;
    };
    let count = bar.menus.len();
    let beside = |by: usize| {
        let mut menus = (1..count).map(|k| (open + by * k) % count);
        menus.find(|&k| bar.menus[k].there).unwrap_or(open)
    };
    let items = bar.menus[open].items.len();
    let (open, at) = match key {
        KeyCode::ArrowLeft => (Some(beside(count - 1)), Some(0)),
        KeyCode::ArrowRight => (Some(beside(1)), Some(0)),
        KeyCode::ArrowDown => (Some(open), Some(bar.at.map_or(0, |at| (at + 1) % items))),
        KeyCode::ArrowUp => {
            let before = bar.at.map_or(items - 1, |at| (at + items - 1) % items);
            (Some(open), Some(before))
        }
        KeyCode::Enter => {
            let chosen = bar.at.map(|at| bar.menus[open].items[at].action);
            bar.open = None;
            return chosen.map_or(Key::Taken, Key::Does);
        }
        _ => (None, None),
    };
    (bar.open, bar.at, bar.reveal) = (open, at, true);
    Key::Taken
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

/// Goes to the field (F): what is typed next is an identifier, of what is to be shown `beside` the
/// rest or in its place.
pub fn type_identifier(world: &mut World, beside: bool) {
    let field = world.get_resource::<Bar>().map(|b| b.identifier);
    type_into(world, field, Some(if beside { "+ " } else { "" }.into()));
}

/// Goes to the field for a picture's size on paper, `now` what it has, and shows it.
pub fn type_paper(world: &mut World, now: String) {
    let field = world.get_resource::<Bar>().map(|b| b.paper);
    type_where_hidden(world, field, now);
}

/// Goes to the field for a colour of one's own, `now` what there is, and shows it.
pub fn type_colour(world: &mut World, now: String) {
    let field = world.get_resource::<Bar>().map(|b| b.colour);
    type_where_hidden(world, field, now);
}

/// Goes to a `field` that is shown while it is typed in alone.
fn type_where_hidden(world: &mut World, field: Option<Entity>, now: String) {
    if let Some(field) = field {
        widgets::display(world, field, true);
        type_into(world, Some(field), Some(now));
    }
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
/// pointer is over, what is `selected` and what `is_on`. A menu is there if its first action
/// `is_for` what is shown.
pub fn update(
    world: &mut World,
    is_for: impl Fn(Action) -> bool,
    selected: &str,
    is_on: impl Fn(Action) -> bool,
) -> Option<Asked> {
    let mut bar = world.remove_resource::<Bar>()?;
    let asked = bar.take_clicks(world).or_else(|| bar.take_typed(world));
    for menu in &mut bar.menus {
        menu.there = menu.items.first().is_some_and(|i| is_for(i.action));
    }
    bar.typing = bar.has_keyboard(world);
    bar.show(world, is_on);
    // (one of the three, for the line to have room)
    let others = [bar.paper, bar.colour].map(|field| (field, bar.is_typed(world, field)));
    for (field, is_typed) in others {
        widgets::display(world, field, is_typed);
    }
    let is_free = others.iter().all(|(_, is_typed)| !is_typed);
    widgets::display(world, bar.selection, is_free);
    let mut fields = world.query_mut::<&mut TextInput>();
    let idle = |f: &TextInput| !f.is_focused() && f.value != selected;
    if let Some(mut field) = fields.get_mut(bar.selection).filter(|f| idle(f)) {
        field.value = selected.into();
    }
    drop(fields);
    let fields = world.query::<&TextInput>();
    let written = bar.fields().map(|field| {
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

/// What was typed as identifiers: `4hhb`, `4hhb 1hho`, `+ 1hho`.
fn read_identifiers(typed: &str) -> Asked {
    let typed = typed.trim();
    let (beside, named) = match typed.strip_prefix('+') {
        Some(named) => (true, named),
        None => (false, typed),
    };
    let mut entries = Vec::new();
    for word in named.split([' ', ',', '+']).filter(|w| !w.is_empty()) {
        match Entry::parse(word) {
            Some(entry) => entries.push(entry),
            None => return Asked::Unknown(word.into()),
        }
    }
    match entries.is_empty() {
        true => Asked::Unknown(typed.into()),
        false => Asked::Fetch { entries, beside },
    }
}

impl Bar {
    /// Every field it has.
    fn fields(&self) -> [Entity; 4] {
        [self.identifier, self.paper, self.colour, self.selection]
    }

    fn has_keyboard(&self, world: &World) -> bool {
        let mut fields = self.fields().into_iter();
        fields.any(|field| self.is_typed(world, field))
    }

    /// Whether `field` has it.
    fn is_typed(&self, world: &World, field: Entity) -> bool {
        let fields = world.query::<&TextInput>();
        fields.get(field).is_some_and(|f| f.is_focused())
    }

    fn take_clicks(&mut self, world: &World) -> Option<Asked> {
        let clicks = world.query::<&Clicked>();
        let clicked = |node: Entity| clicks.get(node).is_some_and(|c| c.0);
        let states = world.query::<&Interaction>();
        let over = |node: Entity| states.get(node).is_some_and(|s| *s != Interaction::None);
        if let Some(k) = self.menus.iter().position(|m| clicked(m.title)) {
            (self.open, self.at) = ((self.open != Some(k)).then_some(k), None);
            return None;
        }
        // With one open, the pointer passing over another's title opens that.
        let now = self.menus.iter().position(|m| over(m.title));
        if now != self.over[0] {
            self.over[0] = now;
            if self.open.is_some() && now.is_some() && now != self.open {
                (self.open, self.at) = (now, None);
            }
        }
        let open = &self.menus[self.open?];
        let now = open.items.iter().position(|i| over(i.row));
        if now != self.over[1] {
            (self.over[1], self.at) = (now, now);
        }
        let item = open.items.iter().find(|i| clicked(i.row))?;
        self.open = None;
        Some(Asked::Do(item.action))
    }

    fn take_typed(&mut self, world: &mut World) -> Option<Asked> {
        let mut fields = world.query_mut::<&mut TextInput>();
        if let Some(field) = fields.get_mut(self.selection).filter(|f| f.is_submitted()) {
            return Some(Asked::Select(field.value.trim().into()));
        }
        if let Some(field) = fields.get_mut(self.paper).filter(|f| f.is_submitted()) {
            return Some(Asked::Paper(field.value.trim().into()));
        }
        if let Some(field) = fields.get_mut(self.colour).filter(|f| f.is_submitted()) {
            return Some(Asked::Colour(field.value.trim().into()));
        }
        let mut field = fields.get_mut(self.identifier)?;
        if !field.is_submitted() || field.value.trim().is_empty() {
            return None;
        }
        let typed = std::mem::take(&mut field.value);
        Some(read_identifiers(&typed))
    }

    fn show(&mut self, world: &mut World, is_on: impl Fn(Action) -> bool) {
        let [_, high] = widgets::window(world);
        for (k, menu) in self.menus.iter().enumerate() {
            let lit = self.open == Some(k) || widgets::is_over(world, menu.title);
            widgets::fill(world, menu.title, if lit { LIT } else { CLEAR });
            for (row, item) in menu.items.iter().enumerate() {
                let lit = self.open == Some(k) && self.at == Some(row);
                widgets::fill(world, item.row, if lit { LIT } else { CLEAR });
                let mark = if is_on(item.action) { "✓" } else { "" };
                let mut texts = world.query_mut::<&mut Text>();
                let text = texts.get_mut(item.mark);
                if let Some(mut text) = text.filter(|t| t.content != mark) {
                    text.content = mark.into();
                }
            }
            let open = menu.there && self.open == Some(k);
            widgets::display(world, menu.title, menu.there);
            widgets::display(world, menu.list, open);
            // Under its title, wherever on the bar that is, and no longer than the window has room for.
            let Some((corner, size)) = widgets::place(world, menu.title) else {
                continue;
            };
            let [left, top] = [corner.x, corner.y + size.y + 2.0];
            let inset = UiRect {
                left: Val::Px(left),
                top: Val::Px(top),
                right: Val::Auto,
                bottom: Val::Auto,
            };
            let tallest = Val::Px((high - top).max(ITEM));
            let mut layouts = world.query_mut::<&mut Layout>();
            let list = layouts.get_mut(menu.list);
            let is_there = |l: &Layout| (l.inset, l.max_height) == (inset, tallest);
            if let Some(mut list) = list.filter(|l| !is_there(l)) {
                (list.inset, list.max_height) = (inset, tallest);
            }
        }
        if let Some(menu) = self.open.map(|k| &self.menus[k]).filter(|_| self.reveal) {
            let item = self.at.map(|at| &menu.items[at].row);
            self.reveal = !widgets::reveal(world, menu.list, item);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn several_identifiers_are_read_and_a_plus_keeps_what_is_shown() {
        let read = |typed: &str| match read_identifiers(typed) {
            Asked::Fetch { entries, beside } => (entries.len(), beside),
            Asked::Unknown(word) => panic!("{typed}: {word}"),
            _ => unreachable!("it is neither"),
        };
        assert_eq!(read("4hhb"), (1, false));
        assert_eq!(read(" 4hhb 1hho,P69905 "), (3, false));
        assert_eq!(read("+ 1hho"), (1, true));
        assert_eq!(read("+1hho + 2hhb"), (2, true));
        for (typed, unknown) in [("4hhb hemoglobin", "hemoglobin"), ("+ ", "+")] {
            let asked = read_identifiers(typed);
            assert!(matches!(asked, Asked::Unknown(word) if word == unknown));
        }
    }
}
