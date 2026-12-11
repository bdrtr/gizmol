//! The command line in the window (Enter): a field along the foot, over the panels there, for
//! [commands](crate::command) to be typed into, and over it what was typed and what came of that. ↑ and
//! ↓ go through the lines typed before, and Escape closes it.
//!
//! What is typed is a line of the view's script like any other; what came of it, and of the lines of
//! scripts run meanwhile, is in the view's [`Log`].

use gizmo::core::input::Input;
use gizmo::core::HierarchyExt;
use gizmo::prelude::*;
use gizmo::renderer::components::{Text, TextAnchor};
use gizmo::renderer::text::FontId;
use gizmo::ui::{
    ClipContent, Display, FlexDirection, Node, PositionType, Scroll, Style as Layout, TextInput,
    UiRect, Val,
};

use crate::command::Command;
use crate::script::{Outcome, Said};
use crate::view::View;
use crate::widgets::{self, button, label, plain, CLEAR, LABEL, QUIET};
use crate::{plots, sequence, timeline};

/// How high the field is, and the room about what is in the panel, pixels.
const FIELD: f32 = 26.0;
const PADDING: f32 = 10.0;
/// What the scrollbar takes of the width, pixels.
const BAR: f32 = 12.0;
/// The most of the window's height that what was said takes; the rest is scrolled to.
const TALLEST: f32 = 0.35;
/// How many things said are kept, and how many lines of one are shown: a table of a hundred thousand
/// atoms is for a file.
const KEPT: usize = 200;
const LINES: usize = 200;

const PLACEHOLDER: &str = "a command";
/// What stands over the first line typed.
const HINT: &str =
    "help: the commands there are · \u{2191} and \u{2193}: what was typed before · Esc: close";

const PANEL: [f32; 4] = [0.08, 0.09, 0.12, 0.92];
const TYPED: [f32; 4] = [0.16, 0.18, 0.23, 1.0];
/// Why a line was not done.
const WRONG: [f32; 4] = [1.0, 0.55, 0.45, 1.0];

/// Something in the panel.
#[derive(Clone, Debug, PartialEq)]
pub enum Entry {
    /// A line typed.
    Typed(String),
    /// What one had to say.
    Said(String),
    /// Why one was not done.
    Wrong(String),
}

/// What was typed, and what came of it and of the lines of scripts.
#[derive(Default)]
pub struct Log {
    entries: Vec<Entry>,
    /// How many there ever were: what the panel watches to show the new ones.
    count: usize,
}

impl Log {
    /// Takes in what came of a line.
    pub fn take_in(&mut self, outcome: &Outcome) {
        match outcome {
            Ok(Said::Nothing) => {}
            Ok(Said::Note(said) | Said::Answer(said)) => self.add(Entry::Said(said.clone())),
            Err(why) => self.add(Entry::Wrong(why.clone())),
        }
    }

    fn add(&mut self, entry: Entry) {
        self.entries.push(entry);
        self.count += 1;
        let over = self.entries.len().saturating_sub(KEPT);
        self.entries.drain(..over);
    }

    /// What there is, the last of it last.
    pub fn entries(&self) -> &[Entry] {
        &self.entries
    }

    /// The lines typed, each once where it was typed again and again, the last of them last.
    fn typed(&self) -> Vec<&str> {
        let typed = self.entries.iter().filter_map(|entry| match entry {
            Entry::Typed(line) => Some(line.as_str()),
            _ => None,
        });
        let mut typed: Vec<&str> = typed.collect();
        typed.dedup();
        typed
    }
}

/// The panel: its nodes, and what is done in it.
struct Panel {
    font: FontId,
    root: Entity,
    list: Entity,
    field: Entity,
    /// A text for each entry shown, and how many entries there were when they were made.
    rows: Vec<Entity>,
    made: usize,
    /// How wide a line of them can be before it goes on under itself.
    wide: Option<f32>,
    /// The last of them, if that is a line typed: what comes next came of it.
    asked: Option<Entity>,
    /// The row to be brought into view, with those after it, once it is laid out.
    reveal: Option<Entity>,
    is_shown: bool,
    /// Whether the field had the keyboard in the last frame.
    is_typing: bool,
    /// How many lines back from the last typed the one in the field is, and what was there before.
    back: usize,
    draft: String,
}

/// Makes the panel, closed.
pub fn setup(world: &mut World, font: FontId) {
    let root = world.spawn_bundle(plain(
        Layout {
            display: Display::None,
            position_type: PositionType::Absolute,
            inset: UiRect {
                left: Val::Px(0.0),
                right: Val::Px(0.0),
                top: Val::Auto,
                bottom: Val::Px(0.0),
            },
            flex_direction: FlexDirection::Column,
            row_gap: Val::Px(4.0),
            padding: UiRect {
                left: Val::Px(PADDING),
                right: Val::Px(PADDING),
                top: Val::Px(6.0),
                bottom: Val::Px(6.0),
            },
            ..Default::default()
        },
        PANEL,
    ));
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
    let hint = world.spawn_bundle(plain(Layout::default(), CLEAR));
    world.add_component(hint, label(HINT, font, TextAnchor::TopLeft, QUIET));
    world.add_child(list, hint);
    let field = world.spawn_bundle(button(
        Layout {
            height: Val::Px(FIELD),
            padding: UiRect {
                left: Val::Px(8.0),
                right: Val::Px(8.0),
                ..UiRect::ZERO
            },
            ..Default::default()
        },
        TYPED,
    ));
    let text = label(PLACEHOLDER, font, TextAnchor::CenterLeft, QUIET);
    world.add_component(field, text);
    world.add_component(field, TextInput::new(0));
    world.add_child(root, list);
    world.add_child(root, field);
    world.insert_resource(Panel {
        font,
        root,
        list,
        field,
        rows: Vec::new(),
        made: 0,
        wide: None,
        asked: None,
        reveal: None,
        is_shown: false,
        is_typing: false,
        back: 0,
        draft: String::new(),
    });
}

/// Shows the panel, and gives its field the keyboard.
pub fn open(world: &mut World) {
    let Some(mut panel) = world.get_resource_mut::<Panel>() else {
        return;
    };
    panel.is_shown = true;
    let field = panel.field;
    drop(panel);
    let mut fields = world.query_mut::<&mut TextInput>();
    if let Some(mut field) = fields.get_mut(field) {
        field.set_focused(true);
    }
}

/// Whether the panel is shown.
pub fn is_shown(world: &World) -> bool {
    world.get_resource::<Panel>().is_some_and(|p| p.is_shown)
}

/// Whether a command is being typed: the keys are the field's then.
pub fn is_typing(world: &World) -> bool {
    let Some(panel) = world.get_resource::<Panel>() else {
        return false;
    };
    // Enter and Escape take the focus away in the frame they are pressed in, and are the field's.
    let fields = world.query::<&TextInput>();
    panel.is_typing || fields.get(panel.field).is_some_and(|f| f.is_focused())
}

/// Whether window point `at` (pixels) is on the panel: a press there is the panel's.
pub fn covers(world: &World, at: (f32, f32)) -> bool {
    let root = world.get_resource::<Panel>().map(|p| p.root);
    root.is_some_and(|root| widgets::covers(world, root, at))
}

/// How high the panel is, pixels: nothing, while it is closed.
pub fn height(world: &World) -> f32 {
    let root = world.get_resource::<Panel>().map(|p| p.root);
    root.map_or(0.0, |root| widgets::height(world, root))
}

/// The field and the texts over it, for the self-test.
pub fn shown(world: &World) -> Option<(Entity, Vec<Entity>)> {
    let panel = world.get_resource::<Panel>()?;
    panel.is_shown.then(|| (panel.field, panel.rows.clone()))
}

/// One frame: what was typed done, and the panel brought up to what was said.
pub fn update(world: &mut World, view: &mut View, input: &Input) {
    let Some(mut panel) = world.remove_resource::<Panel>() else {
        return;
    };
    if panel.is_shown {
        panel.take_typed(world, view, input);
        panel.show(world, &view.log);
        let under = timeline::height(world) + sequence::height(world) + plots::height(world);
        widgets::raise(world, panel.root, under);
    }
    widgets::display(world, panel.root, panel.is_shown);
    world.insert_resource(panel);
}

impl Panel {
    fn take_typed(&mut self, world: &mut World, view: &mut View, input: &Input) {
        let mut fields = world.query_mut::<&mut TextInput>();
        let Some(mut field) = fields.get_mut(self.field) else {
            return;
        };
        let was_typing = std::mem::replace(&mut self.is_typing, field.is_focused());
        let pressed = |key: KeyCode| input.is_key_just_pressed(key as u32);
        if field.is_submitted() {
            let line = std::mem::take(&mut field.value).trim().to_string();
            (self.back, self.is_typing) = (0, true);
            // For the next.
            field.set_focused(true);
            if line.is_empty() {
                return;
            }
            // Standard input has an end only where something is piped into gizmol: waiting for it here
            // could take for ever.
            let from_input = matches!(Command::read(&line), Ok(Some(Command::Run(file))) if file.as_os_str() == "-");
            if !from_input {
                view.script.add(line.as_str());
            }
            view.log.add(Entry::Typed(line));
            if from_input {
                let why = "run -: only as `gizmol --run -`, where something is piped into it";
                view.log.add(Entry::Wrong(why.into()));
            }
        } else if was_typing && !field.is_focused() && pressed(KeyCode::Escape) {
            self.is_shown = false;
        } else if field.is_focused() {
            let typed = view.log.typed();
            let back = match () {
                () if pressed(KeyCode::ArrowUp) => (self.back + 1).min(typed.len()),
                () if pressed(KeyCode::ArrowDown) => self.back.saturating_sub(1),
                () => self.back,
            };
            if back == self.back {
                return;
            }
            if self.back == 0 {
                self.draft = field.value.clone();
            }
            self.back = back;
            field.value = match back {
                0 => std::mem::take(&mut self.draft),
                back => typed[typed.len() - back].into(),
            };
            let end = field.value.chars().count();
            field.set_caret(end);
        }
    }

    /// Writes what was said since the last time, and has that brought into view: from its beginning,
    /// where there is not the room for all of it.
    fn show(&mut self, world: &mut World, log: &Log) {
        let window = world.get_resource::<gizmo::core::window::WindowInfo>();
        let (wide, high) = window.map_or((1280.0, 800.0), |w| (w.width, w.height));
        let ink = {
            let fields = world.query::<&TextInput>();
            let empty = fields.get(self.field).is_none_or(|f| f.value.is_empty());
            crate::draw::translucent(if empty { QUIET } else { LABEL })
        };
        if let Some(mut text) = (world.query_mut::<&mut Text>()).get_mut(self.field) {
            text.color = ink;
        }
        let tallest = Val::Px((high * TALLEST).round());
        let mut layouts = world.query_mut::<&mut Layout>();
        if let Some(mut list) = (layouts.get_mut(self.list)).filter(|l| l.max_height != tallest) {
            list.max_height = tallest;
        }
        drop(layouts);
        let wide = Some((wide - 2.0 * PADDING - BAR).max(100.0));
        if self.wide != wide {
            self.wide = wide;
            let mut texts = world.query_mut::<&mut Text>();
            for &row in &self.rows {
                (texts.get_mut(row).into_iter()).for_each(|mut text| text.max_width = wide);
            }
        }
        self.scroll(world);
        let new = log.count - self.made;
        if new == 0 {
            return;
        }
        self.made = log.count;
        let entries = &log.entries[log.entries.len().saturating_sub(new)..];
        for entry in entries {
            let (text, colour) = match entry {
                Entry::Typed(line) => (format!("› {line}"), QUIET),
                Entry::Said(said) => (for_the_panel(said), LABEL),
                Entry::Wrong(why) => (for_the_panel(why), WRONG),
            };
            let row = world.spawn_bundle(plain(Layout::default(), CLEAR));
            let mut text = label(&text, self.font, TextAnchor::TopLeft, colour);
            text.max_width = wide;
            world.add_component(row, text);
            world.add_child(self.list, row);
            // What came of a line is seen with it.
            let asked = self.asked.take();
            if let Entry::Typed(_) = entry {
                (self.asked, self.reveal) = (Some(row), Some(row));
            } else {
                self.reveal = asked.or(self.reveal).or(Some(row));
            }
            self.rows.push(row);
        }
        let over = self.rows.len().saturating_sub(KEPT);
        for row in self.rows.drain(..over) {
            world.despawn_recursive(row);
        }
    }

    /// Brings what is to be seen into view, once it is laid out.
    fn scroll(&mut self, world: &mut World) {
        let last = self.rows.last().copied();
        let Some((row, last)) = self.reveal.zip(last) else {
            return;
        };
        let nodes = world.query::<&Node>();
        let top = |node: Entity| nodes.get(node).filter(|n| n.size.y > 0.0);
        let Some(((row, last), list)) = top(row).zip(top(last)).zip(top(self.list)) else {
            return;
        };
        let end = last.position.y + last.size.y - (list.position.y + list.size.y);
        let by = end.min(row.position.y - list.position.y);
        drop(nodes);
        if let Some(mut scroll) = (world.query_mut::<&mut Scroll>()).get_mut(self.list) {
            scroll.offset.y = (scroll.offset.y + by).max(0.0);
        }
        self.reveal = None;
    }
}

/// What was said as the panel has it: no columns, which are none in letters of different widths, and no
/// more lines than anyone reads there.
fn for_the_panel(said: &str) -> String {
    let close_up = |line: &str| {
        let parts = line
            .split("  ")
            .map(str::trim)
            .filter(|part| !part.is_empty());
        parts.collect::<Vec<_>>().join("  ·  ")
    };
    let count = said.lines().count();
    let lines = said.lines().take(LINES).map(close_up);
    let mut lines: Vec<String> = lines.collect();
    if count > LINES {
        let more = count - LINES;
        lines.push(format!(
            "… and {more} lines more: `into FILE.csv` writes a table"
        ));
    }
    lines.join("\n")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_lines_typed_are_there_once_each_time_they_are_others() {
        let mut log = Log::default();
        for line in ["list", "list", "style cartoon", "list"] {
            log.add(Entry::Typed(line.into()));
            log.take_in(&Ok(Said::Nothing));
            log.take_in(&Err("no".into()));
        }
        assert_eq!(log.typed(), ["list", "style cartoon", "list"]);
        assert_eq!(log.entries().len(), 8);
        (0..2 * KEPT).for_each(|k| log.add(Entry::Said(k.to_string())));
        assert_eq!((log.entries().len(), log.count), (KEPT, 8 + 2 * KEPT));
    }

    #[test]
    fn a_long_answer_is_cut_and_its_columns_are_none() {
        assert_eq!(
            for_the_panel("call A B     calls it"),
            "call A B  ·  calls it"
        );
        let long = "x\n".repeat(LINES + 5);
        let shown = for_the_panel(&long);
        assert_eq!(shown.lines().count(), LINES + 1);
        assert!(shown.ends_with("5 lines more: `into FILE.csv` writes a table"));
    }
}
