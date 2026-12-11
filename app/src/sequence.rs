//! The sequence panel (S): a chain's amino acids and nucleotides as letters along the bottom of
//! the window, coloured as the cartoon is, with a tab for each chain above them.
//!
//! A click on a letter picks its residue's alpha carbon (a nucleotide's C4′), as a click on its
//! ribbon does, and a click on a tab shows that chain. A drag along the letters selects their
//! residues; with Ctrl, they and a click's are added to what is selected. The letters of what is
//! selected are marked; picking an atom of another chain, or selecting what is in others alone,
//! shows that chain, scrolled to the residue. The pointer over a letter names its residue in the
//! HUD.
//!
//! Built on Gizmo's UI (`gizmo::ui`): the panel is a column of two rows, the tabs and a scrolled,
//! clipped strip of letters, each letter a button of its own fixed size, so the letters line up
//! whatever the font. The UI lays them out and says which was clicked; this module makes them and
//! keeps them in step with the view. The panel exists only in a window: pictures leave it out.

use std::sync::Arc;

use gizmo::core::HierarchyExt;
use gizmo::prelude::*;
use gizmo::renderer::components::{Text, TextAnchor};
use gizmo::renderer::text::FontId;
use gizmo::ui::{
    AlignItems, BackgroundColor, ButtonBundle, Clicked, ClipContent, Display, FlexDirection,
    FlexWrap, Interaction, Node, NodeBundle, PositionType, Scroll, Style as Layout, UiRect, Val,
};
use gizmol_core::scene::Plan;
use gizmol_core::secondary::{self, Secondary};
use gizmol_core::sequence::{self, Chain};
use gizmol_core::Trajectory;

use crate::draw::{opaque, translucent};
use crate::selected::Found;
use crate::timeline;
use crate::view::View;
use crate::widgets;

/// A letter's box, pixels: wide enough for a W, as tall as a line.
const CELL: Vec2 = Vec2::new(13.0, 20.0);
/// A letter's size, pixels.
const LETTER_PX: f32 = 15.0;
/// The space before every tenth letter, pixels: the letters in tens, to count along.
const TENS: f32 = 6.0;
/// The space before a letter after a gap in the chain, pixels.
const GAP: f32 = 18.0;
/// How many lines of letters show at once; the rest are scrolled to.
const LINES: f32 = 3.0;
/// A tab's height, and the width of each character of its chain's name, pixels.
const TAB_HEIGHT: f32 = 22.0;
const TAB_CHAR: f32 = 9.0;
/// The space between tabs, pixels.
const TAB_GAP: f32 = 4.0;
/// How many lines of tabs show at once; the rest are scrolled to. A virus has hundreds of chains.
const TAB_LINES: f32 = 2.0;

// Colours, sRGB with an alpha; the UI takes them linear ([`translucent`]).
const PANEL: [f32; 4] = [0.08, 0.09, 0.12, 0.88];
const TAB: [f32; 4] = [0.2, 0.22, 0.27, 1.0];
const TAB_SHOWN: [f32; 4] = [0.45, 0.5, 0.6, 1.0];
/// As the dots on the molecule are, and dark under the letters, which keep their colours.
const SELECTED: [f32; 4] = [0.04, 0.36, 0.2, 1.0];
const HOVERED: [f32; 4] = [1.0, 1.0, 1.0, 0.18];
const CLEAR: [f32; 4] = [0.0; 4];
const LABEL: [f32; 4] = [0.94, 0.95, 0.97, 1.0];

/// What letters are coloured for.
struct Coloured {
    loaded: u64,
    chain: usize,
    plan: Arc<Plan>,
    structure: Vec<Vec<Secondary>>,
}

/// The panel: its nodes, and what they show.
pub struct Panel {
    font: FontId,
    root: Entity,
    tabs: Entity,
    strip: Entity,
    /// One per chain.
    tab_buttons: Vec<Entity>,
    /// One per monomer of the chain shown.
    cells: Vec<Entity>,
    chains: Vec<Chain>,
    /// The chain shown.
    chosen: usize,
    /// Whether S has it shown.
    shown: bool,
    /// The [`View::loaded`] count the chains were read at.
    loaded: Option<u64>,
    /// What the letters were coloured for.
    coloured: Option<Coloured>,
    /// The atoms picked in the last frame.
    picks: Vec<u32>,
    /// The [`Selected::version`](crate::selected::Selected::version) followed last.
    selected: u64,
    /// The last press, if it was on the panel.
    drag: Option<Drag>,
    /// The letter the pointer is over.
    hovered: Option<usize>,
    /// A letter to scroll into view once it is laid out.
    reveal: Option<usize>,
    /// Whether the tab of the chain shown is to be scrolled into view likewise.
    reveal_tab: bool,
}

/// What the pointer does in a frame.
#[derive(Clone, Copy, Debug)]
pub struct Pointer {
    /// Whether its left button went down, if it did: whether on the panel.
    pub pressed: Option<bool>,
    /// Whether that is down.
    pub held: bool,
    /// Whether what it takes is to be added to what is selected (Ctrl).
    pub adding: bool,
}

/// A press on the panel, and the letters it was dragged along.
struct Drag {
    /// The letter it met first, and the one it is on.
    run: Option<(usize, usize)>,
    /// What was selected when it began, if it is added to.
    before: Option<Found>,
    /// Whether it left its first letter: it is not a click.
    moved: bool,
}

/// Makes the panel, empty and shown, for [`update`] to fill.
pub fn setup(world: &mut World, font: FontId) {
    let root = world.spawn_bundle(NodeBundle {
        style: Layout {
            position_type: PositionType::Absolute,
            inset: UiRect {
                left: Val::Px(0.0),
                right: Val::Px(0.0),
                top: Val::Auto,
                bottom: Val::Px(0.0),
            },
            flex_direction: FlexDirection::Column,
            padding: UiRect::all(Val::Px(8.0)),
            row_gap: Val::Px(6.0),
            ..Default::default()
        },
        background_color: BackgroundColor(translucent(PANEL)),
        ..Default::default()
    });
    let tabs = world.spawn_bundle(NodeBundle {
        style: Layout {
            flex_wrap: FlexWrap::Wrap,
            column_gap: Val::Px(TAB_GAP),
            row_gap: Val::Px(TAB_GAP),
            align_items: Some(AlignItems::Center),
            max_height: Val::Px(TAB_LINES * TAB_HEIGHT + (TAB_LINES - 1.0) * TAB_GAP),
            ..Default::default()
        },
        background_color: BackgroundColor(translucent(CLEAR)),
        ..Default::default()
    });
    world.add_component(tabs, Scroll::default().with_speed(TAB_HEIGHT + TAB_GAP));
    world.add_component(tabs, ClipContent);
    let strip = world.spawn_bundle(NodeBundle {
        style: Layout {
            flex_wrap: FlexWrap::Wrap,
            max_height: Val::Px(LINES * CELL.y),
            ..Default::default()
        },
        background_color: BackgroundColor(translucent(CLEAR)),
        ..Default::default()
    });
    world.add_component(strip, Scroll::default().with_speed(CELL.y));
    world.add_component(strip, ClipContent);
    world.add_child(root, tabs);
    world.add_child(root, strip);
    world.insert_resource(Panel {
        font,
        root,
        tabs,
        strip,
        tab_buttons: Vec::new(),
        cells: Vec::new(),
        chains: Vec::new(),
        chosen: 0,
        shown: true,
        loaded: None,
        coloured: None,
        picks: Vec::new(),
        selected: 0,
        drag: None,
        hovered: None,
        reveal: None,
        reveal_tab: false,
    });
}

/// Shows the panel, or hides it (S).
pub fn toggle(world: &mut World) {
    if let Some(mut panel) = world.get_resource_mut::<Panel>() {
        panel.shown = !panel.shown;
    }
}

/// Whether the panel is to be shown, as S has it.
pub fn is_shown(world: &World) -> bool {
    world.get_resource::<Panel>().is_some_and(|p| p.shown)
}

/// Whether window point `at` (pixels) is on the panel: a press there is the panel's, not the
/// molecule's. Asked of the panel's own box, so a letter scrolled out of it covers nothing.
pub fn covers(world: &World, at: (f32, f32)) -> bool {
    let Some(panel) = world.get_resource::<Panel>() else {
        return false;
    };
    widgets::covers(world, panel.root, at)
}

/// How high the panel is, pixels: none of it, while it is hidden.
pub fn height(world: &World) -> f32 {
    let root = world.get_resource::<Panel>().map(|p| p.root);
    root.map_or(0.0, |root| widgets::height(world, root))
}

/// The residue under the pointer, for the HUD: its name, number and chain.
pub fn hovered(world: &World, view: &View) -> Option<String> {
    let panel = world.get_resource::<Panel>()?;
    let monomer = &panel.chains.get(panel.chosen)?.monomers[panel.hovered?];
    let label = view.trajectory.labels.get(monomer.trace as usize)?;
    let mut said = format!("{} {}, chain {}", label.residue, label.number, label.chain);
    if let [_, _, ..] = &view.trajectory.structures[..] {
        let of = view.trajectory.structure_of(monomer.trace as usize);
        said += &format!(" of {}", view.trajectory.structures[of].name);
    }
    Some(said)
}

/// What the panel shows, and its nodes: for the self-test to read and click.
pub struct Shown {
    /// The chains, as the panel lists them.
    pub chains: Vec<Chain>,
    /// The chain shown.
    pub chosen: usize,
    /// Its letters, one node each.
    pub cells: Vec<Entity>,
    /// A tab for each chain.
    pub tabs: Vec<Entity>,
    /// The panel's own node.
    pub root: Entity,
}

/// What the panel shows, if there is one.
pub fn shown(world: &World) -> Option<Shown> {
    let p = world.get_resource::<Panel>()?;
    Some(Shown {
        chains: p.chains.clone(),
        chosen: p.chosen,
        cells: p.cells.clone(),
        tabs: p.tab_buttons.clone(),
        root: p.root,
    })
}

/// One frame: the chains read again after a load, clicks on tabs and letters, the chain of a new
/// pick shown, then the letters' colours and marks brought up to the view.
pub fn update(world: &mut World, view: &mut View, pointer: Pointer) {
    let Some(mut panel) = world.remove_resource::<Panel>() else {
        return;
    };
    if panel.loaded != Some(view.loaded) {
        panel.chains = sequence::chains(&view.trajectory, &view.polymer);
        panel.chosen = panel.chosen.min(panel.chains.len().saturating_sub(1));
        panel.loaded = Some(view.loaded);
        panel.make_tabs(world, &view.trajectory);
        panel.make_cells(world);
    }
    panel.take_clicks(world, view, pointer);
    view.follow_selection();
    panel.follow_picks(world, view);
    panel.follow_selected(world, view);
    panel.colour(world, view);
    panel.mark(world, view);
    panel.scroll_to_reveal(world);
    let display = if panel.shown && !panel.chains.is_empty() {
        Display::Flex
    } else {
        Display::None
    };
    if let Some(mut layout) = world.query_mut::<&mut Layout>().get_mut(panel.root) {
        layout.display = display;
    }
    widgets::raise(world, panel.root, timeline::height(world));
    world.insert_resource(panel);
}

impl Panel {
    /// A tab for each chain, the one shown lit; of several structures, with which it is of.
    fn make_tabs(&mut self, world: &mut World, trajectory: &Trajectory) {
        for tab in self.tab_buttons.drain(..) {
            world.despawn_recursive(tab);
        }
        for (k, chain) in self.chains.iter().enumerate() {
            let name = if chain.name.is_empty() {
                "–"
            } else {
                chain.name.as_str()
            };
            let structures = &trajectory.structures;
            let name = match structures.len() {
                0 | 1 => name.to_string(),
                _ => format!("{} {name}", structures[chain.structure].name),
            };
            let tab = world.spawn_bundle(ButtonBundle {
                style: Layout {
                    width: Val::Px(12.0 + TAB_CHAR * name.chars().count() as f32),
                    height: Val::Px(TAB_HEIGHT),
                    ..Default::default()
                },
                background_color: BackgroundColor(translucent(if k == self.chosen {
                    TAB_SHOWN
                } else {
                    TAB
                })),
                ..Default::default()
            });
            world.add_component(
                tab,
                Text::screen(name, self.font, LETTER_PX, Vec2::ZERO)
                    .with_anchor(TextAnchor::Center)
                    .with_color(translucent(LABEL)),
            );
            world.add_child(self.tabs, tab);
            self.tab_buttons.push(tab);
        }
    }

    /// A letter for each monomer of the chain shown, scrolled to its start.
    fn make_cells(&mut self, world: &mut World) {
        for cell in self.cells.drain(..) {
            world.despawn_recursive(cell);
        }
        let Some(chain) = self.chains.get(self.chosen) else {
            return;
        };
        for (k, monomer) in chain.monomers.iter().enumerate() {
            let before = if monomer.after_gap {
                GAP
            } else if k > 0 && k % 10 == 0 {
                TENS
            } else {
                0.0
            };
            let cell = world.spawn_bundle(ButtonBundle {
                style: Layout {
                    width: Val::Px(CELL.x),
                    height: Val::Px(CELL.y),
                    margin: UiRect {
                        left: Val::Px(before),
                        ..UiRect::ZERO
                    },
                    ..Default::default()
                },
                background_color: BackgroundColor(translucent(CLEAR)),
                ..Default::default()
            });
            world.add_component(
                cell,
                Text::screen(monomer.letter.to_string(), self.font, LETTER_PX, Vec2::ZERO)
                    .with_anchor(TextAnchor::Center)
                    .with_color(translucent(LABEL)),
            );
            world.add_child(self.strip, cell);
            self.cells.push(cell);
        }
        if let Some(mut scroll) = world.query_mut::<&mut Scroll>().get_mut(self.strip) {
            scroll.offset = Vec2::ZERO;
        }
        for (k, &tab) in self.tab_buttons.iter().enumerate() {
            if let Some(mut fill) = world.query_mut::<&mut BackgroundColor>().get_mut(tab) {
                fill.0 = translucent(if k == self.chosen { TAB_SHOWN } else { TAB });
            }
        }
        (self.coloured, self.hovered, self.reveal) = (None, None, None);
    }

    /// A click on a tab shows its chain; a click on a letter picks its residue, or with Ctrl adds
    /// it to what is selected; a double click turns the camera about it, and a drag selects.
    fn take_clicks(&mut self, world: &mut World, view: &mut View, pointer: Pointer) {
        let clicked: Vec<Entity> = world
            .query::<(Entity, &Clicked)>()
            .iter()
            .filter(|(_, c)| c.0)
            .map(|(e, _)| e)
            .collect();
        for entity in clicked {
            if let Some(k) = self.tab_buttons.iter().position(|&t| t == entity) {
                self.chosen = k;
                self.make_cells(world);
            } else if let Some(k) = self.cells.iter().position(|&c| c == entity) {
                // Not where a drag ended, along the letters or of the molecule.
                if self.drag.as_ref().is_none_or(|drag| drag.moved) {
                    continue;
                }
                let trace = self.chains[self.chosen].monomers[k].trace;
                match pointer.adding {
                    true => view.gather(trace),
                    false => view.click(Some(trace)),
                }
            }
        }
        let states = world.query::<&Interaction>();
        let over = |c: &Entity| {
            states
                .get(*c)
                .is_some_and(|i| matches!(*i, Interaction::Hovered | Interaction::Pressed))
        };
        self.hovered = self.cells.iter().position(over);
        drop(states);
        if let Some(here) = pointer.pressed {
            self.drag = here.then(|| Drag {
                run: None,
                before: view.selected().filter(|_| pointer.adding).cloned(),
                moved: false,
            });
        }
        let on = self.drag.as_mut().zip(self.hovered);
        let Some((drag, k)) = on.filter(|_| pointer.held) else {
            return;
        };
        let (from, to) = *drag.run.get_or_insert((k, k));
        if to != k {
            (drag.run, drag.moved) = (Some((from, k)), true);
            let monomers = &self.chains[self.chosen].monomers[from.min(k)..=from.max(k)];
            let atoms: Vec<u32> = monomers.iter().map(|m| m.trace).collect();
            view.select_with(drag.before.as_ref(), &atoms);
        }
    }

    /// Where none of what is newly selected is in the chain shown, the first chain with some is
    /// shown instead, scrolled to it.
    fn follow_selected(&mut self, world: &mut World, view: &View) {
        let version = view.selection_version();
        if std::mem::replace(&mut self.selected, version) == version {
            return;
        }
        let Some(found) = view.selected() else {
            return;
        };
        let holds = |m: &sequence::Monomer| m.atoms.clone().any(|a| found.set.atoms[a as usize]);
        let has = |chain: &Chain| chain.monomers.iter().position(holds);
        if self.chains.get(self.chosen).and_then(has).is_some() {
            return;
        }
        let mut chains = self.chains.iter().enumerate();
        if let Some((chain, k)) = chains.find_map(|(c, chain)| Some((c, has(chain)?))) {
            self.chosen = chain;
            self.make_cells(world);
            (self.reveal, self.reveal_tab) = (Some(k), true);
        }
    }

    /// A pick new since the last frame, of a residue of another chain, shows that chain; either
    /// way its letter is scrolled into view.
    fn follow_picks(&mut self, world: &mut World, view: &View) {
        let picks = view.picks.atoms();
        let Some(&newest) = picks.last() else {
            return;
        };
        if self.picks.contains(&newest) {
            return;
        }
        let holds = |m: &sequence::Monomer| m.atoms.contains(&newest);
        let found = self
            .chains
            .iter()
            .enumerate()
            .find_map(|(c, chain)| chain.monomers.iter().position(holds).map(|k| (c, k)));
        if let Some((chain, k)) = found {
            if chain != self.chosen {
                self.chosen = chain;
                self.make_cells(world);
                self.reveal_tab = true;
            }
            self.reveal = Some(k);
        }
    }

    /// The letters coloured as the cartoon colours their residues; in a style without one, by the
    /// structure the file states or hydrogen bonds show.
    fn colour(&mut self, world: &mut World, view: &View) {
        let fresh = self.coloured.as_ref().is_some_and(|c| {
            (c.loaded, c.chain) == (view.loaded, self.chosen)
                && Arc::ptr_eq(&c.plan, &view.plan)
                && (view.structure.is_empty() || c.structure == view.structure)
        });
        if fresh || self.cells.is_empty() {
            return;
        }
        let t = &view.trajectory;
        let structure = if view.structure.is_empty() {
            secondary::assign(t, &view.polymer, view.frame)
        } else {
            view.structure.clone()
        };
        let colours = view.plan.residue_colours(t, &view.polymer, &structure);
        let monomers = &self.chains[self.chosen].monomers;
        let mut texts = world.query_mut::<&mut Text>();
        for (&cell, monomer) in self.cells.iter().zip(monomers) {
            if let (Some(mut text), Some(&colour)) =
                (texts.get_mut(cell), colours.get(monomer.index))
            {
                text.color = opaque(colour);
            }
        }
        self.coloured = Some(Coloured {
            loaded: view.loaded,
            chain: self.chosen,
            plan: view.plan.clone(),
            structure: view.structure.clone(),
        });
    }

    /// The letters of residues with an atom selected marked, the one under the pointer lit.
    fn mark(&mut self, world: &mut World, view: &View) {
        self.picks = view.picks.atoms().to_vec();
        let Some(chain) = self.chains.get(self.chosen) else {
            return;
        };
        let mut fills = world.query_mut::<&mut BackgroundColor>();
        for (k, (&cell, monomer)) in self.cells.iter().zip(&chain.monomers).enumerate() {
            let of_it = |found: &Found| {
                let mut atoms = monomer.atoms.clone();
                atoms.any(|a| found.set.atoms[a as usize])
            };
            let fill = translucent(if view.selected().is_some_and(of_it) {
                SELECTED
            } else if self.hovered == Some(k) {
                HOVERED
            } else {
                CLEAR
            });
            if let Some(mut f) = fills.get_mut(cell) {
                if f.0 != fill {
                    f.0 = fill;
                }
            }
        }
    }

    /// Scrolls the letter and the tab to reveal into view, each once it is laid out.
    fn scroll_to_reveal(&mut self, world: &mut World) {
        if let Some(k) = self.reveal {
            if scroll_to(world, self.strip, self.cells.get(k)) {
                self.reveal = None;
            }
        }
        if self.reveal_tab && scroll_to(world, self.tabs, self.tab_buttons.get(self.chosen)) {
            self.reveal_tab = false;
        }
    }
}

/// Scrolls `strip` by as little as brings `item`, one of its lines, into view; whether it could,
/// both being laid out.
fn scroll_to(world: &mut World, strip: Entity, item: Option<&Entity>) -> bool {
    let nodes = world.query::<&Node>();
    let (Some(shown), Some(item)) = (nodes.get(strip), item.and_then(|&i| nodes.get(i))) else {
        return false;
    };
    if item.size.y <= 0.0 || shown.size.y <= 0.0 {
        return false;
    }
    let top = item.position.y - shown.content_position().y;
    let bottom = top + item.size.y - shown.content_size().y;
    let by = if top < 0.0 { top } else { bottom.max(0.0) };
    drop(nodes);
    if by != 0.0 {
        if let Some(mut scroll) = world.query_mut::<&mut Scroll>().get_mut(strip) {
            scroll.offset.y += by;
        }
    }
    true
}
