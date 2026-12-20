//! The interfaces of what is shown (`interfaces`): every two chains that lie against one another, as a
//! square at the foot of the window with the largest listed under it.
//!
//! Along the square and down it are the chains, in the file's order; a place is the lighter the larger the
//! interface of its two, and dark where they do not touch. What the pointer is over is written over it. A
//! click there, or on one of the list, selects the residues at that interface, of both chains.
//!
//! They are worked out on a thread of their own, again when the atoms or the frame are others; the square is
//! one of [`crate::square`]'s.

use std::sync::Arc;

use gizmo::core::HierarchyExt;
use gizmo::prelude::*;
use gizmo::renderer::components::TextAnchor;
use gizmo::renderer::text::FontId;
use gizmo::ui::{FlexDirection, Style as Layout, Val};
use gizmol_core::interface::{self, Between, Chain};

use crate::host::Pending;
use crate::square::{self, a_button, is_clicked, put, GUTTER, LINE, MARK, POINTER_LAYER};
use crate::view::View;
use crate::widgets::{self, label, plain, write, Pointer, CLEAR, LABEL, LIT, QUIET};

/// How many of the interfaces are listed.
const LISTED: usize = 5;
/// The room for what is under the square: the interfaces.
const ROUND: f32 = LISTED as f32 * (LINE + 4.0);
/// The width of a line of the list.
const WIDE: f32 = 340.0;

/// Where two chains do not touch, a chain against itself, and the smallest interface and the largest, sRGB
/// 0–255.
const APART: [u8; 3] = [16, 18, 24];
const ITSELF: [u8; 3] = [44, 48, 58];
const SMALL: [f32; 3] = [45.0, 70.0, 150.0];
const LARGE: [f32; 3] = [250.0, 205.0, 80.0];
/// What marks the place the pointer is over.
const OVER: [f32; 4] = [1.0, 1.0, 1.0, 0.7];
/// The most chains that are named along the square.
const NAMED: usize = 14;

/// The chains and the interfaces between them.
pub struct Found {
    pub chains: Vec<Chain>,
    pub between: Vec<Between>,
}

/// The panel: its nodes, and what they show.
pub struct Panel {
    panel: square::Panel,
    lines: [Entity; LISTED],
    /// Round the place the pointer is over.
    over_box: Entity,
    /// What they were last asked of: the atoms, by how many times some were loaded before, and the frame.
    asked: Option<(u64, usize)>,
    work: Option<Pending<Found>>,
    found: Option<Arc<Found>>,
    /// What is drawn.
    drawn: Option<Arc<Found>>,
    /// The two chains the pointer is over, down the square and along it.
    over: Option<[usize; 2]>,
}

/// Makes the panel, for [`update`] to show.
pub fn setup(world: &mut World, font: FontId) {
    let panel = square::Panel::new(world, font, "interfaces between the chains");
    let list = world.spawn_bundle(plain(
        Layout {
            flex_direction: FlexDirection::Column,
            row_gap: Val::Px(4.0),
            height: Val::Px(ROUND),
            ..Default::default()
        },
        CLEAR,
    ));
    let lines = [0; LISTED].map(|_| {
        let node = a_button(world, font, "", WIDE);
        world.add_component(node, label("", font, TextAnchor::CenterLeft, LABEL));
        world.add_child(list, node);
        node
    });
    world.add_child(panel.root, list);
    let over_box = panel.a_box(world, OVER, POINTER_LAYER);
    world.insert_resource(Panel {
        panel,
        lines,
        over_box,
        asked: None,
        work: None,
        found: None,
        drawn: None,
        over: None,
    });
}

/// The panel's own node, if there is one.
pub fn root(world: &World) -> Option<Entity> {
    world.get_resource::<Panel>().map(|p| p.panel.root)
}

/// Whether window point `at` (pixels) is on the panel: a press there is the panel's.
pub fn covers(world: &World, at: (f32, f32)) -> bool {
    root(world).is_some_and(|root| widgets::covers(world, root, at))
}

/// Whether they are still being worked out: a picture waits for it.
pub fn is_measuring(world: &World) -> bool {
    let panel = world.get_resource::<Panel>();
    panel.is_some_and(|p| p.work.as_ref().is_some_and(|work| !work.is_done()))
}

/// What the panel shows, for the self-test to read and click.
pub struct Shown {
    /// The panel's own node.
    pub root: Entity,
    /// Where the square is, window pixels: its upper left corner and its size.
    pub square: (Vec2, Vec2),
    /// What is said over it, and the interfaces listed.
    pub said: Entity,
    pub lines: [Entity; LISTED],
    /// They.
    pub found: Option<Arc<Found>>,
}

/// What the panel shows, if there is one.
pub fn shown(world: &World) -> Option<Shown> {
    let panel = world.get_resource::<Panel>()?;
    Some(Shown {
        root: panel.panel.root,
        square: widgets::place(world, panel.panel.square).unwrap_or_default(),
        said: panel.panel.said,
        lines: panel.lines,
        found: panel.found.clone(),
    })
}

/// One frame: the working out followed, the pointer's doings, and the panel brought up to both and to the
/// view.
pub fn update(world: &mut World, view: &mut View, pointer: Pointer) {
    let Some(mut panel) = world.remove_resource::<Panel>() else {
        return;
    };
    if panel.panel.is_closed(world) {
        view.interfaces = false;
    }
    panel.follow(view);
    let is_shown = panel.asked.is_some();
    if is_shown {
        panel.point(world, view, pointer);
        panel.show(world);
    }
    widgets::display(world, panel.panel.root, is_shown);
    world.insert_resource(panel);
}

impl Panel {
    /// Works out the interfaces of what the view shows, where they are not those worked out.
    fn follow(&mut self, view: &mut View) {
        if !view.interfaces {
            (self.asked, self.work, self.found) = (None, None, None);
            return;
        }
        if let Some(work) = self.work.take_if(|work| work.is_done()) {
            self.found = work.finish().ok().map(Arc::new);
        }
        let of = (view.loaded, view.frame());
        // (one at a time: another frame may come before these are done)
        if self.asked != Some(of) && self.work.is_none() {
            self.asked = Some(of);
            let (trajectory, polymer) = (view.trajectory.clone(), view.polymer.clone());
            let (chemistry, frame) = (view.chemistry_of_shown(), of.1);
            self.work = Some(Pending::work(move || {
                let all = vec![true; trajectory.elements.len()];
                let chains = interface::chains(&trajectory, &polymer, &all);
                let between = interface::between_all(&trajectory, &chains, &chemistry, frame);
                Found { chains, between }
            }));
        }
    }

    /// The interface of chains `a` and `b`, if they have one.
    fn between(found: &Found, [a, b]: [usize; 2]) -> Option<&Between> {
        let pair = [a.min(b), a.max(b)];
        found.between.iter().find(|between| between.chains == pair)
    }

    /// Finds the two chains the pointer is over, and selects the residues at their interface on a press; a
    /// click on one of the list does too.
    fn point(&mut self, world: &World, view: &mut View, pointer: Pointer) {
        self.over = None;
        let Some(found) = self.found.clone() else {
            return;
        };
        let pressed = self.lines.iter().position(|line| is_clicked(world, *line));
        if let Some(between) = pressed.and_then(|k| found.between.get(k)) {
            view.select_with(None, &between.atoms);
        }
        let place = widgets::place(world, self.panel.square);
        let is_over = widgets::covers(world, self.panel.square, pointer.at);
        let (Some((corner, size)), true) = (place, is_over && !found.chains.is_empty()) else {
            return;
        };
        let count = found.chains.len();
        let among = |at: f32, from: f32, side: f32| {
            let k = (at - from) / side.max(1.0) * count as f32;
            (k.max(0.0) as usize).min(count - 1)
        };
        let here = [
            among(pointer.at.1, corner.y, size.y),
            among(pointer.at.0, corner.x, size.x),
        ];
        self.over = Some(here);
        if let Some(between) = Self::between(&found, here).filter(|_| pointer.pressed) {
            view.select_with(None, &between.atoms);
        }
    }

    /// Brings the nodes up to what is found and to where the pointer is.
    fn show(&mut self, world: &mut World) {
        let mut is_new = self.panel.fit(world, ROUND);
        is_new |= match (&self.drawn, &self.found) {
            (Some(drawn), Some(now)) => !Arc::ptr_eq(drawn, now),
            (None, None) => false,
            _ => true,
        };
        if is_new {
            self.draw(world);
        }
        let said = self.said();
        write(world, self.panel.said, &said, QUIET);
        let found = self.found.clone();
        for (k, &line) in self.lines.iter().enumerate() {
            let between = found
                .as_ref()
                .and_then(|found| Some((found, found.between.get(k)?)));
            widgets::display(world, line, between.is_some());
            let Some((found, between)) = between else {
                continue;
            };
            let is_over = self
                .over
                .is_some_and(|here| Self::between(found, here) == Some(between));
            let lit = widgets::is_over(world, line) || is_over;
            widgets::fill(world, line, if lit { LIT } else { CLEAR });
            write(
                world,
                line,
                &format!("  {}", between.said(&found.chains)),
                LABEL,
            );
        }
        let side = self.panel.side;
        let place = self.over.zip(found).map(|([down, along], found)| {
            let each = side / found.chains.len() as f32;
            [
                GUTTER + along as f32 * each,
                MARK + down as f32 * each,
                each.max(1.0),
                1.0,
            ]
        });
        put(world, self.over_box, place);
    }

    /// Draws the square, and the chains' names beside it.
    fn draw(&mut self, world: &mut World) {
        self.drawn = self.found.clone();
        let (side, pixels) = (self.panel.side, self.panel.pixels);
        let Some(found) = self.found.clone().filter(|found| !found.chains.is_empty()) else {
            self.panel.number(world, &[]);
            self.panel.paint(world, &vec![0; pixels * pixels * 4]);
            return;
        };
        let count = found.chains.len();
        let largest = found.between.first().map_or(1.0, |between| between.area);
        let colour = |a: usize, b: usize| -> [u8; 3] {
            if a == b {
                return ITSELF;
            }
            match Self::between(&found, [a, b]) {
                Some(between) => {
                    let share = (between.area / largest).sqrt() as f32;
                    std::array::from_fn(|c| (SMALL[c] + (LARGE[c] - SMALL[c]) * share) as u8)
                }
                None => APART,
            }
        };
        let mut picture = Vec::with_capacity(pixels * pixels * 4);
        for y in 0..pixels {
            for x in 0..pixels {
                let [a, b] = [y, x].map(|at| (at * count / pixels).min(count - 1));
                picture.extend(colour(a, b));
                picture.push(255);
            }
        }
        self.panel.paint(world, &picture);
        let every = count.div_ceil(NAMED);
        let names = (0..count).step_by(every).map(|k| {
            let at = (k as f32 + 0.5) / count as f32 * side;
            (at, Some(at), found.chains[k].name.clone())
        });
        self.panel.number(world, &names.collect::<Vec<_>>());
    }

    /// What is said over the square.
    fn said(&self) -> String {
        let Some(found) = &self.found else {
            return "working out what each chain buries of the others…".into();
        };
        if let Some(here) = self.over {
            let [a, b] = here.map(|k| found.chains[k].name.as_str());
            return match Self::between(found, here) {
                Some(between) => format!(
                    "{} · {} and {} residues",
                    between.said(&found.chains),
                    between.residues[0],
                    between.residues[1]
                ),
                None if here[0] == here[1] => format!("chain {a}"),
                None => format!("{a} and {b} do not touch"),
            };
        }
        match (found.chains.len(), found.between.len()) {
            (0, _) => "there is no chain of a protein, of DNA or of RNA here".into(),
            (1, _) => "there is one chain here, and an interface is between two".into(),
            (chains, 0) => format!("{chains} chains, none of which touch"),
            (chains, 1) => format!("{chains} chains, 1 interface"),
            (chains, many) => format!("{chains} chains, {many} interfaces, the largest first"),
        }
    }
}
