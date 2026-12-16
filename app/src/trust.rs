//! The predicted aligned error of a prediction (`pae`): how far it expects each residue to be off, once
//! it is laid on the truth by each other one, as a square at the foot of the window, dark where it is sure.
//!
//! Along the square is the residue that may be off, and down it the one that it is laid by, as in
//! AlphaFold's database. What the pointer is over is written over it. A click selects the two residues, and
//! a drag those along both sides of what it marks, whose mean error is written then: along the diagonal a
//! domain, and away from it two, with how far to trust how they lie. What is selected is marked along the
//! sides.
//!
//! The square is one of [`crate::square`]'s.

use std::ops::Range;
use std::sync::Arc;

use gizmo::core::HierarchyExt;
use gizmo::prelude::*;
use gizmo::renderer::components::TextAnchor;
use gizmo::renderer::text::FontId;
use gizmo::ui::{Style as Layout, Val};
use gizmol_core::aligned_error::{colour, AlignedError, MOST};

use crate::pairs::{Inks, Pairs, Said};
use crate::square::{GUTTER, LINE};
use crate::view::{Trust, View};
use crate::widgets::{self, label, placed, plain, write, Pointer, CLEAR, QUIET};

/// The width of the scale of its colours, and the boxes that is of.
const SCALE: f32 = 120.0;
const STEPS: usize = 30;

/// What is drawn over the square, to be seen on both ends of the scale.
const INKS: Inks = Inks {
    marked: [0.95, 0.35, 0.10, 1.0],
    cross: [0.95, 0.35, 0.10, 0.55],
    bound: [0.10, 0.12, 0.16, 0.9],
};

/// The panel, and what it shows.
pub struct Panel {
    pairs: Pairs,
    /// What is drawn.
    drawn: Option<Arc<AlignedError>>,
    /// What was marked last, and the mean error of that.
    mean: Option<([Range<usize>; 2], f64)>,
}

/// Makes the panel, for [`update`] to show.
pub fn setup(world: &mut World, font: FontId) {
    let pairs = Pairs::new(world, font, "predicted aligned error", INKS);
    let scale = make_scale(world, font);
    world.add_child(pairs.panel.root, scale);
    world.insert_resource(Panel {
        pairs,
        drawn: None,
        mean: None,
    });
}

/// The scale of the colours, with what its ends are for.
fn make_scale(world: &mut World, font: FontId) -> Entity {
    let row = world.spawn_bundle(plain(
        Layout {
            height: Val::Px(LINE),
            ..Default::default()
        },
        CLEAR,
    ));
    let mut add = |layout: Layout, colour: [f32; 4], text: Option<(&str, TextAnchor)>| {
        let node = world.spawn_bundle(plain(layout, colour));
        if let Some((text, anchor)) = text {
            world.add_component(node, label(text, font, anchor, QUIET));
        }
        world.add_child(row, node);
    };
    let beside = placed(0.0, 0.0, GUTTER - 8.0, LINE);
    add(beside, CLEAR, Some(("0 Å", TextAnchor::CenterRight)));
    let each = SCALE / STEPS as f32;
    for k in 0..STEPS {
        let [r, g, b] = colour((k as f32 + 0.5) / STEPS as f32 * MOST);
        let place = placed(GUTTER + k as f32 * each, 5.0, each, LINE - 10.0);
        add(place, [r, g, b, 1.0], None);
    }
    let after = placed(GUTTER + SCALE + 8.0, 0.0, 150.0, LINE);
    let most = format!("{MOST:.0} Å");
    add(after, CLEAR, Some((&most, TextAnchor::CenterLeft)));
    row
}

/// The panel's own node, if there is one.
pub fn root(world: &World) -> Option<Entity> {
    world.get_resource::<Panel>().map(|p| p.pairs.panel.root)
}

/// Whether window point `at` (pixels) is on the panel: a press there is the panel's.
pub fn covers(world: &World, at: (f32, f32)) -> bool {
    root(world).is_some_and(|root| widgets::covers(world, root, at))
}

/// What the panel shows, for the self-test to read and click.
pub struct Shown {
    /// The panel's own node, what is said over the square, and what closes it.
    pub root: Entity,
    pub said: Entity,
    pub close: Entity,
    /// Where the square is, window pixels: its upper left corner and its size.
    pub square: (Vec2, Vec2),
}

/// What the panel shows, if there is one.
pub fn shown(world: &World) -> Option<Shown> {
    let panel = &world.get_resource::<Panel>()?.pairs.panel;
    Some(Shown {
        root: panel.root,
        said: panel.said,
        close: panel.close(),
        square: widgets::place(world, panel.square).unwrap_or_default(),
    })
}

/// One frame: the pointer's doings on the square, and the panel brought up to them and to the view.
pub fn update(world: &mut World, view: &mut View, pointer: Pointer) {
    let Some(mut panel) = world.remove_resource::<Panel>() else {
        return;
    };
    if panel.pairs.panel.is_closed(world) {
        view.trust = None;
    }
    // (taken for as long, for the panel to change the view)
    let trust = view.trust.take();
    match &trust {
        Some(trust) => {
            panel.pairs.point(world, view, &trust.residues, pointer);
            panel.show(world, view, trust);
        }
        None => panel.pairs.let_go(),
    }
    widgets::display(world, panel.pairs.panel.root, trust.is_some());
    view.trust = trust;
    world.insert_resource(panel);
}

impl Panel {
    /// Brings the nodes up to the error, to what is selected and to where the pointer is.
    fn show(&mut self, world: &mut World, view: &View, trust: &Trust) {
        let of = &trust.residues;
        let is_another = self.pairs.show(world, view, of, LINE + 4.0);
        let is_it = |drawn: &Arc<AlignedError>| Arc::ptr_eq(drawn, &trust.error);
        if is_another || !self.drawn.as_ref().is_some_and(is_it) {
            (self.drawn, self.mean) = (Some(trust.error.clone()), None);
            let picture = trust.error.picture(self.pairs.panel.pixels);
            self.pairs.panel.paint(world, &picture);
        }
        let system = &view.trajectory;
        let said = match self.pairs.said() {
            Said::Marked([by, across]) => {
                let mean = self.mean(trust, [by.clone(), across.clone()]);
                let (what, by) = (of.names(&across, system), of.names(&by, system));
                format!("{mean:.1} Å: {what} by {by}")
            }
            Said::Over([by, what]) => {
                let error = trust.error.at(by, what);
                let (what, by) = (of.name(what, system), of.name(by, system));
                format!("{error:.1} Å: {what} by {by}")
            }
            Said::All => "how far each residue is off, laid by another".into(),
        };
        write(world, self.pairs.panel.said, &said, QUIET);
    }

    /// The mean error of what is `marked`, down the square and along it.
    fn mean(&mut self, trust: &Trust, marked: [Range<usize>; 2]) -> f64 {
        let kept = self.mean.take().filter(|(of, _)| *of == marked);
        let find = || {
            let [by, of] = marked.clone();
            trust.error.mean(by, of).unwrap_or_default()
        };
        let mean = kept.map_or_else(find, |(_, mean)| mean);
        self.mean = Some((marked, mean));
        mean
    }
}
