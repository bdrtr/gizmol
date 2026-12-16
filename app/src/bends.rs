//! The Ramachandran plot of the proteins shown (`ramachandran`): how each amino acid is bent, about its
//! N–Cα along a square at the foot of the window and about its Cα–C up it, over how others of its kind are.
//!
//! One kind is shown at a time, by a button that says how many of it are bent as hardly any is: those are
//! red, as are the buttons that have some. A click on a dot picks the residue; what is selected is ringed.
//! Under the square the doubtful ones of every kind are gone through, one after another, the camera
//! turning about each.
//!
//! The square is one of [`crate::square`]'s.

use std::sync::Arc;

use gizmo::core::HierarchyExt;
use gizmo::prelude::*;
use gizmo::renderer::components::TextAnchor;
use gizmo::renderer::text::FontId;
use gizmo::ui::{FlexWrap, Style as Layout, Val};
use gizmol_core::ramachandran::{bends, Bend, Kind, Verdict};

use crate::plots;
use crate::square::{self, a_button, is_clicked, put, GUTTER, LINE, MARK, POINTER_LAYER};
use crate::view::View;
use crate::widgets::{self, label, plain, write, Pointer, CLEAR, LABEL, LIT, QUIET};

/// The widths of the buttons of the kinds, three to a row, and of those that step.
const TAB: f32 = 113.0;
const STEP: f32 = 28.0;
/// What is under the square and over it, besides what every such panel has: two rows of kinds and the line
/// that steps through the doubtful.
const ROUND: f32 = 3.0 * (LINE + 4.0) + 4.0;

/// The square: where none is, where a few are, and where 98 in 100 are, sRGB 0–255.
const NOWHERE: [u8; 3] = [22, 25, 33];
const ALLOWED: [u8; 3] = [38, 58, 92];
const FAVOURED: [u8; 3] = [57, 96, 152];
/// The lines at no turn about either bond.
const AXIS: [u8; 3] = [88, 96, 114];
/// The dots: favoured, allowed, and hardly ever seen; and what is round the last and those selected.
const DOTS: [[u8; 3]; 3] = [[222, 229, 238], [255, 209, 64], [255, 92, 60]];
const RIM: [u8; 3] = [12, 14, 18];
const RING: [u8; 3] = [64, 255, 160];
/// Their radii, pixels of the layout.
const RADII: [f32; 3] = [1.6, 2.6, 3.6];
/// How near the pointer is to one that it is on.
const REACH: f32 = 7.0;

const TAB_IDLE: [f32; 4] = [0.2, 0.22, 0.27, 1.0];
const WRONG: [f32; 4] = [1.0, 0.55, 0.45, 1.0];
const HERE: [f32; 4] = [1.0, 1.0, 1.0, 0.8];

/// The panel: its nodes, and what they show.
pub struct Panel {
    panel: square::Panel,
    tabs: [Entity; 6],
    /// The doubtful ones: the one before, what is said, the one after, and all of them selected.
    back: Entity,
    doubt: Entity,
    on: Entity,
    all: Entity,
    /// What a box round the dot under the pointer is of.
    sides: [Entity; 4],
    /// The kind shown.
    kind: Kind,
    /// How each residue is bent, and the count of loads and the frame that is in.
    bends: Arc<Vec<Bend>>,
    of: Option<(u64, usize)>,
    /// The square under the dots, and the kind it is of.
    ground: Option<(Kind, Vec<u8>)>,
    /// What is drawn: the kind, and the count of selections.
    drawn: Option<(Kind, u64)>,
    /// The doubtful one that was gone to last, among them.
    at: Option<usize>,
    /// The residue the pointer is on.
    over: Option<usize>,
}

/// Makes the panel, for [`update`] to show.
pub fn setup(world: &mut World, font: FontId) {
    let panel = square::Panel::new(world, font, "Ramachandran plot");
    let row = world.spawn_bundle(plain(
        Layout {
            flex_wrap: FlexWrap::Wrap,
            column_gap: Val::Px(4.0),
            row_gap: Val::Px(4.0),
            width: Val::Px(3.0 * TAB + 8.0),
            ..Default::default()
        },
        CLEAR,
    ));
    let tabs = Kind::ALL.map(|kind| {
        let tab = a_button(world, font, kind.name(), TAB);
        world.add_child(row, tab);
        tab
    });
    let steps = world.spawn_bundle(plain(Layout::default(), CLEAR));
    let back = a_button(world, font, "←", STEP);
    let said = Layout {
        flex_grow: 1.0,
        height: Val::Px(LINE),
        ..Default::default()
    };
    let doubt = world.spawn_bundle(plain(said, CLEAR));
    world.add_component(doubt, label("", font, TextAnchor::Center, LABEL));
    let on = a_button(world, font, "→", STEP);
    let all = a_button(world, font, "select all", 84.0);
    for node in [back, doubt, on, all] {
        world.add_child(steps, node);
    }
    world.add_child(panel.root, row);
    world.add_child(panel.root, steps);
    let sides = [HERE; 4].map(|colour| panel.a_box(world, colour, POINTER_LAYER));
    world.insert_resource(Panel {
        panel,
        tabs,
        back,
        doubt,
        on,
        all,
        sides,
        kind: Kind::General,
        bends: Arc::default(),
        of: None,
        ground: None,
        drawn: None,
        at: None,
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

/// What the panel shows, for the self-test to read and click.
pub struct Shown {
    /// The panel's own node, what is said over the square, and what closes it.
    pub root: Entity,
    pub said: Entity,
    pub close: Entity,
    /// Where the square is, window pixels: its upper left corner and its size.
    pub square: (Vec2, Vec2),
    /// The buttons of the kinds.
    pub tabs: [Entity; 6],
    /// What is said of the doubtful ones, what goes on to the next, and what selects all of them.
    pub doubt: Entity,
    pub on: Entity,
    pub all: Entity,
    /// How each residue is bent.
    pub bends: Arc<Vec<Bend>>,
}

/// What the panel shows, if there is one.
pub fn shown(world: &World) -> Option<Shown> {
    let panel = world.get_resource::<Panel>()?;
    Some(Shown {
        root: panel.panel.root,
        said: panel.panel.said,
        close: panel.panel.close(),
        square: widgets::place(world, panel.panel.square).unwrap_or_default(),
        tabs: panel.tabs,
        doubt: panel.doubt,
        on: panel.on,
        all: panel.all,
        bends: panel.bends.clone(),
    })
}

/// One frame: the residues measured where they were not, the pointer's doings, and the panel brought up to
/// both and to the view.
pub fn update(world: &mut World, view: &mut View, pointer: Pointer) {
    let Some(mut panel) = world.remove_resource::<Panel>() else {
        return;
    };
    if panel.panel.is_closed(world) {
        view.bends = false;
    }
    if view.bends {
        panel.measure(view);
        panel.take_clicks(world, view);
        panel.point(world, view, pointer);
        panel.show(world, view);
    } else {
        // (measured anew when it is shown again)
        (panel.of, panel.over, panel.at) = (None, None, None);
    }
    widgets::display(world, panel.panel.root, view.bends);
    world.insert_resource(panel);
}

/// How far along a side of one `angle` is, of 1: −180° at 0.
fn along(angle: f64) -> f32 {
    ((angle + 180.0) / 360.0) as f32
}

impl Panel {
    /// Measures how the residues are bent in the frame shown, unless that is done.
    fn measure(&mut self, view: &View) {
        let of = (view.loaded, view.frame());
        if self.of == Some(of) {
            return;
        }
        let is_another = self.of.is_none_or(|(loaded, _)| loaded != view.loaded);
        let frame = view.trajectory.frames.at(of.1);
        self.bends = Arc::new(bends(&view.trajectory, &view.polymer, frame.exact()));
        (self.of, self.drawn) = (Some(of), None);
        if is_another {
            self.at = None;
            // A kind there is some of.
            let has = |kind: Kind| self.bends.iter().any(|bend| bend.kind == kind);
            if !has(self.kind) {
                let some = Kind::ALL.into_iter().find(|&kind| has(kind));
                self.kind = some.unwrap_or(Kind::General);
            }
        }
    }

    /// The doubtful ones, by their places among all.
    fn doubtful(&self) -> Vec<usize> {
        let is_one = |&k: &usize| self.bends[k].verdict() == Verdict::Outlier;
        (0..self.bends.len()).filter(is_one).collect()
    }

    /// The buttons: another kind, another doubtful one, all of them.
    fn take_clicks(&mut self, world: &World, view: &mut View) {
        if let Some(k) = self.tabs.iter().position(|&tab| is_clicked(world, tab)) {
            self.kind = Kind::ALL[k];
        }
        let doubtful = self.doubtful();
        let count = doubtful.len();
        if count == 0 {
            return;
        }
        if is_clicked(world, self.all) {
            let atoms: Vec<u32> = doubtful.iter().map(|&k| self.bends[k].atom).collect();
            view.select_with(None, &atoms);
        }
        let next = match self.at {
            at if is_clicked(world, self.on) => at.map_or(0, |at| (at + 1) % count),
            at if is_clicked(world, self.back) => {
                at.map_or(count - 1, |at| (at.min(count) + count - 1) % count)
            }
            _ => return,
        };
        self.at = Some(next);
        let bend = &self.bends[doubtful[next]];
        self.kind = bend.kind;
        view.visit(bend.atom);
    }

    /// Finds the residue the pointer is on, and picks it where that is pressed.
    fn point(&mut self, world: &World, view: &mut View, pointer: Pointer) {
        self.over = None;
        let Some((corner, size)) = widgets::place(world, self.panel.square) else {
            return;
        };
        let near = |bend: &Bend| {
            let [x, y] = [along(bend.phi), 1.0 - along(bend.psi)];
            let x = corner.x + x * size.x - pointer.at.0;
            let y = corner.y + y * size.y - pointer.at.1;
            (x * x + y * y).sqrt()
        };
        if !widgets::covers(world, self.panel.square, pointer.at) {
            return;
        }
        let shown = (0..self.bends.len()).filter(|&k| self.bends[k].kind == self.kind);
        let nearest = shown
            .map(|k| (near(&self.bends[k]), k))
            .min_by(|a, b| a.0.total_cmp(&b.0));
        self.over = nearest.filter(|(far, _)| *far <= REACH).map(|(_, k)| k);
        if let Some(k) = self.over.filter(|_| pointer.pressed) {
            let atom = self.bends[k].atom;
            match pointer.adding {
                true => view.gather(atom),
                false => view.click(Some(atom)),
            }
        }
    }

    /// Brings the nodes up to the residues, what is selected and where the pointer is.
    fn show(&mut self, world: &mut World, view: &View) {
        if self.panel.fit(world, ROUND) {
            (self.ground, self.drawn) = (None, None);
            let side = self.panel.side;
            let numbers = [-180.0, -90.0, 0.0, 90.0, 180.0].map(|angle: f64| {
                let at = along(angle) * (side - 1.0);
                (
                    at,
                    side - 1.0 - at,
                    format!("{angle:.0}°").replace('-', "−"),
                )
            });
            self.panel.number(world, &numbers);
        }
        let now = (self.kind, view.selection_version());
        if self.drawn != Some(now) {
            self.drawn = Some(now);
            let picture = self.picture(view);
            self.panel.paint(world, &picture);
        }
        for (kind, tab) in Kind::ALL.into_iter().zip(self.tabs) {
            let lit = kind == self.kind || widgets::is_over(world, tab);
            widgets::fill(world, tab, if lit { LIT } else { TAB_IDLE });
            let of_it = self.bends.iter().filter(|bend| bend.kind == kind);
            let wrong = of_it.filter(|bend| bend.verdict() == Verdict::Outlier);
            let (said, ink) = match wrong.count() {
                0 => (kind.name().to_string(), LABEL),
                count => (format!("{}: {count}", kind.name()), WRONG),
            };
            write(world, tab, &said, ink);
        }
        for step in [self.back, self.on, self.all] {
            let lit = widgets::is_over(world, step);
            widgets::fill(world, step, if lit { LIT } else { CLEAR });
        }
        let name = |bend: &Bend| plots::residue_at(&view.trajectory, bend.atom);
        let said = match self.over.map(|k| &self.bends[k]) {
            Some(bend) => format!(
                "{}: φ {}, ψ {}, {}",
                name(bend),
                degrees(bend.phi),
                degrees(bend.psi),
                bend.verdict().name()
            ),
            None => self.summary(),
        };
        write(world, self.panel.said, &said, QUIET);
        let doubtful = self.doubtful();
        self.at = self.at.filter(|&at| at < doubtful.len());
        let said = match (self.at, doubtful.len()) {
            (_, 0) => "none is an outlier".into(),
            (None, 1) => "1 outlier".into(),
            (None, count) => format!("{count} outliers"),
            (Some(at), count) => {
                format!("{}, {} of {count}", name(&self.bends[doubtful[at]]), at + 1)
            }
        };
        write(world, self.doubt, &said, LABEL);
        for node in [self.back, self.on, self.all] {
            widgets::display(world, node, !doubtful.is_empty());
        }
        self.ring(world);
    }

    /// How many are bent as most are, in words.
    fn summary(&self) -> String {
        let count = self.bends.len();
        if count == 0 {
            return "there is no protein, with its backbone".into();
        }
        let of = |verdict: Verdict| {
            let found = self.bends.iter().filter(|bend| bend.verdict() == verdict);
            found.count() as f64 / count as f64 * 100.0
        };
        format!(
            "{count} residues: {:.1} % favoured, {:.1} % outliers",
            of(Verdict::Favoured),
            of(Verdict::Outlier)
        )
    }

    /// The square: how its kind is bent, and over it a dot for each residue of it.
    fn picture(&mut self, view: &View) -> Vec<u8> {
        let side = self.panel.pixels;
        if self
            .ground
            .as_ref()
            .is_none_or(|(kind, _)| *kind != self.kind)
        {
            self.ground = Some((self.kind, ground(self.kind, side)));
        }
        let mut picture = self
            .ground
            .as_ref()
            .map(|g| g.1.clone())
            .unwrap_or_default();
        let scale = side as f32 / self.panel.side;
        let selected = view.selected();
        let is_selected = |bend: &Bend| selected.is_some_and(|f| f.set.atoms[bend.atom as usize]);
        let mut shown: Vec<&Bend> = self.bends.iter().filter(|b| b.kind == self.kind).collect();
        // The doubtful over the others, and what is selected over all.
        shown.sort_by_key(|bend| (is_selected(bend), bend.verdict()));
        for bend in shown {
            let verdict = bend.verdict();
            let at = [along(bend.phi), 1.0 - along(bend.psi)].map(|part| part * side as f32);
            let radius = RADII[verdict as usize] * scale;
            if is_selected(bend) {
                dot(
                    &mut picture,
                    side,
                    at,
                    radius.max(2.4 * scale) + 2.0 * scale,
                    RING,
                );
            }
            if is_selected(bend) || verdict != Verdict::Favoured {
                dot(&mut picture, side, at, radius + scale, RIM);
            }
            dot(&mut picture, side, at, radius, DOTS[verdict as usize]);
        }
        picture
    }

    /// Puts a box round the dot the pointer is on.
    fn ring(&self, world: &mut World) {
        let side = self.panel.side;
        let round = self.over.map(|k| {
            let bend = &self.bends[k];
            let (left, top) = (
                GUTTER + along(bend.phi) * side - REACH,
                MARK + (1.0 - along(bend.psi)) * side - REACH,
            );
            let wide = 2.0 * REACH;
            [
                [left, top, wide, 1.0],
                [left, top + wide, wide, 1.0],
                [left, top, 1.0, wide],
                [left + wide, top, 1.0, wide],
            ]
        });
        for (k, node) in self.sides.into_iter().enumerate() {
            put(world, node, round.map(|round| round[k]));
        }
    }
}

/// `angle` in words: `−63°`.
fn degrees(angle: f64) -> String {
    format!("{angle:.0}°").replace('-', "−")
}

/// The square for `kind`, `side` pixels wide and high, with nothing on it: φ from the left, ψ from the foot.
fn ground(kind: Kind, side: usize) -> Vec<u8> {
    let angle = |k: usize| (k as f64 + 0.5) / side as f64 * 360.0 - 180.0;
    let mut picture = Vec::with_capacity(side * side * 4);
    for row in 0..side {
        for column in 0..side {
            let is_axis = row == side / 2 || column == side / 2;
            let verdict = kind.verdict(kind.share(angle(column), -angle(row)));
            let colour = match verdict {
                _ if is_axis => AXIS,
                Verdict::Favoured => FAVOURED,
                Verdict::Allowed => ALLOWED,
                Verdict::Outlier => NOWHERE,
            };
            picture.extend(colour);
            picture.push(255);
        }
    }
    picture
}

/// Draws a disc of `radius` about `at` in a picture `side` pixels wide, its edge smooth.
fn dot(picture: &mut [u8], side: usize, at: [f32; 2], radius: f32, colour: [u8; 3]) {
    let reach = |middle: f32| {
        let from = (middle - radius - 1.0).floor().max(0.0) as usize;
        from..((middle + radius + 1.0).ceil().max(0.0) as usize).min(side)
    };
    for row in reach(at[1]) {
        for column in reach(at[0]) {
            let [x, y] = [column as f32 + 0.5 - at[0], row as f32 + 0.5 - at[1]];
            let far = (x * x + y * y).sqrt();
            let part = (radius - far + 0.5).clamp(0.0, 1.0);
            let pixel = &mut picture[(row * side + column) * 4..][..3];
            for (under, over) in pixel.iter_mut().zip(colour) {
                let mixed = f32::from(*under) * (1.0 - part) + f32::from(over) * part;
                *under = mixed.round() as u8;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_square_has_helices_low_on_the_left_and_dots_where_they_belong() {
        let mut picture = ground(Kind::General, 90);
        let pixel = |picture: &[u8], x: usize, y: usize| {
            let at = (y * 90 + x) * 4;
            [picture[at], picture[at + 1], picture[at + 2]]
        };
        // φ −63°, ψ −42°: from the left, and from the top.
        let (x, y) = (29, 55);
        assert_eq!(pixel(&picture, x, y), FAVOURED);
        assert_eq!(pixel(&picture, 60, 67), NOWHERE);
        assert_eq!(pixel(&picture, 45, 3), AXIS);
        dot(&mut picture, 90, [29.5, 55.5], 2.0, DOTS[2]);
        assert_eq!(pixel(&picture, x, y), DOTS[2]);
        assert_eq!(pixel(&picture, x + 4, y), FAVOURED);
        // One at the very edge is drawn as far as there is square.
        dot(&mut picture, 90, [0.0, 90.0], 3.0, DOTS[1]);
        assert_eq!(pixel(&picture, 0, 89), DOTS[1]);
    }
}
