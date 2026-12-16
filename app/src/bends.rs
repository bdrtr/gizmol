//! How each amino acid of the proteins shown is bent, over how others of its kind are, in a square at the
//! foot of the window: its backbone, about its N–Cα along and about its Cα–C up, which is the Ramachandran
//! plot (`ramachandran`); or its side chain, about its first bond along and about its second up
//! (`rotamers`). One with a single bond to turn about has its place in the chain up the square instead.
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
use gizmol_core::rotamers::{self, side_chains, SideChain, KINDS};
use gizmol_core::Trajectory;

use crate::plots;
use crate::square::{self, a_button, is_clicked, put, GUTTER, LINE, MARK, POINTER_LAYER};
use crate::view::View;
use crate::widgets::{self, label, plain, write, Pointer, CLEAR, LABEL, LIT, QUIET};

/// The widths of the buttons of the kinds, three to a row or nine, and of those that step.
const TABS: [f32; 2] = [113.0, 35.0];
const STEP: f32 = 28.0;
/// What is under the square and over it, besides what every such panel has: two rows of kinds and the line
/// that steps through the doubtful.
const ROUND: f32 = 3.0 * (LINE + 4.0) + 4.0;

/// The square: where none is, where a few are, and where 98 in 100 are, sRGB 0–255.
const NOWHERE: [u8; 3] = [22, 25, 33];
const ALLOWED: [u8; 3] = [38, 58, 92];
const FAVOURED: [u8; 3] = [57, 96, 152];
/// The lines at no turn about either bond, or between what the angles of side chains keep to.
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

/// Which angles of the residues the square is of.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Angles {
    Backbones,
    SideChains,
}

impl Angles {
    const ALL: [Angles; 2] = [Angles::Backbones, Angles::SideChains];

    fn title(self) -> &'static str {
        match self {
            Angles::Backbones => "Ramachandran plot",
            Angles::SideChains => "Rotamers of the side chains",
        }
    }

    /// The kinds of residue there are, each with a square of its own.
    fn kinds(self) -> Vec<&'static str> {
        match self {
            Angles::Backbones => Kind::ALL.map(Kind::name).to_vec(),
            Angles::SideChains => KINDS.iter().map(|kind| kind.name).collect(),
        }
    }

    /// The angles at the left and at the foot of the square, and those that have their numbers.
    fn from(self) -> f64 {
        match self {
            Angles::Backbones => -180.0,
            Angles::SideChains => 0.0,
        }
    }

    fn numbered(self) -> &'static [f64] {
        match self {
            Angles::Backbones => &[-180.0, -90.0, 0.0, 90.0, 180.0],
            // Where the three rotamers about a bond are.
            Angles::SideChains => &[60.0, 180.0, 300.0],
        }
    }

    /// How far along a side of the square `angle` is, of 1.
    fn along(self, angle: f64) -> f32 {
        match self {
            // (180° is at the end, and −180° at the beginning)
            Angles::Backbones => ((angle + 180.0) / 360.0) as f32,
            Angles::SideChains => (angle.rem_euclid(360.0) / 360.0) as f32,
        }
    }

    /// Whether the residues of `kind` have two angles for the square.
    fn are_two(self, kind: usize) -> bool {
        self == Angles::Backbones || KINDS[kind].judged_by() > 1
    }
}

/// How the residues are bent.
pub enum Bent {
    Backbones(Vec<Bend>),
    SideChains(Vec<SideChain>),
}

impl Bent {
    fn of(angles: Angles, view: &View) -> Bent {
        let frame = view.trajectory.frames.at(view.frame());
        match angles {
            Angles::Backbones => {
                Bent::Backbones(bends(&view.trajectory, &view.polymer, frame.exact()))
            }
            Angles::SideChains => Bent::SideChains(side_chains(&view.trajectory, frame.exact())),
        }
    }

    /// A dot for each of them.
    fn dots(&self) -> Vec<Dot> {
        match self {
            Bent::Backbones(bends) => {
                let along = |angle| Angles::Backbones.along(angle);
                let dot = |bend: &Bend| Dot {
                    atom: bend.atom,
                    kind: bend.kind as usize,
                    at: [along(bend.phi), 1.0 - along(bend.psi)],
                    verdict: bend.verdict(),
                };
                bends.iter().map(dot).collect()
            }
            Bent::SideChains(sides) => {
                let kind = |side: &SideChain| {
                    let is_it = |kind: &rotamers::Kind| kind.name == side.kind.name;
                    KINDS.iter().position(is_it).unwrap_or_default()
                };
                let mut counts = [0; KINDS.len()];
                sides.iter().for_each(|side| counts[kind(side)] += 1);
                let mut before = [0; KINDS.len()];
                let along = |angle| Angles::SideChains.along(angle);
                let dot = |side: &SideChain| {
                    let kind = kind(side);
                    let down = match side.angles() {
                        [_, chi2, ..] if Angles::SideChains.are_two(kind) => 1.0 - along(*chi2),
                        _ => (before[kind] as f32 + 0.5) / counts[kind] as f32,
                    };
                    before[kind] += 1;
                    Dot {
                        atom: side.atom,
                        kind,
                        at: [along(side.angles()[0]), down],
                        verdict: side.verdict(),
                    }
                };
                sides.iter().map(dot).collect()
            }
        }
    }

    /// What is said of the residue of dot `k`.
    fn said(&self, k: usize, trajectory: &Trajectory) -> String {
        match self {
            Bent::Backbones(bends) => {
                let bend = &bends[k];
                let name = plots::residue_at(trajectory, bend.atom);
                let [phi, psi] = [bend.phi, bend.psi].map(degrees);
                format!("{name}: φ {phi}, ψ {psi}, {}", bend.verdict().name())
            }
            Bent::SideChains(sides) => {
                let side = &sides[k];
                let name = plots::residue_at(trajectory, side.atom);
                let angles: Vec<String> = side.angles().iter().copied().map(degrees).collect();
                let rotamer = side
                    .rotamer()
                    .map_or(String::new(), |name| format!("{name}, "));
                let verdict = side.verdict().name();
                format!("{name}: χ {}, {rotamer}{verdict}", angles.join(" "))
            }
        }
    }
}

/// One residue in the square.
pub struct Dot {
    /// The alpha carbon of its residue, and its kind, among [`Angles::kinds`].
    pub atom: u32,
    pub kind: usize,
    /// How far from the left it is and how far from the top, of 1.
    pub at: [f32; 2],
    pub verdict: Verdict,
}

/// The panel: its nodes, and what they show.
pub struct Panel {
    panel: square::Panel,
    /// The angles it is of, what has the buttons of their kinds, and those.
    angles: Angles,
    rows: [Entity; 2],
    tabs: [Vec<Entity>; 2],
    /// The doubtful ones: the one before, what is said, the one after, and all of them selected.
    back: Entity,
    doubt: Entity,
    on: Entity,
    all: Entity,
    /// What a box round the dot under the pointer is of.
    sides: [Entity; 4],
    /// The kind shown.
    kind: usize,
    /// How each residue is bent, the dots of that, and the angles, the count of loads and the frame it is
    /// of.
    bent: Bent,
    dots: Arc<Vec<Dot>>,
    of: Option<(Angles, u64, usize)>,
    /// The square under the dots, and the kind it is of.
    ground: Option<(usize, Vec<u8>)>,
    /// Whether the numbers beside it are those of two angles.
    numbered: Option<bool>,
    /// What is drawn: the kind, and the count of selections.
    drawn: Option<(usize, u64)>,
    /// The doubtful one that was gone to last, among them.
    at: Option<usize>,
    /// The residue the pointer is on.
    over: Option<usize>,
}

/// Makes the panel, for [`update`] to show.
pub fn setup(world: &mut World, font: FontId) {
    let panel = square::Panel::new(world, font, Angles::Backbones.title());
    let rows = TABS.map(|wide| {
        let count = (3.0 * TABS[0] / wide).floor();
        world.spawn_bundle(plain(
            Layout {
                flex_wrap: FlexWrap::Wrap,
                column_gap: Val::Px(4.0),
                row_gap: Val::Px(4.0),
                width: Val::Px(count * (wide + 4.0) - 4.0),
                ..Default::default()
            },
            CLEAR,
        ))
    });
    let tabs = Angles::ALL.map(|angles| {
        let a_tab = |name| {
            let tab = a_button(world, font, name, TABS[angles as usize]);
            world.add_child(rows[angles as usize], tab);
            tab
        };
        angles.kinds().into_iter().map(a_tab).collect()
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
    for row in rows {
        world.add_child(panel.root, row);
    }
    world.add_child(panel.root, steps);
    let sides = [HERE; 4].map(|colour| panel.a_box(world, colour, POINTER_LAYER));
    world.insert_resource(Panel {
        panel,
        angles: Angles::Backbones,
        rows,
        tabs,
        back,
        doubt,
        on,
        all,
        sides,
        kind: 0,
        bent: Bent::Backbones(Vec::new()),
        dots: Arc::default(),
        of: None,
        ground: None,
        numbered: None,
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
    pub tabs: Vec<Entity>,
    /// What is said of the doubtful ones, what goes on to the next, and what selects all of them.
    pub doubt: Entity,
    pub on: Entity,
    pub all: Entity,
    /// The residues.
    pub dots: Arc<Vec<Dot>>,
}

/// What the panel shows, if there is one.
pub fn shown(world: &World) -> Option<Shown> {
    let panel = world.get_resource::<Panel>()?;
    Some(Shown {
        root: panel.panel.root,
        said: panel.panel.said,
        close: panel.panel.close(),
        square: widgets::place(world, panel.panel.square).unwrap_or_default(),
        tabs: panel.tabs[panel.angles as usize].clone(),
        doubt: panel.doubt,
        on: panel.on,
        all: panel.all,
        dots: panel.dots.clone(),
    })
}

/// One frame: the residues measured where they were not, the pointer's doings, and the panel brought up to
/// both and to the view.
pub fn update(world: &mut World, view: &mut View, pointer: Pointer) {
    let Some(mut panel) = world.remove_resource::<Panel>() else {
        return;
    };
    if panel.panel.is_closed(world) {
        view.bends = None;
    }
    if let Some(angles) = view.bends {
        panel.measure(world, view, angles);
        panel.take_clicks(world, view);
        panel.point(world, view, pointer);
        panel.show(world, view);
    } else {
        // (measured anew when it is shown again)
        (panel.of, panel.over, panel.at) = (None, None, None);
    }
    widgets::display(world, panel.panel.root, view.bends.is_some());
    world.insert_resource(panel);
}

impl Panel {
    /// Measures the `angles` of the residues in the frame shown, unless that is done.
    fn measure(&mut self, world: &mut World, view: &View, angles: Angles) {
        let of = (angles, view.loaded, view.frame());
        if self.of == Some(of) {
            return;
        }
        let is_another = self.of.is_none_or(|was| (was.0, was.1) != (of.0, of.1));
        self.bent = Bent::of(angles, view);
        self.dots = Arc::new(self.bent.dots());
        (self.of, self.drawn) = (Some(of), None);
        if self.angles != angles {
            self.angles = angles;
            (self.ground, self.numbered, self.kind) = (None, None, 0);
        }
        if is_another {
            write(world, self.panel.title, angles.title(), LABEL);
            self.at = None;
            // A kind there is some of.
            if !self.dots.iter().any(|dot| dot.kind == self.kind) {
                self.kind = self.dots.iter().map(|dot| dot.kind).min().unwrap_or(0);
            }
        }
    }

    /// The doubtful ones, by their places among all.
    fn doubtful(&self) -> Vec<usize> {
        let is_one = |&k: &usize| self.dots[k].verdict == Verdict::Outlier;
        (0..self.dots.len()).filter(is_one).collect()
    }

    /// The buttons: another kind, another doubtful one, all of them.
    fn take_clicks(&mut self, world: &World, view: &mut View) {
        let mut tabs = self.tabs[self.angles as usize].iter();
        if let Some(k) = tabs.position(|&tab| is_clicked(world, tab)) {
            self.kind = k;
        }
        let doubtful = self.doubtful();
        let count = doubtful.len();
        if count == 0 {
            return;
        }
        if is_clicked(world, self.all) {
            let atoms: Vec<u32> = doubtful.iter().map(|&k| self.dots[k].atom).collect();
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
        let dot = &self.dots[doubtful[next]];
        self.kind = dot.kind;
        view.visit(dot.atom);
    }

    /// Finds the residue the pointer is on, and picks it where that is pressed.
    fn point(&mut self, world: &World, view: &mut View, pointer: Pointer) {
        self.over = None;
        let Some((corner, size)) = widgets::place(world, self.panel.square) else {
            return;
        };
        let near = |dot: &Dot| {
            let x = corner.x + dot.at[0] * size.x - pointer.at.0;
            let y = corner.y + dot.at[1] * size.y - pointer.at.1;
            (x * x + y * y).sqrt()
        };
        if !widgets::covers(world, self.panel.square, pointer.at) {
            return;
        }
        let shown = (0..self.dots.len()).filter(|&k| self.dots[k].kind == self.kind);
        let nearest = shown
            .map(|k| (near(&self.dots[k]), k))
            .min_by(|a, b| a.0.total_cmp(&b.0));
        self.over = nearest.filter(|(far, _)| *far <= REACH).map(|(_, k)| k);
        if let Some(k) = self.over.filter(|_| pointer.pressed) {
            let atom = self.dots[k].atom;
            match pointer.adding {
                true => view.gather(atom),
                false => view.click(Some(atom)),
            }
        }
    }

    /// Brings the nodes up to the residues, what is selected and where the pointer is.
    fn show(&mut self, world: &mut World, view: &View) {
        if self.panel.fit(world, ROUND) {
            (self.ground, self.numbered, self.drawn) = (None, None, None);
        }
        self.number(world);
        let now = (self.kind, view.selection_version());
        if self.drawn != Some(now) {
            self.drawn = Some(now);
            let picture = self.picture(view);
            self.panel.paint(world, &picture);
        }
        for (row, angles) in self.rows.into_iter().zip(Angles::ALL) {
            widgets::display(world, row, angles == self.angles);
        }
        let tabs = &self.tabs[self.angles as usize];
        let mut wrong = vec![0; tabs.len()];
        for dot in self
            .dots
            .iter()
            .filter(|dot| dot.verdict == Verdict::Outlier)
        {
            wrong[dot.kind] += 1;
        }
        let mut pointed_at = None;
        for (kind, (&tab, name)) in tabs.iter().zip(self.angles.kinds()).enumerate() {
            let is_over = widgets::is_over(world, tab);
            if is_over {
                pointed_at = Some(kind);
            }
            let lit = kind == self.kind || is_over;
            widgets::fill(world, tab, if lit { LIT } else { TAB_IDLE });
            let (said, ink) = match (wrong[kind], self.angles) {
                (0, _) => (name.to_string(), LABEL),
                // (a narrow one has no room for how many: its line says that)
                (_, Angles::SideChains) => (name.to_string(), WRONG),
                (count, Angles::Backbones) => (format!("{name}: {count}"), WRONG),
            };
            write(world, tab, &said, ink);
        }
        for step in [self.back, self.on, self.all] {
            let lit = widgets::is_over(world, step);
            widgets::fill(world, step, if lit { LIT } else { CLEAR });
        }
        let said = match self.over {
            Some(k) => self.bent.said(k, &view.trajectory),
            None => self.summary(pointed_at),
        };
        write(world, self.panel.said, &said, QUIET);
        let doubtful = self.doubtful();
        self.at = self.at.filter(|&at| at < doubtful.len());
        let said = match (self.at, doubtful.len()) {
            (_, 0) => "none is an outlier".into(),
            (None, 1) => "1 outlier".into(),
            (None, count) => format!("{count} outliers"),
            (Some(at), count) => {
                let name = plots::residue_at(&view.trajectory, self.dots[doubtful[at]].atom);
                format!("{name}, {} of {count}", at + 1)
            }
        };
        write(world, self.doubt, &said, LABEL);
        for node in [self.back, self.on, self.all] {
            widgets::display(world, node, !doubtful.is_empty());
        }
        self.ring(world);
    }

    /// Writes the angles beside the square, unless they are there.
    fn number(&mut self, world: &mut World) {
        let are_two = self.angles.are_two(self.kind);
        if self.numbered == Some(are_two) {
            return;
        }
        self.numbered = Some(are_two);
        let last = self.panel.side - 1.0;
        let numbers = self.angles.numbered().iter().map(|&angle| {
            let at = ((angle - self.angles.from()) / 360.0) as f32 * last;
            (at, are_two.then_some(last - at), degrees(angle_from(angle)))
        });
        let numbers: Vec<_> = numbers.collect();
        self.panel.number(world, &numbers);
    }

    /// How many are bent as most are, in words: of one `kind`, or of all.
    fn summary(&self, kind: Option<usize>) -> String {
        let of_it = (self.dots.iter()).filter(|dot| kind.is_none_or(|kind| dot.kind == kind));
        let mut counts = [0; 3];
        of_it.for_each(|dot| counts[dot.verdict as usize] += 1);
        let count: usize = counts.iter().sum();
        let kinds = self.angles.kinds();
        let what = kind.map_or("residues", |kind| kinds[kind]);
        if count == 0 {
            return match (kind, self.angles) {
                (Some(_), _) => format!("no {what}"),
                (_, Angles::Backbones) => "there is no protein, with its backbone".into(),
                (_, Angles::SideChains) => "no side chain is whole".into(),
            };
        }
        let of = |verdict: Verdict| counts[verdict as usize] as f64 / count as f64 * 100.0;
        format!(
            "{count} {what}: {:.1} % favoured, {:.1} % outliers",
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
            self.ground = Some((self.kind, ground(self.angles, self.kind, side)));
        }
        let mut picture = self
            .ground
            .as_ref()
            .map(|g| g.1.clone())
            .unwrap_or_default();
        let scale = side as f32 / self.panel.side;
        let selected = view.selected();
        let is_selected = |dot: &Dot| selected.is_some_and(|f| f.set.atoms[dot.atom as usize]);
        let of_it = self.dots.iter().filter(|dot| dot.kind == self.kind);
        let mut shown: Vec<&Dot> = of_it.collect();
        // The doubtful over the others, and what is selected over all.
        shown.sort_by_key(|dot| (is_selected(dot), dot.verdict));
        for one in shown {
            let verdict = one.verdict;
            let at = one.at.map(|part| part * side as f32);
            let radius = RADII[verdict as usize] * scale;
            if is_selected(one) {
                dot(
                    &mut picture,
                    side,
                    at,
                    radius.max(2.4 * scale) + 2.0 * scale,
                    RING,
                );
            }
            if is_selected(one) || verdict != Verdict::Favoured {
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
            let at = self.dots[k].at;
            let (left, top) = (GUTTER + at[0] * side - REACH, MARK + at[1] * side - REACH);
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

/// `angle`, of one counted up from 0 or from −180, as it is written: from −180 to 180.
fn angle_from(angle: f64) -> f64 {
    if angle > 180.0 {
        angle - 360.0
    } else {
        angle
    }
}

/// The square for `kind` of those `angles` have, `side` pixels wide and high, with nothing on it: the first
/// angle from the left, the second from the foot. Of a side chain that turns about more than two bonds, what
/// is thought of it as the others are best.
fn ground(angles: Angles, kind: usize, side: usize) -> Vec<u8> {
    let plane = match angles {
        Angles::Backbones => None,
        Angles::SideChains => Some(KINDS[kind].plane()),
    };
    let verdict = |first: f64, second: f64| match &plane {
        Some(plane) => rotamers::verdict(plane.share(first, second)),
        None => {
            let kind = Kind::ALL[kind];
            kind.verdict(kind.share(first, second))
        }
    };
    // Where the lines are, in parts of the side.
    let lines: &[f64] = match angles {
        Angles::Backbones => &[0.5],
        Angles::SideChains => &[1.0 / 3.0, 2.0 / 3.0],
    };
    let is_line = |k: usize| lines.iter().any(|at| k == (at * side as f64) as usize);
    let are_two = angles.are_two(kind);
    let angle = |k: f64| (k + 0.5) / side as f64 * 360.0 + angles.from();
    let mut picture = Vec::with_capacity(side * side * 4);
    for row in 0..side {
        for column in 0..side {
            let is_axis = is_line(column) || are_two && is_line(side - 1 - row);
            let colour = match verdict(angle(column as f64), angle((side - 1 - row) as f64)) {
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
        let mut picture = ground(Angles::Backbones, Kind::General as usize, 90);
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
