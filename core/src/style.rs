//! Representations: how a trajectory's atoms and bonds become the balls and sticks a viewer
//! draws. A style decides sizes and which shapes there are; colour is the atom's, looked up by
//! the index each shape carries, so how atoms are coloured can change apart from how they are
//! drawn. The cartoon draws proteins as ribbons ([`crate::cartoon`]), the surface as what water can
//! touch of them ([`crate::surface`]), and both the rest as balls and sticks; the see-through
//! surface is the one inside the other, and the sugar symbols a cartoon whose sugars are the solids that papers
//! draw them as ([`crate::sugars`]). Ball and stick, and the cartoon's ligands, draw a double or
//! triple bond the file states ([`Trajectory::orders`]) as two or three thinner sticks side by side,
//! and one it calls aromatic as two, the one on the ring's side broken in the middle.
//!
//! What of a system is drawn in which style is a [`crate::scene::Scene`]'s.
//!
//! **Adding a style** is a variant of [`Style`], its line in [`Style::ALL`], and its sizes in
//! [`Style::ball_radius`] and [`Style::stick_radius`].

use std::collections::{BTreeMap, HashMap};
use std::ops::Range;

use crate::bonds::Order;
use crate::model::distance;
use crate::polymer::Polymer;
use crate::sugars::{self, Sugar};
use crate::vector::{across, add, any_across, length, normalised, scale, sub};
use crate::{Particle, Trajectory};

/// How atoms and bonds are drawn.
#[doc(alias("representation"))]
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Style {
    /// Balls a quarter of the van der Waals radius, thin sticks: the default for small molecules.
    BallAndStick,
    /// Balls at the van der Waals radius, no sticks: the space each atom takes.
    SpaceFilling,
    /// Sticks, and balls as thick as the sticks to round their joints: the bonds, uncluttered.
    Licorice,
    /// Proteins as ribbons through their alpha carbons, coiled along helices and ending in arrows
    /// along strands; ligands, ions and anything else not a protein in ball and stick; water left
    /// out. The default for a system with a protein.
    Cartoon,
    /// Proteins, DNA and RNA as their molecular surface, what water can touch of them
    /// ([`crate::surface`]); what is not one of them as in the cartoon. With none of them, the
    /// surface of everything but water.
    Surface,
    /// The cartoon, all it draws, inside the surface, which a viewer draws see-through: how the
    /// chain runs under its surface, and what its pockets hold. Narrowed to a site, its atoms
    /// alone: the ribbons would stand before the pocket.
    SeeThrough,
    /// The cartoon, its sugars as the symbols of the nomenclature for them, joined by sticks
    /// ([`crate::sugars`]): a ball for a hexose, a cube for an N-acetylated one. Narrowed to a site, those of the
    /// site are atoms.
    Symbols,
}

impl Style {
    /// Every style, in the order a viewer offers them.
    pub const ALL: [Style; 7] = [
        Style::BallAndStick,
        Style::SpaceFilling,
        Style::Licorice,
        Style::Cartoon,
        Style::Surface,
        Style::SeeThrough,
        Style::Symbols,
    ];

    /// What a system is first shown in: a cartoon if it has a protein, DNA or RNA, else ball and
    /// stick.
    pub fn default_for(polymer: &Polymer) -> Style {
        if polymer.is_empty() {
            Style::BallAndStick
        } else {
            Style::Cartoon
        }
    }

    /// The style's name, for a viewer to show.
    pub fn name(self) -> &'static str {
        match self {
            Style::BallAndStick => "ball and stick",
            Style::SpaceFilling => "space filling",
            Style::Licorice => "licorice",
            Style::Cartoon => "cartoon",
            Style::Surface => "surface",
            Style::SeeThrough => "see-through surface",
            Style::Symbols => "sugar symbols",
        }
    }

    /// The style called `name`, in any case, its words apart by spaces or dashes: `space-filling`.
    pub fn named(name: &str) -> Option<Style> {
        Style::ALL.into_iter().find(|s| is_named(s.name(), name))
    }

    /// Whether the style draws the proteins, DNA and RNA as ribbons ([`crate::cartoon`]), drawn all
    /// or narrowed to a site (`in_site`).
    pub fn has_ribbons(self, in_site: bool) -> bool {
        matches!(self, Style::Cartoon | Style::Symbols) || self == Style::SeeThrough && !in_site
    }

    /// Whether the style draws the molecular surface ([`crate::surface`]).
    pub fn has_surface(self) -> bool {
        matches!(self, Style::Surface | Style::SeeThrough)
    }

    /// An atom's ball, or a bead's, Å.
    pub fn ball_radius(self, particle: Particle) -> f32 {
        let whole = particle.radius() as f32;
        // (a bead's is the larger part of it, as its sticks are thicker)
        let part = match particle {
            Particle::Atom(_) => 0.25,
            Particle::Bead(_) => 0.4,
        };
        match self {
            Style::SpaceFilling => whole,
            Style::Licorice => LICORICE * thickness(particle),
            _ => part * whole,
        }
    }

    /// A bond's stick, Å, between atoms; `None` when the style draws no sticks.
    pub fn stick_radius(self) -> Option<f32> {
        match self {
            Style::SpaceFilling => None,
            Style::Licorice => Some(LICORICE),
            _ => Some(0.12),
        }
    }

    /// The half of a bond's stick at `particle`, Å: a bead's thicker than an atom's.
    pub fn stick_radius_at(self, particle: Particle) -> Option<f32> {
        self.stick_radius()
            .map(|radius| radius * thickness(particle))
    }

    /// Whether the style draws a bond that is not single as two or three sticks side by side, each
    /// [`MULTIPLE`] as thick as a single bond's: not licorice, whose sticks are as thick as its
    /// balls, nor space filling, which has none.
    pub fn shows_orders(self) -> bool {
        !matches!(self, Style::SpaceFilling | Style::Licorice)
    }

    /// Whether the style draws atom `atom` as a ball, drawn whole or narrowed to a site it is or is
    /// not in (`in_site`): every atom, but for the cartoon's, which leaves out its proteins'
    /// (`polymer`'s) and water. With a site, the site's atoms only — and, for the cartoon, those
    /// besides its own. The surface's are the cartoon's but for what it goes round; the
    /// see-through surface's are the cartoon's, or the site's only.
    pub(crate) fn draws_atom(
        self,
        trajectory: &Trajectory,
        polymer: &Polymer,
        in_site: Option<bool>,
        atom: u32,
    ) -> bool {
        let i = atom as usize;
        let water = trajectory.is_water(i);
        let is_own = !(polymer.members[i] || water);
        match self {
            Style::Cartoon | Style::Symbols => in_site == Some(true) || is_own,
            Style::SeeThrough => in_site.unwrap_or(is_own),
            Style::Surface => !polymer.members[i] && in_site.unwrap_or(!water),
            _ => in_site.unwrap_or(true),
        }
    }
}

/// The balls and sticks of frame `frame`, positions relative to `origin` (Å), each atom in the
/// style `style` gives it, if it is drawn as a ball and is in that frame; the sticks
/// between the symbols of `drawn`; and the atoms that the residues drawn as ribbon, and the symbols, are picked by.
pub(crate) fn shapes(
    style: impl Fn(u32) -> Option<Style>,
    drawn: &Drawn,
    trajectory: &Trajectory,
    bonds: &[(u32, u32)],
    frame: usize,
    origin: [f64; 3],
) -> Shapes {
    let now = trajectory.frames.at(frame);
    let positions = &now.positions;
    let at = |i: u32| relative(positions[i as usize], origin);
    let styles = (0..trajectory.elements.len() as u32)
        .map(|atom| style(atom).filter(|_| now.has(atom as usize)))
        .collect::<Vec<Option<Style>>>();
    let balls = styles.iter().enumerate().filter_map(|(atom, style)| {
        let style = (*style)?;
        let particle = trajectory.particle(atom);
        Some(style.ball(particle, positions[atom], origin, atom as u32))
    });
    let handle = |trace| Ball {
        atom: trace,
        centre: at(trace),
        radius: HANDLE,
    };
    let orders = Orders::of(&styles, trajectory, bonds);
    let mut sticks = Vec::with_capacity(bonds.len() * 2);
    for &(i, j) in bonds {
        let (Some(of_i), Some(of_j)) = (styles[i as usize], styles[j as usize]) else {
            continue;
        };
        // Each half as its own atom's style has it.
        let at_particle =
            |style: Style, atom: u32| style.stick_radius_at(trajectory.particle(atom as usize));
        let halves = [at_particle(of_i, i), at_particle(of_j, j)];
        if halves == [None; 2] {
            continue;
        }
        let shown = of_i.shows_orders() && of_j.shows_orders();
        let order = orders.of_bond(i, j).filter(|_| shown);
        let lines = match order {
            None => 1,
            Some(Order::Double | Order::Aromatic) => 2,
            Some(Order::Triple) => 3,
        };
        // A single bond is one line along the bond; more are side by side across it, in the plane
        // of a third atom bonded to one end: a ring's plane, a carbonyl's.
        let side = match order {
            None => [0.0; 3],
            Some(Order::Aromatic) => orders.ring_side(positions, i, j),
            Some(_) => orders.side(positions, i, j),
        };
        let side = side.map(|v| v * MULTIPLE_SPACING);
        let (a, b) = (at(i), at(j));
        let thin = if lines == 1 { 1.0 } else { MULTIPLE };
        for line in 0..lines {
            let shift = line as f32 - (lines - 1) as f32 / 2.0;
            // Of an aromatic bond's two lines the last, on the ring's side, is broken in the middle.
            let gap = match order {
                Some(Order::Aromatic) if line == 1 => AROMATIC_GAP / 2.0,
                _ => 0.0,
            };
            for (atom, radius, first) in [(i, halves[0], true), (j, halves[1], false)] {
                let Some(radius) = radius.map(|r| r * thin) else {
                    continue;
                };
                let step = side.map(|v| v as f32 * radius);
                let moved = |p: [f32; 3]| [0, 1, 2].map(|k| p[k] + shift * step[k]);
                let (a, b) = (moved(a), moved(b));
                let along = |t: f32| [0, 1, 2].map(|k| a[k] * (1.0 - t) + b[k] * t);
                let (from, to) = match first {
                    true => (a, along(0.5 - gap)),
                    false => (along(0.5 + gap), b),
                };
                sticks.push(Stick {
                    atom,
                    from,
                    to,
                    radius,
                });
            }
        }
    }
    drawn.join(&styles, trajectory, bonds, positions, origin, &mut sticks);
    let symbols = drawn.symbols.iter().filter(|s| s.is_in(positions));
    let reached = symbols.map(|sugar| sugar.reached(positions, origin));
    let traces = drawn.traces.iter().map(|&(_, trace)| trace);
    Shapes {
        balls: balls.collect(),
        sticks,
        handles: traces.map(handle).chain(reached).collect(),
    }
}

/// What is drawn and not as balls: the residues a ribbon goes through, and the sugars that are symbols.
pub(crate) struct Drawn<'a> {
    /// The atoms of each such residue, and the one its ribbon passes through.
    pub traces: Vec<(Range<u32>, u32)>,
    /// The sugars.
    pub symbols: Vec<&'a Sugar>,
    /// Which atoms each surface covers.
    pub covers: Vec<&'a [bool]>,
}

/// What a bond ends in that is not between two balls.
#[derive(Clone, Copy, PartialEq)]
enum End {
    /// The middle of this sugar's symbol.
    Symbol(usize),
    /// A place: an atom's that is a ball or under a surface, or where a ribbon goes through the atom's residue.
    Place([f64; 3]),
}

impl Drawn<'_> {
    /// Adds to `sticks` those from each symbol to what its sugar is bonded to: the middle of another, an atom that
    /// is drawn in one of `styles`, the ribbon through the residue that the atom is of, or the atom under a surface.
    fn join(
        &self,
        styles: &[Option<Style>],
        trajectory: &Trajectory,
        bonds: &[(u32, u32)],
        positions: &[[f64; 3]],
        origin: [f64; 3],
        sticks: &mut Vec<Stick>,
    ) {
        if self.symbols.is_empty() {
            return;
        }
        let mut under: HashMap<u32, usize> = HashMap::new();
        for (k, sugar) in self.symbols.iter().enumerate() {
            under.extend(sugar.under.iter().map(|&atom| (atom, k)));
        }
        let mut traces: Vec<&(Range<u32>, u32)> = self.traces.iter().collect();
        traces.sort_by_key(|(atoms, _)| atoms.start);
        let now = |atom: u32| Some(positions[atom as usize]).filter(|p| p[0].is_finite());
        let end = |atom: u32| {
            if let Some(&k) = under.get(&atom) {
                return self.symbols[k].is_in(positions).then_some(End::Symbol(k));
            }
            if styles[atom as usize].is_some() {
                return now(atom).map(End::Place);
            }
            let next = traces.partition_point(|(atoms, _)| atoms.start <= atom);
            let before = next.checked_sub(1).map(|k| traces[k]);
            if let Some((_, trace)) = before.filter(|(atoms, _)| atoms.contains(&atom)) {
                return now(*trace).map(End::Place);
            }
            let is_covered = self.covers.iter().any(|covers| covers[atom as usize]);
            now(atom).filter(|_| is_covered).map(End::Place)
        };
        for &(i, j) in bonds {
            let is_one = |atom| under.contains_key(&atom);
            if !(is_one(i) || is_one(j)) {
                continue;
            }
            let (Some(a), Some(b)) = (end(i), end(j)) else {
                continue;
            };
            if a == b {
                continue;
            }
            let place = |end: End| match end {
                End::Symbol(k) => self.symbols[k].centre(positions),
                End::Place(place) => place,
            };
            let [from, to] = [a, b].map(|end| relative(place(end), origin));
            let half = [0, 1, 2].map(|k| (from[k] + to[k]) / 2.0);
            // Each half in the colour of its sugar's link; that of what is no symbol, in the other's.
            let owner = |one: End, other: End| match (one, other) {
                (End::Symbol(k), _) | (_, End::Symbol(k)) => self.symbols[k].trace(),
                _ => i,
            };
            // To an atom, such as a sulphate's oxygen, as thin as its own bonds.
            let is_ball = |atom: u32| styles[atom as usize].is_some() && !is_one(atom);
            let ball = [i, j].into_iter().find(|&atom| is_ball(atom));
            let thin = ball.and_then(|atom| {
                let particle = trajectory.particle(atom as usize);
                styles[atom as usize]?.stick_radius_at(particle)
            });
            let radius = thin.unwrap_or(sugars::LINK);
            for (atom, from, to) in [(owner(a, b), from, half), (owner(b, a), half, to)] {
                sticks.push(Stick {
                    atom,
                    from,
                    to,
                    radius,
                });
            }
        }
    }
}

impl Style {
    /// The ball of atom `atom`, an atom of an element or a bead, at `position`, relative to
    /// `origin`, as it is drawn.
    pub fn ball(self, particle: Particle, position: [f64; 3], origin: [f64; 3], atom: u32) -> Ball {
        Ball {
            atom,
            centre: relative(position, origin),
            radius: self.ball_radius(particle),
        }
    }
}

/// A double or triple bond's sticks, as thick as a single bond's times this.
pub const MULTIPLE: f32 = 0.6;
/// The distance between the middles of a double or triple bond's sticks, in their radii.
const MULTIPLE_SPACING: f64 = 3.0;
/// How much of an aromatic bond's second line is left out in its middle.
const AROMATIC_GAP: f32 = 0.16;
/// The most atoms of a ring looked for at an aromatic bond.
const LARGEST_RING: usize = 8;

/// The orders of the bonds a style draws, and what places their lines.
struct Orders<'a> {
    /// The trajectory's orders, if any style drawn shows them.
    stated: Option<&'a BTreeMap<(u32, u32), Order>>,
    /// Up to two atoms bonded to each atom: enough to find, for any bond, a third atom bonded to
    /// one of its ends. Empty when no order is shown.
    neighbours: Vec<[Option<u32>; 2]>,
    /// The atoms each atom of an aromatic ring has such a bond to.
    aromatic: HashMap<u32, Vec<u32>>,
}

impl<'a> Orders<'a> {
    fn of(
        styles: &[Option<Style>],
        trajectory: &'a Trajectory,
        bonds: &[(u32, u32)],
    ) -> Orders<'a> {
        let shows = styles.iter().flatten().any(|s| s.shows_orders());
        if !shows || trajectory.orders.is_empty() {
            return Orders {
                stated: None,
                neighbours: Vec::new(),
                aromatic: HashMap::new(),
            };
        }
        let mut neighbours = vec![[None; 2]; trajectory.elements.len()];
        for &(i, j) in bonds {
            for (atom, other) in [(i, j), (j, i)] {
                let slots = &mut neighbours[atom as usize];
                if let Some(free) = slots.iter_mut().find(|s| s.is_none()) {
                    *free = Some(other);
                }
            }
        }
        let mut aromatic: HashMap<u32, Vec<u32>> = HashMap::new();
        for (&(i, j), _) in trajectory
            .orders
            .iter()
            .filter(|(_, o)| **o == Order::Aromatic)
        {
            aromatic.entry(i).or_default().push(j);
            aromatic.entry(j).or_default().push(i);
        }
        Orders {
            stated: Some(&trajectory.orders),
            neighbours,
            aromatic,
        }
    }

    /// What bond `(i, j)` is, if it is not single.
    fn of_bond(&self, i: u32, j: u32) -> Option<Order> {
        self.stated?.get(&(i, j)).copied()
    }

    /// The unit direction across aromatic bond `(i, j)` to the middle of the smallest ring it is in;
    /// where it is in none, as [`side`](Self::side) has it.
    fn ring_side(&self, positions: &[[f64; 3]], i: u32, j: u32) -> [f64; 3] {
        let at = |atom: u32| positions[atom as usize];
        let along = sub(at(j), at(i));
        let inward = self.ring(i, j).map(|ring| {
            let sum = ring.iter().map(|&atom| at(atom)).fold([0.0; 3], add);
            across(sub(scale(sum, 1.0 / ring.len() as f64), at(i)), along)
        });
        match inward.filter(|v| length(*v) > 0.1) {
            Some(inward) => normalised(inward),
            None => self.side(positions, i, j),
        }
    }

    /// The atoms of the smallest ring of aromatic bonds that `(i, j)` is one of, if any is of no more
    /// than [`LARGEST_RING`].
    fn ring(&self, i: u32, j: u32) -> Option<Vec<u32>> {
        // Each atom reached from `i` not over the bond itself, and the one before it on the way.
        let mut reached = vec![(i, 0)];
        let (mut from, mut steps) = (0..1, 1);
        while steps < LARGEST_RING && !from.is_empty() {
            let end = reached.len();
            for k in from {
                let atom = reached[k].0;
                for &next in self.aromatic.get(&atom).into_iter().flatten() {
                    if (atom, next) == (i, j) || reached.iter().any(|&(of, _)| of == next) {
                        continue;
                    }
                    reached.push((next, k));
                    if next == j {
                        let mut ring = Vec::new();
                        let mut at = reached.len() - 1;
                        while at != 0 {
                            ring.push(reached[at].0);
                            at = reached[at].1;
                        }
                        ring.push(i);
                        return Some(ring);
                    }
                }
            }
            (from, steps) = (end..reached.len(), steps + 1);
        }
        None
    }

    /// The unit direction across bond `(i, j)` its lines are spread along: in the plane of a third
    /// atom bonded to either end, where there is one off the bond's line; else any.
    fn side(&self, positions: &[[f64; 3]], i: u32, j: u32) -> [f64; 3] {
        let (a, b) = (positions[i as usize], positions[j as usize]);
        let along = sub(b, a);
        let beside = |atom: u32, other: u32| -> Vec<u32> {
            let slots = self
                .neighbours
                .get(atom as usize)
                .copied()
                .unwrap_or_default();
            slots
                .into_iter()
                .flatten()
                .filter(|&n| n != other)
                .collect()
        };
        let thirds = beside(i, j).into_iter().chain(beside(j, i));
        thirds
            .map(|k| across(sub(positions[k as usize], a), along))
            .find(|v| length(*v) > 0.1)
            .map_or_else(|| any_across(along), normalised)
    }
}

/// `p` relative to `origin`, as drawn.
pub(crate) fn relative(p: [f64; 3], origin: [f64; 3]) -> [f32; 3] {
    [0, 1, 2].map(|k| (p[k] - origin[k]) as f32)
}

/// Whether what is called `name` is meant by `said`, in any case, its words apart by spaces or
/// dashes.
pub(crate) fn is_named(name: &str, said: &str) -> bool {
    let plain = |text: &str| text.trim().replace(' ', "-").to_lowercase();
    plain(name) == plain(said)
}

/// The radius of licorice's sticks and balls, Å.
const LICORICE: f32 = 0.2;
/// How much thicker a bead's sticks and licorice are than an atom's: less than beads are farther
/// apart than atoms, 4.7 Å to 1.5 Å, so that they stay sticks.
const BEAD_STICKS: f32 = 3.0;

/// How much thicker `particle`'s sticks are than an atom's.
fn thickness(particle: Particle) -> f32 {
    match particle {
        Particle::Atom(_) => 1.0,
        Particle::Bead(_) => BEAD_STICKS,
    }
}

/// How far from an alpha carbon or a C4′ a click on the cartoon picks it, Å: about the ribbon's
/// half-width.
const HANDLE: f32 = 1.2;

/// An atom, drawn as a sphere.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ball {
    /// The atom's index: what colours it.
    pub atom: u32,
    /// Å, relative to the origin asked for.
    pub centre: [f32; 3],
    /// Å.
    pub radius: f32,
}

/// Half a bond, drawn as a cylinder in its atom's colour.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Stick {
    /// The atom whose half this is: what colours it.
    pub atom: u32,
    /// Å, relative to the origin asked for.
    pub from: [f32; 3],
    /// Å, likewise.
    pub to: [f32; 3],
    /// Å.
    pub radius: f32,
}

impl Stick {
    /// Its length, Å.
    pub fn length(&self) -> f32 {
        distance(self.from.map(f64::from), self.to.map(f64::from)) as f32
    }

    /// A ball at its middle, as thick as it.
    pub fn middle(&self) -> Ball {
        Ball {
            atom: self.atom,
            centre: [0, 1, 2].map(|k| (self.from[k] + self.to[k]) / 2.0),
            radius: self.radius,
        }
    }

    /// Balls in its place, as thick as it and side by side: what stands for it where only balls are
    /// looked at.
    pub fn beads(&self) -> impl Iterator<Item = Ball> {
        let Stick {
            atom,
            from,
            to,
            radius,
        } = *self;
        let count = (self.length() / (2.0 * radius).max(0.4)).ceil().max(1.0) as usize;
        (0..count).map(move |k| {
            let along = (k as f32 + 0.5) / count as f32;
            let centre = [0, 1, 2].map(|i| from[i] + (to[i] - from[i]) * along);
            Ball {
                atom,
                centre,
                radius,
            }
        })
    }
}

/// What one frame draws as balls and sticks.
///
/// Their order is fixed: `balls` are the atoms drawn, in their order; `sticks` the bonds between two
/// of them, in their order, each as halves — from its first atom to the middle, then from the middle
/// to its second atom — one pair of halves for each of its lines (two for a double bond its styles
/// show and for an aromatic one, three for a triple). A half whose atom's style has no sticks is left
/// out.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Shapes {
    /// One per atom drawn.
    pub balls: Vec<Ball>,
    /// Two per line of each bond drawn, or none.
    pub sticks: Vec<Stick>,
    /// Atoms that can be picked though no ball is drawn for them: in a cartoon, each amino acid's
    /// alpha carbon and each nucleotide's C4′, where the band passes, and the carbon that a sugar's symbol
    /// stands at. Not drawn.
    pub handles: Vec<Ball>,
}

impl Shapes {
    /// Every ball a click can pick: those drawn, then the handles.
    pub fn pickable(&self) -> impl Iterator<Item = Ball> + '_ {
        self.balls.iter().chain(&self.handles).copied()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::colour::Colouring;
    use crate::formats::pdb;
    use crate::scene::{Part, Role, Scene};
    use crate::select::Selection;
    use crate::Element;
    use crate::{bonds, samples};

    /// What frame `frame` draws with everything in `style`, and `parts` besides.
    fn drawn(
        style: Style,
        (t, bonds): (&Trajectory, &[(u32, u32)]),
        parts: &[(&str, Role)],
        frame: usize,
        origin: [f64; 3],
    ) -> Shapes {
        let mut scene = Scene::of_all(style, Colouring::Standard);
        let of = |text: &str| Selection::parse(text).expect(text);
        let parts = parts
            .iter()
            .map(|&(text, role)| Part::new(of(text), role, 0));
        scene.parts.extend(parts);
        let polymer = Polymer::of(t);
        let plan = scene.plan(t, &polymer);
        plan.shapes(t, bonds, &polymer, frame, origin)
    }

    /// The first frame's, of everything.
    fn whole(style: Style, t: &Trajectory, bonds: &[(u32, u32)]) -> Shapes {
        drawn(style, (t, bonds), &[], 0, [0.0; 3])
    }

    #[test]
    fn each_style_draws_what_it_says() {
        let water = samples::water();
        let bonds = bonds::of(&water);
        let o = Element::O.vdw_radius() as f32;
        let polymer = Polymer::of(&water);
        let shapes = |style: Style| whole(style, &water, &bonds);

        let ball_and_stick = shapes(Style::BallAndStick);
        assert_eq!(
            (ball_and_stick.balls.len(), ball_and_stick.sticks.len()),
            (3, 4)
        );
        assert_eq!(ball_and_stick.balls[0].radius, 0.25 * o);

        let space = shapes(Style::SpaceFilling);
        assert_eq!((space.balls.len(), space.sticks.len()), (3, 0));
        assert_eq!(space.balls[0].radius, o);

        let licorice = shapes(Style::Licorice);
        assert_eq!(licorice.sticks.len(), 4);
        let stick = licorice.sticks[0].radius;
        assert!(licorice.balls.iter().all(|b| b.radius == stick));

        // With no protein, the cartoon is ball and stick, and nothing to pick but the balls.
        let cartoon = shapes(Style::Cartoon);
        assert_eq!(
            (cartoon.balls, cartoon.sticks),
            (ball_and_stick.balls, ball_and_stick.sticks)
        );
        assert!(cartoon.handles.is_empty());
        assert_eq!(Style::default_for(&polymer), Style::BallAndStick);
    }

    #[test]
    fn the_see_through_surface_holds_all_the_cartoon_draws() {
        let t = pdb::parse(include_str!("../tests/data/1bna.pdb")).expect("1BNA");
        let (bonds, polymer) = (crate::bonds::of(&t), Polymer::of(&t));
        let cartoon = whole(Style::Cartoon, &t, &bonds);
        let inside = whole(Style::SeeThrough, &t, &bonds);
        assert_eq!(inside, cartoon);
        assert_eq!(inside.handles.len(), polymer.nucleotide_count());
        // Of a site, its atoms alone: as ball and stick has them, and no ribbon to pick.
        let site = [("residues within 5 of chain A and 6", Role::Site)];
        let in_site = |style| drawn(style, (&t, &bonds), &site, 0, [0.0; 3]);
        let (plain, inside) = (in_site(Style::BallAndStick), in_site(Style::SeeThrough));
        assert!(!inside.balls.is_empty());
        assert_eq!(inside, plain);
        for style in Style::ALL {
            let ribbons = (style.has_ribbons(false), style.has_ribbons(true));
            assert_eq!(ribbons.1, [Style::Cartoon, Style::Symbols].contains(&style));
            assert_eq!(ribbons.0 && style.has_surface(), style == Style::SeeThrough);
        }
    }

    #[test]
    fn a_site_narrows_a_style_and_adds_to_the_cartoon() {
        let t =
            crate::formats::pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("crambin");
        let bonds = crate::bonds::of(&t);
        let polymer = Polymer::of(&t);
        let around = "residues within 5 of 29";
        let site = Selection::parse(around).and_then(|s| s.atoms(&t, &polymer, 0));
        let site = site.expect("a site");
        let inside = site.iter().filter(|&&s| s).count();
        for style in [Style::BallAndStick, Style::Cartoon] {
            let shapes = drawn(style, (&t, &bonds), &[(around, Role::Site)], 0, [0.0; 3]);
            // Crambin is all protein: in either style, the site's atoms and nothing else.
            assert_eq!(shapes.balls.len(), inside, "{}", style.name());
            assert!(shapes.balls.iter().all(|b| site[b.atom as usize]));
            assert!(shapes.sticks.iter().all(|s| site[s.atom as usize]));
            assert!(!shapes.sticks.is_empty());
        }
        // The cartoon keeps its handles on every amino acid, in the site or not.
        let narrowed = [(around, Role::Site)];
        let cartoon = drawn(Style::Cartoon, (&t, &bonds), &narrowed, 0, [0.0; 3]);
        assert_eq!(cartoon.handles.len(), 46);
    }

    #[test]
    fn a_hidden_chain_is_drawn_in_no_style() {
        let t = crate::formats::pdb::parse(include_str!("../tests/data/1bna.pdb")).expect("1BNA");
        let bonds = crate::bonds::of(&t);
        let hidden: Vec<bool> = t.labels.iter().map(|l| l.chain == "A").collect();
        let shapes = |style| {
            let parts = [("chain A", Role::Hidden)];
            drawn(style, (&t, &bonds), &parts, 0, [0.0; 3])
        };
        for style in Style::ALL {
            let shapes = shapes(style);
            assert!(
                shapes.balls.iter().all(|b| !hidden[b.atom as usize]),
                "{}",
                style.name()
            );
            assert!(shapes.sticks.iter().all(|s| !hidden[s.atom as usize]));
            assert!(shapes.handles.iter().all(|h| !hidden[h.atom as usize]));
        }
        // In ball and stick, chain B's atoms are all there; in the cartoon, its 12 handles.
        let all = shapes(Style::BallAndStick);
        assert_eq!(all.balls.len(), hidden.iter().filter(|&&h| !h).count());
        let cartoon = shapes(Style::Cartoon);
        assert_eq!(cartoon.handles.len(), 12);
    }

    #[test]
    fn a_cartoon_leaves_out_its_proteins_and_water_and_keeps_the_rest() {
        let mut t = pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("crambin reads");
        let protein = Polymer::of(&t);
        assert_eq!(Style::default_for(&protein), Style::Cartoon);
        // Crambin is all protein: no balls, no sticks, a handle on each alpha carbon.
        let bonds = bonds::of(&t);
        let all = whole(Style::Cartoon, &t, &bonds);
        assert_eq!(
            (all.balls.len(), all.sticks.len(), all.handles.len()),
            (0, 0, 46)
        );
        let ca = |i: usize| protein.backbones[0].residues[i].ca;
        assert_eq!(all.handles[3].atom, ca(3));
        assert_eq!(all.pickable().count(), 46);
        // Its last residue in a chain of its own is not a protein (one amino acid is no chain):
        // drawn in ball and stick, its bonds but not the peptide bond to the chain. Named water,
        // it is left out.
        let last = protein.backbones[0].residues[45].atoms.clone();
        for i in last.clone() {
            t.labels[i as usize].chain = "B".into();
        }
        let ligand = whole(Style::Cartoon, &t, &bonds);
        let atoms: Vec<u32> = ligand.balls.iter().map(|b| b.atom).collect();
        assert_eq!(atoms, last.clone().collect::<Vec<_>>());
        let inside = bonds
            .iter()
            .filter(|(i, j)| last.contains(i) && last.contains(j))
            .count();
        // A pair of halves for each line: two for each of Asn 46's double bonds (its carbonyl
        // and its amide's), from the dictionary.
        let doubles = t
            .orders
            .keys()
            .filter(|(i, j)| last.contains(i) && last.contains(j))
            .count();
        assert_eq!(doubles, 2);
        assert_eq!(ligand.sticks.len(), 2 * (inside + doubles));
        assert_eq!(ligand.pickable().count(), atoms.len() + 45);
        for i in last {
            t.labels[i as usize].residue = "HOH".into();
        }
        let water = whole(Style::Cartoon, &t, &bonds);
        assert!(water.balls.is_empty());
    }

    #[test]
    fn a_bond_is_two_halves_that_meet_in_the_middle() {
        let water = samples::water();
        let bonds = bonds::of(&water);
        let origin = [0.5, -1.0, 2.0];
        let shapes = drawn(Style::BallAndStick, (&water, &bonds), &[], 0, origin);
        for (k, &(i, j)) in bonds.iter().enumerate() {
            let (first, second) = (shapes.sticks[2 * k], shapes.sticks[2 * k + 1]);
            assert_eq!((first.atom, second.atom), (i, j));
            assert_eq!(first.from, shapes.balls[i as usize].centre);
            assert_eq!(first.to, second.from);
            assert_eq!(second.to, shapes.balls[j as usize].centre);
            let now = water.frames.at(0);
            let p = &now.positions;
            let bond = distance(p[i as usize], p[j as usize]) as f32;
            assert!((first.length() + second.length() - bond).abs() < 1e-5);
        }
        // Relative to the origin: the oxygen at (0, 0, 0) is drawn at −origin.
        assert_eq!(shapes.balls[0].centre, [-0.5, 1.0, -2.0]);
    }

    /// A molecule of `atoms` with the bonds distances show, and `orders` stated.
    fn with_orders(
        atoms: &[(Element, [f64; 3])],
        orders: &[((u32, u32), Order)],
    ) -> (Trajectory, Vec<(u32, u32)>) {
        let (elements, positions) = atoms.iter().copied().unzip();
        let mut t = Trajectory::single("", elements, positions);
        t.orders = orders.iter().copied().collect();
        let bonds = bonds::of(&t);
        (t, bonds)
    }

    /// The sticks of bond `(i, j)` that start at atom `i`: one per line.
    fn lines_from(shapes: &Shapes, i: u32, j: u32) -> Vec<Stick> {
        let pairs = shapes.sticks.chunks(2);
        let of_bond = pairs.filter(|pair| (pair[0].atom, pair[1].atom) == (i, j));
        of_bond.map(|pair| pair[0]).collect()
    }

    fn gap(a: [f32; 3], b: [f32; 3]) -> f32 {
        distance(a.map(f64::from), b.map(f64::from)) as f32
    }

    #[test]
    fn a_double_bond_is_two_thinner_sticks_in_the_molecule_s_plane() {
        // Acetate, flat in z = 0: its C=O stated double, C–O⁻ and C–C single.
        let (t, bonds) = with_orders(
            &[
                (Element::C, [0.0, 0.0, 0.0]),
                (Element::C, [1.52, 0.0, 0.0]),
                (Element::O, [2.15, 1.07, 0.0]),
                (Element::O, [2.15, -1.07, 0.0]),
            ],
            &[((1, 2), Order::Double)],
        );
        assert_eq!(bonds, [(0, 1), (1, 2), (1, 3)]);
        let shapes = whole(Style::BallAndStick, &t, &bonds);
        assert_eq!(
            shapes.sticks.len(),
            2 * 4,
            "two lines of C=O, one of each other bond"
        );
        let thin = 0.12 * MULTIPLE;
        let double = lines_from(&shapes, 1, 2);
        assert_eq!(double.len(), 2);
        let [one, other] = [double[0], double[1]];
        assert!(
            double.iter().all(|s| s.radius == thin && s.from[2] == 0.0),
            "{double:?}"
        );
        // Side by side, three radii apart, either side of the bond, parallel to it.
        assert!((gap(one.from, other.from) - 3.0 * thin).abs() < 1e-5);
        let middle = [0, 1, 2].map(|k| (one.from[k] + other.from[k]) / 2.0);
        assert!(gap(middle, [1.52, 0.0, 0.0]) < 1e-5);
        assert!((one.length() - other.length()).abs() < 1e-5);
        // The single bonds as before.
        for (i, j) in [(0, 1), (1, 3)] {
            let single = lines_from(&shapes, i, j);
            assert_eq!((single.len(), single[0].radius), (1, 0.12));
        }
        // Licorice and space filling show no orders.
        let licorice = whole(Style::Licorice, &t, &bonds);
        assert_eq!(licorice.sticks.len(), 2 * 3);
    }

    #[test]
    fn a_triple_bond_on_a_line_is_three_sticks_about_it() {
        // Hydrogen cyanide, H–C≡N on the x axis: no third atom off the bond's line.
        let (t, bonds) = with_orders(
            &[
                (Element::H, [-1.06, 0.0, 0.0]),
                (Element::C, [0.0, 0.0, 0.0]),
                (Element::N, [1.16, 0.0, 0.0]),
            ],
            &[((1, 2), Order::Triple)],
        );
        let shapes = whole(Style::Cartoon, &t, &bonds);
        let triple = lines_from(&shapes, 1, 2);
        assert_eq!(triple.len(), 3);
        let thin = 0.12 * MULTIPLE;
        assert_eq!(triple[1].from, [0.0; 3], "the middle line on the bond");
        for side in [triple[0], triple[2]] {
            assert!((gap(side.from, [0.0; 3]) - 3.0 * thin).abs() < 1e-5);
            assert!(side.from[0].abs() < 1e-6, "across the bond");
        }
    }

    #[test]
    fn an_aromatic_bond_is_a_line_and_one_broken_on_the_ring_s_side() {
        // Naphthalene's ten carbons, flat in z = 0: two hexagons that share a bond, 0–5.
        let (side, high) = (1.4, 1.4 * 3f64.sqrt() / 2.0);
        let hexagon = |x: f64| {
            [
                (1.0, 0.5),
                (1.0, -0.5),
                (0.0, -1.0),
                (-1.0, -0.5),
                (-1.0, 0.5),
                (0.0, 1.0),
            ]
            .map(|(i, k)| [x + i * high, k * side, 0.0])
        };
        let (left, right) = (hexagon(-high), hexagon(high));
        let atoms = [left[0], left[5], left[4], left[3], left[2], left[1]];
        let atoms = atoms
            .into_iter()
            .chain([right[5], right[0], right[1], right[2]]);
        let atoms: Vec<(Element, [f64; 3])> = atoms.map(|p| (Element::C, p)).collect();
        let pairs = [
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 4),
            (4, 5),
            (0, 5),
            (0, 6),
            (6, 7),
            (7, 8),
            (8, 9),
        ];
        let pairs = pairs.into_iter().chain([(5, 9)]);
        let orders: Vec<_> = pairs.map(|pair| (pair, Order::Aromatic)).collect();
        let (t, bonds) = with_orders(&atoms, &orders);
        assert_eq!(bonds.len(), 11, "{bonds:?}");
        let shapes = whole(Style::BallAndStick, &t, &bonds);
        assert_eq!(shapes.sticks.len(), 2 * 2 * 11);
        for pair in shapes.sticks.chunks(4) {
            let [first, second, broken, rest] = pair else {
                panic!("two lines of two halves")
            };
            assert_eq!(first.to, second.from, "one line is whole");
            let bond = first.length() + second.length();
            assert!((gap(broken.to, rest.from) - AROMATIC_GAP * bond).abs() < 1e-4);
            // Nearer the middle of a ring it is in; the bond between the two is in both.
            if (first.atom, second.atom) == (0, 5) {
                continue;
            }
            let nearest = |stick: &Stick| {
                let middles = [-high, high].map(|x| [x as f32, 0.0, 0.0]);
                let of = middles.map(|middle| gap(stick.from, middle));
                of[0].min(of[1])
            };
            assert!(
                nearest(broken) < nearest(first) - 0.05,
                "{broken:?} {first:?}"
            );
        }
    }

    #[test]
    fn an_atom_that_is_not_in_a_frame_is_not_drawn_in_it() {
        let mut t = samples::water_stretch(2);
        let bonds = bonds::of(&t);
        t.frames.edit(1).positions[2] = crate::model::NOWHERE;
        assert!(!t.is_of_several(), "the first has them all");
        for style in [Style::BallAndStick, Style::SpaceFilling, Style::Licorice] {
            let drawn = drawn(style, (&t, &bonds), &[], 1, [0.0; 3]);
            let balls: Vec<u32> = drawn.balls.iter().map(|b| b.atom).collect();
            assert_eq!(balls, [0, 1]);
            assert!(drawn.sticks.iter().all(|s| s.atom != 2 && s.length() > 0.0));
        }
    }

    #[test]
    fn the_frame_moves_shapes_and_changes_nothing_else() {
        let t = samples::water_stretch(8);
        let bonds = bonds::of(&t);
        // Of a lone molecule the surface style draws the surface, and no shapes.
        for style in Style::ALL.into_iter().filter(|&s| s != Style::Surface) {
            let first = whole(style, &t, &bonds);
            let later = drawn(style, (&t, &bonds), &[], 3, [0.0; 3]);
            assert_ne!(first, later, "{}", style.name());
            let who = |s: &Shapes| {
                let balls: Vec<_> = s.balls.iter().map(|b| (b.atom, b.radius)).collect();
                let sticks: Vec<_> = s.sticks.iter().map(|b| (b.atom, b.radius)).collect();
                (balls, sticks)
            };
            assert_eq!(who(&first), who(&later), "{}", style.name());
        }
    }
}
