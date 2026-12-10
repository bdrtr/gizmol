//! Representations: how a trajectory's atoms and bonds become the balls and sticks a viewer
//! draws. A style decides sizes and which shapes there are; colour is the atom's, looked up by
//! the index each shape carries, so how atoms are coloured can change apart from how they are
//! drawn. The cartoon draws proteins as ribbons ([`crate::cartoon`]), the surface as what water can
//! touch of them ([`crate::surface`]), and both the rest as balls and sticks; the see-through
//! surface is the one inside the other. What is drawn of the system, apart from how, is its [`Scope`]: a [`Site`] narrows any
//! style to its atoms, and adds them to the cartoon's; hidden atoms are drawn in none. Ball and
//! stick, and the cartoon's ligands, draw a double or triple bond the file states
//! ([`Trajectory::orders`]) as two or three thinner sticks side by side.
//!
//! **Adding a style** is a variant of [`Style`], its line in [`Style::ALL`], and its sizes in
//! [`Style::ball_radius`] and [`Style::stick_radius`].

use std::collections::BTreeMap;

use crate::model::distance;
use crate::polymer::{is_water, Polymer};
use crate::site::Site;
use crate::vector::{across, any_across, length, normalised, sub};
use crate::{surface, Element, Trajectory};

/// What of a system is drawn, apart from how: everything or a site, less the atoms hidden. The
/// default is everything.
#[derive(Clone, Copy, Debug, Default)]
pub struct Scope<'a> {
    /// The site the drawing is narrowed to, if it is.
    pub site: Option<&'a Site>,
    /// Whether each atom is hidden (its chain is); empty when none is.
    pub hidden: &'a [bool],
}

impl Scope<'_> {
    /// Whether atom `atom` is hidden.
    pub fn hides(&self, atom: u32) -> bool {
        self.hidden.get(atom as usize).copied().unwrap_or(false)
    }
}

/// How atoms and bonds are drawn.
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
}

impl Style {
    /// Every style, in the order a viewer offers them.
    pub const ALL: [Style; 6] = [
        Style::BallAndStick,
        Style::SpaceFilling,
        Style::Licorice,
        Style::Cartoon,
        Style::Surface,
        Style::SeeThrough,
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
        }
    }

    /// Whether the style draws the proteins, DNA and RNA as ribbons ([`crate::cartoon`]), drawn all
    /// or narrowed to a site (`in_site`).
    pub fn has_ribbons(self, in_site: bool) -> bool {
        self == Style::Cartoon || self == Style::SeeThrough && !in_site
    }

    /// Whether the style draws the molecular surface ([`crate::surface`]).
    pub fn has_surface(self) -> bool {
        matches!(self, Style::Surface | Style::SeeThrough)
    }

    /// An atom's ball, Å.
    pub fn ball_radius(self, element: Element) -> f32 {
        let vdw = element.vdw_radius() as f32;
        match self {
            Style::BallAndStick | Style::Cartoon | Style::Surface | Style::SeeThrough => 0.25 * vdw,
            Style::SpaceFilling => vdw,
            Style::Licorice => LICORICE,
        }
    }

    /// A bond's stick, Å; `None` when the style draws no sticks.
    pub fn stick_radius(self) -> Option<f32> {
        match self {
            Style::BallAndStick | Style::Cartoon | Style::Surface | Style::SeeThrough => Some(0.12),
            Style::SpaceFilling => None,
            Style::Licorice => Some(LICORICE),
        }
    }

    /// Whether the style draws a double or triple bond as two or three sticks side by side, each
    /// [`MULTIPLE`] as thick as a single bond's: not licorice, whose sticks are as thick as its
    /// balls, nor space filling, which has none.
    pub fn shows_orders(self) -> bool {
        !matches!(self, Style::SpaceFilling | Style::Licorice)
    }

    /// Whether the style draws atom `atom` as a ball: every atom, but for the cartoon's, which
    /// leaves out its proteins' (`polymer`'s) and water. With a site in `scope`, the site's atoms
    /// only — and, for the cartoon, the site's atoms besides its own. The surface's are what it
    /// does not enclose; the see-through surface's are the cartoon's, or the site's only. A hidden
    /// atom never.
    pub fn draws_atom(
        self,
        trajectory: &Trajectory,
        polymer: &Polymer,
        scope: Scope,
        atom: u32,
    ) -> bool {
        if scope.hides(atom) {
            return false;
        }
        let i = atom as usize;
        let in_site = scope.site.map(|s| s.atoms[i]);
        let water = trajectory
            .labels
            .get(i)
            .is_some_and(|l| is_water(&l.residue));
        match self {
            Style::Cartoon => in_site == Some(true) || !(polymer.members[i] || water),
            Style::SeeThrough => in_site.unwrap_or(!(polymer.members[i] || water)),
            Style::Surface => {
                !surface::encloses(trajectory, polymer, atom) && in_site.unwrap_or(!water)
            }
            _ => in_site.unwrap_or(true),
        }
    }

    /// The shapes for frame `frame`, positions relative to `origin` (Å); `polymer` is the
    /// trajectory's proteins, `scope` what of it is drawn.
    ///
    /// Their order is fixed: `balls` are the atoms drawn, in their order; `sticks` the bonds
    /// between two of them, in their order, each as halves — from its first atom to the middle,
    /// then from the middle to its second atom — one pair of halves for each of its lines (two
    /// for a double bond the style shows, three for a triple). Which atoms and bonds they are
    /// depends on the atoms, the bonds and the style, never on the frame: a viewer makes its
    /// shapes once and moves them frame by frame.
    pub fn shapes(
        self,
        trajectory: &Trajectory,
        bonds: &[(u32, u32)],
        polymer: &Polymer,
        scope: Scope,
        frame: usize,
        origin: [f64; 3],
    ) -> Shapes {
        let at = |i: u32| relative(trajectory.frames[frame].positions[i as usize], origin);
        let drawn = |atom: u32| self.draws_atom(trajectory, polymer, scope, atom);
        let balls = (0..trajectory.elements.len() as u32)
            .filter(|&atom| drawn(atom))
            .map(|atom| self.ball(trajectory, frame, origin, atom))
            .collect();
        let mut handles = Vec::new();
        if self.has_ribbons(scope.site.is_some()) {
            for (_, trace) in polymer.monomers().filter(|&(_, trace)| !scope.hides(trace)) {
                handles.push(Ball {
                    atom: trace,
                    centre: at(trace),
                    radius: HANDLE,
                });
            }
        }
        let mut sticks = Vec::new();
        if let Some(radius) = self.stick_radius() {
            let orders = Orders::of(self, trajectory, bonds);
            let positions = &trajectory.frames[frame].positions;
            sticks.reserve(bonds.len() * 2);
            for &(i, j) in bonds.iter().filter(|&&(i, j)| drawn(i) && drawn(j)) {
                let (a, b) = (at(i), at(j));
                let lines = orders.lines(i, j);
                // A single bond is one line along the bond; more are side by side across it, in
                // the plane of a third atom bonded to one end: a ring's plane, a carbonyl's.
                let (radius, step) = if lines == 1 {
                    (radius, [0.0; 3])
                } else {
                    let side = orders
                        .side(positions, i, j)
                        .map(|v| (v * MULTIPLE_SPACING) as f32);
                    (radius * MULTIPLE, side.map(|v| v * radius * MULTIPLE))
                };
                for line in 0..lines {
                    let shift = line as f32 - (lines - 1) as f32 / 2.0;
                    let moved = |p: [f32; 3]| [0, 1, 2].map(|k| p[k] + shift * step[k]);
                    let (a, b) = (moved(a), moved(b));
                    let middle = [0, 1, 2].map(|k| (a[k] + b[k]) / 2.0);
                    for (atom, from, to) in [(i, a, middle), (j, middle, b)] {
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
        Shapes {
            balls,
            sticks,
            handles,
        }
    }
}

impl Style {
    /// Atom `atom`'s ball in frame `frame`, relative to `origin`: the one [`shapes`](Self::shapes)
    /// draws for it.
    pub fn ball(self, trajectory: &Trajectory, frame: usize, origin: [f64; 3], atom: u32) -> Ball {
        Ball {
            atom,
            centre: relative(trajectory.frames[frame].positions[atom as usize], origin),
            radius: self.ball_radius(trajectory.elements[atom as usize]),
        }
    }
}

/// A double or triple bond's sticks, as thick as a single bond's times this.
pub const MULTIPLE: f32 = 0.6;
/// The distance between the middles of a double or triple bond's sticks, in their radii.
const MULTIPLE_SPACING: f64 = 3.0;

/// The orders of the bonds a style draws, and what places their lines.
struct Orders<'a> {
    /// The trajectory's orders, if the style shows them.
    stated: Option<&'a BTreeMap<(u32, u32), u8>>,
    /// Up to two atoms bonded to each atom: enough to find, for any bond, a third atom bonded to
    /// one of its ends. Empty when no order is shown.
    neighbours: Vec<[Option<u32>; 2]>,
}

impl<'a> Orders<'a> {
    fn of(style: Style, trajectory: &'a Trajectory, bonds: &[(u32, u32)]) -> Orders<'a> {
        if !style.shows_orders() || trajectory.orders.is_empty() {
            return Orders {
                stated: None,
                neighbours: Vec::new(),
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
        Orders {
            stated: Some(&trajectory.orders),
            neighbours,
        }
    }

    /// How many lines bond `(i, j)` is drawn with.
    fn lines(&self, i: u32, j: u32) -> u8 {
        let stated = self.stated.and_then(|orders| orders.get(&(i, j)));
        stated.copied().unwrap_or(1).max(1)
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
fn relative(p: [f64; 3], origin: [f64; 3]) -> [f32; 3] {
    [0, 1, 2].map(|k| (p[k] - origin[k]) as f32)
}

/// The radius of licorice's sticks and balls, Å.
const LICORICE: f32 = 0.2;

/// How far from an alpha carbon or a C4′ a click on the cartoon picks it, Å: about the ribbon's
/// half-width.
const HANDLE: f32 = 1.2;

/// An atom, drawn as a sphere.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ball {
    /// The atom's index: what colours it.
    pub atom: u32,
    /// Å, relative to the origin [`Style::shapes`] was given.
    pub centre: [f32; 3],
    /// Å.
    pub radius: f32,
}

/// Half a bond, drawn as a cylinder in its atom's colour.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Stick {
    /// The atom whose half this is: what colours it.
    pub atom: u32,
    /// Å, relative to the origin [`Style::shapes`] was given.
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
}

/// What one frame draws, in the order [`Style::shapes`] gives.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Shapes {
    /// One per atom drawn.
    pub balls: Vec<Ball>,
    /// Two per line of each bond drawn, or none.
    pub sticks: Vec<Stick>,
    /// Atoms that can be picked though no ball is drawn for them: in a cartoon, each amino acid's
    /// alpha carbon and each nucleotide's C4′, where the band passes. Not drawn.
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
    use crate::formats::pdb;
    use crate::{bonds, samples};

    #[test]
    fn each_style_draws_what_it_says() {
        let water = samples::water();
        let bonds = bonds::of(&water);
        let o = Element::O.vdw_radius() as f32;
        let polymer = Polymer::of(&water);
        let shapes =
            |style: Style| style.shapes(&water, &bonds, &polymer, Scope::default(), 0, [0.0; 3]);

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
        let c4 = polymer.nucleic[0].nucleotides[5].c4;
        let site = Site::around(&t, &[c4], 0, crate::site::REACH);
        let shapes = |style: Style, site: Option<&Site>| {
            let scope = Scope {
                site,
                ..Scope::default()
            };
            style.shapes(&t, &bonds, &polymer, scope, 0, [0.0; 3])
        };
        let (cartoon, inside) = (
            shapes(Style::Cartoon, None),
            shapes(Style::SeeThrough, None),
        );
        assert_eq!(inside, cartoon);
        assert_eq!(inside.handles.len(), polymer.nucleotide_count());
        // Of a site, its atoms alone: as ball and stick has them, and no ribbon to pick.
        let (plain, inside) = (
            shapes(Style::BallAndStick, site.as_ref()),
            shapes(Style::SeeThrough, site.as_ref()),
        );
        assert!(!inside.balls.is_empty());
        assert_eq!(inside, plain);
        for style in Style::ALL {
            let ribbons = (style.has_ribbons(false), style.has_ribbons(true));
            assert_eq!(ribbons.1, style == Style::Cartoon);
            assert_eq!(ribbons.0 && style.has_surface(), style == Style::SeeThrough);
        }
    }

    #[test]
    fn a_site_narrows_a_style_and_adds_to_the_cartoon() {
        let t =
            crate::formats::pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("crambin");
        let bonds = crate::bonds::of(&t);
        let polymer = Polymer::of(&t);
        let tyr = polymer.backbones[0].residues[28].ca;
        let site = Site::around(&t, &[tyr], 0, crate::site::REACH).expect("a site");
        let inside = site.atoms.iter().filter(|&&s| s).count();
        for style in [Style::BallAndStick, Style::Cartoon] {
            let scope = Scope {
                site: Some(&site),
                ..Scope::default()
            };
            let shapes = style.shapes(&t, &bonds, &polymer, scope, 0, [0.0; 3]);
            // Crambin is all protein: in either style, the site's atoms and nothing else.
            assert_eq!(shapes.balls.len(), inside, "{}", style.name());
            assert!(shapes.balls.iter().all(|b| site.atoms[b.atom as usize]));
            assert!(shapes.sticks.iter().all(|s| site.atoms[s.atom as usize]));
            assert!(!shapes.sticks.is_empty());
        }
        // The cartoon keeps its handles on every amino acid, in the site or not.
        let scope = Scope {
            site: Some(&site),
            ..Scope::default()
        };
        let cartoon = Style::Cartoon.shapes(&t, &bonds, &polymer, scope, 0, [0.0; 3]);
        assert_eq!(cartoon.handles.len(), 46);
    }

    #[test]
    fn a_hidden_chain_is_drawn_in_no_style() {
        let t = crate::formats::pdb::parse(include_str!("../tests/data/1bna.pdb")).expect("1BNA");
        let bonds = crate::bonds::of(&t);
        let polymer = Polymer::of(&t);
        let hidden = t.in_chains(&["A".to_string()]);
        let scope = Scope {
            hidden: &hidden,
            ..Scope::default()
        };
        for style in Style::ALL {
            let shapes = style.shapes(&t, &bonds, &polymer, scope, 0, [0.0; 3]);
            assert!(
                shapes.balls.iter().all(|b| !hidden[b.atom as usize]),
                "{}",
                style.name()
            );
            assert!(shapes.sticks.iter().all(|s| !hidden[s.atom as usize]));
            assert!(shapes.handles.iter().all(|h| !hidden[h.atom as usize]));
        }
        // In ball and stick, chain B's atoms are all there; in the cartoon, its 12 handles.
        let all = Style::BallAndStick.shapes(&t, &bonds, &polymer, scope, 0, [0.0; 3]);
        assert_eq!(all.balls.len(), hidden.iter().filter(|&&h| !h).count());
        let cartoon = Style::Cartoon.shapes(&t, &bonds, &polymer, scope, 0, [0.0; 3]);
        assert_eq!(cartoon.handles.len(), 12);
    }

    #[test]
    fn a_cartoon_leaves_out_its_proteins_and_water_and_keeps_the_rest() {
        let mut t = pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("crambin reads");
        let protein = Polymer::of(&t);
        assert_eq!(Style::default_for(&protein), Style::Cartoon);
        // Crambin is all protein: no balls, no sticks, a handle on each alpha carbon.
        let bonds = bonds::of(&t);
        let all = Style::Cartoon.shapes(&t, &bonds, &protein, Scope::default(), 0, [0.0; 3]);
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
        let polymer = Polymer::of(&t);
        let ligand = Style::Cartoon.shapes(&t, &bonds, &polymer, Scope::default(), 0, [0.0; 3]);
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
        let water =
            Style::Cartoon.shapes(&t, &bonds, &Polymer::of(&t), Scope::default(), 0, [0.0; 3]);
        assert!(water.balls.is_empty());
    }

    #[test]
    fn a_bond_is_two_halves_that_meet_in_the_middle() {
        let water = samples::water();
        let bonds = bonds::of(&water);
        let origin = [0.5, -1.0, 2.0];
        let shapes = Style::BallAndStick.shapes(
            &water,
            &bonds,
            &Polymer::of(&water),
            Scope::default(),
            0,
            origin,
        );
        for (k, &(i, j)) in bonds.iter().enumerate() {
            let (first, second) = (shapes.sticks[2 * k], shapes.sticks[2 * k + 1]);
            assert_eq!((first.atom, second.atom), (i, j));
            assert_eq!(first.from, shapes.balls[i as usize].centre);
            assert_eq!(first.to, second.from);
            assert_eq!(second.to, shapes.balls[j as usize].centre);
            let p = &water.frames[0].positions;
            let bond = distance(p[i as usize], p[j as usize]) as f32;
            assert!((first.length() + second.length() - bond).abs() < 1e-5);
        }
        // Relative to the origin: the oxygen at (0, 0, 0) is drawn at −origin.
        assert_eq!(shapes.balls[0].centre, [-0.5, 1.0, -2.0]);
    }

    /// A molecule of `atoms` with the bonds distances show, and `orders` stated.
    fn with_orders(
        atoms: &[(Element, [f64; 3])],
        orders: &[((u32, u32), u8)],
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
            &[((1, 2), 2)],
        );
        assert_eq!(bonds, [(0, 1), (1, 2), (1, 3)]);
        let shapes =
            Style::BallAndStick.shapes(&t, &bonds, &Polymer::of(&t), Scope::default(), 0, [0.0; 3]);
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
        let licorice =
            Style::Licorice.shapes(&t, &bonds, &Polymer::of(&t), Scope::default(), 0, [0.0; 3]);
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
            &[((1, 2), 3)],
        );
        let shapes =
            Style::Cartoon.shapes(&t, &bonds, &Polymer::of(&t), Scope::default(), 0, [0.0; 3]);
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
    fn the_frame_moves_shapes_and_changes_nothing_else() {
        let t = samples::water_stretch(8);
        let bonds = bonds::of(&t);
        let polymer = Polymer::of(&t);
        // Of a lone molecule the surface style draws the surface, and no shapes.
        for style in Style::ALL.into_iter().filter(|&s| s != Style::Surface) {
            let first = style.shapes(&t, &bonds, &polymer, Scope::default(), 0, [0.0; 3]);
            let later = style.shapes(&t, &bonds, &polymer, Scope::default(), 3, [0.0; 3]);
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
