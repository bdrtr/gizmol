//! Sugars, and the symbols that papers draw them by: the Symbol Nomenclature for Glycans (SNFG), as
//! <https://www.ncbi.nlm.nih.gov/glycans/snfg.html> has it. A hexose is a ball, one with an acetylated nitrogen a cube,
//! a pentose a star; glucose is blue, mannose green, galactose yellow.
//!
//! Which sugar a residue is, is told by its name: those of the PDB's components out of the wwPDB's dictionary, which has
//! the symbol of each (`packaging/sugars.py`), and those that the force fields CHARMM36 and GLYCAM06 give them. The
//! force fields' names are short and others may have them, so that such a residue is also to be made as that sugar
//! is. One is drawn as its symbol only where its ring is there: five to seven atoms, of which one is an oxygen.
//!
//! What a symbol stands for is the sugar. A sulphate or a phosphate on it is drawn as atoms beside it, as a paper
//! writes 6S beside the symbol; a methyl or an acetyl on an oxygen is not seen.

use std::collections::HashMap;
use std::ops::Range;
use std::sync::OnceLock;

use crate::mesh::TriMesh;
use crate::model::distance;
use crate::style::{relative, Ball};
use crate::vector::{add, any_across, cross, dot, length, normalised, scale, sub};
use crate::{Element, Trajectory};

/// The components of the PDB that each symbol is of, a symbol in a line.
const NAMES: &str = include_str!("sugars/names.txt");

/// How far apart two atoms of a sugar are at most that are bonded, Å.
const BONDED: f64 = 1.95;

/// How many atoms but hydrogens a residue that is a sugar has at most: twice what the largest of the PDB's has.
const MOST_ATOMS: usize = 56;
/// And how many of those each is bonded to.
const MOST_BONDS: usize = 6;

/// The solid that a symbol is drawn as.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Shape {
    /// A filled circle: the hexoses.
    Ball,
    /// A filled square: those with an acetylated nitrogen.
    Cube,
    /// A crossed square: those with a bare one.
    CrossedCube,
    /// A divided diamond: their acids.
    DividedDiamond,
    /// A filled triangle: those that lack an oxygen.
    Cone,
    /// A divided triangle: those with an acetylated nitrogen that lack an oxygen.
    DividedCone,
    /// A flat rectangle: those that lack two.
    Bar,
    /// A filled star: the pentoses.
    Star,
    /// A filled diamond: the sialic acids.
    Diamond,
    /// A flat hexagon: several others.
    Hexagon,
    /// A pentagon: others again, such as fructose.
    Pentagon,
}

impl Shape {
    /// What the solid is called.
    pub fn name(self) -> &'static str {
        match self {
            Shape::Ball => "ball",
            Shape::Cube => "cube",
            Shape::CrossedCube => "cube, half white",
            Shape::DividedDiamond => "diamond, half white",
            Shape::Cone => "cone",
            Shape::DividedCone => "cone, half white",
            Shape::Bar => "bar",
            Shape::Star => "star",
            Shape::Diamond => "diamond",
            Shape::Hexagon => "hexagon",
            Shape::Pentagon => "pentagon",
        }
    }
}

/// The colours of the nomenclature, sRGB.
const BLUE: [u8; 3] = [0, 114, 188];
const GREEN: [u8; 3] = [0, 166, 81];
const YELLOW: [u8; 3] = [255, 212, 0];
const ORANGE: [u8; 3] = [244, 121, 32];
const PINK: [u8; 3] = [246, 158, 161];
const PURPLE: [u8; 3] = [165, 67, 153];
const LIGHT_BLUE: [u8; 3] = [143, 204, 233];
const BROWN: [u8; 3] = [161, 122, 77];
const RED: [u8; 3] = [237, 28, 36];

/// The other half of a symbol of two colours.
pub const WHITE: [f32; 3] = [1.0; 3];

/// A sugar that has a symbol.
#[derive(Debug, PartialEq, Eq)]
pub struct Symbol {
    /// Its short name: `GlcNAc`.
    pub name: &'static str,
    /// What it is drawn as.
    pub shape: Shape,
    /// In which colour, sRGB.
    colour: [u8; 3],
}

impl Symbol {
    /// Its colour, sRGB 0–1.
    pub fn colour(&self) -> [f32; 3] {
        self.colour.map(|c| f32::from(c) / 255.0)
    }

    /// The sugar called `name`, as the nomenclature writes it.
    pub fn named(name: &str) -> Option<&'static Symbol> {
        SYMBOLS.iter().find(|symbol| symbol.name == name)
    }
}

const fn symbol(name: &'static str, shape: Shape, colour: [u8; 3]) -> Symbol {
    Symbol {
        name,
        shape,
        colour,
    }
}

/// Every sugar that the table or a force field names, in the order of the nomenclature.
pub static SYMBOLS: [Symbol; 57] = [
    symbol("Glc", Shape::Ball, BLUE),
    symbol("Man", Shape::Ball, GREEN),
    symbol("Gal", Shape::Ball, YELLOW),
    symbol("Gul", Shape::Ball, ORANGE),
    symbol("Alt", Shape::Ball, PINK),
    symbol("All", Shape::Ball, PURPLE),
    symbol("Tal", Shape::Ball, LIGHT_BLUE),
    symbol("Ido", Shape::Ball, BROWN),
    symbol("GlcNAc", Shape::Cube, BLUE),
    symbol("ManNAc", Shape::Cube, GREEN),
    symbol("GalNAc", Shape::Cube, YELLOW),
    symbol("GulNAc", Shape::Cube, ORANGE),
    symbol("AltNAc", Shape::Cube, PINK),
    symbol("AllNAc", Shape::Cube, PURPLE),
    symbol("TalNAc", Shape::Cube, LIGHT_BLUE),
    symbol("IdoNAc", Shape::Cube, BROWN),
    symbol("GlcN", Shape::CrossedCube, BLUE),
    symbol("ManN", Shape::CrossedCube, GREEN),
    symbol("GalN", Shape::CrossedCube, YELLOW),
    symbol("GlcA", Shape::DividedDiamond, BLUE),
    symbol("ManA", Shape::DividedDiamond, GREEN),
    symbol("GalA", Shape::DividedDiamond, YELLOW),
    symbol("GulA", Shape::DividedDiamond, ORANGE),
    symbol("AltA", Shape::DividedDiamond, PINK),
    symbol("AllA", Shape::DividedDiamond, PURPLE),
    symbol("TalA", Shape::DividedDiamond, LIGHT_BLUE),
    symbol("IdoA", Shape::DividedDiamond, BROWN),
    symbol("Qui", Shape::Cone, BLUE),
    symbol("Rha", Shape::Cone, GREEN),
    symbol("6dGul", Shape::Cone, ORANGE),
    symbol("Fuc", Shape::Cone, RED),
    symbol("QuiNAc", Shape::DividedCone, BLUE),
    symbol("FucNAc", Shape::DividedCone, RED),
    symbol("Oli", Shape::Bar, BLUE),
    symbol("Tyv", Shape::Bar, GREEN),
    symbol("Abe", Shape::Bar, ORANGE),
    symbol("Par", Shape::Bar, PINK),
    symbol("Dig", Shape::Bar, PURPLE),
    symbol("Ara", Shape::Star, GREEN),
    symbol("Lyx", Shape::Star, YELLOW),
    symbol("Xyl", Shape::Star, ORANGE),
    symbol("Rib", Shape::Star, PINK),
    symbol("Kdn", Shape::Diamond, GREEN),
    symbol("Neu5Ac", Shape::Diamond, PURPLE),
    symbol("Neu5Gc", Shape::Diamond, LIGHT_BLUE),
    symbol("LDmanHep", Shape::Hexagon, GREEN),
    symbol("Kdo", Shape::Hexagon, YELLOW),
    symbol("DDmanHep", Shape::Hexagon, PINK),
    symbol("MurNAc", Shape::Hexagon, PURPLE),
    symbol("MurNGc", Shape::Hexagon, LIGHT_BLUE),
    symbol("Mur", Shape::Hexagon, BROWN),
    symbol("Bac", Shape::Hexagon, BLUE),
    symbol("Api", Shape::Pentagon, BLUE),
    symbol("Fru", Shape::Pentagon, GREEN),
    symbol("Tag", Shape::Pentagon, YELLOW),
    symbol("Sor", Shape::Pentagon, ORANGE),
    symbol("Psi", Shape::Pentagon, PINK),
];

/// A sugar of a system that can be drawn as its symbol.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Sugar {
    /// Which it is.
    pub symbol: &'static Symbol,
    /// The atoms of its residue.
    pub atoms: Range<u32>,
    /// The atoms that the symbol stands for: those of the residue, but for a sulphate or a phosphate on it.
    pub under: Vec<u32>,
    /// Its ring, one after another: first the carbon that it is joined to the next by, last the oxygen.
    pub ring: Vec<u32>,
}

impl Sugar {
    /// The atom that stands for it: the carbon that joins it to the next.
    pub fn trace(&self) -> u32 {
        self.ring[0]
    }

    /// Whether all of its ring is where the atoms are `at`.
    pub(crate) fn is_in(&self, at: &[[f64; 3]]) -> bool {
        let mut places = self.ring.iter().map(|&atom| at[atom as usize]);
        places.all(|place| place[0].is_finite())
    }

    /// The middle of its ring where the atoms are `at`.
    pub fn centre(&self, at: &[[f64; 3]]) -> [f64; 3] {
        let places = self.ring.iter().map(|&atom| at[atom as usize]);
        scale(places.fold([0.0; 3], add), 1.0 / self.ring.len() as f64)
    }

    /// The ball that its symbol is picked by where the atoms are `at`, relative to `origin`.
    pub(crate) fn reached(&self, at: &[[f64; 3]], origin: [f64; 3]) -> Ball {
        Ball {
            atom: self.trace(),
            centre: relative(self.centre(at), origin),
            radius: REACH,
        }
    }
}

/// How near the pointer is to be to the middle of a symbol, Å.
const REACH: f32 = RADIUS as f32;

/// The sugars of `trajectory` whose residues are at `sites`, with their rings in the first frame.
pub(crate) fn of(trajectory: &Trajectory, sites: &[Range<u32>]) -> Vec<Sugar> {
    let now = trajectory.frames.at(0);
    let sugars = sites.iter().filter_map(|site| {
        let name = trajectory.labels[site.start as usize].residue.as_str();
        let named = Named::of(name)?;
        let made = Made::of(trajectory, site.clone(), &now.positions)?;
        Some(Sugar {
            symbol: named.symbol(&made)?,
            atoms: site.clone(),
            under: made.under,
            ring: made.ring,
        })
    });
    sugars.collect()
}

/// What a residue's name says it is.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Named {
    /// One of the PDB's components: this sugar.
    Component(&'static Symbol),
    /// By CHARMM36's name: this sugar, or one that is made from it, as glucosamine is from glucose.
    From(&'static str),
    /// By GLYCAM06's name: this sugar.
    As(&'static str),
}

impl Named {
    fn of(name: &str) -> Option<Named> {
        static KNOWN: OnceLock<HashMap<&'static str, &'static Symbol>> = OnceLock::new();
        let known = KNOWN.get_or_init(|| {
            let lines = NAMES.lines().filter_map(|line| {
                let mut words = line.split(' ');
                Some((Symbol::named(words.next()?)?, words))
            });
            let each = lines.flat_map(|(symbol, names)| names.map(move |name| (name, symbol)));
            each.collect()
        });
        if let Some(symbol) = known.get(name) {
            return Some(Named::Component(symbol));
        }
        let charmm = charmm(name).map(Named::From);
        charmm.or_else(|| glycam(name).map(Named::As))
    }

    /// The symbol of one that is `made` so; none where it is not made as its name says.
    fn symbol(self, made: &Made) -> Option<&'static Symbol> {
        let from = match self {
            Named::Component(symbol) => return Some(symbol),
            Named::From(name) => name,
            // (what it is made from has the first three letters of its name)
            Named::As(name @ "Neu5Ac") => name,
            Named::As(name) => &name[..3],
        };
        let is_hexose = Symbol::named(from).is_some_and(|s| s.shape == Shape::Ball);
        let ends = match (made.carbons, made.nitrogens, made.is_acid) {
            (6, 0, false) if is_hexose && !made.has_methyl => "",
            (6, 0, false) if ["Fuc", "Rha", "Qui"].contains(&from) && made.has_methyl => "",
            (6, 0, false) if ["Fru", "Psi", "Sor", "Tag"].contains(&from) => "",
            (6, 0, true) if is_hexose => "A",
            (6, 1, false) if is_hexose => "N",
            (8, 1, false) if is_hexose => "NAc",
            (5, 0, false) if ["Ara", "Lyx", "Rib", "Xyl"].contains(&from) => "",
            (11, 1, true) if from == "Neu5Ac" => "",
            _ => return None,
        };
        let name = format!("{from}{ends}");
        let is_it = !matches!(self, Named::As(said) if said != name);
        Symbol::named(&name).filter(|_| is_it)
    }
}

/// The sugar that CHARMM36 calls `name`, or that it is made from: `AGLC` and `BGLC` are the two ways round of
/// glucose, and `BGLCNA` is N-acetylglucosamine, or `BGLC` where a file has room for four letters.
fn charmm(name: &str) -> Option<&'static str> {
    let stem = name.strip_prefix(['A', 'B'])?;
    let hexoses = [
        ("GLC", "Glc"),
        ("MAN", "Man"),
        ("GAL", "Gal"),
        ("GUL", "Gul"),
        ("ALT", "Alt"),
        ("ALL", "All"),
        ("TAL", "Tal"),
        ("IDO", "Ido"),
    ];
    let whole = [
        ("FUC", "Fuc"),
        ("RHM", "Rha"),
        ("XYL", "Xyl"),
        ("XYF", "Xyl"),
        ("LYF", "Lyx"),
        ("RIB", "Rib"),
        ("ARB", "Ara"),
        ("FRU", "Fru"),
        ("NE5", "Neu5Ac"),
        ("NE5A", "Neu5Ac"),
        ("NE5AC", "Neu5Ac"),
    ];
    let is_made_of = |of: &str| {
        let rest = stem.strip_prefix(of);
        rest.is_some_and(|rest| ["", "N", "NA", "N0", "A", "A0"].contains(&rest))
    };
    let mut hexoses = hexoses.iter().filter(|(of, _)| is_made_of(of));
    let mut whole = whole.iter().filter(|(of, _)| stem == *of);
    hexoses.next().or_else(|| whole.next()).map(|(_, is)| *is)
}

/// The sugar that GLYCAM06 calls `name`. `4YB` is linked on at its fourth carbon (`0`
/// nowhere, and the last letters of the alphabet where there are several), N-acetylglucosamine (`Y`; in small letters the
/// mirror image), and has its first carbon one way round (`B`).
fn glycam(name: &str) -> Option<&'static str> {
    let mut letters = name.chars();
    let (linked, which) = (letters.next()?, letters.next()?);
    let is_linked = linked.is_ascii_digit() || ('P'..='Z').contains(&linked);
    // (of a glucosamine also what its nitrogen has on it)
    let last = letters.as_str();
    let is_whole = match which.to_ascii_uppercase() {
        'Y' => ["A", "B", "N", "n", "S", "s", "NP", "nP"].contains(&last),
        'Z' | 'U' => ["A", "B", "AP", "BP"].contains(&last),
        _ => ["A", "B", "D", "U"].contains(&last),
    };
    if !(is_linked && is_whole) {
        return None;
    }
    Some(match which.to_ascii_uppercase() {
        'G' => "Glc",
        'M' => "Man",
        'L' => "Gal",
        'Y' if ["A", "B"].contains(&last) => "GlcNAc",
        'Y' => "GlcN",
        'W' => "ManNAc",
        'V' => "GalNAc",
        'Z' => "GlcA",
        'O' => "GalA",
        'U' => "IdoA",
        'K' => "Gul",
        'E' => "Alt",
        'N' => "All",
        'T' => "Tal",
        'I' => "Ido",
        'F' => "Fuc",
        'H' => "Rha",
        'Q' => "Qui",
        'A' => "Ara",
        'D' => "Lyx",
        'R' => "Rib",
        'X' => "Xyl",
        'C' => "Fru",
        'P' => "Psi",
        'B' => "Sor",
        'J' => "Tag",
        'S' => "Neu5Ac",
        _ => return None,
    })
}

/// How a residue with one sugar's ring is made.
struct Made {
    ring: Vec<u32>,
    under: Vec<u32>,
    /// How many carbons and nitrogens the sugar has, and whether one of them has an acid's two oxygens.
    carbons: usize,
    nitrogens: usize,
    is_acid: bool,
    /// Whether a carbon outside the ring has no oxygen, as a fucose's sixth.
    has_methyl: bool,
}

impl Made {
    /// The residue `site`, its atoms `at` these places; none if it has no ring of a sugar, or more than one.
    fn of(trajectory: &Trajectory, site: Range<u32>, at: &[[f64; 3]]) -> Option<Made> {
        let element = |atom: u32| trajectory.elements[atom as usize];
        // Of several conformations the first.
        let letter = |atom: u32| trajectory.labels[atom as usize].alternate;
        let first = site.clone().find_map(letter);
        let is_first = |&atom: &u32| letter(atom).is_none_or(|letter| Some(letter) == first);
        let heavy = site.clone().filter(is_first);
        let heavy: Vec<u32> = heavy.filter(|&atom| element(atom) != Element::H).collect();
        if heavy.len() > MOST_ATOMS {
            return None;
        }
        let near = |atom: u32| {
            let place = at[atom as usize];
            let others = heavy.iter().copied().filter(move |&other| other != atom);
            others.filter(move |&other| distance(place, at[other as usize]) < BONDED)
        };
        let near: HashMap<u32, Vec<u32>> = heavy.iter().map(|&a| (a, near(a).collect())).collect();
        // (atoms on top of one another are no sugar, and would have ways round without end)
        if near.values().any(|beside| beside.len() > MOST_BONDS) {
            return None;
        }
        let is = |atom: &u32, of: Element| element(*atom) == of;

        let mut rings = Vec::new();
        for &oxygen in heavy.iter().filter(|atom| is(atom, Element::O)) {
            // The carbons on from it, and back to it: each ring both ways round.
            let mut paths: Vec<Vec<u32>> = vec![vec![oxygen]];
            while let Some(path) = paths.pop() {
                for &next in &near[&path[path.len() - 1]] {
                    if next == oxygen && path.len() >= 5 && path[1] < path[path.len() - 1] {
                        rings.push(path.clone());
                    } else if path.len() < 7 && is(&next, Element::C) && !path.contains(&next) {
                        paths.push([&path[..], &[next]].concat());
                    }
                }
            }
        }
        let [ring] = &mut rings[..] else {
            return None;
        };
        // From the carbon beside the oxygen that has the lower number.
        let number = |atom: u32| {
            let name = trajectory.labels[atom as usize].name.as_str();
            let digits = name.trim_start_matches(|c: char| !c.is_ascii_digit());
            digits.chars().next()
        };
        if number(ring[1]) > number(ring[ring.len() - 1]) {
            ring[1..].reverse();
        }
        ring.rotate_left(1);

        // A sulphate or a phosphate, with its oxygens. (one on a nitrogen leaves the nitrogen to the sugar)
        let is_middle = |atom: &&u32| {
            let organic = [Element::C, Element::N, Element::O];
            let on = [Element::N, Element::O];
            !organic.contains(&element(**atom))
                && near[atom].iter().all(|&other| on.contains(&element(other)))
        };
        let of_middle = |middle: &u32| {
            let its = near[middle].iter().copied();
            let oxygens = its.filter(|atom| is(atom, Element::O));
            oxygens.chain([*middle]).collect::<Vec<u32>>()
        };
        let middles = heavy.iter().filter(is_middle);
        let beside: Vec<u32> = middles.flat_map(of_middle).collect();
        let of_sugar = |of: Element| {
            let its = heavy.iter().filter(move |atom| is(atom, of));
            its.filter(|atom| !beside.contains(atom))
        };
        let oxygens = |atom: &u32| near[atom].iter().filter(|other| is(other, Element::O));
        let outside = of_sugar(Element::C).filter(|atom| !ring.contains(atom));
        let outside: Vec<usize> = outside.map(|atom| oxygens(atom).count()).collect();
        Some(Made {
            carbons: of_sugar(Element::C).count(),
            nitrogens: of_sugar(Element::N).count(),
            is_acid: outside.contains(&2),
            has_methyl: outside.contains(&0),
            under: site.filter(|atom| !beside.contains(atom)).collect(),
            ring: std::mem::take(ring),
        })
    }
}

/// How large a symbol is: from its middle, Å. Two sugars that are joined are 5 to 6 Å apart.
const RADIUS: f64 = 1.75;

/// How thick the stick is that joins two symbols, or one to what it is on: its radius, Å.
pub(crate) const LINK: f32 = 0.3;

/// Puts the symbols of those of `sugars` that are `drawn` into `mesh`, where the atoms are `at`, relative to
/// `origin`: what the `k`-th has in its colour is owned by `first + 2k`, and what it has in white by the next.
pub fn put(
    sugars: &[Sugar],
    drawn: &[bool],
    at: &[[f64; 3]],
    origin: [f64; 3],
    first: u32,
    mesh: &mut TriMesh,
) {
    let shown = sugars.iter().zip(drawn).enumerate();
    let shown: Vec<(usize, &Sugar)> = shown
        .filter(|(_, (sugar, drawn))| **drawn && sugar.is_in(at))
        .map(|(k, (sugar, _))| (k, sugar))
        .collect();
    // Round to the eye, and coarser in a fibre of thousands.
    let round = if shown.len() > 1000 { 16 } else { 40 };
    for (k, sugar) in shown {
        let owner = first + 2 * k as u32;
        let mut solid = Solid {
            mesh,
            axes: axes(sugar, at),
            centre: sub(sugar.centre(at), origin),
            owners: [owner, owner + 1],
        };
        solid.put(sugar.symbol.shape, round);
    }
}

/// The directions of a sugar's symbol: from the carbon that joins it to the next towards its far side, in the plane of
/// its ring; across that; and out of the plane.
fn axes(sugar: &Sugar, at: &[[f64; 3]]) -> [[f64; 3]; 3] {
    let centre = sugar.centre(at);
    let place = |k: usize| sub(at[sugar.ring[k % sugar.ring.len()] as usize], centre);
    let sides = (0..sugar.ring.len()).map(|k| cross(place(k), place(k + 1)));
    let out = normalised(sides.fold([0.0; 3], add));
    let along = scale(place(0), -1.0);
    let along = sub(along, scale(out, dot(along, out)));
    let along = match length(along) > 1e-6 {
        true => normalised(along),
        false => any_across(out),
    };
    [along, cross(out, along), out]
}

/// A polygon of `count` corners round the middle, the `k`-th `radius(k)` from it, the first ahead.
fn polygon(count: usize, radius: impl Fn(usize) -> f64) -> Vec<[f64; 2]> {
    let corner = |k: usize| {
        let (y, x) = (std::f64::consts::TAU * k as f64 / count as f64).sin_cos();
        [radius(k) * x, radius(k) * y]
    };
    (0..count).map(corner).collect()
}

/// A solid being put into a mesh, in directions of its own.
struct Solid<'a> {
    mesh: &'a mut TriMesh,
    axes: [[f64; 3]; 3],
    centre: [f64; 3],
    /// What its colour is owned by, and its white.
    owners: [u32; 2],
}

/// The colour of a face.
#[derive(Clone, Copy, PartialEq)]
enum Half {
    Coloured,
    White,
}

impl Solid<'_> {
    fn turned(&self, [x, y, z]: [f64; 3]) -> [f64; 3] {
        let [along, across, out] = self.axes;
        add(add(scale(along, x), scale(across, y)), scale(out, z))
    }

    /// A corner of it at `place`, facing `normal`, both in its own directions.
    fn corner(&mut self, place: [f64; 3], normal: [f64; 3], half: Half) -> u32 {
        let (place, normal) = (self.turned(place), self.turned(normalised(normal)));
        let mesh = &mut *self.mesh;
        (mesh.positions).push(add(self.centre, place).map(|v| v as f32));
        mesh.normals.push(normal.map(|v| v as f32));
        mesh.owner.push(self.owners[half as usize]);
        mesh.positions.len() as u32 - 1
    }

    /// A flat face with these `corners`, counter-clockwise from outside, which is convex.
    fn face(&mut self, corners: &[[f64; 3]], half: Half) {
        let normal = cross(sub(corners[1], corners[0]), sub(corners[2], corners[0]));
        let at: Vec<u32> = (corners.iter())
            .map(|&corner| self.corner(corner, normal, half))
            .collect();
        for k in 1..at.len() - 1 {
            self.mesh.triangles.push([at[0], at[k], at[k + 1]]);
        }
    }

    fn put(&mut self, shape: Shape, round: usize) {
        match shape {
            Shape::Ball => self.ball(round),
            Shape::Cube => self.cube(false),
            Shape::CrossedCube => self.cube(true),
            Shape::DividedDiamond => self.diamond(true),
            Shape::Diamond => self.diamond(false),
            Shape::Cone => self.cone(round, false),
            Shape::DividedCone => self.cone(round, true),
            Shape::Bar => self.slab(&[[1.9, 0.9], [-1.9, 0.9], [-1.9, -0.9], [1.9, -0.9]]),
            Shape::Star => self.slab(&polygon(10, |k| if k % 2 == 0 { 2.1 } else { 0.95 })),
            Shape::Hexagon => {
                let regular = polygon(6, |_| 2.0).into_iter();
                let flat: Vec<[f64; 2]> = regular.map(|[x, y]| [x, 0.65 * y]).collect();
                self.slab(&flat);
            }
            Shape::Pentagon => self.slab(&polygon(5, |_| RADIUS)),
        }
    }

    fn ball(&mut self, round: usize) {
        let half = round / 2;
        let turn = |k: usize, of: usize| std::f64::consts::PI * k as f64 / of as f64;
        let mut rows: Vec<Vec<u32>> = Vec::new();
        for i in 0..=half {
            let (down, height) = turn(i, half).sin_cos();
            let row = (0..=round).map(|k| {
                let (y, x) = turn(2 * (k % round), round).sin_cos();
                // (the two ends are one place, whatever the sine of half a turn comes to)
                let down = if i == 0 || i == half { 0.0 } else { down };
                let out = [down * x, down * y, height];
                self.corner(scale(out, RADIUS), out, Half::Coloured)
            });
            rows.push(row.collect());
        }
        for (i, pair) in rows.windows(2).enumerate() {
            for k in 0..round {
                let [a, b] = [pair[0][k], pair[0][k + 1]];
                let [c, d] = [pair[1][k], pair[1][k + 1]];
                if i > 0 {
                    self.mesh.triangles.push([a, c, b]);
                }
                if i + 1 < half {
                    self.mesh.triangles.push([b, c, d]);
                }
            }
        }
    }

    /// A cube; `crossed`, from corner to corner, one half of it is white.
    fn cube(&mut self, crossed: bool) {
        let h = 0.8 * RADIUS;
        let white = if crossed { Half::White } else { Half::Coloured };
        let at = |x: f64, y: f64, z: f64| [x * h, y * h, z * h];
        let [a, b, c, d] = [[1.0, 1.0], [-1.0, 1.0], [-1.0, -1.0], [1.0, -1.0]];
        let low = |[x, y]: [f64; 2]| at(x, y, -1.0);
        let high = |[x, y]: [f64; 2]| at(x, y, 1.0);
        // Cut through the corners a and c.
        self.face(&[high(a), high(b), high(c)], white);
        self.face(&[high(c), high(d), high(a)], Half::Coloured);
        self.face(&[low(c), low(b), low(a)], white);
        self.face(&[low(a), low(d), low(c)], Half::Coloured);
        for (from, to, half) in [
            (a, b, white),
            (b, c, white),
            (c, d, Half::Coloured),
            (d, a, Half::Coloured),
        ] {
            self.face(&[low(from), low(to), high(to), high(from)], half);
        }
    }

    /// Eight faces; `divided`, those of one end are white.
    fn diamond(&mut self, divided: bool) {
        let r = 1.25 * RADIUS;
        for x in [1.0, -1.0] {
            let half = match divided && x < 0.0 {
                true => Half::White,
                false => Half::Coloured,
            };
            for y in [1.0, -1.0] {
                for z in [1.0, -1.0] {
                    let mut corners = [[x * r, 0.0, 0.0], [0.0, y * r, 0.0], [0.0, 0.0, z * r]];
                    if x * y * z < 0.0 {
                        corners.reverse();
                    }
                    self.face(&corners, half);
                }
            }
        }
    }

    /// A cone that points away from what the sugar is joined to; `divided`, one side of it is white.
    fn cone(&mut self, round: usize, divided: bool) {
        let (tip, foot, radius) = (1.1 * RADIUS, -0.75 * RADIUS, 0.95 * RADIUS);
        let turn = |k: f64| (std::f64::consts::TAU * k / round as f64).sin_cos();
        let rim = |k: usize| {
            let (z, y) = turn((k % round) as f64);
            [foot, radius * y, radius * z]
        };
        let side = |k: f64| {
            let (z, y) = turn(k);
            [radius, (tip - foot) * y, (tip - foot) * z]
        };
        for k in 0..round {
            let half = match divided && k >= round / 2 {
                true => Half::White,
                false => Half::Coloured,
            };
            let at = k as f64;
            let corners = [
                self.corner([tip, 0.0, 0.0], side(at + 0.5), half),
                self.corner(rim(k), side(at), half),
                self.corner(rim(k + 1), side(at + 1.0), half),
            ];
            self.mesh.triangles.push(corners);
            self.face(&[[foot, 0.0, 0.0], rim(k + 1), rim(k)], half);
        }
    }

    /// What is flat: as high as thick, in the plane of the ring, with this `outline`, counter-clockwise, of which every corner
    /// is seen from the middle.
    fn slab(&mut self, outline: &[[f64; 2]]) {
        let h = 0.4 * RADIUS;
        let coloured = Half::Coloured;
        for k in 0..outline.len() {
            let ([ax, ay], [bx, by]) = (outline[k], outline[(k + 1) % outline.len()]);
            self.face(&[[0.0, 0.0, h], [ax, ay, h], [bx, by, h]], coloured);
            self.face(&[[0.0, 0.0, -h], [bx, by, -h], [ax, ay, -h]], coloured);
            let side = [[ax, ay, -h], [bx, by, -h], [bx, by, h], [ax, ay, h]];
            self.face(&side, coloured);
        }
    }
}

#[cfg(test)]
mod tests {
    use std::collections::{HashMap, HashSet};

    use super::*;
    use crate::colour::Colouring;
    use crate::formats::pdb;
    use crate::key::{self, Entry};
    use crate::polymer::Polymer;
    use crate::scene::{Part, Plan, Role, Scene};
    use crate::select::Selection;
    use crate::style::{Shapes, Style};
    use crate::{bonds, solid};

    const GLYCAN: &str = include_str!("../tests/data/3d11_glycan.pdb");
    const HEPARIN: &str = include_str!("../tests/data/1axm_heparin.pdb");

    fn names(trajectory: &Trajectory) -> Vec<&'static str> {
        let sugars = of(trajectory, &trajectory.sites());
        sugars.iter().map(|sugar| sugar.symbol.name).collect()
    }

    /// The glycan with the residue `from` called `to` and its first `lost` atoms left out.
    fn renamed(from: &str, to: &str, lost: usize) -> Vec<&'static str> {
        let mut seen = 0;
        let lines = GLYCAN.lines().filter_map(|line| {
            if !line.starts_with("HETATM") || &line[17..26] != from {
                return Some(line.to_string());
            }
            seen += 1;
            let written = format!("{}{to:<4}{}", &line[..17], &line[21..]);
            (seen > lost).then_some(written)
        });
        let lines: Vec<String> = lines.collect();
        names(&pdb::parse(&lines.join("\n")).expect("it reads"))
    }

    /// What is drawn of `trajectory` as `parts`.
    fn drawn(trajectory: &Trajectory, parts: &[(&str, Role)]) -> (Polymer, Plan, Shapes) {
        let polymer = Polymer::of(trajectory);
        let mut scene = Scene::of_all(Style::Symbols, Colouring::Chain);
        let parts = parts
            .iter()
            .map(|&(of, role)| Part::new(Selection::parse(of).expect(of), role, 0));
        scene.parts.extend(parts);
        let plan = scene.plan(trajectory, &polymer);
        let bonds = bonds::of(trajectory);
        let shapes = plan.shapes(trajectory, &bonds, &polymer, 0, [0.0; 3]);
        (polymer, plan, shapes)
    }

    #[test]
    fn the_table_names_known_sugars_and_each_component_once() {
        let mut seen = HashSet::new();
        for line in NAMES.lines() {
            let mut words = line.split(' ');
            let symbol = words.next().expect("a symbol");
            assert!(Symbol::named(symbol).is_some(), "{symbol}");
            assert!(words.all(|component| seen.insert(component)), "{line}");
        }
        assert_eq!(seen.len(), 276);
        for (component, symbol) in [("NAG", "GlcNAc"), ("BMA", "Man"), ("SIA", "Neu5Ac")] {
            let named = Named::of(component);
            assert_eq!(named, Symbol::named(symbol).map(Named::Component));
        }
        let called: HashSet<&str> = SYMBOLS.iter().map(|symbol| symbol.name).collect();
        assert_eq!(called.len(), SYMBOLS.len());
        // (no two sugars look alike)
        let looks: HashSet<_> = SYMBOLS.iter().map(|s| (s.shape, s.colour)).collect();
        assert_eq!(looks.len(), SYMBOLS.len());
    }

    #[test]
    fn a_sugar_is_found_with_its_ring() {
        let t = pdb::parse(GLYCAN).expect("it reads");
        let sugars = of(&t, &t.sites());
        let found: Vec<&str> = sugars.iter().map(|s| s.symbol.name).collect();
        assert_eq!(found, ["GlcNAc", "GlcNAc", "Man", "Man", "Man"]);
        let name = |&atom: &u32| t.labels[atom as usize].name.as_str();
        let ring: Vec<&str> = sugars[0].ring.iter().map(name).collect();
        assert_eq!(ring, ["C1", "C2", "C3", "C4", "C5", "O5"]);
        // The place that Mol* 5.14.0 has for it.
        let centre = sugars[0].centre(&t.frames.first().positions);
        assert!(distance(centre, [21.697, 10.928, 116.057]) < 0.002);
        // One whose ring is not whole is none.
        assert_eq!(
            renamed("NAG D   1", "NAG", 1),
            ["GlcNAc", "Man", "Man", "Man"]
        );
    }

    #[test]
    fn a_force_field_s_name_is_a_sugar_s_where_the_residue_is_made_as_one() {
        for (name, is) in [
            ("BGLC", Some("GlcNAc")), // of BGLCNA
            ("4YB", Some("GlcNAc")),
            ("VMB", None),
            ("ALA", None),
        ] {
            let found = renamed("NAG D   1", name, 0);
            assert_eq!(found.first(), is.as_ref().or(Some(&"GlcNAc")), "{name}");
            assert_eq!(found.len(), if is.is_some() { 5 } else { 4 }, "{name}");
        }
        for (name, is) in [
            ("AMAN", "Man"),
            ("VMA", "Man"),
            ("0LB", "Gal"),
            ("BGAL", "Gal"),
        ] {
            assert_eq!(renamed("BMA D   3", name, 0)[2], is, "{name}");
        }
        assert_eq!(
            renamed("BMA D   3", "0fA", 0).len(),
            4,
            "it lacks no oxygen"
        );
        let from = [
            ("ANE5AC", "Neu5Ac"),
            ("ANE5", "Neu5Ac"),
            ("AFUC", "Fuc"),
            ("BGLCA", "Glc"),
        ];
        for (name, is) in from {
            assert_eq!(Named::of(name), Some(Named::From(is)), "{name}");
        }
        for (name, is) in [
            ("0SA", "Neu5Ac"),
            ("2uA", "IdoA"),
            ("0VB", "GalNAc"),
            ("4Ys", "GlcN"),
        ] {
            assert_eq!(Named::of(name), Some(Named::As(is)), "{name}");
        }
        for other in [
            "ALA", "ARG", "HEM", "HOH", "BGLU", "A", "DA", "ROH", "4XY", "",
        ] {
            assert_eq!(Named::of(other), None, "{other}");
        }
    }

    #[test]
    fn symbols_stand_for_the_atoms_and_are_joined_by_sticks() {
        let t = pdb::parse(GLYCAN).expect("it reads");
        let (polymer, plan, shapes) = drawn(&t, &[]);
        assert!(shapes.balls.is_empty(), "the rest is a ribbon");
        assert_eq!(plan.symbols, [Some(0); 5]);
        // Four between the five of them and one to the protein, each of two halves.
        assert_eq!(shapes.sticks.len(), 10);
        let place = |k: usize| polymer.sugars[k].centre(&t.frames.first().positions);
        let first = relative(place(0), [0.0; 3]);
        assert!(shapes
            .sticks
            .iter()
            .any(|s| s.from == first || s.to == first));
        // A click takes the symbol: its ball is there, and stands for the carbon it is joined by.
        let handles = &shapes.handles;
        let symbols: Vec<u32> = handles[handles.len() - 5..]
            .iter()
            .map(|b| b.atom)
            .collect();
        let traces: Vec<u32> = polymer.sugars.iter().map(Sugar::trace).collect();
        assert_eq!(symbols, traces);
        // What the sticks are coloured by is in the key, and each symbol.
        let colours = plan.atom_colours(&t, &polymer);
        let its = Colouring::Chain.atoms(&t, &polymer);
        assert_eq!(colours[traces[0] as usize], its[traces[0] as usize]);
        let key = key::of(&plan, &t, &polymer, &[], None);
        let said: Vec<&str> = (key.iter())
            .filter_map(|entry| match entry {
                Entry::Colour(_, said) => Some(said.as_str()),
                Entry::Scale { .. } => None,
            })
            .collect();
        assert_eq!(said, ["chain A", "chain D", "Man (ball)", "GlcNAc (cube)"]);
    }

    #[test]
    fn a_sulphate_is_drawn_beside_its_sugar() {
        let t = pdb::parse(HEPARIN).expect("it reads");
        assert_eq!(names(&t), ["GlcN", "IdoA"]);
        let (_, _, shapes) = drawn(&t, &[]);
        let count = |of: &str| {
            let balls = shapes.balls.iter();
            let symbols = balls.map(|b| t.elements[b.atom as usize].symbol());
            symbols.filter(|&symbol| symbol == of).count()
        };
        // Three, one of them on the nitrogen, which is the sugar's.
        assert_eq!(["S", "O", "N", "C"].map(count), [3, 11, 0, 0]);
    }

    #[test]
    fn the_last_part_that_has_a_sugar_draws_it_and_a_site_has_its_atoms() {
        let t = pdb::parse(GLYCAN).expect("it reads");
        let licorice = Role::Drawn(Style::Licorice, Colouring::Standard);
        let (_, plan, shapes) = drawn(&t, &[("chain D and 1", licorice)]);
        assert_eq!(plan.symbols, [None, Some(0), Some(0), Some(0), Some(0)]);
        assert_eq!(shapes.balls.len(), 14);
        // (from the second's symbol to the first's carbon or oxygen)
        assert!(shapes.sticks.iter().any(|s| s.radius == LINK));
        let (_, plan, shapes) = drawn(&t, &[("chain D and 1", Role::Hidden)]);
        assert_eq!(plan.symbols[0], None);
        assert_eq!(shapes.balls.len(), 0);
        let (_, plan, shapes) = drawn(&t, &[("chain D and 1-2", Role::Site)]);
        assert_eq!(plan.symbols, [None, None, Some(0), Some(0), Some(0)]);
        assert_eq!(shapes.balls.len(), 28);
        // On a surface alone the first still has its stick, which goes to the atom under it.
        let mut scene = Scene::of_all(Style::Surface, Colouring::Standard);
        let again = Role::Drawn(Style::Symbols, Colouring::Standard);
        let sugars = Selection::parse("sugar").expect("a word");
        scene.parts.push(Part::new(sugars, again, 0));
        let polymer = Polymer::of(&t);
        let plan = scene.plan(&t, &polymer);
        assert!(plan.ribbons.iter().all(Option::is_none));
        let shapes = plan.shapes(&t, &bonds::of(&t), &polymer, 0, [0.0; 3]);
        assert_eq!(shapes.sticks.len(), 10);

        let (_, plan, _) = drawn(&t, &[("sugar", licorice), ("sugar and 3", again)]);
        assert_eq!(plan.symbols, [None, None, Some(2), None, None]);
    }

    #[test]
    fn atoms_on_top_of_one_another_are_no_sugar() {
        let t = pdb::parse(GLYCAN).expect("it reads");
        let mut one = t.clone();
        one.frames.edit(0).positions.fill([0.0; 3]);
        assert!(names(&one).is_empty());
    }

    #[test]
    fn sugars_can_be_selected() {
        let t = pdb::parse(GLYCAN).expect("it reads");
        let polymer = Polymer::of(&t);
        let count = |of: &str| {
            let atoms = Selection::parse(of).and_then(|s| s.atoms(&t, &polymer, 0));
            atoms.expect(of).iter().filter(|atom| **atom).count()
        };
        assert_eq!(count("sugar"), count("chain D"));
        assert_eq!(count("sugars and protein"), 0);
    }

    #[test]
    fn every_solid_is_closed_and_faces_outwards() {
        let t = pdb::parse(GLYCAN).expect("it reads");
        let at = &t.frames.first().positions;
        let mut sugar = of(&t, &t.sites()).remove(0);
        for symbol in &SYMBOLS {
            sugar.symbol = symbol;
            let centre = sugar.centre(at);
            let mut mesh = TriMesh::default();
            put(&[sugar.clone()], &[true], at, centre, 7, &mut mesh);
            let name = symbol.shape.name();
            // Each edge is of two triangles, which go along it in opposite ways.
            let place = |v: u32| mesh.positions[v as usize].map(|x| (x * 1e4).round() as i64);
            let mut edges: HashMap<_, i32> = HashMap::new();
            let mut volume = 0.0;
            for &[a, b, c] in &mesh.triangles {
                for (from, to) in [(a, b), (b, c), (c, a)] {
                    *edges.entry((place(from), place(to))).or_default() += 1;
                    *edges.entry((place(to), place(from))).or_default() -= 1;
                }
                let [p, q, r] = [a, b, c].map(|v| mesh.positions[v as usize].map(f64::from));
                let out = cross(sub(q, p), sub(r, p));
                volume += dot(p, cross(q, r)) / 6.0;
                assert!(length(out) > 1e-6, "{name}: a triangle of no size");
                for v in [a, b, c] {
                    let normal = mesh.normals[v as usize].map(f64::from);
                    assert!((length(normal) - 1.0).abs() < 1e-5, "{name}");
                    assert!(
                        dot(normal, normalised(out)) > 0.9,
                        "{name}: it faces inwards"
                    );
                }
            }
            assert!(edges.values().all(|&count| count == 0), "{name} is open");
            // About as large as each other, so that none stands out.
            assert!((6.0..24.0).contains(&volume), "{name}: {volume}");
            let reach = mesh.positions.iter().map(|p| length(p.map(f64::from)));
            assert!(reach.fold(0.0, f64::max) < 2.5, "{name}");
            let owners: HashSet<u32> = mesh.owner.iter().copied().collect();
            let halves = if name.ends_with("half white") { 2 } else { 1 };
            assert_eq!(owners.len(), halves, "{name}");
            assert!(owners.iter().all(|owner| [7, 8].contains(owner)));
        }
    }

    #[test]
    fn a_model_has_the_symbols_as_a_piece_of_their_own() {
        let t = pdb::parse(GLYCAN).expect("it reads");
        let (polymer, plan, shapes) = drawn(&t, &[]);
        let structure = crate::secondary::assign(&t, &polymer, 0);
        let fine = crate::cartoon::Resolution {
            sections: 4,
            sides: 8,
        };
        let mesh = plan.cartoon(&t, &polymer, &structure, 0, [0.0; 3], fine);
        let colours = plan.cartoon_colours(&t, &polymer, &structure);
        let pieces = solid::ribbons(&plan, &mesh, &colours);
        let called: Vec<&str> = pieces.iter().map(|piece| piece.name.as_str()).collect();
        assert_eq!(called, ["everything, ribbons", "everything, sugars"]);
        assert!(pieces[1].colours.contains(&SYMBOLS[1].colour()));
        let colours = plan.atom_colours(&t, &polymer);
        let sticks = solid::balls_and_sticks(&plan, &polymer, &shapes, &colours);
        assert_eq!(sticks.expect("a model").len(), 1, "the links");
    }
}
