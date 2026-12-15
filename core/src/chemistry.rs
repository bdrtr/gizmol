//! What an atom can do for the atoms around its molecule: give a hydrogen to a hydrogen bond or
//! take one, carry a charge, or be a carbon that water leaves alone. [`contacts`](crate::contacts)
//! are between such atoms.
//!
//! It is read off the bonds, their orders, and the hydrogens and charges the file has. A residue
//! whose file has none of its hydrogens is taken to be as in water at pH 7: carboxylic acids,
//! phosphates and sulfates without their proton, aliphatic amines, guanidines and amidines with one
//! more. Which way round histidine's ring has its hydrogens no such file says, so both of its
//! nitrogens give and take, and it may carry a charge. Where the orders are not known either, as
//! of a ligand in a PDB file, what is flat counts as having a double bond.

use std::collections::BTreeMap;
use std::ops::Range;

use crate::bonds::Order;
use crate::conformations::Together;
use crate::contacts::Group;
use crate::polymer::Polymer;
use crate::vector::{add, dot, length, normalised, sub};
use crate::{Element, Trajectory};

mod rings;

const N: Element = Element::N;
const O: Element = Element::O;
const C: Element = Element::C;
const H: Element = Element::H;

/// A C–O bond shorter than this, Å, whose order is not known is a double one, or a carboxylate's:
/// 1.23 and 1.25 in a structure, and 1.36 or more where it is single.
const SHORT_CO: f64 = 1.30;
/// The same of a triple C–N bond: 1.15, and 1.27 or more where it is double.
const SHORT_CN: f64 = 1.21;
/// The directions to three neighbours sum to nothing where they are in one plane with the atom, and
/// to 1 at a tetrahedron's corner; under this they are flat.
const FLAT: f64 = 0.5;
/// The cosine of the least angle between two neighbours of an atom that is flat: 115°, between a
/// tetrahedron's 109.5° and 120°. (A ring of five has less, but is known by its size.)
const WIDE: f64 = -0.4226;

/// Where an atom's hydrogens are, that it gives to hydrogen bonds.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum Gives {
    /// Where the file has them.
    Stated(Vec<u32>),
    /// One, pointing away from these neighbours: an amide's, a ring's.
    Away(Vec<u32>),
    /// Two, at the corners of a tetrahedron that these two neighbours leave: a secondary amine's.
    Corners([u32; 2]),
    /// Two in the plane of this neighbour and that neighbour's: an amide's NH₂.
    Flat([u32; 2]),
    /// On a cone about the bond to this neighbour, wherever it is best: a hydroxyl's, NH₃⁺'s.
    Turning(u32),
    /// Anywhere: water's.
    Free,
}

/// What every atom of a system can do.
#[derive(Clone, Debug, Default)]
pub struct Chemistry {
    near: Neighbours,
    /// The hydrogens each atom gives, if it does.
    pub(crate) gives: Vec<Option<Gives>>,
    /// Whether each takes a hydrogen.
    pub(crate) takes: Vec<bool>,
    /// Whether each is a carbon bonded to nothing but carbon and hydrogen.
    pub(crate) greasy: Vec<bool>,
    /// The charged group each is of, if it is of one.
    pub(crate) charged: Vec<Option<Charged>>,
    /// The positive ones of these, and the flat rings.
    pub(crate) positive: Vec<Group>,
    pub(crate) rings: Vec<Group>,
    /// The carbon of each chlorine, bromine and iodine, and whether each atom takes a halogen bond.
    pub(crate) halogen: Vec<Option<u32>>,
    pub(crate) takes_halogen: Vec<bool>,
    /// Whether each is a hydrogen, and whether a water's oxygen.
    hydrogen: Vec<bool>,
    pub(crate) water: Vec<bool>,
    /// Which residue each is of, else, where the file names none, which molecule.
    pub(crate) unit: Vec<u32>,
    /// Which structure each is of, and for each pair of them whether there are contacts between.
    structure: Vec<u32>,
    meet: Vec<Vec<bool>>,
    /// Which are there at the same time.
    together: Together,
    /// Where residues are in several conformations, the same of the system in each alone, and whether
    /// each atom is there then: an atom beside several has the neighbours of one at a time.
    pub(crate) alone: Vec<(Vec<bool>, Chemistry)>,
}

/// A charged group's atom.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Charged {
    /// Whether it is positive.
    pub is_positive: bool,
    /// Which group it is: its first atom.
    pub group: u32,
}

/// Each atom's neighbours along bonds.
#[derive(Clone, Debug, Default)]
struct Neighbours {
    start: Vec<u32>,
    all: Vec<u32>,
}

impl Neighbours {
    fn of(count: usize, bonds: &[(u32, u32)]) -> Neighbours {
        let mut start = vec![0u32; count + 1];
        for &(i, j) in bonds {
            start[i as usize + 1] += 1;
            start[j as usize + 1] += 1;
        }
        for k in 0..count {
            start[k + 1] += start[k];
        }
        let mut next = start.clone();
        let mut all = vec![0; 2 * bonds.len()];
        for &(i, j) in bonds {
            for (from, to) in [(i, j), (j, i)] {
                all[next[from as usize] as usize] = to;
                next[from as usize] += 1;
            }
        }
        Neighbours { start, all }
    }

    fn at(&self, atom: u32) -> &[u32] {
        let atom = atom as usize;
        &self.all[self.start[atom] as usize..self.start[atom + 1] as usize]
    }
}

/// How a nitrogen's or an oxygen's bonds are.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Bonding {
    Single,
    Double,
    Triple,
    Aromatic,
}

/// What is known of a system while its chemistry is worked out.
struct Reading<'a> {
    trajectory: &'a Trajectory,
    polymer: &'a Polymer,
    near: &'a Neighbours,
    positions: &'a [[f64; 3]],
    /// Whether the orders of each atom's bonds are known.
    known: Vec<bool>,
    /// Whether the file has hydrogens of each atom's residue.
    hydrogens: Vec<bool>,
    /// Each atom's charge, where the file gives whole ones.
    formal: Option<&'a [f32]>,
}

impl Chemistry {
    /// What the atoms of `trajectory` can do, whose chains are `polymer` and whose bonds are `bonds`
    /// ([`bonds::of`](crate::bonds::of)).
    pub fn of(trajectory: &Trajectory, polymer: &Polymer, bonds: &[(u32, u32)]) -> Chemistry {
        let together = Together::of(trajectory);
        let alone = together.each().into_iter().map(|is_there| {
            let is_bond = |(i, j): &&(u32, u32)| is_there[*i as usize] && is_there[*j as usize];
            let bonds: Vec<(u32, u32)> = bonds.iter().filter(is_bond).copied().collect();
            let chemistry = Chemistry::of_one(trajectory, polymer, &bonds, together.clone());
            (is_there, chemistry)
        });
        let alone = alone.collect();
        Chemistry {
            alone,
            ..Chemistry::of_one(trajectory, polymer, bonds, together)
        }
    }

    /// The same of a system that has one conformation of each residue.
    fn of_one(
        trajectory: &Trajectory,
        polymer: &Polymer,
        bonds: &[(u32, u32)],
        together: Together,
    ) -> Chemistry {
        let count = trajectory.elements.len();
        let near = Neighbours::of(count, bonds);
        let first = trajectory.frames.first();
        let unit = units(trajectory, &near);
        // Of a residue, or of a molecule: whether the file has orders for it, and hydrogens.
        let mut of_unit = vec![(false, false); count];
        for &(i, _) in trajectory.orders.keys() {
            of_unit[unit[i as usize] as usize].0 = true;
        }
        for (i, element) in trajectory.elements.iter().enumerate() {
            let of = &mut of_unit[unit[i] as usize];
            of.0 |= trajectory.states_bonds_of(i);
            of.1 |= *element == H;
        }
        let charges = Some(&trajectory.charges[..]).filter(|c| c.len() == count);
        let is_whole = |charges: &&[f32]| charges.iter().all(|c| c.fract().abs() < 1e-3);
        let reading = Reading {
            trajectory,
            polymer,
            near: &near,
            positions: &first.positions,
            known: unit.iter().map(|&u| of_unit[u as usize].0).collect(),
            hydrogens: unit.iter().map(|&u| of_unit[u as usize].1).collect(),
            formal: charges.filter(is_whole),
        };
        let charged = reading.charged();
        let polar = (0..count as u32).map(|i| reading.polar(i, &charged));
        let (gives, takes) = polar.unzip();
        let greasy = (0..count as u32).map(|i| reading.is_greasy(i)).collect();
        let structure = (0..count).map(|i| trajectory.structure_of(i) as u32);
        let is_water = |i: usize| trajectory.elements[i] == O && trajectory.is_water(i);
        let takes: Vec<bool> = takes;
        let takes_halogen = (0..count as u32).map(|i| {
            let is_end = || reading.heavy(i).count() == 1;
            (takes[i as usize] && reading.heavy(i).next().is_some())
                || (trajectory.elements[i as usize].symbol() == "S" && is_end())
        });
        Chemistry {
            positive: positive(&charged),
            rings: reading.rings(),
            halogen: (0..count as u32).map(|i| reading.halogen(i)).collect(),
            takes_halogen: takes_halogen.collect(),
            hydrogen: trajectory.elements.iter().map(|e| *e == H).collect(),
            water: (0..count).map(is_water).collect(),
            gives,
            takes,
            greasy,
            charged,
            structure: structure.collect(),
            meet: reading.meet(),
            unit,
            near,
            together,
            alone: Vec::new(),
        }
    }

    /// Whether atoms `a` and `b` are ones there can be a contact between: not both of one molecule
    /// with three bonds or fewer between them, and of two structures, not of two that are laid over
    /// one another; nor two that are never there together, of a residue in several conformations.
    pub(crate) fn can_meet(&self, a: u32, b: u32) -> bool {
        let (of_a, of_b) = (self.structure[a as usize], self.structure[b as usize]);
        match of_a == of_b {
            true => self.together.are(a, b) && !self.is_within(a, b, 3),
            false => self.meet[of_a as usize][of_b as usize],
        }
    }

    /// The neighbours of `atom` that are not hydrogens.
    pub(crate) fn heavy(&self, atom: u32) -> impl Iterator<Item = u32> + '_ {
        let near = self.near.at(atom).iter().copied();
        near.filter(|&n| !self.hydrogen[n as usize])
    }

    /// Whether `b` is at most `bonds` bonds from `a`.
    fn is_within(&self, a: u32, b: u32, bonds: usize) -> bool {
        let further = |&next: &u32| bonds > 0 && self.is_within(next, b, bonds - 1);
        a == b || (bonds > 0 && self.near.at(a).iter().any(further))
    }
}

/// The positive groups of `charged`.
fn positive(charged: &[Option<Charged>]) -> Vec<Group> {
    let each = (0..)
        .zip(charged)
        .filter_map(|(atom, of)| Some((atom, (*of)?)));
    let mut groups: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    for (atom, of) in each.filter(|(_, of)| of.is_positive) {
        groups.entry(of.group).or_default().push(atom);
    }
    let groups = groups.values().filter_map(|atoms| Group::of(atoms));
    groups.collect()
}

/// Which residue each atom is of, by the first atom of it; where the file names none, which molecule.
fn units(trajectory: &Trajectory, near: &Neighbours) -> Vec<u32> {
    let mut unit: Vec<u32> = (0..trajectory.elements.len() as u32).collect();
    let residues: Vec<Range<u32>> = trajectory.residues().collect();
    let is_named = |r: &Range<u32>| !trajectory.labels[r.start as usize].is_blank();
    let owners = trajectory.residues_owning(&residues);
    for (residue, owner) in residues.iter().zip(owners) {
        if is_named(residue) {
            let range = residue.start as usize..residue.end as usize;
            unit[range].fill(residues[owner].start);
        }
    }
    let is_unnamed = |i: u32| {
        trajectory
            .labels
            .get(i as usize)
            .is_none_or(|l| l.is_blank())
    };
    let mut seen = vec![false; unit.len()];
    for first in 0..unit.len() as u32 {
        if !is_unnamed(first) || std::mem::replace(&mut seen[first as usize], true) {
            continue;
        }
        let mut rest = vec![first];
        while let Some(atom) = rest.pop() {
            unit[atom as usize] = first;
            let next = near.at(atom).iter().copied().filter(|&n| is_unnamed(n));
            rest.extend(next.filter(|&n| !std::mem::replace(&mut seen[n as usize], true)));
        }
    }
    unit
}

impl Reading<'_> {
    fn is(&self, atom: u32, element: Element) -> bool {
        self.trajectory.elements[atom as usize] == element
    }

    /// The neighbours of `atom` that are not hydrogens.
    fn heavy(&self, atom: u32) -> impl Iterator<Item = u32> + '_ {
        let near = self.near.at(atom).iter().copied();
        near.filter(|&n| !self.is(n, H))
    }

    /// Whether `atom` has nothing but one neighbour, hydrogens counted.
    fn is_terminal(&self, atom: u32) -> bool {
        self.near.at(atom).len() == 1
    }

    fn apart(&self, a: u32, b: u32) -> [f64; 3] {
        sub(self.positions[b as usize], self.positions[a as usize])
    }

    /// The bond between `a` and `b`, as the file has it or, of a carbon, as its length shows.
    fn bond(&self, a: u32, b: u32) -> Bonding {
        match self.trajectory.orders.get(&(a.min(b), a.max(b))) {
            Some(Order::Double) => return Bonding::Double,
            Some(Order::Triple) => return Bonding::Triple,
            Some(Order::Aromatic) => return Bonding::Aromatic,
            None if self.known[a as usize] => return Bonding::Single,
            None => {}
        }
        let is_between = |one, other| {
            (self.is(a, one) && self.is(b, other)) || (self.is(a, other) && self.is(b, one))
        };
        let apart = length(self.apart(a, b));
        if is_between(C, O) && apart < SHORT_CO {
            Bonding::Double
        } else if is_between(C, N) && apart < SHORT_CN {
            Bonding::Triple
        } else {
            Bonding::Single
        }
    }

    /// Whether `atom` has a bond that is more than single; where no orders are known, whether it is
    /// flat.
    fn is_unsaturated(&self, atom: u32) -> bool {
        let mut near = self.near.at(atom).iter();
        near.any(|&n| self.bond(atom, n) != Bonding::Single)
            || (!self.known[atom as usize] && self.is_flat(atom))
    }

    /// Whether `atom` and its neighbours are in one plane, as far as they show.
    fn is_flat(&self, atom: u32) -> bool {
        let near = self.near.at(atom).iter();
        let ways: Vec<[f64; 3]> = near.map(|&n| normalised(self.apart(atom, n))).collect();
        match ways[..] {
            [a, b] => dot(a, b) < WIDE || self.is_in_five(atom),
            [a, b, c] => length(add(add(a, b), c)) < FLAT,
            _ => false,
        }
    }

    /// Whether `atom` and two neighbours are in a ring of five.
    fn is_in_five(&self, atom: u32) -> bool {
        let next: Vec<u32> = self.heavy(atom).collect();
        let beyond = |from: u32| self.heavy(from).filter(move |&n| n != atom);
        let is_closed = |a: u32, b: u32| {
            beyond(a).any(|x| beyond(b).any(|y| x != y && self.near.at(x).contains(&y)))
        };
        let pairs = next.iter().enumerate();
        pairs
            .into_iter()
            .any(|(k, &a)| next[k + 1..].iter().any(|&b| is_closed(a, b)))
    }

    /// Whether `atom` is one of the two nitrogens of histidine's ring, in a file without hydrogens.
    fn is_histidine_ring(&self, atom: u32) -> bool {
        let label = &self.trajectory.labels.get(atom as usize);
        !self.hydrogens[atom as usize]
            && label.is_some_and(|label| {
                matches!(label.residue.as_str(), "HIS" | "HIP" | "HSP")
                    && matches!(label.name.as_str(), "ND1" | "NE2")
            })
            && self.heavy(atom).count() == 2
    }

    /// The charge the file gives `atom`, if it gives whole ones.
    fn formal(&self, atom: u32) -> f32 {
        self.formal.map_or(0.0, |charges| charges[atom as usize])
    }

    /// The charged group each atom is of.
    fn charged(&self) -> Vec<Option<Charged>> {
        let count = self.trajectory.elements.len() as u32;
        let mut charged = vec![None; count as usize];
        let mut group = |atoms: &[u32], is_positive: bool| {
            let Some(&group) = atoms.iter().min() else {
                return;
            };
            for &atom in atoms {
                charged[atom as usize].get_or_insert(Charged { is_positive, group });
            }
        };
        for atom in 0..count {
            let element = self.trajectory.elements[atom as usize];
            match element {
                N if self.is_histidine_ring(atom) => {
                    // The ring's other one is two bonds away.
                    let carbons = self.heavy(atom);
                    let others = carbons.flat_map(|c| self.heavy(c));
                    let other = others
                        .into_iter()
                        .find(|&n| n != atom && self.is_histidine_ring(n));
                    group(&[&[atom][..], other.as_slice()].concat(), true);
                }
                _ if element == C || element.symbol() == "P" || element.symbol() == "S" => {
                    let ends = |of: Element| {
                        let ends = self.heavy(atom);
                        let ends = ends.filter(move |&n| self.is(n, of) && self.is_terminal(n));
                        ends.collect::<Vec<u32>>()
                    };
                    let oxygens = ends(O);
                    let least = if element.symbol() == "S" { 3 } else { 2 };
                    if oxygens.len() >= least && self.near.at(atom).len() >= 3 {
                        group(&oxygens, false);
                    } else if element == C {
                        group(&self.amidine(atom), true);
                    }
                }
                _ => {}
            }
        }
        // Of those in no group of several, the ones that are charged alone.
        for atom in 0..count {
            if self.is(atom, N) && self.is_charged_amine(atom) {
                group(&[atom], true);
            } else if self.is(atom, O) && self.formal(atom) < -0.5 && !self.is_beside(atom, 0.5) {
                group(&[atom], false);
            }
        }
        charged
    }

    /// Whether a neighbour of `atom` has a charge of the same sign as `sign`: the two are one
    /// uncharged group, a nitro's or an N-oxide's.
    fn is_beside(&self, atom: u32, sign: f32) -> bool {
        let mut near = self.near.at(atom).iter();
        near.any(|&n| self.formal(n) * sign > 0.0)
    }

    /// The nitrogens about the carbon of a guanidine or an amidine with its extra hydrogen: arginine's.
    fn amidine(&self, carbon: u32) -> Vec<u32> {
        let heavy: Vec<u32> = self.heavy(carbon).collect();
        let nitrogens: Vec<u32> = heavy.iter().copied().filter(|&n| self.is(n, N)).collect();
        let others = heavy.iter().filter(|&&n| !self.is(n, N));
        let is_one = match self.hydrogens[carbon as usize] {
            true => nitrogens.iter().all(|&n| self.near.at(n).len() == 3),
            false => nitrogens.iter().filter(|&&n| self.is_terminal(n)).count() >= 2,
        };
        let all_carbon = others.into_iter().all(|&n| self.is(n, C));
        match nitrogens.len() >= 2 && self.near.at(carbon).len() == 3 && all_carbon && is_one {
            true => nitrogens,
            false => Vec::new(),
        }
    }

    /// Whether `nitrogen` is an amine with a charge: one with four neighbours or, without hydrogens,
    /// an aliphatic one; or what the file says is.
    fn is_charged_amine(&self, nitrogen: u32) -> bool {
        if self.formal(nitrogen) > 0.5 {
            return !self.is_beside(nitrogen, -0.5);
        }
        let i = nitrogen as usize;
        let near = self.near.at(nitrogen);
        // (bonded to a metal it has no hydrogen to take, and no charge)
        let carbon = |&n: &u32| self.is(n, C) || self.is(n, H);
        if near.is_empty() || !near.iter().all(carbon) {
            return false;
        }
        if self.hydrogens[i] || near.len() == 4 {
            return near.len() == 4;
        }
        // A chain's own nitrogen may be its end, or only where the file lost what is before it.
        let is_backbone = self.polymer.members[i] && self.trajectory.labels[i].name == "N";
        !is_backbone && !self.is_conjugated(nitrogen)
    }

    /// Whether `nitrogen`'s lone pair is drawn into a double bond beside it, or it has one itself: an
    /// amide's, an aniline's.
    fn is_conjugated(&self, nitrogen: u32) -> bool {
        self.is_unsaturated(nitrogen) || self.heavy(nitrogen).any(|n| self.is_unsaturated(n))
    }

    /// The hydrogens `atom` gives to hydrogen bonds, and whether it takes one.
    fn polar(&self, atom: u32, charged: &[Option<Charged>]) -> (Option<Gives>, bool) {
        let element = self.trajectory.elements[atom as usize];
        if element != N && element != O {
            return (None, false);
        }
        let near = self.near.at(atom);
        let charge = charged[atom as usize];
        if self.hydrogens[atom as usize] {
            let hydrogens: Vec<u32> = near.iter().copied().filter(|&n| self.is(n, H)).collect();
            let gives = (!hydrogens.is_empty()).then_some(Gives::Stated(hydrogens));
            let takes = match element {
                O => near.len() < 3,
                _ => {
                    let has_pair = near.len() < 3 || (near.len() == 3 && !self.is_conjugated(atom));
                    has_pair && charge.is_none_or(|c| !c.is_positive)
                }
            };
            return (gives, takes);
        }
        match element {
            O => self.oxygen(atom, charge.is_some()),
            _ => self.nitrogen(atom, charge),
        }
    }

    /// The same of an oxygen whose hydrogens the file does not have.
    fn oxygen(&self, atom: u32, is_charged: bool) -> (Option<Gives>, bool) {
        match *self.near.at(atom) {
            [] => (Some(Gives::Free), true),
            [next] => {
                let acid = matches!(self.trajectory.elements[next as usize].symbol(), "P" | "S");
                let is_bare = is_charged || acid || self.bond(atom, next) != Bonding::Single;
                ((!is_bare).then_some(Gives::Turning(next)), true)
            }
            [_, _] => (None, true),
            _ => (None, false),
        }
    }

    /// The same of a nitrogen whose hydrogens the file does not have.
    fn nitrogen(&self, atom: u32, charge: Option<Charged>) -> (Option<Gives>, bool) {
        let near = self.near.at(atom);
        let bonds: Vec<Bonding> = near.iter().map(|&n| self.bond(atom, n)).collect();
        let has = |bond: Bonding| bonds.contains(&bond);
        let away = || Some(Gives::Away(near.to_vec()));
        match *near {
            [] => (Some(Gives::Free), false),
            [_] if has(Bonding::Triple) => (None, true),
            [next] if !has(Bonding::Single) || self.is_unsaturated(next) => {
                let beyond = self.heavy(next).find(|&n| n != atom);
                let flat = beyond.map_or(Gives::Turning(next), |n| Gives::Flat([next, n]));
                (Some(flat), false)
            }
            [next] => (Some(Gives::Turning(next)), false),
            [_, _] if self.is_histidine_ring(atom) => (away(), true),
            [_, _] if self.formal(atom) > 0.5 => (away(), false),
            [_, _] if has(Bonding::Double) => (None, true),
            [_, _] if has(Bonding::Aromatic) => {
                // A ring's of six has no hydrogen; which of a ring's of five have one is not said.
                (away().filter(|_| self.is_in_five(atom)), true)
            }
            [_, _] if self.is_conjugated(atom) => (away(), !self.known[atom as usize]),
            [a, b] => (Some(Gives::Corners([a, b])), false),
            [_, _, _] if charge.is_some_and(|c| c.is_positive) && !self.is_conjugated(atom) => {
                (away(), false)
            }
            _ => (None, false),
        }
    }

    /// The carbon of a halogen that has a side without electrons, across from it, for another atom's lone
    /// pair: chlorine, bromine and iodine have; fluorine has none.
    fn halogen(&self, atom: u32) -> Option<u32> {
        let symbol = self.trajectory.elements[atom as usize].symbol();
        match *self.near.at(atom) {
            [carbon] if matches!(symbol, "Cl" | "Br" | "I") && self.is(carbon, C) => Some(carbon),
            _ => None,
        }
    }

    /// Whether `atom` is a carbon bonded to nothing but carbon and hydrogen.
    fn is_greasy(&self, atom: u32) -> bool {
        let near = self.near.at(atom);
        let is_plain = |&n: &u32| self.is(n, C) || self.is(n, H);
        self.is(atom, C) && !near.is_empty() && near.iter().all(is_plain)
    }

    /// For each pair of structures whether there are contacts between them: a ligand's poses beside
    /// their protein, or two that are docked, but not two laid over one another. What has no protein,
    /// DNA or RNA is never laid over what has, whatever else that has in the same place.
    fn meet(&self) -> Vec<Vec<bool>> {
        let wholes = self.trajectory.wholes();
        let has_polymer: Vec<bool> = wholes
            .iter()
            .map(|w| self.polymer.members[w.start as usize..w.end as usize].contains(&true))
            .collect();
        let places = |k: usize| {
            let atoms = wholes[k]
                .clone()
                .filter(|&i| !self.is(i, H) && !self.is_in_water(i));
            atoms
                .map(|i| self.positions[i as usize])
                .collect::<Vec<_>>()
        };
        let mut meet = vec![vec![true; wholes.len()]; wholes.len()];
        for a in 0..wholes.len() {
            for b in a + 1..wholes.len() {
                if has_polymer[a] == has_polymer[b] && is_over(&places(a), &places(b)) {
                    (meet[a][b], meet[b][a]) = (false, false);
                }
            }
        }
        meet
    }

    fn is_in_water(&self, atom: u32) -> bool {
        self.trajectory.is_water(atom as usize)
    }
}

/// Whether the one of `a` and `b` with fewer atoms lies over the other: more than a tenth of its
/// atoms within 1 Å of the other's, where two that touch have none.
fn is_over(a: &[[f64; 3]], b: &[[f64; 3]]) -> bool {
    let (few, many) = if a.len() < b.len() { (a, b) } else { (b, a) };
    let cells = crate::cells::Cells::new(many.iter().copied(), 1.0);
    let is_by = |p: &&[f64; 3]| {
        let mut near = cells.near(**p);
        near.any(|j| crate::model::distance(**p, many[j as usize]) < 1.0)
    };
    few.iter().filter(is_by).count() * 10 > few.len()
}
