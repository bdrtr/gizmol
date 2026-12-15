//! What holds two molecules, or two parts of one, to each other: hydrogen bonds, also by way of a water,
//! salt bridges, hydrophobic contacts, flat rings stacked on one another or under a positive charge, and
//! halogen bonds, by criteria others have published ([`Kind::criterion`]).
//!
//! A hydrogen that a hydrogen bond's nitrogen or oxygen has is where the file has it. Where a file
//! has none of its residue's, as most crystal structures do not, it is put 1 Å from its atom where
//! that one's other bonds leave it, and one that can turn, such as a hydroxyl's, where it is best for
//! the bond. [`Chemistry`] says which atoms give and take.

use std::collections::HashSet;

use crate::cells::Cells;
pub use crate::chemistry::Chemistry;
use crate::chemistry::Gives;
mod group;
mod rings;
mod shares;
mod water;

pub use group::Group;
pub use shares::{Joining, Shares};

use crate::vector::{across, add, any_across, cross, dot, length, normalised, scale, sub};

/// The furthest a hydrogen is from what takes it, Å, and the least angle at it, degrees (Baker and
/// Hubbard, 1984).
const H_BOND: (f64, f64) = (2.5, 120.0);
/// The furthest a charged nitrogen is from a charged oxygen, Å (Barlow and Thornton, 1983).
const SALT: f64 = 4.0;
/// The furthest two carbons are from each other, Å (Salentin et al., 2015).
const HYDROPHOBIC: f64 = 4.0;
/// The furthest a halogen is from what takes it, Å; the angle at the halogen and at what takes it,
/// degrees, and how far from these either may be (Salentin et al., 2015).
const HALOGEN: f64 = 4.0;
const AT_HALOGEN: f64 = 165.0;
const AT_TAKER: f64 = 120.0;
const OFF: f64 = 30.0;
/// How far a hydrogen is put from its nitrogen or oxygen, Å.
const TO_HYDROGEN: f64 = 1.0;
/// The furthest of all from atom to atom, Å: a hydrogen bond's two are within 3.5 and the little a
/// file's hydrogens are further out.
const REACH: f64 = 4.0;
/// The cosine and the sine of the angle between a tetrahedron's axis and its corners, halved: of
/// 109.47°.
const HALF_CORNER: (f64, f64) = (0.577_350_269, 0.816_496_581);
/// The angle at a hydroxyl's oxygen, degrees.
const CORNER: f64 = 109.47;

/// The most contacts drawn: those of a solvated protein with its water are tens of thousands, and no
/// one sees anything in them.
pub const MOST: usize = 5000;

/// A kind of contact.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Kind {
    /// From a nitrogen's or an oxygen's hydrogen to another nitrogen or oxygen.
    Hydrogen,
    /// Between two groups of opposite charge.
    Salt,
    /// Between carbons that are bonded to nothing but carbon and hydrogen.
    Hydrophobic,
    /// Between two flat rings, one on the other or its edge on it.
    Stacking,
    /// Between a positive group and a flat ring it is over.
    Cation,
    /// From a chlorine, a bromine or an iodine, on the side away from its carbon, to a lone pair.
    Halogen,
    /// From a water that has a hydrogen bond to what the contacts are of, its hydrogen bond to the
    /// rest.
    Water,
}

impl Kind {
    /// Every kind.
    pub const ALL: [Kind; 7] = [
        Kind::Hydrogen,
        Kind::Salt,
        Kind::Hydrophobic,
        Kind::Stacking,
        Kind::Cation,
        Kind::Halogen,
        Kind::Water,
    ];

    /// What `count` of it are called.
    pub fn name(self, count: usize) -> &'static str {
        match (self, count) {
            (Kind::Hydrogen, 1) => "hydrogen bond",
            (Kind::Hydrogen, _) => "hydrogen bonds",
            (Kind::Salt, 1) => "salt bridge",
            (Kind::Salt, _) => "salt bridges",
            (Kind::Hydrophobic, 1) => "hydrophobic contact",
            (Kind::Hydrophobic, _) => "hydrophobic contacts",
            (Kind::Stacking, 1) => "π stack",
            (Kind::Stacking, _) => "π stacks",
            (Kind::Cation, 1) => "cation–π contact",
            (Kind::Cation, _) => "cation–π contacts",
            (Kind::Halogen, 1) => "halogen bond",
            (Kind::Halogen, _) => "halogen bonds",
            (Kind::Water, 1) => "water bridge",
            (Kind::Water, _) => "water bridges",
        }
    }

    /// What its lines are drawn in, sRGB: told apart on a dark and on a white background, and by those
    /// who do not see red from green.
    pub fn colour(self) -> [f32; 3] {
        match self {
            Kind::Hydrogen => [0.110, 0.576, 0.871],
            Kind::Salt => [0.910, 0.486, 0.071],
            Kind::Hydrophobic => [0.859, 0.373, 0.659],
            Kind::Stacking => [0.100, 0.480, 0.200],
            Kind::Cation => [0.820, 0.740, 0.050],
            Kind::Halogen => [0.420, 0.150, 0.800],
            Kind::Water => [0.300, 0.850, 0.780],
        }
    }

    /// That colour in words.
    pub fn colour_name(self) -> &'static str {
        match self {
            Kind::Hydrogen => "blue",
            Kind::Salt => "orange",
            Kind::Hydrophobic => "pink",
            Kind::Stacking => "green",
            Kind::Cation => "yellow",
            Kind::Halogen => "violet",
            Kind::Water => "turquoise",
        }
    }

    /// When two atoms are one, and who says so.
    pub fn criterion(self) -> &'static str {
        match self {
            Kind::Hydrogen => "H···A < 2.5 Å, D–H···A > 120°: Baker & Hubbard 1984",
            Kind::Salt => "N to O < 4 Å: Barlow & Thornton 1983",
            Kind::Hydrophobic => "C to C < 4 Å: PLIP, Salentin et al. 2015",
            Kind::Stacking => "middles < 5.5 Å, < 2 Å off, 0 or 90 ± 30°: PLIP",
            Kind::Cation => "< 6 Å from its middle, < 2 Å off: PLIP",
            Kind::Halogen => "X···A < 4 Å, C–X···A 165 ± 30°: PLIP",
            Kind::Water => "a hydrogen bond to each, 71–140° apart as in PLIP",
        }
    }
}

/// Which contacts of something are shown.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Which {
    /// Hydrogen bonds and salt bridges.
    Polar,
    /// Those and every other kind.
    All,
}

impl Which {
    /// What they are called, for a viewer to show.
    pub fn name(self) -> &'static str {
        match self {
            Which::Polar => "polar contacts",
            Which::All => "contacts",
        }
    }

    /// Whether `kind` is one of them.
    pub fn has(self, kind: Kind) -> bool {
        self == Which::All || matches!(kind, Kind::Hydrogen | Kind::Salt)
    }
}

/// Two atoms in contact.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Contact {
    /// Of which kind.
    pub kind: Kind,
    /// The two, no hydrogens: of a hydrogen bond the one that gives first, of a salt bridge the
    /// positive one, of a halogen bond the halogen. Of a ring or a charge over one, the first atom of it.
    pub atoms: [u32; 2],
    /// A hydrogen bond's hydrogen, where the file has it.
    pub hydrogen: Option<u32>,
    /// The rings, or the charge and the ring, where it is between these and not between atoms.
    pub groups: [Option<Group>; 2],
    /// What its [criterion](Kind::criterion) goes by, Å: from the hydrogen, or between the two.
    pub length: f64,
}

impl Contact {
    /// Where a line between the two is drawn from and to, with the atoms at `positions`: a hydrogen bond's
    /// from its hydrogen, a ring's from its middle.
    pub fn ends(&self, positions: &[[f64; 3]]) -> [[f64; 3]; 2] {
        let [one, other] = self
            .groups
            .map(|group| group.map(|group| group.middle(positions)));
        let at = |atom: u32| positions[atom as usize];
        [
            one.unwrap_or_else(|| at(self.hydrogen.unwrap_or(self.atoms[0]))),
            other.unwrap_or_else(|| at(self.atoms[1])),
        ]
    }

    /// The middle of that line.
    pub fn middle(&self, positions: &[[f64; 3]]) -> [f64; 3] {
        let [from, to] = self.ends(positions);
        scale(add(from, to), 0.5)
    }
}

/// The contacts, `which`, between `of` and every other atom, with the atoms at `positions`; where
/// `of` is every atom, among them all but those of one residue. None is of an atom that is `hidden`.
///
/// Of a salt bridge's two groups the two atoms that are nearest, and a carbon has one hydrophobic
/// contact with a residue, its nearest, much as in PLIP: a ring on a ring is a few lines and no net.
///
/// Where residues are in several conformations, all there are in one or another of them.
pub fn between(
    chemistry: &Chemistry,
    positions: &[[f64; 3]],
    of: &[bool],
    hidden: &[bool],
    which: Which,
) -> Vec<Contact> {
    let threads = crate::parallel::threads();
    between_on(threads, chemistry, positions, of, hidden, which)
}

/// The same, with `threads` of the machine's.
fn between_on(
    threads: usize,
    chemistry: &Chemistry,
    positions: &[[f64; 3]],
    of: &[bool],
    hidden: &[bool],
    which: Which,
) -> Vec<Contact> {
    if chemistry.alone.is_empty() {
        return at_one_time(threads, chemistry, positions, of, hidden, which);
    }
    let in_one = |(is_there, chemistry): &(Vec<bool>, Chemistry)| {
        let hidden = hidden.iter().zip(is_there);
        let hidden: Vec<bool> = hidden
            .map(|(hidden, is_there)| *hidden || !is_there)
            .collect();
        at_one_time(threads, chemistry, positions, of, &hidden, which)
    };
    let mut all: Vec<Contact> = chemistry.alone.iter().flat_map(in_one).collect();
    each_once(&mut all);
    all
}

/// Leaves each contact of `all` once, the shortest, and puts them in order: the same two may be there the
/// other way round.
fn each_once(all: &mut Vec<Contact>) {
    let who = |c: &Contact| {
        let mut ends = [0, 1].map(|k| (c.atoms[k], c.groups[k]));
        ends.sort_unstable();
        (c.kind, ends)
    };
    all.sort_by(|x, y| who(x).cmp(&who(y)).then(x.length.total_cmp(&y.length)));
    all.dedup_by_key(|c| who(c));
}

/// The same of a system that has one conformation of each residue.
fn at_one_time(
    threads: usize,
    chemistry: &Chemistry,
    positions: &[[f64; 3]],
    of: &[bool],
    hidden: &[bool],
    which: Which,
) -> Vec<Contact> {
    let takes_part = |i: &u32| {
        let i = *i as usize;
        let polar = chemistry.gives[i].is_some() || chemistry.takes[i];
        let halogen = chemistry.halogen[i].is_some() || chemistry.takes_halogen[i];
        let greasy = which == Which::All && (chemistry.greasy[i] || halogen);
        (polar || greasy || chemistry.charged[i].is_some())
            && !hidden[i]
            && positions[i].iter().all(|v| v.is_finite())
    };
    let is_all = !of.contains(&false);
    let all = 0..positions.len() as u32;
    let own: Vec<u32> = all
        .clone()
        .filter(|&i| of[i as usize])
        .filter(takes_part)
        .collect();
    if own.is_empty() && which == Which::Polar {
        return Vec::new();
    }
    // Few are near a ligand: the others are known by the box around it.
    let mut lowest = [f64::INFINITY; 3];
    let mut highest = [f64::NEG_INFINITY; 3];
    for p in own.iter().map(|&i| positions[i as usize]) {
        for k in 0..3 {
            lowest[k] = lowest[k].min(p[k] - REACH);
            highest[k] = highest[k].max(p[k] + REACH);
        }
    }
    let is_by = |i: &u32| {
        let p = positions[*i as usize];
        (0..3).all(|k| lowest[k] <= p[k] && p[k] <= highest[k])
    };
    let others: Vec<u32> = match is_all {
        true => own.clone(),
        false => {
            let others = all.filter(|&i| !of[i as usize]);
            others.filter(is_by).filter(takes_part).collect()
        }
    };
    let cells = Cells::new(own.iter().map(|&i| positions[i as usize]), REACH);
    let found = crate::parallel::in_parallel_on(threads, others.len(), |k| {
        let other = others[k];
        let mut found = Vec::new();
        for near in cells.near(positions[other as usize]) {
            let one = own[near as usize];
            if is_all && one >= other {
                continue;
            }
            pair(chemistry, positions, [one, other], which, &mut found);
        }
        found
    });
    let mut found: Vec<Contact> = found.into_iter().flatten().collect();
    if which == Which::All {
        found.extend(rings::found(chemistry, positions, of, hidden));
        if !is_all {
            found.extend(water::bridges(chemistry, positions, (of, hidden), &found));
        }
    }
    thinned(chemistry, found)
}

/// Adds to `found` the contacts of two atoms.
fn pair(
    chemistry: &Chemistry,
    positions: &[[f64; 3]],
    [a, b]: [u32; 2],
    which: Which,
    found: &mut Vec<Contact>,
) {
    let (i, j) = (a as usize, b as usize);
    let apart = length(sub(positions[j], positions[i]));
    if apart >= REACH {
        return;
    }
    let before = found.len();
    for [giver, taker] in [[a, b], [b, a]] {
        let Some(gives) = &chemistry.gives[giver as usize] else {
            continue;
        };
        if chemistry.takes[taker as usize] {
            if let Some((length, hydrogen)) = bonded(gives, giver, taker, positions) {
                found.push(Contact {
                    kind: Kind::Hydrogen,
                    atoms: [giver, taker],
                    hydrogen,
                    groups: [None; 2],
                    length,
                });
            }
        }
    }
    // Two that could each give to the other, as two waters, are one bond.
    if found.len() == before + 2 {
        let is_later = found[before].length <= found[before + 1].length;
        found.remove(before + usize::from(is_later));
    }
    let is_apart = chemistry.unit[i] != chemistry.unit[j];
    if let (Some(one), Some(other)) = (chemistry.charged[i], chemistry.charged[j]) {
        if is_apart && one.is_positive != other.is_positive && apart < SALT {
            found.push(Contact {
                kind: Kind::Salt,
                atoms: if one.is_positive { [a, b] } else { [b, a] },
                hydrogen: None,
                groups: [None; 2],
                length: apart,
            });
        }
    }
    let greasy = chemistry.greasy[i] && chemistry.greasy[j];
    if which == Which::All && is_apart && greasy && apart < HYDROPHOBIC {
        found.push(Contact {
            kind: Kind::Hydrophobic,
            atoms: [a, b],
            hydrogen: None,
            groups: [None; 2],
            length: apart,
        });
    }
    for [halogen, taker] in [[a, b], [b, a]] {
        let is_one = which == Which::All && is_apart && apart < HALOGEN;
        if is_one && takes_halogen(chemistry, positions, halogen, taker) {
            found.push(Contact {
                kind: Kind::Halogen,
                atoms: [halogen, taker],
                hydrogen: None,
                groups: [None; 2],
                length: apart,
            });
        }
    }
    if found.len() > before && !chemistry.can_meet(a, b) {
        found.truncate(before);
    }
}

/// Whether `halogen` is one whose side away from its carbon is where a lone pair of `taker` is.
fn takes_halogen(chemistry: &Chemistry, positions: &[[f64; 3]], halogen: u32, taker: u32) -> bool {
    let Some(carbon) = chemistry.halogen[halogen as usize] else {
        return false;
    };
    let is_about = |[a, at, b]: [u32; 3], angle: f64| {
        let way = |to: u32| normalised(sub(positions[to as usize], positions[at as usize]));
        let is = dot(way(a), way(b)).clamp(-1.0, 1.0).acos().to_degrees();
        (is - angle).abs() < OFF
    };
    chemistry.takes_halogen[taker as usize]
        && is_about([carbon, halogen, taker], AT_HALOGEN)
        && (chemistry.heavy(taker)).all(|next| is_about([halogen, taker, next], AT_TAKER))
}

/// How far `taker` is from the hydrogen of `giver` that is bonded to it, if one is, and which one of
/// the file's it is.
fn bonded(
    gives: &Gives,
    giver: u32,
    taker: u32,
    positions: &[[f64; 3]],
) -> Option<(f64, Option<u32>)> {
    let at = |i: u32| positions[i as usize];
    let (d, a) = (at(giver), at(taker));
    let to = |i: u32| normalised(sub(at(i), d));
    let of = |h: [f64; 3]| {
        let (to_d, to_a) = (sub(d, h), sub(a, h));
        let cosine = dot(to_d, to_a) / (length(to_d) * length(to_a));
        let is_one = length(to_a) < H_BOND.0 && cosine < H_BOND.1.to_radians().cos();
        is_one.then(|| length(to_a))
    };
    let placed = |ways: &[[f64; 3]]| {
        let each = ways.iter().map(|&way| add(d, scale(way, TO_HYDROGEN)));
        each.filter_map(of).min_by(f64::total_cmp)
    };
    // The one that is `off` degrees from the way to the taker.
    let turned = |off: f64| {
        let way = normalised(sub(a, d));
        let off = off.to_radians();
        placed(&[add(
            scale(way, off.cos()),
            scale(any_across(way), off.sin()),
        )])
    };
    let length = match gives {
        Gives::Stated(hydrogens) => {
            let each = hydrogens
                .iter()
                .filter_map(|&h| Some((of(at(h))?, Some(h))));
            return each.min_by(|x, y| x.0.total_cmp(&y.0));
        }
        Gives::Away(near) => {
            let sum = near.iter().map(|&n| to(n)).fold([0.0; 3], add);
            placed(&[normalised(scale(sum, -1.0))])
        }
        Gives::Corners([one, other]) => {
            let (u, v) = (to(*one), to(*other));
            let middle = scale(normalised(add(u, v)), -HALF_CORNER.0);
            let aside = scale(normalised(cross(u, v)), HALF_CORNER.1);
            placed(&[add(middle, aside), sub(middle, aside)])
        }
        Gives::Flat([next, beyond]) => {
            let on = scale(to(*next), -1.0);
            let aside = normalised(across(sub(at(*beyond), at(*next)), on));
            let (on, aside) = (scale(on, 0.5), scale(aside, 0.75_f64.sqrt()));
            placed(&[add(on, aside), sub(on, aside)])
        }
        Gives::Turning(next) => {
            let to_taker = dot(to(*next), normalised(sub(a, d))).clamp(-1.0, 1.0);
            turned((to_taker.acos().to_degrees() - CORNER).abs())
        }
        Gives::Free => turned(0.0),
    };
    length.map(|length| (length, None))
}

/// `found` with one salt bridge for two groups, and no atom in two hydrophobic contacts with one
/// residue: the shortest first. In the order of their kinds and atoms.
fn thinned(chemistry: &Chemistry, mut found: Vec<Contact>) -> Vec<Contact> {
    let order = |c: &Contact| (c.kind, c.atoms);
    found.sort_by(|x, y| x.length.total_cmp(&y.length).then(order(x).cmp(&order(y))));
    let group = |atom: u32| chemistry.charged[atom as usize].map_or(atom, |c| c.group);
    let unit = |atom: u32| chemistry.unit[atom as usize];
    let mut taken = HashSet::new();
    found.retain(|contact| {
        let [a, b] = contact.atoms;
        let ends = match contact.kind {
            Kind::Salt => [(group(a), group(b)); 2],
            Kind::Hydrophobic => [(a, unit(b)), (b, unit(a))],
            _ => return true,
        };
        let is_free = ends
            .iter()
            .all(|&end| !taken.contains(&(contact.kind, end)));
        if is_free {
            taken.extend(ends.map(|end| (contact.kind, end)));
        }
        is_free
    });
    found.sort_by_key(order);
    found
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats::{gro, pdb, sdf};
    use crate::polymer::Polymer;
    use crate::select::Selection;
    use crate::{bonds, samples, Trajectory};

    /// The contacts between `of` and the others of `t`, with `hidden` hidden: each its kind, its two
    /// atoms as `87:NE2`, and its length.
    fn found(t: &Trajectory, of: &str, hidden: &str, which: Which) -> Vec<(Kind, String, f64)> {
        let polymer = Polymer::of(t);
        let chemistry = Chemistry::of(t, &polymer, &bonds::of(t));
        let atoms = |text: &str| match text {
            "" => vec![false; t.elements.len()],
            text => {
                let of = Selection::parse(text).expect(text);
                of.atoms(t, &polymer, 0).expect(text)
            }
        };
        let now = t.frames.first();
        let all = between(&chemistry, now.exact(), &atoms(of), &atoms(hidden), which);
        let name = |atom: u32| match t.labels.get(atom as usize) {
            Some(label) => format!("{}:{}", label.number, label.name),
            None => atom.to_string(),
        };
        let written = |c: &Contact| {
            let [a, b] = c.atoms.map(name);
            (c.kind, format!("{a} {b}"), c.length)
        };
        all.iter().map(written).collect()
    }

    fn names(found: &[(Kind, String, f64)], kind: Kind) -> Vec<&str> {
        let of_kind = found.iter().filter(|(k, _, _)| *k == kind);
        of_kind.map(|(_, name, _)| name.as_str()).collect()
    }

    /// A GRO file's atoms: residue number and name, atom name, position in Å.
    fn gro(atoms: &[(u32, &str, &str, [f64; 3])]) -> Trajectory {
        let lines = atoms
            .iter()
            .enumerate()
            .map(|(k, (number, residue, name, p))| {
                let [x, y, z] = p.map(|v| v / 10.0);
                format!(
                    "{number:>5}{residue:<5}{name:>5}{:>5}{x:>9.4}{y:>9.4}{z:>9.4}\n",
                    k + 1
                )
            });
        let lines: String = lines.collect();
        let text = format!("made\n{}\n{lines}   9.0 9.0 9.0\n", atoms.len());
        gro::parse(&text).expect(&text)
    }

    #[test]
    fn the_base_pairs_of_dna() {
        let t = pdb::parse(include_str!("../tests/data/1bna.pdb")).expect("1BNA");
        let all = found(&t, "chain A", "water", Which::Polar);
        // CGCGAATTCGCG with itself: eight pairs of C and G with three bonds and four of A and T with
        // two; and guanine 24's N2, which is as near cytosine 1's N3 as to have a second.
        assert_eq!(all.len(), 8 * 3 + 4 * 2 + 1);
        let bonds = names(&all, Kind::Hydrogen);
        for bond in [
            "1:N4 24:O6",
            "24:N1 1:N3",
            "24:N2 1:O2",
            "5:N6 20:O4",
            "20:N3 5:N1",
        ] {
            assert!(bonds.contains(&bond), "{bond} of {bonds:?}");
        }
        // The other strand has the same.
        assert_eq!(found(&t, "chain B", "water", Which::Polar).len(), all.len());
        // With half of it hidden there is nothing to be bonded to there.
        let hidden = found(&t, "chain A", "water or 19-24", Which::Polar);
        assert!(hidden.len() < all.len() / 2 + 2 && !hidden.is_empty());
    }

    #[test]
    fn crambin_s_salt_bridges_and_helices() {
        let t = pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("1CRN");
        let all = found(&t, "all", "", Which::All);
        // The two its paper has: between arginine 10 and the chain's end, and arginine 17 and
        // glutamate 23.
        assert_eq!(names(&all, Kind::Salt), ["10:NE 46:OXT", "17:NH2 23:OE2"]);
        let bonds = names(&all, Kind::Hydrogen);
        // Of the helix from 7 to 19 each amide's to the carbonyl four before.
        for bond in ["11:N 7:O", "12:N 8:O", "13:N 9:O", "14:N 10:O", "15:N 11:O"] {
            assert!(bonds.contains(&bond), "{bond} of {bonds:?}");
        }
        // No nitrogen of an amide takes one, nor does a proline give one.
        assert!(bonds
            .iter()
            .all(|b| !b.ends_with(":N") && !b.starts_with("5:N ")));
        // All of them within what the criteria say.
        for (kind, name, length) in &all {
            let most = if *kind == Kind::Hydrogen { 2.5 } else { 4.0 };
            assert!(*length < most, "{name} {length}");
        }
        let polar = found(&t, "all", "", Which::Polar);
        assert!(names(&polar, Kind::Hydrophobic).is_empty());
        assert_eq!(names(&polar, Kind::Hydrogen), bonds);
    }

    #[test]
    fn two_waters_are_bonded_once_along_a_hydrogen_the_file_has() {
        // The oxygens 2.9 Å apart along x, the first one's hydrogen between them or turned aside.
        let waters = |degrees: f64, with: bool| {
            let (s, c) = degrees.to_radians().sin_cos();
            let mut atoms = vec![
                (1, "SOL", "OW", [0.0, 0.0, 0.0]),
                (1, "SOL", "HW1", [0.96 * c, 0.96 * s, 0.0]),
                (1, "SOL", "HW2", [-0.3, 0.0, 0.91]),
                (2, "SOL", "OW", [2.9, 0.0, 0.0]),
                (2, "SOL", "HW1", [3.5, 0.75, 0.0]),
                (2, "SOL", "HW2", [3.5, -0.75, 0.0]),
            ];
            atoms.retain(|(_, _, name, _)| with || *name == "OW");
            found(&gro(&atoms), "all", "", Which::All)
        };
        let straight = waters(0.0, true);
        assert_eq!(names(&straight, Kind::Hydrogen), ["1:OW 2:OW"]);
        assert!((straight[0].2 - 1.94).abs() < 1e-3);
        // 60° at the oxygen: 1.94 and 120° at the hydrogen are long past.
        assert!(waters(60.0, true).is_empty());
        // Without hydrogens in the file they may be anywhere.
        let bare = waters(0.0, false);
        assert_eq!(names(&bare, Kind::Hydrogen), ["1:OW 2:OW"]);
        assert!((bare[0].2 - 1.9).abs() < 1e-3);
    }

    #[test]
    fn a_hydroxyl_turns_to_what_it_is_bonded_to_only_as_far_as_it_can() {
        // Methanol's oxygen, and a water at an angle to its bond with the carbon.
        let at = |degrees: f64, apart: f64| {
            let (s, c) = degrees.to_radians().sin_cos();
            let t = gro(&[
                (1, "MOH", "C", [1.43, 0.0, 0.0]),
                (1, "MOH", "O", [0.0, 0.0, 0.0]),
                (2, "SOL", "OW", [apart * c, apart * s, 0.0]),
            ]);
            let polymer = Polymer::of(&t);
            let chemistry = Chemistry::of(&t, &polymer, &bonds::of(&t));
            let positions = t.frames.first().positions.clone();
            let gives = chemistry.gives[1].as_ref().expect("a hydroxyl");
            bonded(gives, 1, 2, &positions).map(|(length, _)| length)
        };
        // At the corner of its tetrahedron, in line with the hydrogen.
        assert!((at(109.47, 2.8).expect("a bond") - 1.8).abs() < 1e-3);
        // Beyond the oxygen, where the hydrogen is 70° from the way there; and nearly on its carbon.
        assert_eq!(at(180.0, 2.8), None);
        assert_eq!(at(60.0, 2.8), None);
    }

    #[test]
    fn an_amide_s_hydrogens_are_in_its_plane() {
        // Formamide flat in z = 0 and a water: in line with one of the hydrogens, and over the
        // nitrogen.
        let with = |p: [f64; 3]| {
            let t = gro(&[
                (1, "FMD", "C", [0.0, 0.0, 0.0]),
                (1, "FMD", "O", [-0.615, 1.065, 0.0]),
                (1, "FMD", "N", [1.33, 0.0, 0.0]),
                (2, "SOL", "OW", p),
            ]);
            found(&t, "2", "", Which::Polar)
        };
        let (s, c) = 60.0_f64.to_radians().sin_cos();
        for side in [1.0, -1.0] {
            let bond = with([1.33 + 2.9 * c, side * 2.9 * s, 0.0]);
            assert_eq!(names(&bond, Kind::Hydrogen), ["1:N 2:OW"]);
            assert!((bond[0].2 - 1.9).abs() < 1e-3);
        }
        assert!(with([1.33, 0.0, 2.9]).is_empty());
    }

    #[test]
    fn a_ligand_s_charges_and_greasy_carbons() {
        // Acetate, its charge on one oxygen; beside it methylammonium, and butane's carbons.
        let molfile = |name: &str, atoms: &[(&str, [f64; 3])], bonds: &[[u32; 3]], more: &str| {
            let line = |(element, [x, y, z]): &(&str, [f64; 3])| {
                format!("{x:>10.4}{y:>10.4}{z:>10.4} {element:<3} 0  0\n")
            };
            let atom_lines: String = atoms.iter().map(line).collect();
            let bond_lines = bonds
                .iter()
                .map(|[a, b, o]| format!("{a:>3}{b:>3}{o:>3}  0\n"));
            let (na, nb) = (atoms.len(), bonds.len());
            format!(
                "{name}\n made\n\n{na:>3}{nb:>3}  0  0  0  0  0  0  0  0999 V2000\n{atom_lines}{}{more}M  END\n$$$$\n",
                bond_lines.collect::<String>()
            )
        };
        let acetate = molfile(
            "ACT",
            &[
                ("C", [-1.5, 0.0, 0.0]),
                ("C", [0.0, 0.0, 0.0]),
                ("O", [0.62, 1.08, 0.0]),
                ("O", [0.62, -1.08, 0.0]),
            ],
            &[[1, 2, 1], [2, 3, 2], [2, 4, 1]],
            "M  CHG  1   4  -1\n",
        );
        let amine = molfile(
            "NME",
            &[("N", [3.2, 1.9, 0.0]), ("C", [3.2, 3.37, 0.0])],
            &[[1, 2, 1]],
            "",
        );
        let butane = molfile(
            "BUT",
            &[
                ("C", [-3.0, 3.4, 0.0]),
                ("C", [-1.5, 3.6, 0.0]),
                ("C", [-0.9, 5.0, 0.0]),
                ("C", [0.6, 5.0, 0.0]),
            ],
            &[[1, 2, 1], [2, 3, 1], [3, 4, 1]],
            "",
        );
        let read = |text: &str, name: &str| sdf::parse(text).expect(text).named(name);
        let parts = [read(&acetate, "a"), read(&amine, "b"), read(&butane, "c")];
        let each: Vec<_> = parts
            .iter()
            .map(|t| (t, crate::assembly::Operation::IDENTITY))
            .collect();
        let t = Trajectory::together(&each);
        let all = found(&t, "structure a", "", Which::All);
        let lengths = |kind: Kind| -> Vec<f64> {
            let of_kind = all.iter().filter(|(k, _, _)| *k == kind);
            of_kind.map(|(_, _, length)| *length).collect()
        };
        // One salt bridge for the two groups, from the nearer oxygen (2.71 Å), though the charge is
        // written on the other; and the amine's hydrogen bond to it.
        let salt = lengths(Kind::Salt);
        assert!(
            matches!(salt[..], [length] if (length - 2.707).abs() < 1e-2),
            "{all:?}"
        );
        assert!(!lengths(Kind::Hydrogen).is_empty());
        // Of butane's two carbons within reach of the methyl the nearer; the carboxylate's own carbon
        // is not one of these.
        let greasy = lengths(Kind::Hydrophobic);
        assert!(
            matches!(greasy[..], [length] if (length - 3.6).abs() < 1e-9),
            "{all:?}"
        );
    }

    #[test]
    fn structures_laid_over_one_another_have_no_contacts_and_what_lies_beside_does() {
        let crambin = pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("1CRN");
        let at = |x: f64| crate::assembly::Operation {
            translation: [x, 0.0, 0.0],
            ..crate::assembly::Operation::IDENTITY
        };
        let (one, two) = (crambin.clone().named("one"), crambin.named("two"));
        let contacts = |x: f64| {
            let t = Trajectory::together(&[(&one, at(0.0)), (&two, at(x))]);
            found(&t, "structure one", "", Which::All).len()
        };
        assert_eq!(contacts(0.4), 0);
        assert!((18..26).any(|x| contacts(f64::from(x)) > 0));
        assert_eq!(contacts(90.0), 0);
    }

    #[test]
    fn what_has_no_names_is_told_apart_by_its_molecules() {
        // Benzene has nothing to be in contact with, and a methane's carbon beside another's has.
        assert!(found(&samples::benzene(), "all", "", Which::All).is_empty());
        let methane = samples::methane();
        let shifted = crate::assembly::Operation {
            translation: [3.7, 0.0, 0.0],
            ..crate::assembly::Operation::IDENTITY
        };
        let each = [
            (&methane, crate::assembly::Operation::IDENTITY),
            (&methane, shifted),
        ];
        let two = Trajectory {
            structures: Vec::new(),
            ..Trajectory::together(&each)
        };
        assert_eq!(found(&two, "all", "", Which::All).len(), 1);
    }

    /// Molecules, each its atoms, where they are, and its bonds with their orders (4 is aromatic), as one
    /// system of several structures; a charge is of the atom numbered before it.
    type Made<'a> = (
        &'a [(&'a str, [f64; 3])],
        &'a [[u32; 3]],
        Option<(u32, i32)>,
    );

    fn together(molecules: &[Made]) -> Trajectory {
        let made = molecules.iter().map(|(atoms, bonds, charge)| {
            let mut sdf = format!(
                "\n\n\n{:>3}{:>3}  0  0  0  0  0  0  0  0999 V2000\n",
                atoms.len(),
                bonds.len()
            );
            for (symbol, [x, y, z]) in *atoms {
                sdf += &format!("{x:10.4}{y:10.4}{z:10.4} {symbol:<3} 0  0\n");
            }
            for [a, b, order] in *bonds {
                sdf += &format!("{a:>3}{b:>3}{order:>3}  0\n");
            }
            if let Some((atom, charge)) = charge {
                sdf += &format!("M  CHG  1{atom:>4}{charge:>4}\n");
            }
            sdf::parse(&(sdf + "M  END\n$$$$\n")).expect("it reads")
        });
        let made: Vec<Trajectory> = made.collect();
        let here = crate::assembly::Operation::IDENTITY;
        Trajectory::together(&made.iter().map(|t| (t, here)).collect::<Vec<_>>())
    }

    /// A flat ring of six carbons about `middle`, whose plane has `along` and `aside`.
    fn hexagon(
        middle: [f64; 3],
        along: [f64; 3],
        aside: [f64; 3],
    ) -> Vec<(&'static str, [f64; 3])> {
        let corner = |k: u32| {
            let turn = f64::from(k) * 60f64.to_radians();
            let [a, b] =
                [(along, turn.cos()), (aside, turn.sin())].map(|(v, by)| scale(v, 1.39 * by));
            ("C", add(middle, add(a, b)))
        };
        (0..6).map(corner).collect()
    }

    const AROUND: [[u32; 3]; 6] = [
        [1, 2, 4],
        [2, 3, 4],
        [3, 4, 4],
        [4, 5, 4],
        [5, 6, 4],
        [6, 1, 4],
    ];
    const X: [f64; 3] = [1.0, 0.0, 0.0];
    const Y: [f64; 3] = [0.0, 1.0, 0.0];
    const Z: [f64; 3] = [0.0, 0.0, 1.0];

    fn kinds(t: &Trajectory, kind: Kind) -> usize {
        let all = found(t, "all", "", Which::All);
        assert!(names(&found(t, "all", "", Which::Polar), kind).is_empty());
        names(&all, kind).len()
    }

    #[test]
    fn rings_are_stacked_flat_or_upright_and_over_one_another() {
        let flat = hexagon([0.0; 3], X, Y);
        let with = |other: Vec<(&'static str, [f64; 3])>| {
            let t = together(&[(&flat, &AROUND, None), (&other, &AROUND, None)]);
            kinds(&t, Kind::Stacking)
        };
        assert_eq!(with(hexagon([1.5, 0.0, 3.5], X, Y)), 1);
        assert_eq!(with(hexagon([2.5, 0.0, 3.5], X, Y)), 0, "beside");
        assert_eq!(with(hexagon([0.0, 0.0, 5.0], X, Z)), 1, "on its edge");
        assert_eq!(with(hexagon([0.0, 0.0, 5.6], X, Z)), 0, "too far");
        let tilted = scale(add(Y, Z), 0.5f64.sqrt());
        assert_eq!(with(hexagon([0.0, 0.0, 4.0], X, tilted)), 0, "neither");
        // A line is drawn from middle to middle.
        let other = hexagon([0.0, 0.0, 3.5], X, Y);
        let t = together(&[(&flat, &AROUND, None), (&other, &AROUND, None)]);
        let chemistry = Chemistry::of(&t, &Polymer::of(&t), &bonds::of(&t));
        let positions = &t.frames.first().positions;
        let (all, none) = ([true; 12], [false; 12]);
        let found = between(&chemistry, positions, &all, &none, Which::All);
        let stack = found.iter().find(|c| c.kind == Kind::Stacking);
        let [from, to] = stack.expect("a stack").ends(positions);
        assert!(length(from) < 1e-3 && length(sub(to, [0.0, 0.0, 3.5])) < 1e-3);
    }

    #[test]
    fn rings_are_known_by_their_bonds_and_by_their_shape() {
        let count = |t: &Trajectory| {
            let chemistry = Chemistry::of(t, &Polymer::of(t), &bonds::of(t));
            chemistry.rings.len()
        };
        // Twelve base pairs: a purine's two and a pyrimidine's one in each.
        let dna = pdb::parse(include_str!("../tests/data/1bna.pdb")).expect("1BNA");
        assert_eq!(count(&dna), 36);
        // A phenylalanine and two tyrosines; its prolines' are not flat.
        let crambin = pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("1CRN");
        assert_eq!(count(&crambin), 3);
        assert_eq!(count(&samples::benzene()), 1);
        // The same six with single bonds, which is no shape of theirs.
        let single = AROUND.map(|[a, b, _]| [a, b, 1]);
        let ring = hexagon([0.0; 3], X, Y);
        assert_eq!(count(&together(&[(&ring, &single, None)])), 0);
    }

    #[test]
    fn a_positive_charge_is_held_over_a_ring_and_not_beside_it() {
        let ring = hexagon([0.0; 3], X, Y);
        let with = |at: [f64; 3], charge: Option<(u32, i32)>| {
            let amine = [("N", at), ("C", add(at, [0.0, 0.0, 1.47]))];
            let t = together(&[(&ring, &AROUND, None), (&amine, &[[1, 2, 1]], charge)]);
            kinds(&t, Kind::Cation)
        };
        assert_eq!(with([0.5, 0.0, 4.0], Some((1, 1))), 1);
        assert_eq!(with([2.5, 0.0, 4.0], Some((1, 1))), 0);
        assert_eq!(with([0.0, 0.0, 6.1], Some((1, 1))), 0);
    }

    #[test]
    fn a_halogen_is_bonded_on_the_side_away_from_its_carbon() {
        let with = |halogen: &'static str, at: [f64; 3], beyond: [f64; 3]| {
            let one = [("C", [-1.74, 0.0, 0.0]), (halogen, [0.0; 3])];
            let other = [("O", at), ("C", add(at, beyond))];
            let t = together(&[(&one, &[[1, 2, 1]], None), (&other, &[[1, 2, 2]], None)]);
            kinds(&t, Kind::Halogen)
        };
        // The carbonyl's carbon is 120° from the halogen.
        let bent = [0.61, 1.06, 0.0];
        assert_eq!(with("Cl", [3.1, 0.0, 0.0], bent), 1);
        assert_eq!(with("Br", [3.1, 0.0, 0.0], bent), 1);
        assert_eq!(
            with("F", [3.1, 0.0, 0.0], bent),
            0,
            "fluorine has no such side"
        );
        assert_eq!(with("Cl", [0.0, 3.1, 0.0], bent), 0, "beside it");
        assert_eq!(with("Cl", [3.1, 0.0, 0.0], [1.22, 0.0, 0.0]), 0, "end on");
        assert_eq!(with("Cl", [4.1, 0.0, 0.0], bent), 0, "too far");
    }

    #[test]
    fn a_water_between_two_bonds_them() {
        let with = |other: [f64; 3]| {
            let t = gro(&[
                (1, "LIG", "C1", [-1.2, 0.0, 0.0]),
                (1, "LIG", "O1", [0.0, 0.0, 0.0]),
                (2, "SOL", "OW", [2.8, 0.0, 0.0]),
                (3, "ASN", "CG", add(other, [0.0, 1.2, 0.0])),
                (3, "ASN", "OD1", other),
            ]);
            let of = |text: &str| found(&t, text, "", Which::All);
            let [held, all] = [of("LIG"), of("all")];
            assert_eq!(names(&held, Kind::Hydrogen), ["2:OW 1:O1"]);
            // Of everything they are hydrogen bonds like any other.
            assert!(names(&all, Kind::Water).is_empty());
            names(&held, Kind::Water).len()
        };
        assert_eq!(with([3.7, 2.6, 0.0]), 1);
        assert_eq!(with([5.6, 0.0, 0.0]), 0, "across from it");
        assert_eq!(with([4.9, 3.6, 0.0]), 0, "too far from the water");
    }
}
