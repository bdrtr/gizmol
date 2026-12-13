//! A simulation's molecules made whole. Its box repeats in every direction, and a program writes
//! each atom where the box has it: a protein that has drifted over a face is in two pieces at
//! opposite sides, and the chains of one complex may be boxes apart.
//!
//! What belongs together is found once, in the first frame, by distances that go across the box
//! (as [`bonds`] are); then in every frame each atom is put at the image nearest to the one it is
//! bonded to. Proteins, DNA and RNA that touch are kept together as one, at the middle of the box —
//! of a system of neither, the one molecule larger than any other — and every other molecule goes
//! where it is nearest to them, whole.
//!
//! The coordinates are then the file's but for whole steps of the box and, the same for all the
//! atoms of a frame, the way from the middle.

use std::collections::VecDeque;
use std::fmt;
use std::ops::Range;

use crate::bonds;
use crate::cells::Cells;
use crate::polymer::is_monomer;
use crate::unit_cell::Lattice;
use crate::vector::{add, length, scale, sub};
use crate::{Element, Filling, Frame, Trajectory};

/// Nearer than this, Å, two chains touch: an atom of one to an atom of the other.
const CONTACT: f64 = 5.0;

/// Nearer than this, Å, two atoms of two molecules are in one another: no two bonded are either.
const CLASH: f64 = 0.8;

/// More atoms in one another than in the file's own frame, by this, say that its box does not hold.
const CLASHES: usize = 3;

/// Narrower than this, Å, a box is no simulation's: one is twice as wide as the distance its forces are
/// cut off at, some 10 Å. In one a millionth of an Å wide, as a spoiled file had, the images of the
/// atoms that are looked through to find which are bonded were billions.
const NARROWEST: f64 = 5.0;

/// Why a trajectory is left as its file has it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Unmade {
    /// It has no box, or a crystal's.
    NoBox,
    /// Its atoms and its box are not of one another, as once each frame was turned to lie over the
    /// first: steps of the box would put molecules in one another.
    Turned,
    /// Its box is narrower than any simulation's: 5 Å between two faces.
    Narrow,
}

impl fmt::Display for Unmade {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Unmade::NoBox => "there is no box its molecules could be broken across",
            Unmade::Turned => {
                "its atoms were turned and its box was not: molecules stay where the file has them"
            }
            Unmade::Narrow => "its box is narrower than 5 Å, which no simulation's is: molecules stay where the file has them",
        })
    }
}

impl Trajectory {
    /// The same with its molecules whole, and what it is about at the middle of its box; or why it
    /// stays as it is. Of a structure or a run whose first frame has a simulation's box.
    #[doc(alias("unwrap", "pbc", "periodic boundary conditions"))]
    pub fn whole(&self) -> Result<Trajectory, Unmade> {
        let cell = self
            .frames
            .first()
            .cell
            .filter(|cell| cell.filling == Filling::Box);
        if cell.is_some_and(|cell| Lattice::of(&cell).narrowest() < NARROWEST) {
            return Err(Unmade::Narrow);
        }
        let molecules = Molecules::of(self).ok_or(Unmade::NoBox)?;
        let count = self.frames.count();
        for k in [count / 2, count - 1] {
            // (one that cannot be read says so when it is to be shown)
            let Ok(frame) = self.frames.get(k) else {
                continue;
            };
            let clashes = |frame: &Frame| molecules.clashes(self, &frame.positions);
            if clashes(&molecules.placed(&frame)) >= clashes(&frame) + CLASHES {
                return Err(Unmade::Turned);
            }
        }
        Ok(Trajectory {
            frames: self.frames.map(move |frame| molecules.placed(frame)),
            ..self.clone()
        })
    }
}

/// What belongs together, and what it is put together about.
struct Molecules {
    /// Each atom that is moved, and the one it is put nearest to, which comes before it: itself, of
    /// the first of each molecule.
    order: Vec<[u32; 2]>,
    /// Each molecule, as the atoms of it in `order`.
    each: Vec<Range<usize>>,
    /// Which one is kept at the middle, and that middle; none where the box stays where it is.
    about: Option<(usize, [f64; 3])>,
}

impl Molecules {
    /// Those of `trajectory`; none without a simulation's box.
    fn of(trajectory: &Trajectory) -> Option<Molecules> {
        let first = trajectory.frames.first();
        let cell = first.cell.filter(|cell| cell.filling == Filling::Box)?;
        let (lattice, positions) = (Lattice::of(&cell), &first.positions);
        let count = positions.len();
        let mut joined = bonds::across(trajectory, &cell);
        join_residues(trajectory, &mut joined);

        // Which atoms are of proteins, DNA or RNA, and so which molecules are.
        let mut is_solute = vec![false; count];
        let monomers = trajectory.residues().filter(|r| is_monomer(trajectory, r));
        for atom in monomers.flatten() {
            is_solute[atom as usize] = true;
        }
        let alone = Graph::of(count, &joined).molecules();
        let solutes = |order: &[[u32; 2]], each: &[Range<usize>]| -> Vec<usize> {
            let has = |k: &usize| {
                let mut atoms = order[each[*k].clone()].iter();
                atoms.any(|[atom, _]| is_solute[*atom as usize])
            };
            (0..each.len()).filter(has).collect()
        };
        // Those that touch are one from here on.
        let found = solutes(&alone.order, &alone.each);
        if found.len() > 1 {
            let chains = found.iter().map(|&k| &alone.order[alone.each[k].clone()]);
            joined.extend(contacts(chains, &trajectory.elements, positions, &lattice));
        }
        let Found { order, each } = Graph::of(count, &joined).molecules();

        // One that goes on from face to face of the box, as a sheet of graphene, has no whole: its
        // atoms stay, and so does the box.
        let mut placed = positions.clone();
        place(&order, &lattice, &mut placed);
        let mut goes_on = vec![false; count];
        for &(i, j) in &joined {
            let apart = sub(placed[j as usize], placed[i as usize]);
            if length(sub(lattice.nearest(apart), apart)) > 1e-3 {
                goes_on[i as usize] = true;
            }
        }
        let is_endless = |of: &Range<usize>| {
            let mut atoms = order[of.clone()].iter();
            atoms.any(|[atom, _]| goes_on[*atom as usize])
        };
        let endless: Vec<bool> = each.iter().map(is_endless).collect();

        let size = |k: usize| each[k].len();
        let found = solutes(&order, &each);
        let main = found.into_iter().max_by_key(|&k| size(k)).or_else(|| {
            let largest = (0..each.len()).max_by_key(|&k| size(k))?;
            let alike = (0..each.len()).filter(|&k| size(k) == size(largest));
            (alike.count() == 1).then_some(largest)
        });
        let about = main.filter(|_| !endless.contains(&true));
        let each = each.into_iter().zip(endless);
        Some(Molecules {
            about: about.map(|k| (k, cell.middle())),
            each: each.filter_map(|(of, is)| (!is).then_some(of)).collect(),
            order,
        })
    }

    /// `frame` with them whole, and its box about its middle. One without a box is as it was.
    fn placed(&self, frame: &Frame) -> Frame {
        let mut made = frame.clone();
        let Some(cell) = frame.cell else {
            return made;
        };
        let lattice = Lattice::of(&cell);
        let positions = &mut made.positions;
        for of in &self.each {
            place(&self.order[of.clone()], &lattice, positions);
        }
        let centre = |of: &Range<usize>, positions: &[[f64; 3]]| {
            let atoms = self.order[of.clone()].iter();
            let sum = atoms.fold([0.0; 3], |sum, [atom, _]| {
                add(sum, positions[*atom as usize])
            });
            scale(sum, 1.0 / of.len() as f64)
        };
        let (middle, shift) = match self.about {
            Some((main, middle)) => {
                let shift = sub(middle, centre(&self.each[main], positions));
                (middle, shift)
            }
            None => (cell.middle(), [0.0; 3]),
        };
        for of in &self.each {
            let from = sub(add(centre(of, positions), shift), middle);
            let step = add(shift, sub(lattice.nearest(from), from));
            if step != [0.0; 3] {
                for [atom, _] in &self.order[of.clone()] {
                    let p = &mut positions[*atom as usize];
                    *p = add(*p, step);
                }
            }
        }
        made.cell = Some(cell.about(middle).filled(Filling::Compact));
        made
    }

    /// How many atoms are in one of another molecule.
    fn clashes(&self, trajectory: &Trajectory, positions: &[[f64; 3]]) -> usize {
        let mut molecule = vec![u32::MAX; positions.len()];
        for (k, of) in self.each.iter().enumerate() {
            for [atom, _] in &self.order[of.clone()] {
                molecule[*atom as usize] = k as u32;
            }
        }
        // (a place that is no atom, as a water model's, may be near another's)
        let is_atom =
            |i: usize| trajectory.elements[i] != Element::UNKNOWN || trajectory.bead(i).is_some();
        let atoms: Vec<u32> = (0..positions.len() as u32)
            .filter(|&i| is_atom(i as usize))
            .collect();
        let at = |i: u32| positions[i as usize];
        let cells = Cells::new(atoms.iter().map(|&i| at(i)), CLASH);
        let is_in_another = |&&i: &&u32| {
            let near = cells.near(at(i)).map(|k| atoms[k as usize]);
            let mut others = near.filter(|&j| molecule[j as usize] != molecule[i as usize]);
            others.any(|j| length(sub(at(i), at(j))) < CLASH)
        };
        atoms.iter().filter(is_in_another).count()
    }
}

/// Puts each atom of `order` at its image nearest to the one it goes by.
fn place(order: &[[u32; 2]], lattice: &Lattice, positions: &mut [[f64; 3]]) {
    for &[atom, by] in order {
        if atom != by {
            let by = positions[by as usize];
            let from = sub(positions[atom as usize], by);
            positions[atom as usize] = add(by, lattice.nearest(from));
        }
    }
}

/// Joins to `joined` each atom that is bonded to nothing and not alone in its residue, to the one
/// before it there: a water model's place without mass, a coarse model's beads.
fn join_residues(trajectory: &Trajectory, joined: &mut Vec<(u32, u32)>) {
    let mut is_bonded = vec![false; trajectory.elements.len()];
    for &(i, j) in joined.iter() {
        (is_bonded[i as usize], is_bonded[j as usize]) = (true, true);
    }
    for residue in trajectory.residues() {
        let others = residue.skip(1).filter(|&atom| !is_bonded[atom as usize]);
        joined.extend(others.map(|atom| (atom - 1, atom)));
    }
}

/// Of `chains`, as atoms each, the fewest nearest contacts that join those that touch.
fn contacts<'a>(
    chains: impl Iterator<Item = &'a [[u32; 2]]>,
    elements: &[Element],
    positions: &[[f64; 3]],
    lattice: &Lattice,
) -> Vec<(u32, u32)> {
    let heavy = |atom: u32| elements[atom as usize] != Element::H;
    let mut atoms: Vec<(u32, u32)> = Vec::new();
    for (k, chain) in chains.enumerate() {
        let of = chain.iter().map(|[atom, _]| *atom);
        atoms.extend(of.filter(|&a| heavy(a)).map(|atom| (atom, k as u32)));
    }
    let own: Vec<[f64; 3]> = atoms.iter().map(|(a, _)| positions[*a as usize]).collect();
    let (all, of) = lattice.with_images(&own, CONTACT);
    let cells = Cells::new(all.iter().copied(), CONTACT);
    let mut touching = Vec::new();
    for (i, (atom, chain)) in atoms.iter().enumerate() {
        for j in cells.near(all[i]) {
            let (other, its) = atoms[of[j as usize] as usize];
            let apart = length(sub(all[j as usize], all[i]));
            if its > *chain && apart < CONTACT {
                touching.push((apart, (*atom, *chain), (other, its)));
            }
        }
    }
    touching.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut group: Vec<u32> = (0..=atoms.last().map_or(0, |(_, k)| *k)).collect();
    let mut joined = Vec::new();
    for (_, (a, of_a), (b, of_b)) in touching {
        let (one, other) = (group[of_a as usize], group[of_b as usize]);
        if one != other {
            group
                .iter_mut()
                .filter(|g| **g == other)
                .for_each(|g| *g = one);
            joined.push((a, b));
        }
    }
    joined
}

/// Which atoms each atom is joined to.
struct Graph {
    /// Where each atom's begin in `others`, and after the last where they end.
    from: Vec<u32>,
    others: Vec<u32>,
}

/// The molecules found in a [`Graph`], as [`Molecules`] has them.
struct Found {
    order: Vec<[u32; 2]>,
    each: Vec<Range<usize>>,
}

impl Graph {
    fn of(count: usize, joined: &[(u32, u32)]) -> Graph {
        let mut from = vec![0u32; count + 1];
        for &(i, j) in joined {
            from[i as usize + 1] += 1;
            from[j as usize + 1] += 1;
        }
        for k in 0..count {
            from[k + 1] += from[k];
        }
        let (mut next, mut others) = (from.clone(), vec![0; 2 * joined.len()]);
        for &(i, j) in joined {
            for (atom, other) in [(i, j), (j, i)] {
                others[next[atom as usize] as usize] = other;
                next[atom as usize] += 1;
            }
        }
        Graph { from, others }
    }

    fn molecules(&self) -> Found {
        let count = self.from.len() - 1;
        let mut is_found = vec![false; count];
        let mut found = Found {
            order: Vec::with_capacity(count),
            each: Vec::new(),
        };
        let mut waiting = VecDeque::new();
        for first in 0..count as u32 {
            if std::mem::replace(&mut is_found[first as usize], true) {
                continue;
            }
            let start = found.order.len();
            found.order.push([first, first]);
            waiting.push_back(first);
            while let Some(atom) = waiting.pop_front() {
                let of = self.from[atom as usize] as usize..self.from[atom as usize + 1] as usize;
                for &other in &self.others[of] {
                    if !std::mem::replace(&mut is_found[other as usize], true) {
                        found.order.push([other, atom]);
                        waiting.push_back(other);
                    }
                }
            }
            found.each.push(start..found.order.len());
        }
        found
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats::pdb;
    use crate::frames::Frames;
    use crate::model::distance;
    use crate::{AtomLabel, UnitCell};

    /// Numbers from 0 to 1, the same each time.
    fn numbers() -> impl FnMut() -> f64 {
        let mut seed = 0x2545_F491_4F6C_DD1Du64;
        move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    fn dodecahedron() -> UnitCell {
        let edges = [[70.0, 0.0, 0.0], [0.0, 70.0, 0.0], [35.0, 35.0, 49.497]];
        UnitCell::new(edges).expect("a box")
    }

    /// `structure`, in as many waters as there is room for about it in `cell`: whole, about its
    /// middle.
    fn in_water(structure: &str, cell: UnitCell) -> Trajectory {
        let mut t = pdb::parse(structure).expect("it reads");
        let first = t.frames.first();
        let count = first.positions.len() as f64;
        let sum = first.positions.iter().fold([0.0; 3], |s, p| add(s, *p));
        let to_middle = sub(cell.middle(), scale(sum, 1.0 / count));
        let mut positions: Vec<[f64; 3]> =
            first.positions.iter().map(|p| add(*p, to_middle)).collect();
        // About a grid that the box repeats, so that none is in another across its faces; and not
        // on it, where a step of the box could put one grid in the gaps of another.
        let mut next = numbers();
        let [a, b, c] = cell.edges;
        let steps = [a, b, c].map(|edge| (length(edge) / 3.5) as usize);
        let (mut serial, held) = (0, positions.clone());
        for k in 0..steps[0] * steps[1] * steps[2] {
            let at = [
                k % steps[0],
                k / steps[0] % steps[1],
                k / steps[0] / steps[1],
            ];
            let [i, j, k] = [0, 1, 2].map(|n| at[n] as f64 / steps[n] as f64);
            let off = [0, 1, 2].map(|_| 0.8 * (next() - 0.5));
            let o = add(add(add(scale(a, i), scale(b, j)), scale(c, k)), off);
            let lattice = Lattice::of(&cell);
            if held
                .iter()
                .any(|p| length(lattice.nearest(sub(*p, o))) < 3.0)
            {
                continue;
            }
            serial += 1;
            let atoms = [
                (Element::O, "OW", [0.0; 3]),
                (Element::H, "HW1", [0.76, 0.59, 0.0]),
                (Element::H, "HW2", [-0.76, 0.59, 0.0]),
                (Element::UNKNOWN, "MW", [0.0, 0.15, 0.0]),
            ];
            for (element, name, from) in atoms {
                t.elements.push(element);
                positions.push(add(o, from));
                t.labels.push(AtomLabel {
                    name: name.into(),
                    residue: "SOL".into(),
                    number: serial.to_string().into(),
                    ..AtomLabel::default()
                });
            }
        }
        t.b_factors.clear();
        t.frames = Frames::held(vec![Frame {
            positions,
            cell: Some(cell),
            ..Frame::default()
        }]);
        t
    }

    /// `frame` drifted by `by`, and each atom then where the box has it.
    fn broken(frame: &Frame, by: [f64; 3]) -> Frame {
        let lattice = Lattice::of(&frame.cell.expect("a box"));
        let drifted: Vec<[f64; 3]> = frame.positions.iter().map(|p| add(*p, by)).collect();
        Frame {
            positions: lattice.with_images(&drifted, 0.0).0[..drifted.len()].to_vec(),
            ..frame.clone()
        }
    }

    /// How far the first `count` atoms of `a` and `b` are from being the same but for a step, the
    /// same for all.
    fn unlike(a: &Frame, b: &Frame, count: usize) -> f64 {
        let step = sub(b.positions[0], a.positions[0]);
        let pairs = a.positions.iter().zip(&b.positions).take(count);
        pairs
            .map(|(a, b)| distance(add(*a, step), *b))
            .fold(0.0, f64::max)
    }

    #[test]
    fn a_protein_and_its_water_are_put_together_in_every_frame() {
        let square = UnitCell::of_sides([60.0, 50.0, 45.0], [90.0; 3]).expect("a box");
        for cell in [square, dodecahedron()] {
            let t = in_water(include_str!("../tests/data/1crn.pdb"), cell);
            let as_made = t.frames.first();
            let mut next = numbers();
            let frames = (0..5).map(|_| {
                let by = [0, 1, 2].map(|_| (next() - 0.5) * 300.0);
                broken(&as_made, by)
            });
            let t = Trajectory {
                frames: Frames::held(frames.collect()),
                ..t
            };
            let whole = t.whole().expect("it has a box");
            let bonds = bonds::of(&whole);
            let is_broken = |&k: &usize| unlike(&as_made, &t.frames.at(k), 327) > 20.0;
            assert!((0..5).filter(is_broken).count() >= 3);
            for k in 0..5 {
                let (frame, broken) = (whole.frames.at(k), t.frames.at(k));
                // The protein as it was, at the middle of the box.
                assert!(unlike(&as_made, &frame, 327) < 1e-9);
                let sum = frame.positions[..327]
                    .iter()
                    .fold([0.0; 3], |s, p| add(s, *p));
                assert!(distance(scale(sum, 1.0 / 327.0), cell.middle()) < 1e-9);
                // Every water with the place its model has besides, as near the middle as any of
                // its images, and every atom still where the box repeats it.
                let lattice = Lattice::of(&cell);
                for water in frame.positions[327..].chunks(4) {
                    assert!((distance(water[0], water[1]) - 0.962).abs() < 1e-3);
                    assert!((distance(water[0], water[3]) - 0.15).abs() < 1e-9);
                    let from = water.iter().fold([0.0; 3], |s, p| add(s, *p));
                    let from = sub(scale(from, 0.25), cell.middle());
                    assert!(length(from) < length(lattice.nearest(from)) + 1e-6);
                }
                let step = sub(frame.positions[0], broken.positions[0]);
                let of_box = |(made, had): (&[f64; 3], &[f64; 3])| {
                    let rest = lattice.nearest(sub(sub(*made, *had), step));
                    length(rest) < 1e-6
                };
                assert!(frame.positions.iter().zip(&broken.positions).all(of_box));
                let apart = |&(i, j): &(u32, u32)| {
                    distance(frame.positions[i as usize], frame.positions[j as usize])
                };
                assert!(bonds.iter().map(apart).all(|apart| apart < 2.3));
                let cell_then = frame.cell.expect("a box");
                assert_eq!(cell_then.filling, Filling::Compact);
                assert!(distance(cell_then.middle(), cell.middle()) < 1e-9);
            }
            // What is whole already is not made again.
            assert_eq!(whole.whole().err(), Some(Unmade::NoBox));
        }
    }

    #[test]
    fn the_strands_of_a_double_helix_stay_together() {
        let t = in_water(include_str!("../tests/data/1bna.pdb"), dodecahedron());
        let as_made = t.frames.first();
        let dna = t.labels.iter().filter(|l| l.residue.starts_with('D'));
        let dna = dna.count();
        let frames = [[31.0, 0.0, 12.0], [40.0, 35.0, 30.0]].map(|by| broken(&as_made, by));
        let frames = Frames::held(frames.to_vec());
        let whole = Trajectory { frames, ..t }.whole().expect("it has a box");
        for k in 0..2 {
            assert!(unlike(&as_made, &whole.frames.at(k), dna) < 1e-9);
        }
    }

    #[test]
    fn frames_turned_without_their_box_are_left_as_they_are() {
        let t = in_water(include_str!("../tests/data/1crn.pdb"), dodecahedron());
        let first = t.frames.first();
        let middle = first.cell.expect("a box").middle();
        let (sin, cos) = 0.6_f64.sin_cos();
        let turned = first.positions.iter().map(|p| {
            let [x, y, z] = sub(*p, middle);
            add(middle, [cos * x - sin * y, sin * x + cos * y, z])
        });
        let turned = Frame {
            positions: turned.collect(),
            ..(*first).clone()
        };
        let frames = Frames::held(vec![(*first).clone(), turned]);
        let t = Trajectory { frames, ..t };
        assert_eq!(t.whole().err(), Some(Unmade::Turned));
    }

    #[test]
    fn what_goes_on_across_the_box_stays_where_it_is() {
        // A chain of carbon from one face to the other, and a water broken at it.
        let cell = UnitCell::of_sides([15.0, 30.0, 30.0], [90.0; 3]).expect("a box");
        let mut elements = vec![Element::C; 10];
        let mut positions: Vec<[f64; 3]> = (0..10).map(|k| [1.5 * k as f64, 1.0, 1.0]).collect();
        elements.extend([Element::O, Element::H, Element::H]);
        positions.extend([[0.1, 20.0, 20.0], [14.3, 20.5, 20.0], [0.8, 20.6, 20.0]]);
        let mut t = Trajectory::single("", elements, positions.clone());
        t.frames.edit(0).cell = Some(cell);
        let whole = t.whole().expect("it has a box");
        let made = &whole.frames.first().positions;
        assert_eq!(made[..10], positions[..10]);
        assert!(distance(made[10], made[11]) < 1.1 && distance(made[10], made[12]) < 1.1);
        // The bond across the faces is none to draw from one side to the other.
        assert_eq!(bonds::of(&whole).len(), 9 + 2);
        // Of molecules all alike none is the one at the middle; of no box, nothing is made.
        let none = Trajectory::single("", vec![Element::O], vec![[0.0; 3]]);
        assert_eq!(none.whole().err(), Some(Unmade::NoBox));
        // Nor of a box no simulation has, which once left the program at it for ever.
        t.frames.edit(0).cell = UnitCell::of_sides([15.0, 30.0, 1e-6], [90.0; 3]);
        assert_eq!(t.whole().err(), Some(Unmade::Narrow));
    }

    #[test]
    fn an_ion_among_water_is_bonded_to_none_of_it() {
        let mut t = in_water(include_str!("../tests/data/1crn.pdb"), dodecahedron());
        let water = t.labels[327];
        assert_eq!(water.name, "OW");
        let near = t.frames.first().positions[327];
        t.elements.push(Element::from_number(11).expect("sodium"));
        t.labels.push(AtomLabel {
            name: "NA".into(),
            residue: "NA".into(),
            number: "1".into(),
            ..AtomLabel::default()
        });
        t.frames.edit(0).positions.push(add(near, [0.0, -2.3, 0.0]));
        let ion = t.elements.len() as u32 - 1;
        assert!(!bonds::of(&t).iter().any(|&(_, j)| j == ion));
        // In a crystal, which holds still, water does bind a metal.
        let cell = t.frames.first().cell.expect("a box");
        t.frames.edit(0).cell = Some(cell.filled(Filling::Crystal));
        assert!(bonds::of(&t).contains(&(327, ion)));
    }
}
