//! The way from one structure to another that is like it, as frames: how a lid closes or a domain turns, for
//! someone to see. It is a drawing of what differs, and not how the molecule moves: no energy is in it.
//!
//! Atoms that went straight from the one place to the other would go through what turns: halfway through a
//! half turn its bonds have no length left. So each atom's surroundings turn instead ([`Morph::at`]):
//!
//! 1. Round each atom the turn is found that brings what is near it in the one nearest to what is near it in the
//!    other. Partway, each vector between two atoms near each other is turned by that part of the turn, and
//!    the atoms are placed so that the vectors between them are as near to those as they can be, in the least
//!    squares (as-rigid-as-possible interpolation: Alexa, Cohen-Or and Levin, *SIGGRAPH* 2000).
//! 2. From there, they are placed so that the distances between them are as near as can be to what is as
//!    far between the two structures' (elastic network interpolation: Kim, Jernigan and Chirikjian, *Biophys.
//!    J.* 83, 1620, 2002), by majorisation, which never makes it worse.
//!
//! Bonds weigh the most in both, then atoms two bonds apart, which have the angles, then the rest that are near
//! each other in both structures, which hold what is folded together.

use std::collections::HashMap;
use std::f64::consts::PI;
use std::ops::Range;

use crate::cells::Cells;
use crate::displaced::Like;
use crate::model::{distance, NOWHERE};
use crate::parallel::in_parallel;
use crate::polymer::Polymer;
use crate::superpose::turn;
use crate::vector::{add, cross, dot, length, normalised, scale, sub};
use crate::{Frame, Trajectory};

/// Atoms this near each other in both structures, Å, hold each other where they are.
const NEAR: f64 = 5.0;

/// How much a bond weighs, and two atoms bonded to the same one, over two that are only near.
const BOND: f64 = 100.0;
const ANGLE: f64 = 30.0;

/// A bond is one in both structures if it is no longer than this in the other, Å.
const LONGEST: f64 = 2.6;

/// How many times the distances are brought nearer to what they should be.
const ROUNDS: usize = 20;

/// How near ligands of one name lie to each other, Å, to be one that is in both.
const BESIDE: f64 = 10.0;

/// How many steps there are from one structure to the next where no one says: two seconds of a film.
pub const USUAL: usize = 60;

/// The most places of atoms, over all frames, that a way is worked out for.
const MOST: usize = 30_000_000;

/// The way from one set of places of some atoms to another.
pub struct Morph {
    ends: [Vec<[f64; 3]>; 2],
    /// How far what is round each atom turns: about which axis, and by what angle.
    turns: Vec<([f64; 3], f64)>,
    /// The two atoms of each pair that holds, and how much it weighs.
    pairs: Vec<([u32; 2], f64)>,
    /// The sum of the weights at each atom.
    weights: Vec<f64>,
}

impl Morph {
    /// From the places `from` to `to` of the same atoms, with these `bonds` between them.
    ///
    /// # Panics
    ///
    /// If there are not as many of one as of the other.
    pub fn new(from: Vec<[f64; 3]>, to: Vec<[f64; 3]>, bonds: &[(u32, u32)]) -> Morph {
        assert_eq!(from.len(), to.len(), "a place for each atom");
        let count = from.len();
        let far = |at: &[[f64; 3]], a: u32, b: u32| distance(at[a as usize], at[b as usize]);
        let mut held: HashMap<[u32; 2], f64> = HashMap::new();
        let cells = Cells::new(from.iter().copied(), NEAR);
        for (a, at) in (0..).zip(&from) {
            let near = cells.near(*at).filter(|&b| b > a);
            let near = near.filter(|&b| far(&from, a, b) <= NEAR && far(&to, a, b) <= NEAR);
            held.extend(near.map(|b| ([a, b], 1.0)));
        }
        let mut partners: Vec<Vec<u32>> = vec![Vec::new(); count];
        for &(a, b) in bonds {
            if far(&from, a, b).max(far(&to, a, b)) <= LONGEST {
                partners[a as usize].push(b);
                partners[b as usize].push(a);
            }
        }
        for of_one in &partners {
            for (k, &a) in of_one.iter().enumerate() {
                for &b in &of_one[k + 1..] {
                    held.insert([a.min(b), a.max(b)], ANGLE);
                }
            }
        }
        // (last: in a ring of three, two bonded to the same atom are bonded themselves)
        for (a, of_one) in (0..).zip(&partners) {
            held.extend(of_one.iter().filter(|&&b| b > a).map(|&b| ([a, b], BOND)));
        }
        let mut pairs: Vec<([u32; 2], f64)> = held.into_iter().collect();
        pairs.sort_unstable_by_key(|(pair, _)| *pair);

        let mut sums = vec![[[0.0; 3]; 3]; count];
        let mut weights = vec![0.0; count];
        for &([a, b], weight) in &pairs {
            let (a, b) = (a as usize, b as usize);
            let (is, was) = (sub(to[b], to[a]), sub(from[b], from[a]));
            for atom in [a, b] {
                weights[atom] += weight;
                for (row, was) in sums[atom].iter_mut().zip(was) {
                    for (sum, is) in row.iter_mut().zip(is) {
                        *sum += weight * was * is;
                    }
                }
            }
        }
        let mut turns = in_parallel(count, |k| {
            if weights[k] == 0.0 {
                return ([0.0, 0.0, 1.0], 0.0);
            }
            // (of the two ways round, the shorter)
            let [w, x, y, z] = turn(sums[k]);
            let (w, axis) = if w < 0.0 {
                (-w, [-x, -y, -z])
            } else {
                (w, [x, y, z])
            };
            let sine = length(axis);
            match sine < 1e-12 {
                true => ([0.0, 0.0, 1.0], 0.0),
                false => (normalised(axis), 2.0 * sine.atan2(w)),
            }
        });
        go_one_way_round(&mut turns, &pairs);
        Morph {
            ends: [from, to],
            turns,
            pairs,
            weights,
        }
    }

    /// Where the atoms are `along` the way: 0 at its beginning, 1 at its end.
    pub fn at(&self, along: f64) -> Vec<[f64; 3]> {
        let [from, to] = &self.ends;
        if along <= 0.0 {
            return from.clone();
        }
        if along >= 1.0 {
            return to.clone();
        }
        let between = |a: [f64; 3], b: [f64; 3]| add(scale(a, 1.0 - along), scale(b, along));
        let straight = from.iter().zip(to).map(|(a, b)| between(*a, *b));
        let mut places: Vec<[f64; 3]> = straight.collect();
        // A vector, as what is round `atom` has it this far along.
        let turned = |atom: usize, was: [f64; 3], is: [f64; 3]| {
            let (axis, angle) = self.turns[atom];
            let part = along * angle;
            between(about(axis, part, was), about(axis, part - angle, is))
        };
        let wanted = self.pairs.iter().map(|&([a, b], _)| {
            let (a, b) = (a as usize, b as usize);
            let (was, is) = (sub(from[b], from[a]), sub(to[b], to[a]));
            scale(add(turned(a, was, is), turned(b, was, is)), 0.5)
        });
        self.place(&mut places, &wanted.collect::<Vec<_>>());
        for _ in 0..ROUNDS {
            let wanted = self.pairs.iter().map(|&([a, b], _)| {
                let (a, b) = (a as usize, b as usize);
                let far =
                    (1.0 - along) * distance(from[a], from[b]) + along * distance(to[a], to[b]);
                let is = sub(places[b], places[a]);
                let long = length(is);
                // (two atoms in one place have no way from one to the other: they are left there)
                scale(is, if long < 1e-9 { 1.0 } else { far / long })
            });
            let wanted: Vec<[f64; 3]> = wanted.collect();
            self.place(&mut places, &wanted);
        }
        places
    }

    /// Moves `places` to where the vector of each pair is as near as can be to the one `wanted`, in the least
    /// squares, by conjugate gradients. The middle of what hangs together stays where it is.
    fn place(&self, places: &mut [[f64; 3]], wanted: &[[f64; 3]]) {
        // What pulls at each atom, where they are at `at`; toward what is wanted, or toward each other alone.
        let pull = |at: &[[f64; 3]], wanted: Option<&[[f64; 3]]>, pulls: &mut Vec<[f64; 3]>| {
            pulls.clear();
            pulls.resize(at.len(), [0.0; 3]);
            for (k, &([a, b], weight)) in self.pairs.iter().enumerate() {
                let (a, b) = (a as usize, b as usize);
                let mut off = sub(at[b], at[a]);
                if let Some(wanted) = wanted {
                    off = sub(off, wanted[k]);
                }
                for axis in 0..3 {
                    pulls[a][axis] += weight * off[axis];
                    pulls[b][axis] -= weight * off[axis];
                }
            }
        };
        let eased = |pulls: &[[f64; 3]]| -> Vec<[f64; 3]> {
            let each = pulls.iter().zip(&self.weights);
            each.map(|(p, w)| {
                if *w > 0.0 {
                    scale(*p, 1.0 / w)
                } else {
                    [0.0; 3]
                }
            })
            .collect()
        };
        let by_axis = |a: &[[f64; 3]], b: &[[f64; 3]]| {
            a.iter().zip(b).fold([0.0; 3], |sum: [f64; 3], (p, q)| {
                [0, 1, 2].map(|k| sum[k] + p[k] * q[k])
            })
        };
        let mut left = Vec::new();
        pull(places, Some(wanted), &mut left);
        let mut step = eased(&left);
        let mut size = by_axis(&left, &step);
        let enough = places.len() as f64 * SMALL * SMALL * BOND;
        let mut moved = Vec::new();
        for _ in 0..MOST_STEPS {
            if size.iter().sum::<f64>() <= enough {
                break;
            }
            pull(&step, None, &mut moved);
            let against = by_axis(&step, &moved);
            // (an axis that is done, or has nothing to it, stays)
            let by = [0, 1, 2].map(|k| {
                let is_done = against[k] == 0.0;
                if is_done {
                    0.0
                } else {
                    -size[k] / against[k]
                }
            });
            for (k, place) in places.iter_mut().enumerate() {
                for axis in 0..3 {
                    place[axis] += by[axis] * step[k][axis];
                    left[k][axis] += by[axis] * moved[k][axis];
                }
            }
            let next = eased(&left);
            let was = std::mem::replace(&mut size, by_axis(&left, &next));
            let on = [0, 1, 2].map(|k| if was[k] == 0.0 { 0.0 } else { size[k] / was[k] });
            for (step, next) in step.iter_mut().zip(next) {
                *step = [0, 1, 2].map(|k| next[k] + on[k] * step[k]);
            }
        }
    }
}

/// Has each atom turn the way round that those it is held to do. What turns nearly half round could go either
/// way, and two atoms of one side chain that went different ways would meet halfway.
fn go_one_way_round(turns: &mut [([f64; 3], f64)], pairs: &[([u32; 2], f64)]) {
    let mut held: Vec<Vec<(u32, f64)>> = vec![Vec::new(); turns.len()];
    for &([a, b], weight) in pairs {
        held[a as usize].push((b, weight));
        held[b as usize].push((a, weight));
    }
    // Those that turn least first: which way they go is the surest.
    let mut order: Vec<usize> = (0..turns.len()).collect();
    order.sort_by(|&a, &b| turns[a].1.total_cmp(&turns[b].1));
    let mut is_set = vec![false; turns.len()];
    for atom in order {
        let (axis, angle) = turns[atom];
        let set = held[atom]
            .iter()
            .filter(|(other, _)| is_set[*other as usize]);
        // How far round this axis those go, in the mean.
        let (sum, weights) = set.fold((0.0, 0.0), |(sum, weights), &(other, weight)| {
            let (about, angle) = turns[other as usize];
            (sum + weight * angle * dot(axis, about), weights + weight)
        });
        if weights > 0.0 && sum / weights < angle - PI {
            turns[atom].1 = angle - 2.0 * PI;
        }
        is_set[atom] = true;
    }
}

/// How far off its place an atom may be left, Å, about, and after how many steps it is left there anyway.
const SMALL: f64 = 1e-4;
const MOST_STEPS: usize = 400;

/// `v` turned about `axis`, a unit vector, by `angle` radians.
fn about(axis: [f64; 3], angle: f64, v: [f64; 3]) -> [f64; 3] {
    let (sine, cosine) = angle.sin_cos();
    let along = scale(axis, dot(axis, v) * (1.0 - cosine));
    add(add(scale(v, cosine), scale(cross(axis, v), sine)), along)
}

/// The way through several structures, from each to the next, of the atoms that all of them have.
pub struct Way {
    /// Those atoms, each as every structure has it, in their order.
    shared: Vec<Vec<u32>>,
    /// The ways from each structure to the next.
    legs: Vec<Morph>,
    /// How many steps each of them has.
    steps: usize,
    /// How many atoms the system has.
    atoms: usize,
    /// What its frames are called.
    comment: String,
}

impl Way {
    /// The way through the structures of `trajectory`, in their order, where they lie in frame `frame`, with
    /// `steps` from each to the next. `likes` are the residues alike ([`crate::displaced::likes`]), and
    /// `bonds` those drawn. An error says why there is none.
    pub fn through(
        trajectory: &Trajectory,
        polymer: &Polymer,
        likes: &[Like],
        bonds: &[(u32, u32)],
        frame: usize,
        steps: usize,
    ) -> Result<Way, String> {
        let structures = &trajectory.structures;
        if structures.len() < 2 || steps == 0 {
            return Err("a morph is from one structure to another, in a step or more".into());
        }
        let now = trajectory.frames.at(frame);
        let at = now.exact();
        let mut shared = shared(trajectory, polymer, likes, at);
        shared.retain(|each| each.iter().all(|&atom| now.has(atom as usize)));
        if shared.len() < 4 {
            let first = &structures[0].name;
            return Err(format!("too little of {first} is in every other structure"));
        }
        let frames = steps.saturating_mul(structures.len() - 1);
        if frames.saturating_mul(at.len()) > MOST {
            let atoms = at.len();
            return Err(format!(
                "{frames} steps of {atoms} atoms are too much for it: say fewer"
            ));
        }
        let firsts = (0..).zip(&shared).map(|(k, each)| (each[0], k));
        let place_of: HashMap<u32, u32> = firsts.collect();
        let bonds = bonds
            .iter()
            .filter_map(|(a, b)| Some((*place_of.get(a)?, *place_of.get(b)?)));
        let bonds: Vec<(u32, u32)> = bonds.collect();
        let places = |structure: usize| -> Vec<[f64; 3]> {
            let atoms = shared.iter().map(|each| at[each[structure] as usize]);
            atoms.collect()
        };
        let legs = (1..structures.len()).map(|k| Morph::new(places(k - 1), places(k), &bonds));
        let legs = legs.collect();
        let names: Vec<&str> = structures.iter().map(|s| &*s.name).collect();
        Ok(Way {
            legs,
            shared,
            steps,
            atoms: at.len(),
            comment: format!("morph of {}", names.join(" to ")),
        })
    }

    /// Whether each atom of the system is on it: some of the first structure's, as which they go.
    pub fn marked(&self) -> Vec<bool> {
        let mut marked = vec![false; self.atoms];
        for each in &self.shared {
            marked[each[0] as usize] = true;
        }
        marked
    }

    /// How many frames it has.
    pub fn count(&self) -> usize {
        self.steps * self.legs.len() + 1
    }

    /// One of them, of the whole system: what is not on the way is [`NOWHERE`].
    pub fn frame(&self, k: usize) -> Frame {
        let leg = (k / self.steps).min(self.legs.len() - 1);
        let along = (k - leg * self.steps) as f64 / self.steps as f64;
        let mut positions = vec![NOWHERE; self.atoms];
        for (each, place) in self.shared.iter().zip(self.legs[leg].at(along)) {
            positions[each[0] as usize] = place;
        }
        Frame {
            comment: self.comment.clone(),
            positions,
            time: None,
            cell: None,
            unsmoothed: None,
        }
    }

    /// All of them.
    pub fn frames(&self) -> Vec<Frame> {
        in_parallel(self.count(), |k| self.frame(k))
    }
}

/// The atoms of the first structure that all others have, each with its like in every one, in their order.
fn shared(t: &Trajectory, polymer: &Polymer, likes: &[Like], at: &[[f64; 3]]) -> Vec<Vec<u32>> {
    let structures = t.wholes();
    let alike = |of: &Range<u32>| t.elements[of.start as usize..of.end as usize].to_vec();
    let same: Vec<_> = structures.iter().map(alike).collect();
    if likes.is_empty() {
        // Of what has no chains, the same atoms in the same order.
        let is_one = same.windows(2).all(|two| two[0] == two[1]);
        let atoms = 0..if is_one { same[0].len() as u32 } else { 0 };
        let each = atoms.map(|atom| structures.iter().map(|s| s.start + atom).collect());
        return each.collect();
    }
    // Of each atom of the first, its like in each other structure as far as there is one.
    let mut of: HashMap<u32, Vec<u32>> = HashMap::new();
    let ligands = ligands(t, polymer);
    for k in 1..structures.len() {
        let mut residues: Vec<[Range<u32>; 2]> = Vec::new();
        let is_here = |like: &&Like| structures[k].contains(&like.traces[0]);
        residues.extend(likes.iter().filter(is_here).map(|like| like.atoms.clone()));
        residues.extend(nearest(t, &ligands[k], &ligands[0], at));
        for [theirs, ours] in residues {
            let name = |atom: u32| t.labels[atom as usize].name;
            let turned = turned_round(t, &theirs, &ours, at);
            for atom in ours {
                let called = name(atom);
                let swapped = turned.iter().find_map(|[a, b]| match called {
                    _ if called == **a => Some(*b),
                    _ if called == **b => Some(*a),
                    _ => None,
                });
                let called = swapped.unwrap_or(called.as_str());
                let Some(other) = theirs.clone().find(|&a| name(a) == *called) else {
                    continue;
                };
                let is_same = t.elements[atom as usize] == t.elements[other as usize];
                let each = of.entry(atom).or_insert_with(|| vec![atom]);
                if is_same && each.len() == k {
                    each.push(other);
                }
            }
        }
    }
    let mut shared: Vec<Vec<u32>> = of.into_values().collect();
    shared.retain(|each| each.len() == structures.len());
    shared.sort_unstable();
    shared
}

/// The residues of each structure that are in no chain and no water: ligands and ions.
fn ligands(t: &Trajectory, polymer: &Polymer) -> Vec<Vec<Range<u32>>> {
    let mut each = vec![Vec::new(); t.wholes().len()];
    for residue in t.residues() {
        let first = residue.start as usize;
        if !polymer.members[first] && !t.is_water(first) && !t.labels[first].residue.is_empty() {
            each[t.structure_of(first)].push(residue);
        }
    }
    each
}

/// Which of `theirs` goes with which of `ours`: those of one name, the nearest two first, as far as they lie
/// beside each other.
fn nearest(
    t: &Trajectory,
    theirs: &[Range<u32>],
    ours: &[Range<u32>],
    at: &[[f64; 3]],
) -> Vec<[Range<u32>; 2]> {
    let middle = |of: &Range<u32>| {
        let sum = of.clone().fold([0.0; 3], |sum, a| add(sum, at[a as usize]));
        scale(sum, 1.0 / of.len() as f64)
    };
    let name = |of: &Range<u32>| t.labels[of.start as usize].residue;
    let mut all: Vec<(f64, usize, usize)> = Vec::new();
    for (i, one) in theirs.iter().enumerate() {
        for (j, other) in ours.iter().enumerate() {
            if name(one) == name(other) {
                all.push((distance(middle(one), middle(other)), i, j));
            }
        }
    }
    all.retain(|(apart, ..)| *apart <= BESIDE);
    all.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (mut is_taken, mut chosen) = ([vec![false; theirs.len()], vec![false; ours.len()]], vec![]);
    for (_, i, j) in all {
        if !is_taken[0][i] && !is_taken[1][j] {
            (is_taken[0][i], is_taken[1][j]) = (true, true);
            chosen.push([theirs[i].clone(), ours[j].clone()]);
        }
    }
    chosen
}

/// The names in a side chain whose end is the same turned half round, so that which atom has which name is
/// anyone's choice: the four atoms about whose middle two it turns, and the names that then change places.
type TurnedRound = ([&'static str; 4], &'static [[&'static str; 2]]);

const RING: TurnedRound = (["CA", "CB", "CG", "CD1"], &[["CD1", "CD2"], ["CE1", "CE2"]]);

/// Those names, if the two residues have them the other way round than what lies nearer: a ring would turn
/// half round on the way for nothing.
fn turned_round(
    t: &Trajectory,
    theirs: &Range<u32>,
    ours: &Range<u32>,
    at: &[[f64; 3]],
) -> &'static [[&'static str; 2]] {
    let name = t.labels[ours.start as usize].residue;
    if t.labels[theirs.start as usize].residue != name {
        return &[];
    }
    let (about, names): TurnedRound = match name.as_str() {
        "PHE" | "TYR" => RING,
        "ASP" => (["CA", "CB", "CG", "OD1"], &[["OD1", "OD2"]]),
        "GLU" => (["CB", "CG", "CD", "OE1"], &[["OE1", "OE2"]]),
        _ => return &[],
    };
    let bent = |of: &Range<u32>| {
        let atom = |name: &str| of.clone().find(|&a| t.labels[a as usize].name == *name);
        let mut places = [[0.0; 3]; 4];
        for (place, name) in places.iter_mut().zip(about) {
            *place = at[atom(name)? as usize];
        }
        let [a, b, c, d] = places;
        let axis = normalised(sub(c, b));
        let (one, other) = (cross(sub(a, b), axis), cross(sub(d, c), axis));
        Some(dot(cross(one, other), axis).atan2(dot(one, other)))
    };
    let (Some(one), Some(other)) = (bent(theirs), bent(ours)) else {
        return &[];
    };
    match (one - other).cos() < 0.0 {
        true => names,
        false => &[],
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::assembly::Operation;
    use crate::{bonds, displaced, formats};

    const CRAMBIN: &str = include_str!("../tests/data/1crn.pdb");

    fn crambin() -> Trajectory {
        formats::pdb::parse(CRAMBIN).expect("crambin reads")
    }

    fn as_one(each: &[&Trajectory]) -> Trajectory {
        let each = each.iter().map(|t| (*t, Operation::IDENTITY));
        Trajectory::together(&each.collect::<Vec<_>>())
    }

    /// Whether each atom is on the way through the structures of `t`, and its frames.
    fn way(t: &Trajectory, steps: usize) -> Result<(Vec<bool>, Vec<Frame>), String> {
        let polymer = Polymer::of(t);
        let likes = displaced::likes(t, &polymer);
        let bonds = bonds::of(t);
        let way = Way::through(t, &polymer, &likes, &bonds, 0, steps)?;
        Ok((way.marked(), way.frames()))
    }

    /// Crambin with its atoms where `to` has them, by their residue's number.
    fn moved(to: impl Fn(i32, [f64; 3]) -> [f64; 3]) -> Trajectory {
        let mut t = crambin();
        let mut frame = (*t.frames.first()).clone();
        for (place, label) in frame.positions.iter_mut().zip(&t.labels) {
            *place = to(label.number.as_str().parse().expect("a number"), *place);
        }
        t.frames = crate::frames::Frames::held(vec![frame]);
        t
    }

    fn farthest(a: &[[f64; 3]], b: &[[f64; 3]]) -> f64 {
        let apart = a.iter().zip(b).map(|(p, q)| distance(*p, *q));
        apart.fold(0.0, f64::max)
    }

    #[test]
    fn what_turns_as_a_whole_stays_whole() {
        let from = crambin().frames.first().positions.clone();
        let axis = normalised([1.0, 2.0, -0.5]);
        let by = |angle: f64| -> Vec<[f64; 3]> {
            let turned = from.iter().map(|p| about(axis, angle, *p));
            turned.collect()
        };
        let bonds = bonds::of(&crambin());
        let morph = Morph::new(from.clone(), by(2.5), &bonds);
        assert_eq!(morph.at(0.0), from);
        assert_eq!(morph.at(1.0), by(2.5));
        let half = morph.at(0.5);
        // It is the molecule turned half as far, its middle between the two.
        let laid = crate::superpose::fit(&by(1.25), &half);
        let there: Vec<[f64; 3]> = by(1.25).iter().map(|p| laid.apply(*p)).collect();
        assert!(
            farthest(&half, &there) < 0.02,
            "{}",
            farthest(&half, &there)
        );
    }

    #[test]
    fn the_bonds_of_what_swings_keep_their_lengths_on_the_way() {
        // All after residue 30 turned by 100 degrees about where that is.
        let hinge = [9.0, 9.0, 8.0];
        let other = moved(|n, p| match n > 30 {
            true => add(
                hinge,
                about([0.0, 0.0, 1.0], 100f64.to_radians(), sub(p, hinge)),
            ),
            false => p,
        });
        let t = as_one(&[&crambin(), &other]);
        let (marked, frames) = way(&t, 4).expect("a way");
        assert_eq!(frames.len(), 5);
        assert_eq!(marked.iter().filter(|m| **m).count(), 327);
        let long = |frame: &Frame, (a, b): (u32, u32)| {
            distance(frame.positions[a as usize], frame.positions[b as usize])
        };
        let of_first = bonds::of(&crambin());
        // (the one bond that this tears apart is none of the other structure's)
        let last = &frames[4];
        let kept = of_first.iter().filter(|b| long(last, **b) < 2.2);
        let kept: Vec<(u32, u32)> = kept.copied().collect();
        assert!(of_first.len() - kept.len() <= 4);
        for frame in &frames {
            for bond in &kept {
                let ends = [&frames[0], last].map(|f| long(f, *bond));
                let is = long(frame, *bond);
                assert!(is > ends[0].min(ends[1]) - 0.15 && is < ends[0].max(ends[1]) + 0.15);
            }
        }
    }

    #[test]
    fn a_ring_named_the_other_way_round_stays_where_it_is() {
        let mut other = crambin();
        for label in &mut other.labels {
            let to = match (label.residue.as_str(), label.name.as_str()) {
                ("PHE" | "TYR", "CD1") => "CD2",
                ("PHE" | "TYR", "CD2") => "CD1",
                ("PHE" | "TYR", "CE1") => "CE2",
                ("PHE" | "TYR", "CE2") => "CE1",
                _ => continue,
            };
            label.name = to.into();
        }
        let (_, frames) = way(&as_one(&[&crambin(), &other]), 2).expect("a way");
        let [first, half] = [0, 1].map(|k| &frames[k].positions[..327]);
        assert!(farthest(first, half) < 1e-3);
    }

    #[test]
    fn it_goes_through_all_in_their_order_with_what_they_share() {
        let far = moved(|_, [x, y, z]| [x + 6.0, y, z]);
        let mut short = moved(|_, [x, y, z]| [x, y + 6.0, z]);
        // One without the atoms of its last residue by their names.
        for label in &mut short.labels {
            if label.number == *"46"
                && label.name != *"CA"
                && label.name != *"N"
                && label.name != *"C"
            {
                label.name = "X".into();
            }
        }
        let t = as_one(&[&crambin(), &far, &short]);
        let (marked, frames) = way(&t, 2).expect("a way");
        assert_eq!(frames.len(), 5);
        let count = marked.iter().filter(|m| **m).count();
        assert!((320..327).contains(&count), "{count}");
        let first = frames[0].positions[0];
        let off = |k: usize| sub(frames[k].positions[0], first);
        let near = |a: [f64; 3], b: [f64; 3]| distance(a, b) < 0.01;
        assert!(near(off(1), [3.0, 0.0, 0.0]) && near(off(2), [6.0, 0.0, 0.0]));
        assert!(near(off(3), [3.0, 3.0, 0.0]) && near(off(4), [0.0, 6.0, 0.0]));
    }

    #[test]
    fn a_side_chain_that_turns_nearly_half_round_goes_one_way() {
        // Arginine 17's, about the bond from its alpha carbon to its beta.
        let t = crambin();
        let of = |name: &str| {
            let mut atoms = 0..t.labels.len();
            let is_it = |&i: &usize| t.labels[i].number == *"17" && t.labels[i].name == *name;
            atoms.find(is_it).expect("an atom of it")
        };
        let mut there = (*t.frames.first()).clone();
        let (alpha, beta) = (there.positions[of("CA")], there.positions[of("CB")]);
        let axis = normalised(sub(beta, alpha));
        let side = ["CG", "CD", "NE", "CZ", "NH1", "NH2"].map(of);
        for atom in side {
            let off = sub(there.positions[atom], beta);
            there.positions[atom] = add(beta, about(axis, 170f64.to_radians(), off));
        }
        let mut other = crambin();
        other.frames = crate::frames::Frames::held(vec![there]);
        let (_, frames) = way(&as_one(&[&t, &other]), 20).expect("a way");
        let far = distance(frames[0].positions[side[5]], frames[20].positions[side[5]]);
        for two in frames.windows(2) {
            let step = side.map(|atom| distance(two[0].positions[atom], two[1].positions[atom]));
            let most = step.into_iter().fold(0.0, f64::max);
            assert!(most < far / 20.0 * 3.0, "{most} of {far}");
        }
    }

    #[test]
    fn between_what_is_not_alike_there_is_none() {
        let dna = formats::pdb::parse(include_str!("../tests/data/1bna.pdb")).expect("reads");
        assert!(way(&as_one(&[&crambin(), &dna]), 2).is_err());
        assert!(way(&crambin(), 2).is_err());
    }
}
