//! How well each atom of a model fits the map it was built into: the Q-score of Pintilie *et al.* (2020),
//! which the EMDB and the wwPDB's validation reports give of every entry of cryo-EM.
//!
//! Round an atom that is seen well, the map falls off as a bell does, 0.4 Å wide. Its Q is how well what
//! the map has round it correlates with that: 1 where it is so, 0 where the map says nothing of the atom,
//! and under 0 where it is less at the atom than round it. The map has fewer details the worse its
//! resolution, and so a model that is right has a lower Q there too. (The paper's bell is 0.6 Å wide; its
//! authors' program and the archives have since had 0.4, which gives lower numbers.)

use std::ops::Range;

use crate::cells::Cells;
use crate::conformations::Together;
use crate::map::Map;
use crate::model::distance;
use crate::parallel::in_parallel;
use crate::values::Values;
use crate::vector::{add, scale};
use crate::{Element, Trajectory};

/// How wide the bell is, Å.
const WIDTH: f64 = 0.4;

/// How many spheres round an atom are looked at, each a tenth of an Å farther out than the last.
const SPHERES: usize = 20;
const STEP: f64 = 0.1;

/// How many places are looked at on each.
const PLACES: usize = 8;

/// How many times places are laid out on a sphere, at most, until so many are nearer to the atom than to
/// any other: two more each time.
const TRIES: usize = 50;

/// What residues are coloured by between, the first colour for what fits well: about what a model that is
/// right has at 1.7 Å, and at 5 Å.
const ENDS: [f32; 2] = [0.8, 0.2];

/// What they are called.
const NAME: &str = "Q-score";

/// The Q of each of `trajectory`'s atoms that are `marked`, where they are in frame `frame`, in `map`; NaN
/// of those that are not marked, of hydrogens, and of one that is outside the map. What is round an atom is
/// what is nearer to it than to any other of its structure that is there when it is, marked or not, but for
/// hydrogens.
pub fn of_atoms(trajectory: &Trajectory, map: &Map, frame: usize, marked: &[bool]) -> Vec<f32> {
    let now = trajectory.frames.at(frame);
    let positions = now.exact();
    let together = Together::of(trajectory);
    let mut all = vec![f32::NAN; positions.len()];
    for whole in trajectory.wholes() {
        let (first, atoms) = (whole.start, whole.start as usize..whole.end as usize);
        let are = |a: usize, b: usize| together.are(first + a as u32, first + b as u32);
        let (elements, marked) = (&trajectory.elements[atoms.clone()], &marked[atoms.clone()]);
        let of_whole = q_scores(map, elements, &positions[atoms.clone()], marked, are);
        all[atoms].copy_from_slice(&of_whole);
    }
    all
}

/// Those `q` of `trajectory`'s atoms as its residues are coloured by them: each atom has its residue's.
pub fn as_values(trajectory: &Trajectory, q: &[f32]) -> Values {
    let residues = trajectory.residues();
    let residues: Vec<_> = residues.map(|r| r.start as usize..r.end as usize).collect();
    let mut atoms = q.to_vec();
    for (residue, mean) in residues
        .iter()
        .zip(of_residues(q, residues.iter().cloned()))
    {
        atoms[residue.clone()].fill(mean);
    }
    let (of, ends) = (NAME.into(), ENDS);
    Values { of, ends, atoms }
}

/// The Q of each of the atoms `marked` among `positions` (Å), as [`of_atoms`] has them; `are_together` says
/// whether two of them are ever there at once.
fn q_scores(
    map: &Map,
    elements: &[Element],
    positions: &[[f64; 3]],
    marked: &[bool],
    are_together: impl Fn(usize, usize) -> bool + Sync,
) -> Vec<f32> {
    let is_heavy = |i: &usize| elements[*i] != Element::H && positions[*i][0].is_finite();
    let heavy: Vec<usize> = (0..positions.len()).filter(is_heavy).collect();
    // (a place on a sphere is nearer to another atom only if that is within twice the sphere's radius)
    let farthest = 2.0 * SPHERES as f64 * STEP;
    let cells = Cells::new(heavy.iter().map(|&i| positions[i]), farthest);
    let layouts: Vec<Vec<[f64; 3]>> = (0..TRIES).map(|k| evenly(PLACES + 2 * k)).collect();
    let asked: Vec<usize> = heavy.iter().copied().filter(|&i| marked[i]).collect();
    let found = in_parallel(asked.len(), |k| {
        let place = positions[asked[k]];
        let near = cells.near(place).map(|other| heavy[other as usize]);
        let near = near.filter(|&other| are_together(asked[k], other));
        let near = near.map(|other| positions[other]);
        let near = near.filter(|&other| other != place && distance(other, place) < farthest);
        q_score(map, place, &near.collect::<Vec<_>>(), &layouts)
    });
    let mut all = vec![f32::NAN; positions.len()];
    for (i, q) in asked.into_iter().zip(found) {
        all[i] = q.map_or(f32::NAN, |q| q as f32);
    }
    all
}

/// The Q of an atom at `place` with the others `near` it, places on a sphere being laid out as in one of
/// `layouts`.
fn q_score(
    map: &Map,
    place: [f64; 3],
    near: &[[f64; 3]],
    layouts: &[Vec<[f64; 3]>],
) -> Option<f64> {
    let mut sums = Sums::default();
    // (as many times as there are places on a sphere, to weigh as much)
    let middle = map.at(place)?;
    (0..PLACES).for_each(|_| sums.add(middle, 1.0));
    for sphere in 1..=SPHERES {
        let radius = sphere as f64 * STEP;
        let bell = (-0.5 * (radius / WIDTH).powi(2)).exp();
        // (a little less than as far as the atom itself is)
        let is_its = |p: &[f64; 3]| near.iter().all(|&other| distance(other, *p) > 0.9 * radius);
        let laid = layouts.iter().map(|layout| {
            let places = layout.iter().map(|&out| add(place, scale(out, radius)));
            places.filter(is_its).collect::<Vec<_>>()
        });
        // Where there are never so many, as deep between other atoms, none are looked at.
        let places = laid.into_iter().find(|places| places.len() >= PLACES);
        let values = places.into_iter().flatten().filter_map(|p| map.at(p));
        values.for_each(|value| sums.add(value, bell));
    }
    sums.correlation()
}

/// `count` directions evenly apart, of length 1: along a spiral from one pole to the other.
fn evenly(count: usize) -> Vec<[f64; 3]> {
    let mut turn = 0.0f64;
    let along = |k: usize| {
        let height = 2.0 * k as f64 / (count - 1) as f64 - 1.0;
        let across = (1.0 - height * height).max(0.0).sqrt();
        match k == 0 || k == count - 1 {
            true => turn = 0.0,
            false => turn = (turn + 3.6 / (count as f64).sqrt() / across) % std::f64::consts::TAU,
        }
        [across * turn.cos(), across * turn.sin(), height]
    };
    (0..count).map(along).collect()
}

/// What the correlation of two numbers is made of.
#[derive(Default)]
struct Sums {
    count: f64,
    of: [f64; 2],
    squares: [f64; 2],
    products: f64,
}

impl Sums {
    fn add(&mut self, a: f64, b: f64) {
        self.count += 1.0;
        self.of = [self.of[0] + a, self.of[1] + b];
        self.squares = [self.squares[0] + a * a, self.squares[1] + b * b];
        self.products += a * b;
    }

    /// Pearson's; none where one of the two is the same everywhere.
    fn correlation(&self) -> Option<f64> {
        let [a, b] = self.of.map(|sum| sum / self.count);
        let spread = |k: usize, mean: f64| self.squares[k] / self.count - mean * mean;
        let together = self.products / self.count - a * b;
        let q = together / (spread(0, a) * spread(1, b)).sqrt();
        q.is_finite().then_some(q)
    }
}

/// The mean of those of `q` that are numbers; NaN where none is.
pub fn mean(q: &[f32]) -> f32 {
    let known = q.iter().filter(|q| q.is_finite());
    let (sum, count) = known.fold((0.0, 0), |(sum, count), q| (sum + f64::from(*q), count + 1));
    (sum / f64::from(count)) as f32
}

/// The mean of `q` over each of `residues`, a range of atoms each.
pub(crate) fn of_residues(q: &[f32], residues: impl Iterator<Item = Range<usize>>) -> Vec<f32> {
    residues.map(|atoms| mean(&q[atoms])).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::map::{Grid, Kind};

    /// Two atoms 1.5 Å apart, a hydrogen on the first, and one far outside the map.
    const ELEMENTS: [Element; 4] = [Element::C, Element::O, Element::H, Element::C];
    const PLACES_OF: [[f64; 3]; 4] = [
        [5.0, 5.0, 5.0],
        [6.5, 5.0, 5.0],
        [4.0, 5.0, 5.0],
        [50.0, 5.0, 5.0],
    ];

    /// A map 12 Å across, its points 0.2 Å apart, that has `at` each place.
    fn map(at: impl Fn([f64; 3]) -> f64) -> Map {
        let apart = 0.2;
        let points = [61; 3];
        let place = |k: usize| [k % 61, k / 61 % 61, k / 3721].map(|n| n as f64 * apart);
        let values = (0..61 * 61 * 61).map(|k| at(place(k)) as f32).collect();
        let grid = Grid {
            size: points,
            origin: [0.0; 3],
            steps: [[apart, 0.0, 0.0], [0.0, apart, 0.0], [0.0, 0.0, apart]],
        };
        Map::new(Kind::Volume, grid, values, false).expect("a map")
    }

    /// A bell at each of the first two, as wide as one that is seen well.
    fn bells(at: [f64; 3]) -> f64 {
        let bell = |middle| (-0.5 * (distance(at, middle) / WIDTH).powi(2)).exp();
        PLACES_OF[..2].iter().map(|&middle| bell(middle)).sum()
    }

    fn are_known(q: &[f32]) -> Vec<bool> {
        q.iter().map(|q| q.is_finite()).collect()
    }

    fn q_in(map: &Map, marked: [bool; 4]) -> Vec<f32> {
        q_scores(map, &ELEMENTS, &PLACES_OF, &marked, |_, _| true)
    }

    #[test]
    fn an_atom_the_map_has_a_bell_at_fits_and_one_in_a_hole_does_not() {
        let fits = q_in(&map(bells), [true; 4]);
        assert!(fits[0] > 0.99 && fits[1] > 0.99, "{fits:?}");
        let hole = q_in(&map(|at| 1.0 - bells(at)), [true; 4]);
        assert!(hole[0] < -0.99 && hole[1] < -0.99, "{hole:?}");
    }

    #[test]
    fn the_map_is_as_far_from_zero_and_as_strong_as_it_likes() {
        let [as_is, other] = [map(bells), map(|at| 40.0 * bells(at) - 7.0)];
        let [as_is, other] = [&as_is, &other].map(|map| q_in(map, [true; 4]));
        assert!((as_is[0] - other[0]).abs() < 1e-4, "{as_is:?} {other:?}");
    }

    #[test]
    fn an_atom_beside_its_bell_fits_the_less_the_farther_it_is() {
        let map = map(|at| bells([at[0], at[1] + 0.3, at[2]]));
        let farther = self::map(|at| bells([at[0], at[1] + 0.8, at[2]]));
        let (near, far) = (q_in(&map, [true; 4])[0], q_in(&farther, [true; 4])[0]);
        assert!(0.95 > near && near > far + 0.2, "{near} {far}");
    }

    #[test]
    fn hydrogens_what_is_not_asked_for_and_what_is_outside_the_map_have_none() {
        let q = q_in(&map(bells), [true, false, true, true]);
        assert_eq!(are_known(&q), [true, false, false, false]);
        let flat = q_in(&map(|[x, ..]| f64::from(x < 1.0)), [true; 4]);
        assert_eq!(
            are_known(&flat),
            [false; 4],
            "where a map is the same all round it says nothing"
        );
    }

    #[test]
    fn two_that_are_never_there_at_once_are_not_in_each_others_way() {
        // Two places of one atom, 0.3 Å apart: what is between them is the nearer one's, or both's.
        let places = [[5.0, 5.0, 5.0], [5.3, 5.0, 5.0]];
        let one = |at| (-0.5 * (distance(at, places[0]) / WIDTH).powi(2)).exp();
        let q = |are: bool| {
            let elements = [Element::C; 2];
            q_scores(&map(one), &elements, &places, &[true; 2], |_, _| are)[0]
        };
        let alone = q_scores(&map(one), &[Element::C], &places[..1], &[true], |_, _| true)[0];
        assert_eq!(q(false), alone);
        assert_ne!(q(true), alone);
    }

    #[test]
    fn the_places_on_a_sphere_are_evenly_apart() {
        for count in [8, 20, 106] {
            let places = evenly(count);
            let is_one = |p: &[f64; 3]| (distance(*p, [0.0; 3]) - 1.0).abs() < 1e-12;
            assert!(places.len() == count && places.iter().all(is_one));
            let nearest = |k: usize| {
                let others = (0..count).filter(move |&other| other != k);
                others
                    .map(|other| distance(places[k], places[other]))
                    .fold(9.0, f64::min)
            };
            // (were each in the middle of as large a square, they would be this far apart)
            let side = (4.0 * std::f64::consts::PI / count as f64).sqrt();
            let least = (0..count).map(nearest).fold(9.0, f64::min);
            assert!(least > 0.5 * side, "{count}: {least} of {side}");
        }
    }

    #[test]
    fn a_residue_has_the_mean_of_its_atoms_that_have_one() {
        let q = [0.25, 0.75, f32::NAN, f32::NAN, 0.5];
        let of = of_residues(&q, [0..3, 3..4, 4..5].into_iter());
        assert_eq!((of[0], of[2]), (0.5, 0.5));
        assert!(of[1].is_nan() && mean(&[]).is_nan());
    }
}
