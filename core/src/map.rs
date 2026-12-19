//! Numbers on a grid in space: the electron density of a crystal or of cryo-EM, an orbital, an
//! electrostatic potential. And the surface where they cross a level.
//!
//! A crystal's map repeats as the crystal does, and is shown near the atoms one looks at; any other
//! is shown whole. The level of a crystal's is counted in its standard deviations, σ, as
//! crystallographers do; of the others in the numbers' own unit.

use crate::cells::Cells;
use crate::mesh::TriMesh;
use crate::model::distance;
use crate::net::{self, Cell, Vertex};
use crate::vector::{add, cross, dot, length, scale, sub};

/// The most points of a surface's grid: of a map with more, every second is taken, or every third.
const MOST_POINTS: usize = 30_000_000;

/// What a map's numbers are.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Kind {
    /// The electron density of a crystal, 2Fo−Fc or Fo−Fc.
    Crystal,
    /// A density that is all there is, as cryo-EM reconstructs it.
    Volume,
    /// A wave function, or what else a quantum chemist's program writes that has a sign, in atomic
    /// units.
    Orbital,
    /// An electron density that such a program works out, in atomic units.
    Electrons,
    /// An electrostatic potential.
    Potential(Unit),
    /// How many atoms are found there on average through a run, per Å³ ([`crate::density`]).
    #[doc(alias("occupancy", "number density"))]
    Presence {
        /// Whether they are the oxygens of water, so that the number can be held against water's own.
        is_water: bool,
    },
    /// In how many of a run's frames there is a pocket there, in percent ([`crate::pockets`]).
    Room,
}

/// What an electrostatic potential is counted in.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Unit {
    /// kT/e, as programs for molecules in water write it: 25.7 mV at 25 °C.
    Thermal,
    /// Hartree per elementary charge, as a quantum chemist's do.
    Atomic,
}

impl Unit {
    /// Its name.
    pub fn name(self) -> &'static str {
        match self {
            Unit::Thermal => "kT/e",
            Unit::Atomic => "a.u.",
        }
    }
}

impl Kind {
    /// Whether it is the density of what is there to be modelled: of atoms, it is shown near them.
    pub fn is_measured(self) -> bool {
        matches!(self, Kind::Crystal | Kind::Volume)
    }

    /// Whether it is a potential: what a surface can be coloured by.
    pub fn is_potential(self) -> bool {
        matches!(self, Kind::Potential(_))
    }
}

/// Where a map's points are.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Grid {
    /// How many there are along each of its axes.
    pub size: [usize; 3],
    /// The first, Å.
    pub origin: [f64; 3],
    /// From one to the next along each axis, Å.
    pub steps: [[f64; 3]; 3],
}

/// Numbers on a grid.
#[derive(Clone, Debug, PartialEq)]
pub struct Map {
    /// What it is called: the file's name, and which of the file's, if it has several.
    pub name: String,
    /// What its numbers are.
    pub kind: Kind,
    grid: Grid,
    /// The numbers, the first axis fastest.
    values: Vec<f32>,
    /// Whether the whole grid repeats along each axis: a crystal's unit cell.
    repeats: bool,
    /// The directions across the steps: a place's product with each is how many steps along it is.
    across: [[f64; 3]; 3],
    mean: f64,
    sigma: f64,
    range: [f32; 2],
}

/// What is near some atoms.
#[derive(Clone, Copy, Debug)]
pub struct Near<'a> {
    /// Where the atoms are, Å.
    pub points: &'a [[f64; 3]],
    /// As far from one as this, Å.
    pub reach: f64,
}

/// What of a map a surface is wanted of.
#[derive(Clone, Copy, Debug)]
pub struct Cut<'a> {
    /// Where it crosses this.
    pub level: f64,
    /// Near these atoms alone.
    pub near: Option<Near<'a>>,
    /// What its positions are relative to, Å.
    pub origin: [f64; 3],
    /// The most triangles it may have: where it would have more it is of fewer of the map's points.
    pub most: usize,
}

/// What is drawn of a map.
#[derive(Clone, Debug)]
pub struct Shown<T> {
    /// The surface, or its lines.
    pub drawn: T,
    /// Which of the map's points it is of along each axis: all, every second, every third.
    pub every: usize,
}

/// A stretch of a map's grid that a surface is found in.
struct Region {
    /// Which points of the map each of its layers is, along each axis.
    points: [Vec<u32>; 3],
    /// Its first, in the map's points, which may be before them where the map repeats.
    first: [i64; 3],
    /// How many of the map's points are from one of its own to the next.
    every: usize,
}

impl Map {
    /// The numbers `values` at the points of `grid`, the first axis fastest; an error says why they
    /// are no map. `repeats` is whether all of it does, along each axis: a crystal's unit cell.
    pub fn new(kind: Kind, grid: Grid, values: Vec<f32>, repeats: bool) -> Result<Map, String> {
        let [a, b, c] = grid.steps;
        let spans = dot(cross(a, b), c);
        if !(spans.is_finite() && spans.abs() > 1e-12) {
            return Err("its axes span no volume".into());
        }
        let count = grid.size.iter().try_fold(1usize, |n, &k| n.checked_mul(k));
        if grid.size.iter().any(|&n| n < 2) || count != Some(values.len()) {
            let [x, y, z] = grid.size;
            let have = values.len();
            return Err(format!("{have} numbers for {x} × {y} × {z} points"));
        }
        let is_one = |v: &&f32| v.is_finite();
        let finite = || values.iter().filter(is_one).map(|&v| f64::from(v));
        let number = finite().count();
        if number == 0 {
            return Err("none of its numbers is one".into());
        }
        let mean = finite().sum::<f64>() / number as f64;
        let variance = finite().map(|v| (v - mean).powi(2)).sum::<f64>() / number as f64;
        let low = values
            .iter()
            .filter(is_one)
            .copied()
            .fold(f32::INFINITY, f32::min);
        let high = values
            .iter()
            .filter(is_one)
            .copied()
            .fold(f32::NEG_INFINITY, f32::max);
        if low == high {
            return Err(format!("all of its numbers are {low}"));
        }
        Ok(Map {
            name: String::new(),
            kind,
            grid,
            values,
            repeats,
            across: [cross(b, c), cross(c, a), cross(a, b)].map(|v| scale(v, 1.0 / spans)),
            mean,
            sigma: variance.sqrt(),
            range: [low, high],
        })
    }

    /// Where its points are.
    pub fn grid(&self) -> &Grid {
        &self.grid
    }

    /// Whether it repeats, as a crystal does.
    pub fn repeats(&self) -> bool {
        self.repeats
    }

    /// Its numbers at the points of its grid, the first axis fastest: with its kind, grid and whether
    /// it repeats, what it is made of again ([`Map::new`]).
    pub fn values(&self) -> &[f32] {
        &self.values
    }

    /// Its lowest and its highest number, in what its level is counted in.
    pub fn range(&self) -> [f64; 2] {
        self.range.map(|v| self.as_level(f64::from(v)))
    }

    /// How many σ over the mean a number is.
    pub fn in_sigmas(&self, number: f64) -> f64 {
        (number - self.mean) / self.sigma
    }

    /// The corners of the box its points fill, Å.
    pub fn corners(&self) -> [[f64; 3]; 8] {
        std::array::from_fn(|c| {
            let at = [0, 1, 2].map(|k| ((c >> k & 1) * (self.grid.size[k] - 1)) as f64);
            self.place(at)
        })
    }

    /// The number `level` stands for: of a crystal's, that many σ from the mean.
    fn number(&self, level: f64) -> f64 {
        match self.kind == Kind::Crystal {
            true => self.mean + level * self.sigma,
            false => level,
        }
    }

    /// What a number is as a level.
    fn as_level(&self, number: f64) -> f64 {
        match self.kind == Kind::Crystal {
            true => self.in_sigmas(number),
            false => number,
        }
    }

    /// The number that `part` of its points are over.
    pub(crate) fn over(&self, part: f64) -> f64 {
        let every = (self.values.len() / 1_000_000).max(1);
        let some = self.values.iter().step_by(every).copied();
        let mut some: Vec<f32> = some.filter(|v| v.is_finite()).collect();
        let at = ((some.len() as f64 * (1.0 - part)) as usize).min(some.len() - 1);
        let (_, number, _) = some.select_nth_unstable_by(at, f32::total_cmp);
        f64::from(*number)
    }

    /// The middle and the radius of a sphere that holds what is over `level`, Å: all but two
    /// thousandths of it, which are noise far from the rest. None where nothing is.
    pub fn bounds(&self, level: f64) -> Option<([f64; 3], f64)> {
        let number = self.number(level) as f32;
        let [nx, ny, _] = self.grid.size;
        let every = (self.values.len() / 1_000_000).max(1);
        let some = (0..self.values.len()).step_by(every);
        let over = some.filter(|&i| self.values[i] > number);
        let at = |i: usize| self.place([i % nx, i / nx % ny, i / nx / ny].map(|v| v as f64));
        let over: Vec<[f64; 3]> = over.map(at).collect();
        let count = over.len().max(1) as f64;
        let middle = scale(over.iter().copied().fold([0.0; 3], add), 1.0 / count);
        let mut apart: Vec<f64> = over.iter().map(|p| distance(*p, middle)).collect();
        apart.sort_unstable_by(f64::total_cmp);
        let held = apart.get(apart.len() * 998 / 1000)?;
        Some((middle, *held))
    }

    /// The number at `point`, Å, between those around it, as a level; none where the map has none.
    pub fn at(&self, point: [f64; 3]) -> Option<f64> {
        let at = self.steps_to(point);
        let is_in = (0..3).all(|k| 0.0 <= at[k] && at[k] <= (self.grid.size[k] - 1) as f64);
        if !at.iter().all(|v| v.is_finite()) || !(is_in || self.repeats) {
            return None;
        }
        let number = self.between(at);
        number.is_finite().then(|| self.as_level(number))
    }

    /// The place `at` steps from its first point along each axis, Å.
    fn place(&self, at: [f64; 3]) -> [f64; 3] {
        let steps = self.grid.steps;
        (0..3).fold(self.grid.origin, |p, k| add(p, scale(steps[k], at[k])))
    }

    /// How many steps along each axis `point` is from its first.
    fn steps_to(&self, point: [f64; 3]) -> [f64; 3] {
        let from = sub(point, self.grid.origin);
        self.across.map(|axis| dot(axis, from))
    }

    /// The point `i` steps along axis `k`, or the one of the map that it repeats, or the nearest.
    fn point(&self, k: usize, i: i64) -> usize {
        let size = self.grid.size[k] as i64;
        match self.repeats {
            true => i.rem_euclid(size) as usize,
            false => i.clamp(0, size - 1) as usize,
        }
    }

    fn value(&self, [x, y, z]: [usize; 3]) -> f32 {
        let [nx, ny, _] = self.grid.size;
        self.values[(z * ny + y) * nx + x]
    }

    /// The number between the points around `at`, in steps from the first.
    fn between(&self, at: [f64; 3]) -> f64 {
        let first = at.map(|v| v.floor() as i64);
        let past: [f64; 3] = std::array::from_fn(|k| at[k] - first[k] as f64);
        let ends: [[usize; 2]; 3] =
            std::array::from_fn(|k| [self.point(k, first[k]), self.point(k, first[k] + 1)]);
        (0..8).fold(0.0, |sum, c| {
            let end = |k: usize| c >> k & 1;
            let part = |k: usize| [1.0 - past[k], past[k]][end(k)];
            let value = self.value([0, 1, 2].map(|k| ends[k][end(k)]));
            sum + f64::from(value) * part(0) * part(1) * part(2)
        })
    }

    /// The part of the grid that may hold what is `near`, or with none all of it: every `least`th point
    /// of it or, if those are too many, fewer.
    fn region(&self, near: Option<&Near>, least: usize) -> Option<Region> {
        let last = |k: usize| self.grid.size[k] as i64 - i64::from(!self.repeats);
        let mut ends = [0, 1, 2].map(|k| [0, last(k)]);
        if let Some(near) = near {
            let mut low = [f64::INFINITY; 3];
            let mut high = [f64::NEG_INFINITY; 3];
            let points = near
                .points
                .iter()
                .filter(|p| p.iter().all(|v| v.is_finite()));
            for at in points.map(|&p| self.steps_to(p)) {
                for k in 0..3 {
                    // (how many steps `reach` is between the planes of the other two axes)
                    let reach = near.reach * length(self.across[k]);
                    low[k] = low[k].min(at[k] - reach);
                    high[k] = high[k].max(at[k] + reach);
                }
            }
            for k in 0..3 {
                let [least, most] = [low[k].floor(), high[k].ceil()].map(|v| v as i64);
                ends[k] = match self.repeats {
                    true => [least, most],
                    false => [least.max(0), most.min(last(k))],
                };
            }
            // (none of them has a place, or all are outside)
            if !low[0].is_finite() || ends.iter().any(|[from, to]| from >= to) {
                return None;
            }
        }
        let count = |every: usize| -> f64 {
            let along = |[from, to]: [i64; 2]| ((to - from) as f64 / every as f64).ceil() + 1.0;
            ends.iter().map(|&e| along(e)).product()
        };
        let every = (least..).find(|&every| count(every) <= MOST_POINTS as f64)?;
        let points = [0, 1, 2].map(|k| {
            let [from, to] = ends[k];
            let along = (from..=to).step_by(every);
            along.map(|i| self.point(k, i) as u32).collect()
        });
        Some(Region {
            points,
            first: ends.map(|[from, _]| from),
            every,
        })
    }

    /// The surface where it crosses the level of `cut`: what is over that inside, or, under a level
    /// below zero, what is under it.
    pub fn surface(&self, cut: &Cut) -> Shown<TriMesh> {
        let whole = self.within(cut);
        Shown {
            drawn: match cut.near {
                Some(_) => whole.drawn.part(|owner| owner == 1, [0.0; 3]),
                None => whole.drawn,
            },
            every: whole.every,
        }
    }

    /// The same as lines: the sides of the surface's four-cornered pieces, each from one place to
    /// another.
    pub fn lines(&self, cut: &Cut) -> Shown<Vec<[[f32; 3]; 2]>> {
        let whole = self.within(cut);
        let mesh = &whole.drawn;
        let is_near = |v: u32| cut.near.is_none() || mesh.owner[v as usize] == 1;
        let sides = net::sides(mesh).into_iter();
        let sides = sides.filter(|side| side.iter().all(|&v| is_near(v)));
        let at = |v: u32| mesh.positions[v as usize];
        Shown {
            drawn: sides.map(|side| side.map(at)).collect(),
            every: whole.every,
        }
    }

    /// The surface in the box around what is near, of as many points as `cut` has triangles for; a
    /// vertex's owner is 1 if it is near.
    fn within(&self, cut: &Cut) -> Shown<TriMesh> {
        let mut every = 1;
        loop {
            let Some(region) = self.region(cut.near.as_ref(), every) else {
                return Shown {
                    drawn: TriMesh::default(),
                    every: 1,
                };
            };
            every = region.every;
            let drawn = self.surface_in(&region, cut);
            // (with a point in sixteen, what is left is what there is)
            if drawn.triangles.len() <= cut.most || every >= 16 {
                return Shown { drawn, every };
            }
            every += 1;
        }
    }

    /// The surface in `region`.
    fn surface_in(&self, region: &Region, cut: &Cut) -> TriMesh {
        let (level, near, origin) = (cut.level, cut.near.as_ref(), cut.origin);
        // What is under a level below zero is what is over it with every sign turned.
        let sign = if level < 0.0 { -1.0 } else { 1.0 };
        let number = self.number(level) * sign;
        let points = near.map(|near| {
            let finite = near
                .points
                .iter()
                .filter(|p| p.iter().all(|v| v.is_finite()));
            let points: Vec<[f64; 3]> = finite.copied().collect();
            (
                Cells::new(points.iter().copied(), near.reach),
                points,
                near.reach,
            )
        });
        let is_near = |p: [f64; 3]| {
            points.as_ref().is_some_and(|(cells, points, reach)| {
                let mut about = cells.near(p);
                about.any(|i| distance(points[i as usize], p) <= *reach)
            })
        };
        let every = region.every as f64;
        let size = [0, 1, 2].map(|k| region.points[k].len());
        let value = |at: [usize; 3]| {
            let value = self.value([0, 1, 2].map(|k| region.points[k][at[k]] as usize));
            // (what is no number is as if it were far under)
            match value.is_finite() {
                true => value * sign as f32,
                false => -f32::MAX / 4.0,
            }
        };
        let place = |cell: &Cell| {
            // In the map's steps from here on.
            let at: [f64; 3] =
                std::array::from_fn(|k| region.first[k] as f64 + cell.middle[k] * every);
            let slope: [f64; 3] = std::array::from_fn(|k| {
                let beside = |by: f64| {
                    let mut p = at;
                    p[k] += by * every;
                    self.between(p) * sign
                };
                (beside(0.5) - beside(-0.5)) / every
            });
            // Onto the surface, along the slope, but no further than half a cell.
            let steep = dot(slope, slope);
            let off = (number - self.between(at) * sign) / steep;
            let by = scale(slope, off);
            let by = match length(by) {
                far if !far.is_finite() => [0.0; 3],
                far if far > 0.5 * every => scale(by, 0.5 * every / far),
                _ => by,
            };
            let position = self.place(add(at, by));
            let out = (0..3).fold([0.0; 3], |v, k| add(v, scale(self.across[k], -slope[k])));
            let steep = length(out);
            let out = match steep > 0.0 && steep.is_finite() {
                true => scale(out, 1.0 / steep),
                false => [0.0, 0.0, 1.0],
            };
            Vertex {
                position: sub(position, origin).map(|v| v as f32),
                normal: out.map(|v| v as f32),
                owner: u32::from(is_near(position)),
            }
        };
        let mut mesh = net::net(size, number as f32, value, place);
        // Axes that turn the other way round turn the triangles with them.
        let [a, b, c] = self.grid.steps;
        if dot(cross(a, b), c) < 0.0 {
            mesh.triangles.iter_mut().for_each(|tri| tri.swap(1, 2));
        }
        mesh
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// All of where a map crosses `level`.
    fn all(level: f64, origin: [f64; 3]) -> Cut<'static> {
        Cut {
            level,
            near: None,
            origin,
            most: usize::MAX,
        }
    }

    /// A map of `size` points with `steps`, from `origin`, each the number `of` gives its place.
    fn made(
        kind: Kind,
        (size, steps): (usize, [[f64; 3]; 3]),
        origin: [f64; 3],
        of: impl Fn([f64; 3]) -> f64,
    ) -> Map {
        let grid = Grid {
            size: [size; 3],
            origin,
            steps,
        };
        let mut values = Vec::new();
        for z in 0..size {
            for y in 0..size {
                for x in 0..size {
                    let at = [x, y, z].map(|v| v as f64);
                    let p = (0..3).fold(origin, |p, k| add(p, scale(steps[k], at[k])));
                    values.push(of(p) as f32);
                }
            }
        }
        Map::new(kind, grid, values, false).expect("a map")
    }

    const SQUARE: [[f64; 3]; 3] = [[0.25, 0.0, 0.0], [0.0, 0.25, 0.0], [0.0, 0.0, 0.25]];
    /// Steps of three lengths, at angles to one another.
    const SKEWED: [[f64; 3]; 3] = [[0.3, 0.0, 0.0], [0.1, 0.25, 0.0], [-0.05, 0.08, 0.2]];

    fn is_closed(mesh: &TriMesh) -> bool {
        let edges = mesh.edges();
        edges
            .iter()
            .all(|(&(a, b), n)| edges.get(&(b, a)) == Some(n))
    }

    #[test]
    fn a_ball_is_found_whatever_the_grid_s_axes() {
        // What falls from 3 at a centre by 1 an Å: at 1 it is a ball of radius 2.
        let turned = [SKEWED[1], SKEWED[0], SKEWED[2]];
        for steps in [SQUARE, SKEWED, turned] {
            let middle = (0..3).fold([0.0; 3], |p, k| add(p, scale(steps[k], 20.0)));
            let origin = sub([1.0, 2.0, 3.0], middle);
            let map = made(Kind::Volume, (41, steps), origin, |p| {
                3.0 - distance(p, [1.0, 2.0, 3.0])
            });
            let mesh = map.surface(&all(1.0, [1.0, 2.0, 3.0])).drawn;
            assert!(is_closed(&mesh), "{steps:?}");
            let volume = 4.0 / 3.0 * std::f64::consts::PI * 8.0;
            assert!(
                (mesh.volume() / volume - 1.0).abs() < 0.03,
                "{}",
                mesh.volume()
            );
            for (p, n) in mesh.positions.iter().zip(&mesh.normals) {
                let (p, n) = (p.map(f64::from), n.map(f64::from));
                assert!((length(p) - 2.0).abs() < 0.02, "{p:?}");
                assert!(dot(p, n) / length(p) > 0.99, "{p:?} {n:?}");
            }
            // The same as lines: two for each vertex of a net, each as long as a step or so.
            let lines = map.lines(&all(1.0, [0.0; 3])).drawn;
            assert!((lines.len() as f64 / mesh.positions.len() as f64 - 2.0).abs() < 0.05);
        }
    }

    #[test]
    fn a_map_is_made_again_of_what_it_is_made_of() {
        let mut map = made(
            Kind::Potential(Unit::Thermal),
            (9, SKEWED),
            [1.0, -2.0, 0.5],
            |p| p[0] - 0.5 * p[2],
        );
        map.name = "potential".into();
        let mut again = Map::new(map.kind, *map.grid(), map.values().to_vec(), map.repeats());
        again.as_mut().expect("a map").name = map.name.clone();
        assert_eq!(again, Ok(map));
    }

    #[test]
    fn one_too_large_is_of_fewer_points_and_says_so() {
        let map = made(Kind::Volume, (41, SQUARE), [-5.0; 3], |p| 3.0 - length(p));
        let whole = map.surface(&all(0.0, [0.0; 3]));
        let most = whole.drawn.triangles.len() / 3;
        let fewer = map.surface(&Cut {
            most,
            ..all(0.0, [0.0; 3])
        });
        assert_eq!((whole.every, fewer.every), (1, 2));
        assert!(fewer.drawn.triangles.len() <= most && is_closed(&fewer.drawn));
        assert!((fewer.drawn.volume() / whole.drawn.volume() - 1.0).abs() < 0.03);
        // Where it is, whatever its level.
        let (middle, radius) = map.bounds(0.0).expect("it is somewhere");
        assert!(
            length(middle) < 0.01 && (2.8..3.0).contains(&radius),
            "{radius}"
        );
        assert_eq!(map.bounds(4.0), None);
    }

    #[test]
    fn under_a_level_below_zero_is_what_is_lower() {
        let map = made(Kind::Orbital, (41, SQUARE), [-5.0; 3], |p| {
            let [up, down] = [[-2.0, 0.0, 0.0], [2.0, 0.0, 0.0]].map(|at| distance(p, at));
            (-up).exp() - (-down).exp()
        });
        let [over, under] = [0.3, -0.3].map(|level| map.surface(&all(level, [0.0; 3])).drawn);
        assert!(over.positions.iter().all(|p| p[0] < 0.0) && !over.is_empty());
        assert!(under.positions.iter().all(|p| p[0] > 0.0));
        assert!(is_closed(&over) && is_closed(&under));
        assert!((over.volume() - under.volume()).abs() < 1e-3 && under.volume() > 0.0);
    }

    #[test]
    fn a_crystal_s_goes_on_past_its_cell() {
        // A cell 8 Å wide with a density at its corner, which is at every corner.
        let of = |p: [f64; 3]| {
            let away = p.map(|v| v - 8.0 * (v / 8.0).round());
            (-dot(away, away)).exp()
        };
        let quarter = made(Kind::Crystal, (32, SQUARE), [0.0; 3], of);
        let map = Map::new(Kind::Crystal, quarter.grid, quarter.values, true).expect("a map");
        let level = map.as_level(0.5);
        let ball = |points: &[[f64; 3]], reach: f64| {
            let near = Near { points, reach };
            let cut = Cut {
                near: Some(near),
                ..all(level, points[0])
            };
            map.surface(&cut).drawn
        };
        // Whole about a corner far from the first cell, and the same as about the first.
        let first = ball(&[[0.0; 3]], 2.0);
        let far = ball(&[[-16.0, 80.0, 8.0]], 2.0);
        assert!(is_closed(&first) && (first.volume() - far.volume()).abs() < 1e-4);
        // (a little less, of flat pieces between points a quarter of an Å apart)
        let expected = 4.19 * 0.693_f64.powf(1.5);
        assert!(
            (first.volume() / expected - 1.0).abs() < 0.08,
            "{}",
            first.volume()
        );
        // Only what is near: none in the middle of a cell, and half of it from one side.
        assert!(ball(&[[4.0; 3]], 2.0).is_empty());
        let half = ball(&[[1.2, 0.0, 0.0]], 1.0);
        assert!(!half.is_empty() && half.positions.len() < first.positions.len());
        // At a place, as a level: σ over the mean.
        let there = map.at([8.0, -8.0, 0.0]).expect("it is everywhere");
        assert!((there - map.range()[1]).abs() < 1e-6);
    }

    #[test]
    fn a_number_is_between_those_around_it_and_none_outside() {
        let map = made(
            Kind::Potential(Unit::Thermal),
            (11, SKEWED),
            [1.0, 1.0, 1.0],
            |p| 2.0 * p[0] - p[1] + 0.5 * p[2],
        );
        let inside = (0..3).fold([1.0; 3], |p, k| add(p, scale(SKEWED[k], 3.7)));
        let expected = 2.0 * inside[0] - inside[1] + 0.5 * inside[2];
        assert!((map.at(inside).expect("inside") - expected).abs() < 1e-5);
        assert_eq!(map.at([0.5, 1.0, 1.0]), None);
        assert_eq!(map.at([f64::NAN, 1.0, 1.0]), None);
    }

    #[test]
    fn what_is_no_map_is_refused() {
        let grid = |size, steps| Grid {
            size,
            origin: [0.0; 3],
            steps,
        };
        let new = |grid, values| Map::new(Kind::Volume, grid, values, false).map(|_| ());
        let eight = || vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0];
        assert_eq!(new(grid([2; 3], SQUARE), eight()), Ok(()));
        assert!(new(grid([2, 2, 3], SQUARE), eight()).is_err());
        assert!(new(grid([8, 1, 1], SQUARE), eight()).is_err());
        assert!(new(grid([usize::MAX, 2, 2], SQUARE), eight()).is_err());
        assert!(new(grid([2; 3], [SQUARE[0]; 3]), eight()).is_err());
        assert!(new(grid([2; 3], SQUARE), vec![1.0; 8]).is_err());
        assert!(new(grid([2; 3], SQUARE), vec![f32::NAN; 8]).is_err());
    }
}
