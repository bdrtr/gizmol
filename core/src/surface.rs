//! The molecular surface: what a water molecule, rolled over the atoms, can touch — the surface of
//! Richards and Connolly (M. L. Connolly, *J. Appl. Cryst.* 16, 548, 1983), also called the
//! solvent-excluded surface. Where the probe rests on one atom it is the atom's van der Waals
//! sphere; where the probe is held by two or three it is the probe's own side, which fills the
//! clefts too narrow for water. Pockets that hold a ligand are its dents.
//!
//! **How it is found.** Give each atom a ball as wide as its van der Waals radius and the probe's
//! together: the probe's centre can be anywhere outside all the balls, and is on their union's
//! skin when it touches the molecule. The molecular surface is everything inside that union
//! exactly the probe's radius from its skin. So the distance from the skin is worked out at the
//! points of a grid, and the surface is where it crosses the probe's radius.
//!
//! The distance is exact at every grid point, not sampled. The nearest point of the skin is
//! either on a ball — and then on the ball the grid point is deepest in, straight out from its
//! centre, if no other ball covers that spot — or on the circle where two balls meet, along the
//! arcs no third ball covers. So the only error in the surface is the grid's: what passes between
//! its points.
//!
//! The triangles are the surface net of the grid (S. F. F. Gibson, *MICCAI* 1998): one vertex in
//! each cell the surface passes through, moved onto it, and a quad across each grid edge it
//! crosses. Each vertex is the atom's whose van der Waals sphere is nearest.

use std::f64::consts::TAU;
use std::ops::Range;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

use crate::cells::Cells;
use crate::mesh::TriMesh;
use crate::polymer::{is_water, Polymer};
use crate::vector::{add, any_across, cross, dot, length, scale, sub};
use crate::Trajectory;

/// The probe's radius, Å: a water molecule's, as everyone's molecular surface has it.
pub const PROBE: f64 = 1.4;

/// The grid's points, at most: a finer one than this allows is made coarser. Eight bytes each.
const MAX_POINTS: f64 = 4.0e7;

/// Grid layers worked on at once by one thread.
const LAYERS: usize = 8;

/// Whether the surface of a system is drawn round atom `atom`: its proteins, DNA and RNA
/// (`polymer`'s), so a ligand is seen in its pocket; with none of these, everything but water.
pub fn encloses(trajectory: &Trajectory, polymer: &Polymer, atom: u32) -> bool {
    let i = atom as usize;
    if !polymer.is_empty() {
        return polymer.members[i];
    }
    let label = trajectory.labels.get(i);
    !label.is_some_and(|l| is_water(&l.residue))
}

/// An atom's van der Waals sphere.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sphere {
    /// The atom's index.
    pub atom: u32,
    /// Its place, Å.
    pub centre: [f64; 3],
    /// Its van der Waals radius, Å.
    pub radius: f64,
}

/// What a system's surface is drawn round in frame `frame`: the atoms [`encloses`] says, less the
/// `hidden` ones (empty: none is). These are as if they were not there: the surface closes over
/// where they touched the rest, so hiding a chain shows the face it was bound to.
pub fn spheres(
    trajectory: &Trajectory,
    polymer: &Polymer,
    hidden: &[bool],
    frame: usize,
) -> Vec<Sphere> {
    let hides = |atom: u32| hidden.get(atom as usize).copied().unwrap_or(false);
    let atoms = (0..trajectory.elements.len() as u32)
        .filter(|&atom| !hides(atom) && encloses(trajectory, polymer, atom));
    atoms
        .map(|atom| Sphere {
            atom,
            centre: trajectory.frames[frame].positions[atom as usize],
            radius: trajectory.elements[atom as usize].vdw_radius(),
        })
        .collect()
}

/// The surface a water molecule rolled over `spheres` touches, relative to `origin`, from a grid of
/// points `spacing` Å apart — or farther, where that would be too many for memory. Each vertex's
/// [`owner`](TriMesh::owner) is the atom of the sphere nearest to it.
///
/// Shared among the machine's threads; a large system still takes a second (GroEL–GroES, 59 000
/// atoms), so a viewer does well to ask for it on a thread of its own.
pub fn around(spheres: &[Sphere], origin: [f64; 3], spacing: f64) -> TriMesh {
    // From here on each sphere is its ball: as far as the probe's centre is kept from its own.
    let balls: Vec<Sphere> = spheres
        .iter()
        .filter(|s| s.centre.iter().all(|v| v.is_finite()))
        .map(|s| Sphere {
            radius: s.radius + PROBE,
            ..*s
        })
        .collect();
    if balls.is_empty() {
        return TriMesh::default();
    }
    let grid = Grid::around(&balls, spacing);
    let near = neighbours(&balls);
    let arcs = exposed_arcs(&balls, &near);
    let field = Field::of(&grid, &balls, &near, &arcs);
    net(&grid, &field, &balls, origin)
}

/// The points the distance is worked out at.
#[derive(Clone, Copy, Debug)]
struct Grid {
    /// The first point.
    low: [f64; 3],
    /// Between neighbouring points, Å.
    spacing: f64,
    /// Points along each axis.
    size: [usize; 3],
}

impl Grid {
    /// A grid that holds `balls` with room to spare, its outermost points outside all of them.
    fn around(balls: &[Sphere], spacing: f64) -> Grid {
        let mut low = [f64::INFINITY; 3];
        let mut high = [f64::NEG_INFINITY; 3];
        for ball in balls {
            for k in 0..3 {
                low[k] = low[k].min(ball.centre[k] - ball.radius);
                high[k] = high[k].max(ball.centre[k] + ball.radius);
            }
        }
        let mut spacing = spacing;
        loop {
            let size = [0, 1, 2].map(|k| ((high[k] - low[k]) / spacing).ceil() + 3.0);
            if size.iter().product::<f64>() <= MAX_POINTS {
                return Grid {
                    low: low.map(|v| v - spacing),
                    spacing,
                    size: size.map(|n| n as usize),
                };
            }
            spacing *= 1.1;
        }
    }

    /// Points in one layer across the third axis.
    fn layer(&self) -> usize {
        self.size[0] * self.size[1]
    }

    /// Where along axis `axis` its `i`th points are.
    fn at(&self, axis: usize, i: usize) -> f64 {
        self.low[axis] + i as f64 * self.spacing
    }

    /// Which points along axis `axis` are from `low` to `high`, of those in `within`.
    fn between(&self, axis: usize, low: f64, high: f64, within: Range<usize>) -> Range<usize> {
        let place = |v: f64| (v - self.low[axis]) / self.spacing;
        // Saturates at 0 for what is before the grid.
        let first = (place(low).ceil() as usize).max(within.start);
        let end = ((place(high).floor() + 1.0) as usize).min(within.end);
        first..end.max(first)
    }
}

/// For each ball, the others it overlaps, nearest first: what may cover its skin.
fn neighbours(balls: &[Sphere]) -> Vec<Vec<u32>> {
    let widest = balls.iter().map(|b| b.radius).fold(0.0, f64::max);
    let cells = Cells::new(balls.iter().map(|b| b.centre), 2.0 * widest);
    in_parallel(balls.len(), |i| {
        let ball = balls[i];
        let mut near: Vec<(f64, u32)> = cells
            .near(ball.centre)
            .filter(|&j| j as usize != i)
            .filter_map(|j| {
                let other = balls[j as usize];
                let apart = length(sub(other.centre, ball.centre));
                (apart < ball.radius + other.radius).then_some((apart, j))
            })
            .collect();
        near.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        near.into_iter().map(|(_, j)| j).collect()
    })
}

/// `work` of each of `0..count`, in order, shared among the machine's threads: each takes the next
/// few when it is done with its last.
fn in_parallel<T: Send>(count: usize, work: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let few = (count / (threads() * 8)).max(1);
    let next = AtomicUsize::new(0);
    let take = || {
        let mut done = Vec::new();
        loop {
            let first = next.fetch_add(few, Ordering::Relaxed);
            if first >= count {
                return done;
            }
            let made: Vec<T> = (first..(first + few).min(count)).map(&work).collect();
            done.push((first, made));
        }
    };
    let mut parts: Vec<(usize, Vec<T>)> = std::thread::scope(|scope| {
        let threads: Vec<_> = (0..threads()).map(|_| scope.spawn(take)).collect();
        threads
            .into_iter()
            .flat_map(|thread| match thread.join() {
                Ok(done) => done,
                Err(panic) => std::panic::resume_unwind(panic),
            })
            .collect()
    });
    parts.sort_by_key(|&(first, _)| first);
    parts.into_iter().flat_map(|(_, made)| made).collect()
}

fn threads() -> usize {
    std::thread::available_parallelism().map_or(1, usize::from)
}

/// The circle where two balls' skins meet: where the probe touches both atoms at once.
#[derive(Clone, Copy, Debug)]
struct Circle {
    centre: [f64; 3],
    radius: f64,
    /// Through the two balls' centres.
    axis: [f64; 3],
    /// Two directions across the axis: angles are measured from the first towards the second.
    across: [[f64; 3]; 2],
}

/// A stretch of such a circle that no third ball covers.
#[derive(Clone, Copy, Debug)]
struct Arc {
    circle: Circle,
    /// Which way its ends are from the circle's centre, as parts along `circle.across`.
    from: [f64; 2],
    to: [f64; 2],
    /// Whether it is more than half the circle.
    long: bool,
    /// Its ends.
    ends: [[f64; 3]; 2],
    /// A ball that holds it.
    middle: [f64; 3],
    reach: f64,
}

impl Arc {
    /// The stretch of `circle` from angle `from` to angle `to`, at most once round.
    fn of(circle: Circle, from: f64, to: f64) -> Arc {
        let way = |angle: f64| [angle.cos(), angle.sin()];
        let ends = [way(from), way(to)].map(|[u, v]| {
            let out = add(scale(circle.across[0], u), scale(circle.across[1], v));
            add(circle.centre, scale(out, circle.radius))
        });
        let long = to - from > TAU / 2.0;
        // Up to half a circle bulges no farther from its chord's middle than its ends are.
        let (middle, reach) = if long {
            (circle.centre, circle.radius)
        } else {
            let half = scale(sub(ends[1], ends[0]), 0.5);
            (add(ends[0], half), length(half))
        };
        Arc {
            circle,
            from: way(from),
            to: way(to),
            long,
            ends,
            middle,
            reach,
        }
    }

    /// The square of the distance from `p` to the arc, if it is less than `than`.
    fn nearer(&self, p: [f64; 3], than: f64) -> Option<f64> {
        let circle = &self.circle;
        let d = sub(p, circle.centre);
        let along = dot(d, circle.axis);
        if along * along >= than {
            return None;
        }
        // To the whole circle: no farther than to the arc.
        let (u, v) = (dot(d, circle.across[0]), dot(d, circle.across[1]));
        let off = (u * u + v * v).sqrt() - circle.radius;
        let whole = off * off + along * along;
        if whole >= than {
            return None;
        }
        // Past the start and before the end, as turns from one to the other way round the axis.
        let past = self.from[0] * v - self.from[1] * u >= 0.0;
        let before = u * self.to[1] - v * self.to[0] >= 0.0;
        let beside = if self.long {
            past || before
        } else {
            past && before
        };
        let nearest = if beside {
            whole
        } else {
            let [a, b] = self.ends.map(|end| {
                let d = sub(p, end);
                dot(d, d)
            });
            a.min(b)
        };
        (nearest < than).then_some(nearest)
    }
}

/// Every exposed arc of every two balls that meet.
fn exposed_arcs(balls: &[Sphere], near: &[Vec<u32>]) -> Vec<Arc> {
    let of_ball = in_parallel(balls.len(), |i| {
        let mut arcs = Vec::new();
        // The stretches of the circle still bare, as (start, end) angles in 0–2π.
        let mut bare = Vec::new();
        for &j in near[i].iter().filter(|&&j| j as usize > i) {
            let Some(circle) = meeting(balls[i], balls[j as usize]) else {
                continue;
            };
            bare.clear();
            bare.push((0.0, TAU));
            // Deep in the molecule a few balls cover a circle: no need to ask them all.
            for &k in near[i].iter().filter(|&&k| k != j) {
                cover(&circle, balls[k as usize], &mut bare);
                if bare.is_empty() {
                    break;
                }
            }
            arcs.extend(bare.iter().map(|&(from, to)| Arc::of(circle, from, to)));
        }
        arcs
    });
    of_ball.into_iter().flatten().collect()
}

/// The whole circle where the skins of `a` and `b` meet, if they do.
fn meeting(a: Sphere, b: Sphere) -> Option<Circle> {
    let between = sub(b.centre, a.centre);
    let apart = length(between);
    if apart >= a.radius + b.radius || apart <= (a.radius - b.radius).abs() {
        return None;
    }
    let along = (apart * apart + a.radius * a.radius - b.radius * b.radius) / (2.0 * apart);
    let axis = scale(between, 1.0 / apart);
    let u = any_across(axis);
    Some(Circle {
        centre: add(a.centre, scale(axis, along)),
        radius: (a.radius * a.radius - along * along).max(0.0).sqrt(),
        axis,
        across: [u, cross(axis, u)],
    })
}

/// Takes what `ball` covers of `circle` from the stretches still `bare`.
fn cover(circle: &Circle, ball: Sphere, bare: &mut Vec<(f64, f64)>) {
    // A point of the circle at angle θ is inside the ball when
    // |w|² + r² + 2r·a·cos(θ − φ) < R², with w the way from the ball to the circle's centre, and
    // a and φ its length and angle in the circle's plane.
    let w = sub(circle.centre, ball.centre);
    let (u, v) = (dot(w, circle.across[0]), dot(w, circle.across[1]));
    let room = ball.radius * ball.radius - dot(w, w) - circle.radius * circle.radius;
    let span = 2.0 * circle.radius * (u * u + v * v).sqrt();
    if span < 1e-9 {
        // Every point of the circle is as far from the ball's centre. On its skin, as when two
        // atoms are in one place, is not covered.
        if room >= 1e-9 {
            bare.clear();
        }
        return;
    }
    let most = room / span;
    if most >= 1.0 {
        bare.clear();
    } else if most > -1.0 {
        // Covered but for `open` either side of φ.
        let open = most.acos();
        let start = (v.atan2(u) + open).rem_euclid(TAU);
        let end = start + TAU - 2.0 * open;
        take(bare, start, end.min(TAU));
        if end > TAU {
            take(bare, 0.0, end - TAU);
        }
    }
}

/// Takes `start` to `end` from the stretches `bare`.
fn take(bare: &mut Vec<(f64, f64)>, start: f64, end: f64) {
    let mut i = 0;
    while i < bare.len() {
        let (from, to) = bare[i];
        if end <= from || to <= start {
            i += 1;
            continue;
        }
        // What is left of it, on either side, is looked at again and kept.
        bare.swap_remove(i);
        if from < start {
            bare.push((from, start));
        }
        if end < to {
            bare.push((end, to));
        }
    }
}

/// How far inside the balls' skin each grid point is.
struct Field {
    /// The distance to the skin, Å: exact for every point near the surface. Negative outside (how
    /// far from the nearest ball), and no more than needed deep inside.
    depth: Vec<f32>,
    /// The ball each point is deepest in.
    ball: Vec<u32>,
}

impl Field {
    fn of(grid: &Grid, balls: &[Sphere], near: &[Vec<u32>], arcs: &[Arc]) -> Field {
        let points = grid.layer() * grid.size[2];
        let mut field = Field {
            depth: vec![0.0; points],
            ball: vec![0; points],
        };
        // A vertex's slope is taken half a spacing to its sides, between points at most a cell's
        // diagonal farther: what is deeper than that need not be told apart.
        let deepest = PROBE + grid.spacing * (0.5 + 3f64.sqrt());
        let slab = grid.layer() * LAYERS;
        let slabs = Mutex::new(
            field
                .depth
                .chunks_mut(slab)
                .zip(field.ball.chunks_mut(slab))
                .enumerate(),
        );
        std::thread::scope(|scope| {
            for _ in 0..threads() {
                scope.spawn(|| loop {
                    let next = slabs.lock().ok().and_then(|mut slabs| slabs.next());
                    let Some((i, (depth, ball))) = next else {
                        break;
                    };
                    let first = i * LAYERS;
                    let mut slab = Slab {
                        grid,
                        layers: first..(first + LAYERS).min(grid.size[2]),
                        depth,
                        ball,
                    };
                    slab.measure_balls(balls);
                    slab.keep_exposed(balls, near, deepest);
                    for arc in arcs {
                        slab.measure_arc(arc, deepest);
                    }
                });
            }
        });
        field
    }
}

impl Field {
    /// The depth at a place between the grid's points, in spacings from the first of them.
    fn depth_at(&self, grid: &Grid, at: [f64; 3]) -> f64 {
        let cell: [usize; 3] =
            std::array::from_fn(|k| (at[k].max(0.0) as usize).min(grid.size[k] - 2));
        let past: [f64; 3] = std::array::from_fn(|k| at[k] - cell[k] as f64);
        let mut depth = 0.0;
        for c in 0..8 {
            let further = [0, 1, 2].map(|k| c >> k & 1);
            let weight = |k: usize| {
                if further[k] == 1 {
                    past[k]
                } else {
                    1.0 - past[k]
                }
            };
            let [x, y, z] = [0, 1, 2].map(|k| cell[k] + further[k]);
            let point = z * grid.layer() + y * grid.size[0] + x;
            depth += f64::from(self.depth[point]) * weight(0) * weight(1) * weight(2);
        }
        depth
    }

    /// The way out of the balls at a place: how the depth falls from half a spacing on one side of
    /// it to half a spacing on the other, unit length.
    fn out_at(&self, grid: &Grid, at: [f64; 3]) -> [f64; 3] {
        let slope: [f64; 3] = std::array::from_fn(|k| {
            let beside = |by: f64| {
                let mut p = at;
                p[k] += by;
                self.depth_at(grid, p)
            };
            beside(-0.5) - beside(0.5)
        });
        let steep = length(slope);
        if steep > 1e-9 {
            scale(slope, 1.0 / steep)
        } else {
            [0.0, 0.0, 1.0]
        }
    }
}

/// Some of the grid's layers, for one thread to fill in.
struct Slab<'a> {
    grid: &'a Grid,
    layers: Range<usize>,
    depth: &'a mut [f32],
    ball: &'a mut [u32],
}

impl Slab<'_> {
    /// Calls `visit` with the place in the slab and the position of each of its grid points within
    /// `reach` of `centre`.
    fn within(
        &mut self,
        centre: [f64; 3],
        reach: f64,
        mut visit: impl FnMut(&mut Self, usize, [f64; 3]),
    ) {
        let grid = self.grid;
        let [nx, ny, _] = grid.size;
        let along = |axis: usize, half: f64, within: Range<usize>| {
            grid.between(axis, centre[axis] - half, centre[axis] + half, within)
        };
        for z in along(2, reach, self.layers.clone()) {
            let start = (z - self.layers.start) * grid.layer();
            let pz = grid.at(2, z);
            let round = reach * reach - (pz - centre[2]).powi(2);
            for y in along(1, round.max(0.0).sqrt(), 0..ny) {
                let py = grid.at(1, y);
                let half = (round - (py - centre[1]).powi(2)).max(0.0).sqrt();
                for x in along(0, half, 0..nx) {
                    visit(self, start + y * nx + x, [grid.at(0, x), py, pz]);
                }
            }
        }
    }

    /// How deep each point is in the ball it is deepest in, or how far from the nearest.
    fn measure_balls(&mut self, balls: &[Sphere]) {
        // Beyond this from every ball, only that it is outside matters.
        let beyond = 2.0 * self.grid.spacing;
        self.depth.fill(-beyond as f32);
        for (i, ball) in balls.iter().enumerate() {
            self.within(ball.centre, ball.radius + beyond, |slab, at, p| {
                let depth = (ball.radius - length(sub(p, ball.centre))) as f32;
                if depth > slab.depth[at] {
                    slab.depth[at] = depth;
                    slab.ball[at] = i as u32;
                }
            });
        }
    }

    /// Keeps the distance to the ball's skin where that is the union's, and sets the others —
    /// whose nearest is an arc's — to `deepest` until the arcs are measured.
    fn keep_exposed(&mut self, balls: &[Sphere], near: &[Vec<u32>], deepest: f64) {
        let [nx, ny, _] = self.grid.size;
        // The ball that covered the last spot asked about: the next is near it, and most often
        // covered by the same.
        let mut last = 0;
        for (at, (depth, &ball)) in self.depth.iter_mut().zip(self.ball.iter()).enumerate() {
            let deep = f64::from(*depth);
            if deep <= 0.0 {
                continue;
            }
            let of = balls[ball as usize];
            let p = [
                self.grid.at(0, at % nx),
                self.grid.at(1, at / nx % ny),
                self.grid.at(2, self.layers.start + at / nx / ny),
            ];
            let out = sub(p, of.centre);
            let far = length(out);
            let exposed = deep < deepest && far > 1e-6 && {
                let on_skin = add(of.centre, scale(out, of.radius / far));
                let covers = |&k: &u32| {
                    let other = balls[k as usize];
                    let d = sub(on_skin, other.centre);
                    dot(d, d) < other.radius * other.radius - 1e-6
                };
                let others = std::iter::once(last).chain(near[ball as usize].iter().copied());
                let covering = others.into_iter().find(covers);
                last = covering.unwrap_or(last);
                covering.is_none()
            };
            if !exposed {
                *depth = deepest as f32;
            }
        }
    }

    /// Lowers the points inside that `arc` is nearer to than what is there.
    fn measure_arc(&mut self, arc: &Arc, deepest: f64) {
        self.within(arc.middle, arc.reach + deepest, |slab, at, p| {
            let depth = slab.depth[at];
            if depth > 0.0 {
                let than = f64::from(depth) * f64::from(depth);
                if let Some(nearest) = arc.nearer(p, than) {
                    slab.depth[at] = nearest.sqrt() as f32;
                }
            }
        });
    }
}

/// The surface's vertex in one cell of the grid.
struct Vertex {
    /// The cell's place in its layer of cells.
    cell: usize,
    position: [f32; 3],
    normal: [f32; 3],
    atom: u32,
    /// Whether the surface crosses the cell's edge along each axis from its first corner, and if so
    /// whether that corner is inside.
    crossed: [Option<bool>; 3],
}

/// The vertices in the `z`th layer of cells, in their order.
fn layer_of_net(
    grid: &Grid,
    field: &Field,
    balls: &[Sphere],
    origin: [f64; 3],
    z: usize,
) -> Vec<Vertex> {
    let [nx, ny, _] = grid.size;
    let level = PROBE as f32;
    let mut made = Vec::new();
    for y in 0..ny - 1 {
        for x in 0..nx - 1 {
            let cell = y * nx + x;
            // The cell's corners: bit k of a corner's number is whether it is further on axis k.
            let point =
                |c: usize| (z + (c >> 2 & 1)) * grid.layer() + cell + (c & 1) + (c >> 1 & 1) * nx;
            let corner: [f32; 8] = std::array::from_fn(|c| field.depth[point(c)]);
            let inside = corner.iter().filter(|&&d| d > level).count();
            if inside == 0 || inside == 8 {
                continue;
            }
            let middle = crossing(&corner);
            let at = [
                x as f64 + middle[0],
                y as f64 + middle[1],
                z as f64 + middle[2],
            ];
            let normal = field.out_at(grid, at);
            // Onto the surface: out by as much as it is too deep, a distance changing by as much
            // as one moves.
            let off = (field.depth_at(grid, at) - PROBE) / grid.spacing;
            let at = add(at, scale(normal, off.clamp(-0.5, 0.5)));
            let position = add(grid.low, scale(at, grid.spacing));
            // The atom's whose ball it is deepest in, of the cell's corners' balls.
            let atom = (0..8)
                .filter(|&c| corner[c] > 0.0)
                .map(|c| balls[field.ball[point(c)] as usize])
                .map(|b| (b.radius - length(sub(position, b.centre)), b.atom))
                .max_by(|a, b| a.0.total_cmp(&b.0).then(b.1.cmp(&a.1)))
                .map_or(0, |(_, atom)| atom);
            let first = corner[0] > level;
            made.push(Vertex {
                cell,
                position: sub(position, origin).map(|v| v as f32),
                normal: normal.map(|v| v as f32),
                atom,
                crossed: [0, 1, 2]
                    .map(|axis| (first != (corner[1 << axis] > level)).then_some(first)),
            });
        }
    }
    made
}

/// The surface net where `field` crosses the probe's radius.
fn net(grid: &Grid, field: &Field, balls: &[Sphere], origin: [f64; 3]) -> TriMesh {
    let nx = grid.size[0];
    let layers = in_parallel(grid.size[2] - 1, |z| {
        layer_of_net(grid, field, balls, origin, z)
    });
    let mut mesh = TriMesh::default();
    // Each cell's vertex, in the layer of cells before and in this one. What a cell without one
    // holds is never read: the four cells round a crossed edge each have one.
    let mut before = vec![0; grid.layer()];
    let mut here = vec![0; grid.layer()];
    for layer in layers {
        for vertex in layer {
            here[vertex.cell] = mesh.positions.len() as u32;
            mesh.positions.push(vertex.position);
            mesh.normals.push(vertex.normal);
            mesh.owner.push(vertex.atom);
            // A quad across each crossed edge, joining the four cells round it, all made by now:
            // this one and those before it along the other two axes.
            for (axis, inside) in vertex.crossed.into_iter().enumerate() {
                let Some(inside) = inside else {
                    continue;
                };
                // The other two axes, in the order that turns counter-clockwise about this one.
                let others = [(axis + 1) % 3, (axis + 2) % 3];
                let cell = |back: [bool; 2]| {
                    let is = |k: usize| (0..2).any(|o| others[o] == k && back[o]);
                    let row = if is(2) { &before } else { &here };
                    row[vertex.cell - usize::from(is(0)) - nx * usize::from(is(1))]
                };
                let round = [[false, false], [true, false], [true, true], [false, true]];
                push_quad(&mut mesh, round.map(cell), inside);
            }
        }
        std::mem::swap(&mut before, &mut here);
    }
    mesh
}

/// The middle of where the surface crosses the edges of a cell whose corners are `corner` deep, in
/// cell widths from its first corner.
fn crossing(corner: &[f32; 8]) -> [f64; 3] {
    let mut sum = [0.0; 3];
    let mut crossings = 0.0;
    for axis in 0..3 {
        for a in (0..8).filter(|c| c >> axis & 1 == 0) {
            let (from, to) = (f64::from(corner[a]), f64::from(corner[a | 1 << axis]));
            if (from > PROBE) == (to > PROBE) {
                continue;
            }
            let mut crossing = [0, 1, 2].map(|k| (a >> k & 1) as f64);
            crossing[axis] = (PROBE - from) / (to - from);
            sum = add(sum, crossing);
            crossings += 1.0;
        }
    }
    scale(sum, 1.0 / crossings)
}

/// Adds the two triangles of `quad`, split along its shorter diagonal; its corners are
/// counter-clockwise from outside if `out`, else clockwise.
fn push_quad(mesh: &mut TriMesh, quad: [u32; 4], out: bool) {
    let [a, b, c, d] = if out {
        quad
    } else {
        [quad[0], quad[3], quad[2], quad[1]]
    };
    let apart = |p: u32, q: u32| {
        let (p, q) = (mesh.positions[p as usize], mesh.positions[q as usize]);
        (0..3).map(|k| (p[k] - q[k]).powi(2)).sum::<f32>()
    };
    let triangles = if apart(a, c) <= apart(b, d) {
        [[a, b, c], [a, c, d]]
    } else {
        [[a, b, d], [b, c, d]]
    };
    mesh.triangles.extend(triangles);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats::pdb;

    /// The surface of what is shown of a system.
    fn of(t: &Trajectory, hidden: &[bool], origin: [f64; 3], spacing: f64) -> TriMesh {
        around(&spheres(t, &Polymer::of(t), hidden, 0), origin, spacing)
    }

    fn sphere(atom: u32, centre: [f64; 3], radius: f64) -> Sphere {
        Sphere {
            atom,
            centre,
            radius,
        }
    }

    /// Every edge is crossed as often one way as the other, and the triangles face out.
    fn assert_closed(mesh: &TriMesh) {
        let edges = mesh.edges();
        for (&(a, b), n) in &edges {
            assert_eq!(edges.get(&(b, a)), Some(n), "edge {a}–{b}");
        }
        assert!(mesh.volume() > 0.0, "{}", mesh.volume());
        assert!(mesh.normals.iter().all(|n| {
            let n = n.map(f64::from);
            (length(n) - 1.0).abs() < 1e-5
        }));
    }

    fn near(a: f64, b: f64, part: f64) -> bool {
        (a / b - 1.0).abs() < part
    }

    #[test]
    fn a_lone_atom_s_surface_is_its_van_der_waals_sphere() {
        let centre = [0.3, -0.2, 5.1];
        let mesh = around(&[sphere(7, centre, 1.7)], centre, 0.25);
        assert_closed(&mesh);
        for (p, n) in mesh.positions.iter().zip(&mesh.normals) {
            let (p, n) = (p.map(f64::from), n.map(f64::from));
            assert!((length(p) - 1.7).abs() < 0.01, "{p:?}");
            assert!(dot(p, n) / length(p) > 0.999, "{p:?} {n:?}");
        }
        assert!(mesh.owner.iter().all(|&a| a == 7));
        // A little less than the sphere's: flat triangles between points on it.
        let r: f64 = 1.7;
        assert!(
            near(mesh.area(), 2.0 * TAU * r * r, 0.02),
            "{}",
            mesh.area()
        );
        assert!(near(mesh.volume(), 2.0 / 3.0 * TAU * r * r * r, 0.03));
    }

    /// Two atoms as far apart as the probe can just not pass between: two caps, and between them
    /// the saddle the probe's side makes going round, whose area and volume are known.
    #[test]
    fn two_atoms_are_joined_by_the_saddle_a_probe_rolls() {
        let (r, half): (f64, f64) = (1.7, 1.6);
        let ends = [[-half, 0.0, 0.0], [half, 0.0, 0.0]];
        let mesh = around(
            &[sphere(0, ends[0], r), sphere(1, ends[1], r)],
            [0.0; 3],
            0.2,
        );
        assert_closed(&mesh);
        // The probe's centre goes round a circle of radius `away`; it touches each atom at an
        // angle `turn` from the plane between them.
        let reach = r + PROBE;
        let away = (reach * reach - half * half).sqrt();
        let turn = (half / reach).asin();
        assert!(away > PROBE, "the saddle does not close on itself");
        let caps = 2.0 * TAU * r * r * (1.0 + turn.sin());
        let saddle = 2.0 * TAU * PROBE * (away * turn - PROBE * turn.sin());
        assert!(
            near(mesh.area(), caps + saddle, 0.01),
            "{} against {}",
            mesh.area(),
            caps + saddle
        );
        // At the waist the surface is the probe's radius inside its circle.
        let waist = mesh
            .positions
            .iter()
            .filter(|p| p[0].abs() < 0.1)
            .map(|p| f64::from(p[1].hypot(p[2])));
        let (low, high) = waist.fold((f64::MAX, 0.0f64), |(l, h), v| (l.min(v), h.max(v)));
        assert!(
            low > away - PROBE - 0.03 && high < away - PROBE + 0.03,
            "{low}–{high}"
        );
        // Each half is its atom's.
        for (p, &atom) in mesh.positions.iter().zip(&mesh.owner) {
            assert!(
                p[0].abs() < 0.2 || (p[0] > 0.0) == (atom == 1),
                "{p:?} {atom}"
            );
        }
    }

    /// The grid's distances against the plain way: every ball's skin as a cloud of points, the
    /// ones no other ball covers kept, the nearest looked for among them all.
    #[test]
    fn the_distance_to_the_skin_is_exact() {
        // Ten overlapping balls of three sizes at places from a fixed LCG.
        let mut seed = 0x2545_F491_4F6C_DD1Du64;
        let mut next = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        let balls: Vec<Sphere> = (0..10)
            .map(|i| {
                let centre = [next(), next(), next()].map(|v| (v - 0.5) * 7.0);
                sphere(i, centre, PROBE + [1.1, 1.52, 1.8][i as usize % 3])
            })
            .collect();
        let mut skin = Vec::new();
        let count = 10_000;
        for (i, ball) in balls.iter().enumerate() {
            for k in 0..count {
                // Fibonacci's sphere: points about evenly spread.
                let z = 1.0 - (2 * k + 1) as f64 / count as f64;
                let (s, c) = (k as f64 * 2.399_963_229_728_653).sin_cos();
                let around = (1.0 - z * z).sqrt();
                let p = add(ball.centre, scale([around * c, around * s, z], ball.radius));
                let bare = balls
                    .iter()
                    .enumerate()
                    .all(|(j, b)| j == i || length(sub(p, b.centre)) >= b.radius);
                if bare {
                    skin.push(p);
                }
            }
        }
        let grid = Grid::around(&balls, 0.6);
        let near = neighbours(&balls);
        let arcs = exposed_arcs(&balls, &near);
        assert!(arcs.len() > 10, "{} arcs", arcs.len());
        let field = Field::of(&grid, &balls, &near, &arcs);
        let deepest = PROBE + 0.6 * (0.5 + 3f64.sqrt());
        let (mut checked, mut on_arcs) = (0, 0);
        for (i, (&depth, &ball)) in field.depth.iter().zip(&field.ball).enumerate() {
            let depth = f64::from(depth);
            let [nx, ny, _] = grid.size;
            let p = [
                grid.at(0, i % nx),
                grid.at(1, i / nx % ny),
                grid.at(2, i / nx / ny),
            ];
            let inside = balls.iter().any(|b| length(sub(p, b.centre)) < b.radius);
            assert_eq!(inside, depth > 0.0, "{p:?}");
            if !inside {
                continue;
            }
            let nearest = skin
                .iter()
                .map(|q| length(sub(p, *q)))
                .fold(f64::INFINITY, f64::min);
            // The cloud's nearest is never nearer than the skin, and farther by no more than its
            // points are apart.
            if depth < deepest - 1e-3 {
                assert!(
                    nearest > depth - 1e-4 && nearest < depth + 0.1,
                    "{p:?}: {depth} against {nearest}"
                );
                checked += 1;
                let b = balls[ball as usize];
                on_arcs += usize::from(depth > b.radius - length(sub(p, b.centre)) + 1e-3);
            } else {
                assert!(nearest > deepest - 1e-3, "{p:?}: {nearest}");
            }
        }
        // Both kinds of nearest point were met, many times.
        assert!(checked > 1000 && on_arcs > 200, "{checked} {on_arcs}");
    }

    /// Crambin's surface against what it is: a probe resting on any of it overlaps no atom, and
    /// no atom comes through it.
    #[test]
    fn a_probe_fits_on_every_spot_of_crambin_s_surface() {
        let t = pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("crambin reads");
        let origin = t.bounds().0;
        let mesh = of(&t, &[], origin, 0.4);
        assert_closed(&mesh);
        let places = &t.frames[0].positions;
        let gap = |p: [f64; 3]| {
            let to = |i: usize| length(sub(p, places[i])) - t.elements[i].vdw_radius();
            (0..places.len()).map(to).fold(f64::INFINITY, f64::min)
        };
        let mut overlapping = 0;
        for ((p, n), &atom) in mesh.positions.iter().zip(&mesh.normals).zip(&mesh.owner) {
            let p = add(p.map(f64::from), origin);
            let open = gap(p);
            assert!(open > -0.06, "an atom is {open} Å through {p:?}");
            let own =
                length(sub(p, places[atom as usize])) - t.elements[atom as usize].vdw_radius();
            assert!(
                own < open + 0.1,
                "{p:?} is {} Å nearer another atom than {atom}",
                own - open
            );
            let probe = add(p, scale(n.map(f64::from), PROBE));
            overlapping += usize::from(gap(probe) < PROBE - 0.1);
        }
        // All but a few at the sharp creases where the probe is stopped by three atoms, and the
        // surface turns between two grid points.
        assert!(
            overlapping * 50 < mesh.positions.len(),
            "{overlapping} of {}",
            mesh.positions.len()
        );
    }

    /// Strand B hidden, strand A's surface is as if it were alone: closed, and with the face that
    /// was against B.
    #[test]
    fn a_hidden_strand_s_place_is_closed_over() {
        let t = pdb::parse(include_str!("../tests/data/1bna.pdb")).expect("1BNA reads");
        let hidden = t.in_chains(&["B".to_string()]);
        let both = of(&t, &[], [0.0; 3], 0.6);
        let alone = of(&t, &hidden, [0.0; 3], 0.6);
        assert_closed(&both);
        assert_closed(&alone);
        assert!(alone.owner.iter().all(|&a| !hidden[a as usize]));
        let part = both.part(|a| !hidden[a as usize], [0.0; 3]);
        assert!(
            alone.area() > 1.1 * part.area(),
            "{} alone, {} beside B",
            alone.area(),
            part.area()
        );
        // Water is in the file, and in no surface.
        let water = |a: u32| is_water(&t.labels[a as usize].residue);
        assert!((0..t.labels.len() as u32).any(water));
        assert!(!both.owner.iter().any(|&a| water(a)));
    }

    #[test]
    fn a_system_with_no_polymer_is_all_enclosed_but_water() {
        let mut t = pdb::parse(
            "\
HETATM    1  C1  LIG A   1       0.000   0.000   0.000  1.00  0.00           C
HETATM    2  O   HOH A   2       8.000   0.000   0.000  1.00  0.00           O
",
        )
        .expect("two atoms read");
        let polymer = Polymer::of(&t);
        assert!(encloses(&t, &polymer, 0) && !encloses(&t, &polymer, 1));
        // No names, as in an XYZ file: nothing is known to be water.
        t.labels.clear();
        assert!(encloses(&t, &polymer, 1));
    }

    #[test]
    fn atoms_in_one_place_and_none_at_all_are_no_trouble() {
        let one = sphere(0, [0.0; 3], 1.7);
        let twice = around(&[one, sphere(1, [0.0; 3], 1.7)], [0.0; 3], 0.4);
        let once = around(&[one], [0.0; 3], 0.4);
        assert_eq!(twice.positions, once.positions);
        // One inside another, too, and one nowhere.
        let inside = sphere(1, [0.1, 0.0, 0.0], 1.1);
        let nowhere = sphere(2, [f64::NAN, 0.0, 0.0], 1.7);
        assert_eq!(around(&[one, inside, nowhere], [0.0; 3], 0.4), once);
        assert_eq!(around(&[nowhere], [0.0; 3], 0.4), TriMesh::default());
    }
}
