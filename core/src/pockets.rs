//! Pockets and cavities: the room between a molecule's atoms where something else could be, as fpocket
//! finds it (Le Guilloux, Schmidtke & Tufféry, 2009; the numbers here are those of fpocket 4.2).
//!
//! A sphere that touches four atoms' middles and holds none is an alpha sphere: its middle is a corner of
//! the atoms' Voronoi cells ([`crate::delaunay`]). Those from [`SMALLEST`] to [`LARGEST`] Å are neither the gaps of
//! a well packed inside nor the open water. Spheres whose middles are [`JOINED`] Å apart or less are one pocket,
//! one after another; a pocket of fewer than [`FEWEST`] is dropped. How large it is, is the volume of its
//! spheres, each [`SHELL`] Å smaller than it is, which is about what is left of it beside its atoms.
//!
//! What fpocket does not say is whether a pocket is closed, a cavity that a water has no way out of. Here it
//! is one where a ball that keeps [`WAY`] Å from every atom's middle, a water beside a carbon, cannot leave:
//! asked along the edges of the Voronoi cells, where such a ball is farthest from the atoms.

use std::collections::VecDeque;

use crate::cells::Cells;
use crate::delaunay::{Delaunay, NONE};
use crate::model::distance;
use crate::select;
use crate::tables::field;
use crate::vector::{cross, dot, length, sub};
use crate::{Element, Trajectory};

/// The smallest alpha sphere, Å, by its radius.
pub const SMALLEST: f64 = 3.4;
/// The largest.
pub const LARGEST: f64 = 6.2;

/// By how much a radius may be off those, Å: fpocket reads its spheres to so many digits.
const NEARLY: f64 = 1e-3;

/// How far apart the middles of two spheres of one pocket are at most, Å.
pub const JOINED: f64 = 2.4;

/// The fewest spheres a pocket has.
pub const FEWEST: usize = 15;

/// How far apart a pocket's spheres are on average at least, Å: closer, they are all but one.
const SPREAD: f64 = 0.7;

/// How much smaller than it is each sphere is taken to be for a pocket's volume, Å.
pub const SHELL: f64 = 1.6;

/// How far from every atom's middle a water keeps on its way out, Å.
pub const WAY: f64 = 3.0;

/// The most atoms pockets are looked for among.
pub const MOST: usize = 200_000;

/// How wide the columns are that a volume is summed over, Å, and the most of them there are: of more room
/// than that they are wider.
const COLUMN: f64 = 0.1;
const COLUMNS: f64 = 1e6;

/// The most spheres whose distances are all gone through for [`SPREAD`].
const ALL_PAIRS: usize = 3000;

/// An alpha sphere.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sphere {
    /// Its middle, Å.
    pub middle: [f64; 3],
    /// Its radius, Å: how far the middles of its atoms are.
    pub radius: f64,
    /// The four atoms it touches.
    pub atoms: [u32; 4],
    /// Whether a water at its middle has a way out.
    pub is_open: bool,
}

/// A pocket.
#[derive(Clone, Debug, PartialEq)]
pub struct Pocket {
    /// Its alpha spheres.
    pub spheres: Vec<Sphere>,
    /// How large it is, Å³.
    pub volume: f64,
    /// The atoms its spheres touch, in order: what it is between.
    pub atoms: Vec<u32>,
    /// The middle of its spheres' middles, Å.
    pub middle: [f64; 3],
    /// Whether it is a cavity: no water in it has a way out.
    pub is_closed: bool,
}

/// The atoms of `trajectory` that pockets are between, of those `marked`: all but hydrogens and what is no
/// atom at all.
pub fn atoms_of(trajectory: &Trajectory, marked: &[bool]) -> Vec<u32> {
    let is_one =
        |i: &usize| marked[*i] && !matches!(trajectory.elements[*i], Element::H | Element::UNKNOWN);
    let atoms = (0..marked.len()).filter(is_one);
    atoms.map(|i| i as u32).collect()
}

/// The pockets between `atoms` of `trajectory` where they are `at`, the largest first; or why none can be
/// looked for.
pub fn of(trajectory: &Trajectory, at: &[[f64; 3]], atoms: &[u32]) -> Result<Vec<Pocket>, String> {
    // (a prediction's are how sure it is of each atom, and say nothing of how it moves)
    let b_factors = match trajectory.confidence {
        true => None,
        false => Some(&trajectory.b_factors[..]),
    };
    let b_factors = b_factors.filter(|b| b.len() == trajectory.elements.len());
    Ok(gathered(spheres(at, atoms, b_factors)?))
}

/// The alpha spheres between `atoms`, which are `at` these places: those of fpocket. `b_factors` are the
/// atoms', if they have some: where four move far more than most, and not alike, there is no sphere.
pub fn spheres(
    at: &[[f64; 3]],
    atoms: &[u32],
    b_factors: Option<&[f32]>,
) -> Result<Vec<Sphere>, String> {
    let is_there = |atom: &&u32| at[**atom as usize].iter().all(|v| v.is_finite());
    let atoms: Vec<u32> = atoms.iter().filter(is_there).copied().collect();
    if atoms.len() > MOST {
        return Err(format!(
            "pockets are looked for among {MOST} atoms at most, and these are {}",
            atoms.len()
        ));
    }
    let places: Vec<[f64; 3]> = atoms.iter().map(|&atom| at[atom as usize]).collect();
    let made = Delaunay::of(&places)?;
    let count = made.tetrahedra.len();
    // Each tetrahedron's sphere; of one outside, or flat, as large as can be.
    let spheres: Vec<Option<([f64; 3], f64)>> = (0..count)
        .map(|t| {
            (!made.is_outside(t))
                .then(|| made.sphere(t, &places))
                .flatten()
        })
        .collect();
    let is_open = ways_out(&made, &spheres);
    let moving = b_factors.map(|b| Moving::of(b, &atoms));
    let mut found = Vec::new();
    for t in 0..count {
        let Some((middle, radius)) = spheres[t] else {
            continue;
        };
        if !(SMALLEST <= radius + NEARLY && radius - NEARLY <= LARGEST) {
            continue;
        }
        let corners = made.tetrahedra[t].map(|k| k as usize);
        let four = corners.map(|k| atoms[k]);
        if moving.as_ref().is_some_and(|m| m.is_loose(b_factors, four)) {
            continue;
        }
        // A large one that is not in the middle of its four atoms lies outside them.
        let sum = corners
            .iter()
            .fold([0.0; 3], |sum, &k| crate::vector::add(sum, places[k]));
        let between = sum.map(|v| 0.25 * v);
        if distance(between, middle) > 1.0 && radius > LARGEST - 1.5 {
            continue;
        }
        found.push(Sphere {
            middle,
            radius,
            atoms: four,
            is_open: is_open[t],
        });
    }
    Ok(found)
}

/// How much the atoms that pockets are between move, by their B factors: what fpocket holds four of them
/// against.
struct Moving {
    mean: f32,
    span: f32,
}

impl Moving {
    fn of(b_factors: &[f32], atoms: &[u32]) -> Moving {
        let of = atoms.iter().map(|&atom| b_factors[atom as usize]);
        let (mut sum, mut low, mut high) = (0.0f32, f32::INFINITY, f32::NEG_INFINITY);
        for b in of {
            sum += b;
            (low, high) = (low.min(b), high.max(b));
        }
        let count = atoms.len().max(1) as f32;
        Moving {
            mean: sum / count,
            span: (high - low).max(0.0),
        }
    }

    /// Whether these `four` move far more than most, and not alike.
    fn is_loose(&self, b_factors: Option<&[f32]>, four: [u32; 4]) -> bool {
        let Some(b_factors) = b_factors else {
            return false;
        };
        let b = four.map(|atom| b_factors[atom as usize]);
        let mean = 0.25 * b.iter().sum::<f32>();
        let spread = (b.iter().map(|b| (b - mean) * (b - mean)).sum::<f32>() / 3.0).sqrt();
        (spread > self.mean || spread > self.span / 4.0)
            && self.mean > 0.0
            && mean / self.mean > 1.4
    }
}

/// Whether a water at the middle of each tetrahedron's sphere has a way out: along the edges of the Voronoi
/// cells, from one sphere's middle to the next, never nearer than [`WAY`] to an atom's middle.
fn ways_out(made: &Delaunay, spheres: &[Option<([f64; 3], f64)>]) -> Vec<bool> {
    let count = made.tetrahedra.len();
    let radius = |t: usize| spheres[t].map_or(f64::INFINITY, |(_, radius)| radius);
    // Whether the sphere's middle is on the tetrahedron's own side of its face `k`: of one outside, it is.
    let is_on_own_side = |t: usize, k: usize| {
        let Some((middle, _)) = spheres[t] else {
            return true;
        };
        let corners = made.tetrahedra[t];
        let mut face = (0..4).filter(|&m| m != k).map(|m| corners[m] as usize);
        let [a, b, c] = std::array::from_fn(|_| made.places[face.next().unwrap_or(0)]);
        let normal = cross(sub(b, a), sub(c, a));
        let own = dot(normal, sub(made.places[corners[k] as usize], a));
        dot(normal, sub(middle, a)) * own > 0.0
    };
    // How near to its three atoms a ball comes that goes through face `k` of `t` at its middle.
    let through = |t: usize, k: usize| {
        let corners = made.tetrahedra[t];
        let mut face = (0..4).filter(|&m| m != k).map(|m| corners[m] as usize);
        let [a, b, c] = std::array::from_fn(|_| made.places[face.next().unwrap_or(0)]);
        let twice = length(cross(sub(b, a), sub(c, a)));
        match twice > 1e-12 {
            true => distance(a, b) * distance(b, c) * distance(c, a) / (2.0 * twice),
            false => f64::INFINITY,
        }
    };
    let mut is_open: Vec<bool> = (0..count).map(|t| made.is_outside(t)).collect();
    let mut next: VecDeque<usize> = (0..count).filter(|&t| is_open[t]).collect();
    while let Some(t) = next.pop_front() {
        for k in 0..4 {
            let other = made.beyond[t][k];
            if other == NONE || is_open[other as usize] {
                continue;
            }
            let other = other as usize;
            if radius(other) <= WAY || radius(t) <= WAY {
                continue;
            }
            // Between the two middles the way is narrowest in the face, if it goes through its middle; else
            // at the nearer end, which is wide enough.
            let back = made.beyond[other].iter().position(|&b| b as usize == t);
            let crosses =
                is_on_own_side(t, k) && back.is_some_and(|back| is_on_own_side(other, back));
            if crosses && through(t, k) <= WAY {
                continue;
            }
            is_open[other] = true;
            next.push_back(other);
        }
    }
    is_open
}

/// The pockets that `spheres` are, the largest first.
pub fn gathered(spheres: Vec<Sphere>) -> Vec<Pocket> {
    // One pocket are those that are joined, one after another.
    let mut of: Vec<u32> = (0..spheres.len() as u32).collect();
    fn first(of: &mut [u32], mut k: u32) -> u32 {
        while of[k as usize] != k {
            of[k as usize] = of[of[k as usize] as usize];
            k = of[k as usize];
        }
        k
    }
    let cells = Cells::new(spheres.iter().map(|s| s.middle), JOINED);
    for (k, sphere) in spheres.iter().enumerate() {
        for other in cells
            .near(sphere.middle)
            .filter(|&other| other as usize > k)
        {
            if distance(sphere.middle, spheres[other as usize].middle) <= JOINED {
                let (a, b) = (first(&mut of, k as u32), first(&mut of, other));
                of[a.max(b) as usize] = a.min(b);
            }
        }
    }
    let mut each: Vec<Vec<Sphere>> = vec![Vec::new(); spheres.len()];
    for (k, sphere) in spheres.iter().enumerate() {
        each[first(&mut of, k as u32) as usize].push(*sphere);
    }
    let is_one = |spheres: &Vec<Sphere>| spheres.len() >= FEWEST && is_spread(spheres);
    let mut pockets: Vec<Pocket> = each.into_iter().filter(is_one).map(pocket).collect();
    pockets.sort_by(|a, b| b.volume.total_cmp(&a.volume));
    pockets
}

/// Whether `spheres` are apart enough on average to be a pocket.
fn is_spread(spheres: &[Sphere]) -> bool {
    let count = spheres.len();
    if !(2..=ALL_PAIRS).contains(&count) {
        return true;
    }
    let mut sum = 0.0;
    for (k, a) in spheres.iter().enumerate() {
        sum += spheres[k + 1..]
            .iter()
            .map(|b| distance(a.middle, b.middle))
            .sum::<f64>();
    }
    sum / (count * (count - 1) / 2) as f64 >= SPREAD
}

/// The pocket of `spheres`.
fn pocket(spheres: Vec<Sphere>) -> Pocket {
    let mut atoms: Vec<u32> = spheres.iter().flat_map(|s| s.atoms).collect();
    atoms.sort_unstable();
    atoms.dedup();
    let sum = spheres
        .iter()
        .fold([0.0; 3], |sum, s| crate::vector::add(sum, s.middle));
    let balls = spheres.iter().map(|s| (s.middle, s.radius - SHELL));
    Pocket {
        volume: volume(&balls.collect::<Vec<_>>()),
        atoms,
        middle: sum.map(|v| v / spheres.len() as f64),
        is_closed: spheres.iter().all(|s| !s.is_open),
        spheres,
    }
}

/// How much room `balls` take, each a middle and a radius, where they overlap once: summed over columns,
/// each of which has the lengths that the balls cut out of it.
pub fn volume(balls: &[([f64; 3], f64)]) -> f64 {
    let balls: Vec<&([f64; 3], f64)> = balls.iter().filter(|ball| ball.1 > 0.0).collect();
    let ends = |axis: usize, sign: f64| {
        let reach = balls
            .iter()
            .map(|(middle, radius)| sign * middle[axis] + radius);
        reach.fold(f64::NEG_INFINITY, f64::max)
    };
    let (low, high) = (
        [-ends(0, -1.0), -ends(1, -1.0)],
        [ends(0, 1.0), ends(1, 1.0)],
    );
    if balls.is_empty() {
        return 0.0;
    }
    let wide = ((high[0] - low[0]) * (high[1] - low[1]) / COLUMNS)
        .sqrt()
        .max(COLUMN);
    let size = [0, 1].map(|axis| ((high[axis] - low[axis]) / wide).ceil().max(1.0) as usize);
    let mut cut: Vec<Vec<(f32, f32)>> = vec![Vec::new(); size[0] * size[1]];
    let along = |axis: usize, k: usize| low[axis] + (k as f64 + 0.5) * wide;
    for (middle, radius) in balls {
        let within = |axis: usize| {
            let first = ((middle[axis] - radius - low[axis]) / wide - 0.5)
                .ceil()
                .max(0.0);
            let last = ((middle[axis] + radius - low[axis]) / wide - 0.5).floor();
            first as usize..(last.max(-1.0) + 1.0).min(size[axis] as f64) as usize
        };
        for y in within(1) {
            for x in within(0) {
                let (dx, dy) = (along(0, x) - middle[0], along(1, y) - middle[1]);
                let left = radius * radius - dx * dx - dy * dy;
                if left > 0.0 {
                    let half = left.sqrt();
                    cut[y * size[0] + x]
                        .push(((middle[2] - half) as f32, (middle[2] + half) as f32));
                }
            }
        }
    }
    let mut sum = 0.0;
    for lengths in &mut cut {
        lengths.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        let mut end = f32::NEG_INFINITY;
        for &(from, to) in lengths.iter() {
            sum += f64::from((to - from.max(end)).max(0.0));
            end = end.max(to);
        }
    }
    sum * wide * wide
}

/// The cells `cell` Å wide that `pockets` have room in, each once: those whose middle is in one of their
/// spheres, as large as its [volume](Pocket::volume) has it. A cell's middle is at its number times its width.
pub fn room(pockets: &[Pocket], cell: f64) -> Vec<[i32; 3]> {
    let mut cells = Vec::new();
    for sphere in pockets.iter().flat_map(|pocket| &pocket.spheres) {
        let radius = sphere.radius - SHELL;
        let ends = |axis: usize| {
            let first = ((sphere.middle[axis] - radius) / cell).ceil() as i32;
            first..=((sphere.middle[axis] + radius) / cell).floor() as i32
        };
        for z in ends(2) {
            for y in ends(1) {
                for x in ends(0) {
                    let at = [x, y, z].map(|k| f64::from(k) * cell);
                    if distance(at, sphere.middle) < radius {
                        cells.push([x, y, z]);
                    }
                }
            }
        }
    }
    cells.sort_unstable();
    cells.dedup();
    cells
}

/// The colour of the pocket that is so many from the largest, sRGB: those of chains, one after another.
pub fn colour(k: usize) -> [f32; 3] {
    crate::colour::CHAINS[k % crate::colour::CHAINS.len()]
}

/// What is said of `pockets` in a line: how many, and of the largest how large and between how many residues.
pub fn said(trajectory: &Trajectory, pockets: &[Pocket]) -> String {
    let Some(largest) = pockets.first() else {
        return "no pockets".into();
    };
    let closed = pockets.iter().filter(|pocket| pocket.is_closed).count();
    let count = match pockets.len() {
        1 => "1 pocket".into(),
        count => format!("{count} pockets"),
    };
    let closed = match closed {
        0 => String::new(),
        closed => format!(", {closed} closed"),
    };
    format!(
        "{count}{closed}, the largest {:.0} Å³ between {} residues",
        largest.volume,
        residues(trajectory, &largest.atoms)
    )
}

/// `pockets` of `trajectory` as a table: how large each is, whether it is open, where, and between which
/// residues, as they are selected.
pub fn table(trajectory: &Trajectory, pockets: &[Pocket]) -> String {
    let mut table =
        String::from("pocket,volume (Å³),alpha spheres,open,x,y,z,atoms,residues,between\n");
    for (k, pocket) in pockets.iter().enumerate() {
        let [x, y, z] = pocket.middle;
        let between = select::of_residues(trajectory, &pocket.atoms).unwrap_or_default();
        table += &format!(
            "{},{:.0},{},{},{x:.2},{y:.2},{z:.2},{},{},{}\n",
            k + 1,
            pocket.volume,
            pocket.spheres.len(),
            if pocket.is_closed { "no" } else { "yes" },
            pocket.atoms.len(),
            residues(trajectory, &pocket.atoms),
            field(&between),
        );
    }
    table
}

/// How many residues `atoms` are of.
pub fn residues(trajectory: &Trajectory, atoms: &[u32]) -> usize {
    let mut of: Vec<_> = atoms
        .iter()
        .map(|&atom| {
            let label = trajectory.labels.get(atom as usize);
            let structure = trajectory.structure_of(atom as usize);
            (structure, label.map(|l| (l.chain, l.number, l.residue)))
        })
        .collect();
    of.sort_unstable();
    of.dedup();
    of.len()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    /// Atoms 3 Å apart all over a tube 4.5 Å wide with round ends, its axis from −`half` to `half` along z, each
    /// some way off its place as a molecule's are: the room in it is closed. Without those of its upper end
    /// near the axis, if it is `open`.
    fn tube(half: f64, open: bool) -> Vec<[f64; 3]> {
        const WIDE: f64 = 4.5;
        let mut atoms = Vec::new();
        let rings = (2.0 * half / 3.0).round() as usize;
        for ring in 0..=rings {
            let z = -half + 2.0 * half * ring as f64 / rings as f64;
            for k in 0..9 {
                let turn = (k as f64 + 0.5 * (ring % 2) as f64) * 2.0 * PI / 9.0;
                atoms.push([WIDE * turn.cos(), WIDE * turn.sin(), z]);
            }
        }
        for (up, rise) in [(1.0, 0.35 * PI), (1.0, 0.18 * PI), (1.0, 0.0)] {
            for end in [-1.0, 1.0] {
                let (ring, lift) = (
                    WIDE * (0.5 * PI - rise).sin().max(0.0),
                    WIDE * (0.5 * PI - rise).cos(),
                );
                let count = if rise == 0.0 {
                    1
                } else {
                    (2.0 * PI * ring / 3.0).round() as usize
                };
                for k in 0..count {
                    let turn = k as f64 * 2.0 * PI / count as f64;
                    let at = [
                        ring * turn.cos(),
                        ring * turn.sin(),
                        end * up * (half + lift),
                    ];
                    let is_gone = open && end > 0.0 && ring < 4.0;
                    if !is_gone {
                        atoms.push(at);
                    }
                }
            }
        }
        // (off by half an Å at most, each its own way)
        let mut chance = 7u64;
        let mut off = || {
            chance = chance
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((chance >> 33) % 1000) as f64 / 1000.0 - 0.5
        };
        atoms.iter().map(|p| p.map(|v| v + off())).collect()
    }

    fn pockets_of(places: &[[f64; 3]]) -> Vec<Pocket> {
        let atoms: Vec<u32> = (0..places.len() as u32).collect();
        gathered(spheres(places, &atoms, None).expect("spheres"))
    }

    /// The pocket whose middle is nearest the axis of a tube that stands at `x`.
    fn inside(pockets: &[Pocket], x: f64) -> &Pocket {
        let off = |p: &&Pocket| ((p.middle[0] - x).powi(2) + p.middle[1].powi(2)).sqrt();
        let nearest = pockets.iter().min_by(|a, b| off(a).total_cmp(&off(b)));
        nearest.filter(|p| off(p) < 1.0).expect("a pocket inside")
    }

    #[test]
    fn the_room_of_balls_that_overlap_is_counted_once() {
        let one = 4.0 / 3.0 * PI * 8.0;
        let ball = |x: f64| ([x, 0.3, -0.2], 2.0);
        let near = |volume: f64, to: f64| (volume / to - 1.0).abs() < 4e-3;
        assert!(near(volume(&[ball(0.0)]), one), "{}", volume(&[ball(0.0)]));
        assert!(near(volume(&[ball(0.0), ball(0.0)]), one));
        assert!(near(volume(&[ball(0.0), ball(9.0)]), 2.0 * one));
        // Two as far apart as their radius: a lens of 5/16 of one is in both.
        let two = volume(&[ball(0.0), ball(2.0)]);
        assert!(near(two, one * (2.0 - 5.0 / 16.0)), "{two}");
        assert_eq!(volume(&[]), 0.0);
        assert_eq!(volume(&[([0.0; 3], -1.0)]), 0.0);
    }

    #[test]
    fn the_room_in_a_tube_of_atoms_is_a_pocket_and_closed_unless_the_tube_is_open() {
        let places = tube(8.0, false);
        let pockets = pockets_of(&places);
        let inner = inside(&pockets, 0.0);
        assert!(inner.is_closed, "{inner:?}");
        assert!(inner.spheres.len() >= FEWEST);
        let is_in = |s: &Sphere| (s.middle[0].powi(2) + s.middle[1].powi(2)).sqrt() < 3.0;
        assert!(inner.spheres.iter().all(is_in));
        assert!(inner
            .spheres
            .iter()
            .all(|s| (3.4..=6.2).contains(&s.radius)));
        // About the tube that is left once the atoms have their 1.6 Å: 2.9 Å wide.
        let room = PI * 2.9 * 2.9 * 16.0 + 4.0 / 3.0 * PI * 2.9f64.powi(3);
        assert!(
            inner.volume > 0.5 * room && inner.volume < 1.1 * room,
            "{} {room}",
            inner.volume
        );
        assert!(inner.atoms.windows(2).all(|two| two[0] < two[1]));
        assert!(inner.middle[2].abs() < 4.0, "{:?}", inner.middle);
        // With its end open as wide as lets a water through, so is the pocket.
        let pockets = pockets_of(&tube(8.0, true));
        assert!(!inside(&pockets, 0.0).is_closed);
    }

    #[test]
    fn the_cells_a_pocket_has_room_in_are_those_in_its_spheres_each_once() {
        let pockets = pockets_of(&tube(8.0, false));
        let inner = inside(&pockets, 0.0).clone();
        for wide in [0.5, 1.0] {
            let cells = room(std::slice::from_ref(&inner), wide);
            assert!(cells.windows(2).all(|two| two[0] < two[1]));
            let is_in = |cell: &[i32; 3]| {
                let at = cell.map(|k| f64::from(k) * wide);
                let mut spheres = inner.spheres.iter();
                spheres.any(|s| distance(at, s.middle) < s.radius - SHELL)
            };
            assert!(cells.iter().all(is_in));
            let taken = cells.len() as f64 * wide.powi(3);
            assert!(
                (taken / inner.volume - 1.0).abs() < 0.1,
                "{taken} {}",
                inner.volume
            );
        }
        assert_eq!(room(&[], 1.0), Vec::<[i32; 3]>::new());
    }

    #[test]
    fn atoms_packed_close_have_no_pocket_and_the_largest_is_first() {
        // A lattice 3.2 Å apart: the spheres between eight are 2.8 Å.
        let lattice: Vec<[f64; 3]> = (0..512)
            .map(|k| [k % 8, k / 8 % 8, k / 64].map(|v| v as f64 * 3.2))
            .collect();
        assert_eq!(pockets_of(&lattice), []);
        // Two tubes far apart, the second longer.
        let mut places = tube(8.0, false);
        places.extend(tube(15.0, false).iter().map(|p| [p[0] + 40.0, p[1], p[2]]));
        let pockets = pockets_of(&places);
        assert!(pockets.windows(2).all(|two| two[0].volume >= two[1].volume));
        let (short, long) = (inside(&pockets, 0.0), inside(&pockets, 40.0));
        assert!(long.volume > 1.5 * short.volume);
        assert!(std::ptr::eq(long, &pockets[0]));
        // What is not there is not between anything.
        let mut some = tube(8.0, false);
        some[0] = [f64::NAN; 3];
        let atoms: Vec<u32> = (0..some.len() as u32).collect();
        let found = spheres(&some, &atoms, None).expect("spheres");
        assert!(!found.is_empty() && found.iter().all(|s| !s.atoms.contains(&0)));
    }

    #[test]
    fn four_atoms_that_move_far_more_than_most_have_no_sphere() {
        let places = tube(8.0, false);
        let atoms: Vec<u32> = (0..places.len() as u32).collect();
        let still = vec![20.0f32; places.len()];
        let all = spheres(&places, &atoms, Some(&still)).expect("spheres");
        assert_eq!(all, spheres(&places, &atoms, None).expect("spheres"));
        // The upper half moves, some of it much: what is between such atoms is left out.
        let b = |k: usize| match places[k][2] > 0.0 {
            true => 60.0 + 80.0 * (k % 3) as f32,
            false => 10.0,
        };
        let moving: Vec<f32> = (0..places.len()).map(b).collect();
        let fewer = spheres(&places, &atoms, Some(&moving)).expect("spheres");
        assert!(fewer.len() < all.len(), "{} {}", fewer.len(), all.len());
        let is_low = |s: &Sphere| s.atoms.iter().all(|&atom| places[atom as usize][2] <= 0.0);
        assert_eq!(
            fewer.iter().filter(|s| is_low(s)).count(),
            all.iter().filter(|s| is_low(s)).count()
        );
    }
}
