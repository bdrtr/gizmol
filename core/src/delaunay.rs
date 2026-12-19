//! The Delaunay triangulation of points in space: the tetrahedra whose spheres, each through its four
//! corners, hold no other point. The middles of those spheres are the corners of the points' Voronoi cells,
//! which is what the empty room between atoms is found by ([`crate::pockets`]).
//!
//! It is made a point at a time (Bowyer and Watson): the tetrahedra whose spheres hold the new point are
//! taken out, and the hole they leave is filled with tetrahedra from its faces to the point. Whether a point
//! is in a sphere, or on which side of a face, is asked of whole numbers and answered exactly, so that no
//! rounding makes a hole that cannot be filled; the points are put on a fine grid for it, each a little off
//! its place, so that hardly any five of them are on one sphere. (Which tetrahedra there are is found so; how
//! large their spheres are is asked of the points where they are.)

use std::collections::HashMap;

/// No tetrahedron: what is beyond the faces of the four that hold all.
pub const NONE: u32 = u32::MAX;

/// How far from the middle a point is at most, in the grid's steps: 20 bits.
const REACH: i64 = 1 << 20;

/// How far the four corners that hold all the points are, in the grid's steps.
const FAR: i64 = 4 * REACH;

/// The finest the grid is, in steps to an Å, as a power of two: 1.5·10⁻⁵ Å.
const FINEST: u32 = 16;

/// The coarsest it may be: of points farther apart there is none.
const COARSEST: u32 = 4;

/// How much room is left round the points, Å: the four far corners are in no sphere that matters.
const MARGIN: f64 = 16.0;

/// How often a point is put elsewhere before it is left out, where it cannot be put in.
const TRIES: u64 = 8;

/// The tetrahedra of points.
#[derive(Clone, Debug, Default)]
pub struct Delaunay {
    /// How many points it is of. A corner numbered so or higher is one of the four far outside.
    pub count: usize,
    /// Each tetrahedron's corners.
    pub tetrahedra: Vec<[u32; 4]>,
    /// The tetrahedron beyond the face opposite each corner; [`NONE`] beyond the outermost.
    pub beyond: Vec<[u32; 4]>,
    /// Where each point is taken to be, Å: on the grid, some 10⁻⁵ Å from where it is.
    pub places: Vec<[f64; 3]>,
    /// Whether each point is in it: one at the very place of another is not.
    pub is_in: Vec<bool>,
}

type Point = [i64; 3];

/// On which side of the plane through `a`, `b` and `c` the point `d` is: positive, zero or negative.
fn orient(a: Point, b: Point, c: Point, d: Point) -> i32 {
    let [adx, ady, adz] = [a[0] - d[0], a[1] - d[1], a[2] - d[2]];
    let [bdx, bdy, bdz] = [b[0] - d[0], b[1] - d[1], b[2] - d[2]];
    let [cdx, cdy, cdz] = [c[0] - d[0], c[1] - d[1], c[2] - d[2]];
    // In floating point first: all that goes in is exact there, and what comes out is off by less than this.
    let largest = [adx, ady, adz, bdx, bdy, bdz, cdx, cdy, cdz];
    let largest = largest.iter().map(|v| v.abs()).max().unwrap_or(0) as f64;
    let f = |v: i64| v as f64;
    let roughly = f(adx) * (f(bdy) * f(cdz) - f(bdz) * f(cdy))
        + f(bdx) * (f(cdy) * f(adz) - f(cdz) * f(ady))
        + f(cdx) * (f(ady) * f(bdz) - f(adz) * f(bdy));
    if roughly.abs() > 1e-13 * largest * largest * largest {
        return if roughly > 0.0 { 1 } else { -1 };
    }
    let w = |v: i64| i128::from(v);
    let exactly = w(adx) * (w(bdy) * w(cdz) - w(bdz) * w(cdy))
        + w(bdx) * (w(cdy) * w(adz) - w(cdz) * w(ady))
        + w(cdx) * (w(ady) * w(bdz) - w(adz) * w(bdy));
    exactly.signum() as i32
}

/// Whether `e` is in the sphere through `a`, `b`, `c` and `d`, which are a tetrahedron's corners in the
/// order [`orient`] has positive: positive in it, zero on it, negative outside.
fn in_sphere(a: Point, b: Point, c: Point, d: Point, e: Point) -> i32 {
    let from = |p: Point| [p[0] - e[0], p[1] - e[1], p[2] - e[2]];
    let [[aex, aey, aez], [bex, bey, bez], [cex, cey, cez], [dex, dey, dez]] =
        [from(a), from(b), from(c), from(d)];
    let all = [aex, aey, aez, bex, bey, bez, cex, cey, cez, dex, dey, dez];
    let largest = all.iter().map(|v| v.abs()).max().unwrap_or(0) as f64;
    {
        let f = |v: i64| v as f64;
        let ab = f(aex) * f(bey) - f(bex) * f(aey);
        let bc = f(bex) * f(cey) - f(cex) * f(bey);
        let cd = f(cex) * f(dey) - f(dex) * f(cey);
        let da = f(dex) * f(aey) - f(aex) * f(dey);
        let ac = f(aex) * f(cey) - f(cex) * f(aey);
        let bd = f(bex) * f(dey) - f(dex) * f(bey);
        let abc = f(aez) * bc - f(bez) * ac + f(cez) * ab;
        let bcd = f(bez) * cd - f(cez) * bd + f(dez) * bc;
        let cda = f(cez) * da + f(dez) * ac + f(aez) * cd;
        let dab = f(dez) * ab + f(aez) * bd + f(bez) * da;
        let lift = |x: i64, y: i64, z: i64| f(x) * f(x) + f(y) * f(y) + f(z) * f(z);
        let roughly = (lift(dex, dey, dez) * abc - lift(cex, cey, cez) * dab)
            + (lift(bex, bey, bez) * cda - lift(aex, aey, aez) * bcd);
        if roughly.abs() > 1e-12 * largest.powi(5) {
            return if roughly > 0.0 { 1 } else { -1 };
        }
    }
    let w = |v: i64| i128::from(v);
    let ab = w(aex) * w(bey) - w(bex) * w(aey);
    let bc = w(bex) * w(cey) - w(cex) * w(bey);
    let cd = w(cex) * w(dey) - w(dex) * w(cey);
    let da = w(dex) * w(aey) - w(aex) * w(dey);
    let ac = w(aex) * w(cey) - w(cex) * w(aey);
    let bd = w(bex) * w(dey) - w(dex) * w(bey);
    let abc = w(aez) * bc - w(bez) * ac + w(cez) * ab;
    let bcd = w(bez) * cd - w(cez) * bd + w(dez) * bc;
    let cda = w(cez) * da + w(dez) * ac + w(aez) * cd;
    let dab = w(dez) * ab + w(aez) * bd + w(bez) * da;
    let lift = |x: i64, y: i64, z: i64| w(x) * w(x) + w(y) * w(y) + w(z) * w(z);
    let exactly = (lift(dex, dey, dez) * abc - lift(cex, cey, cez) * dab)
        + (lift(bex, bey, bez) * cda - lift(aex, aey, aez) * bcd);
    exactly.signum() as i32
}

/// A number that is another for every `k`, and looks like chance.
fn mixed(k: u64) -> u64 {
    let mut z = k.wrapping_add(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// The tetrahedra while they are made.
struct Making {
    points: Vec<Point>,
    corners: Vec<[u32; 4]>,
    beyond: Vec<[u32; 4]>,
    /// Those that are taken out, to be used again.
    free: Vec<u32>,
    is_gone: Vec<bool>,
    /// Which try each was last looked at in, and whether its sphere held the point then.
    seen: Vec<(u32, bool)>,
    /// How many tries there were to put a point in.
    tries: u32,
    /// One that is there, to begin a search at.
    last: u32,
}

/// What came of putting a point in.
#[derive(PartialEq)]
enum Put {
    In,
    /// It is at the very place of another.
    Twice,
    /// It is in the plane of a face that it would make a tetrahedron with.
    Flat,
}

impl Making {
    fn side(&self, [a, b, c, d]: [u32; 4]) -> i32 {
        let at = |k: u32| self.points[k as usize];
        orient(at(a), at(b), at(c), at(d))
    }

    /// The tetrahedron that `p` is in.
    fn find(&self, p: u32) -> u32 {
        let mut now = self.last;
        // (as many steps as there are tetrahedra lead there, or nowhere)
        for _ in 0..self.corners.len() + 8 {
            let corners = self.corners[now as usize];
            let out = (0..4).find(|&k| {
                let mut with = corners;
                with[k] = p;
                self.side(with) < 0
            });
            match out {
                Some(k) if self.beyond[now as usize][k] != NONE => {
                    now = self.beyond[now as usize][k]
                }
                _ => return now,
            }
        }
        // By going through them all, then.
        let holds = |&t: &u32| {
            !self.is_gone[t as usize]
                && (0..4).all(|k| {
                    let mut with = self.corners[t as usize];
                    with[k] = p;
                    self.side(with) >= 0
                })
        };
        (0..self.corners.len() as u32).find(holds).unwrap_or(now)
    }

    /// Whether the sphere of tetrahedron `t` holds `p`, in this try.
    fn holds(&mut self, t: u32, p: u32) -> bool {
        let (tried, held) = self.seen[t as usize];
        if tried == self.tries {
            return held;
        }
        let [a, b, c, d] = self.corners[t as usize].map(|k| self.points[k as usize]);
        let held = in_sphere(a, b, c, d, self.points[p as usize]) > 0;
        self.seen[t as usize] = (self.tries, held);
        held
    }

    /// Puts point `p` in, if it can be.
    fn add(&mut self, p: u32, edges: &mut HashMap<(u32, u32), (u32, usize)>) -> Put {
        self.tries += 1;
        let first = self.find(p);
        let is_there = |k: u32| self.points[k as usize] == self.points[p as usize];
        if self.corners[first as usize].into_iter().any(is_there) {
            return Put::Twice;
        }
        // The tetrahedra whose spheres hold it, from the one it is in.
        self.seen[first as usize] = (self.tries, true);
        let mut hole = vec![first];
        let mut faces = Vec::new();
        let mut next = 0;
        while next < hole.len() {
            let t = hole[next];
            next += 1;
            for k in 0..4 {
                let other = self.beyond[t as usize][k];
                let is_new = other != NONE && self.seen[other as usize].0 != self.tries;
                if other != NONE && self.holds(other, p) {
                    if is_new {
                        hole.push(other);
                    }
                    continue;
                }
                let mut with = self.corners[t as usize];
                with[k] = p;
                if self.side(with) <= 0 {
                    return Put::Flat;
                }
                faces.push((with, k, t, other));
            }
        }
        // A tetrahedron from each face of the hole to the point, in the places of others before this.
        edges.clear();
        let mut made = Vec::with_capacity(faces.len());
        for &(with, k, t, other) in &faces {
            let new = match self.free.pop() {
                Some(new) => new,
                None => {
                    self.corners.push([0; 4]);
                    self.beyond.push([NONE; 4]);
                    self.is_gone.push(false);
                    self.seen.push((0, false));
                    self.corners.len() as u32 - 1
                }
            };
            self.corners[new as usize] = with;
            self.beyond[new as usize] = [NONE; 4];
            self.beyond[new as usize][k] = other;
            (self.is_gone[new as usize], self.seen[new as usize]) = (false, (0, false));
            if other != NONE {
                let back = self.beyond[other as usize].iter().position(|&b| b == t);
                if let Some(back) = back {
                    self.beyond[other as usize][back] = new;
                }
            }
            // Beyond each of its other faces is the one that shares the edge opposite.
            for j in (0..4).filter(|&j| j != k) {
                let mut edge = (0..4).filter(|&m| m != j && m != k).map(|m| with[m]);
                let (a, b) = (edge.next().unwrap_or(0), edge.next().unwrap_or(0));
                let edge = (a.min(b), a.max(b));
                match edges.remove(&edge) {
                    Some((mate, at)) => {
                        self.beyond[new as usize][j] = mate;
                        self.beyond[mate as usize][at] = new;
                    }
                    None => {
                        edges.insert(edge, (new, j));
                    }
                }
            }
            made.push(new);
        }
        for t in hole {
            self.is_gone[t as usize] = true;
            self.free.push(t);
        }
        self.last = made[0];
        Put::In
    }
}

impl Delaunay {
    /// The tetrahedra of `points`, Å; or why there are none.
    pub fn of(points: &[[f64; 3]]) -> Result<Delaunay, String> {
        if points.iter().flatten().any(|v| !v.is_finite()) {
            return Err("a point is nowhere".into());
        }
        let count = points.len();
        let ends = |axis: usize| {
            let along = points.iter().map(|p| p[axis]);
            along.fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), v| {
                (low.min(v), high.max(v))
            })
        };
        let ends = [ends(0), ends(1), ends(2)];
        let middle = ends.map(|(low, high)| if low <= high { 0.5 * (low + high) } else { 0.0 });
        let half = ends.map(|(low, high)| 0.5 * (high - low).max(0.0));
        let half = half.into_iter().fold(0.0, f64::max) + MARGIN;
        let fine = ((REACH as f64 / half).log2().floor() as i64).min(i64::from(FINEST));
        if fine < i64::from(COARSEST) {
            return Err(format!("the points are {:.0} Å apart: too far", 2.0 * half));
        }
        let steps = (1u64 << fine) as f64;
        // Two steps of the grid off at most: 3·10⁻⁵ Å where it is finest.
        let off = 2i64;
        // (by where it is, so that two at one place still are)
        let on_grid = |k: usize, tried: u64| -> Point {
            let at = points[k].map(|v| v.to_bits());
            let place = mixed(at[0] ^ mixed(at[1] ^ mixed(at[2])));
            std::array::from_fn(|axis| {
                let chance = mixed(place ^ (axis as u64 + 1) ^ (tried << 56));
                let off = (chance % (2 * off as u64 + 1)) as i64 - off;
                ((points[k][axis] - middle[axis]) * steps).round() as i64 + off
            })
        };
        let mut all: Vec<Point> = (0..count).map(|k| on_grid(k, 0)).collect();
        all.extend([
            [FAR, FAR, FAR],
            [FAR, -FAR, -FAR],
            [-FAR, FAR, -FAR],
            [-FAR, -FAR, FAR],
        ]);
        let far: [u32; 4] = std::array::from_fn(|k| (count + k) as u32);
        let mut making = Making {
            points: all,
            corners: vec![far],
            beyond: vec![[NONE; 4]],
            free: Vec::new(),
            is_gone: vec![false],
            seen: vec![(0, false)],
            tries: 0,
            last: 0,
        };
        if making.side(far) < 0 {
            making.corners[0].swap(0, 1);
        }
        // Those near one another one after the other, so that each is found near the last.
        let along = |k: usize| {
            let spread = |v: i64| {
                let mut v = ((v + REACH + 16).max(0) as u64 >> 11) & 0x3ff;
                v = (v | (v << 16)) & 0x0300_00ff;
                v = (v | (v << 8)) & 0x0300_f00f;
                v = (v | (v << 4)) & 0x030c_30c3;
                (v | (v << 2)) & 0x0924_9249
            };
            let [x, y, z] = making.points[k].map(spread);
            x | (y << 1) | (z << 2)
        };
        let mut order: Vec<usize> = (0..count).collect();
        order.sort_by_cached_key(|&k| along(k));
        let mut is_in = vec![false; count];
        let mut edges = HashMap::new();
        for k in order {
            for tried in 0..TRIES {
                if tried > 0 {
                    making.points[k] = on_grid(k, tried);
                }
                match making.add(k as u32, &mut edges) {
                    Put::In => is_in[k] = true,
                    Put::Flat => continue,
                    // (it is wherever the other is)
                    Put::Twice => {}
                }
                break;
            }
        }
        // Those that are left, numbered anew.
        let mut number = vec![NONE; making.corners.len()];
        let mut tetrahedra = Vec::new();
        for (t, corners) in making.corners.iter().enumerate() {
            if !making.is_gone[t] {
                number[t] = tetrahedra.len() as u32;
                tetrahedra.push(*corners);
            }
        }
        let kept = (0..making.corners.len()).filter(|&t| !making.is_gone[t]);
        let renumbered = |b: u32| if b == NONE { NONE } else { number[b as usize] };
        let beyond = kept.map(|t| making.beyond[t].map(renumbered)).collect();
        let place = |p: &Point| std::array::from_fn(|axis| p[axis] as f64 / steps + middle[axis]);
        Ok(Delaunay {
            count,
            tetrahedra,
            beyond,
            places: making.points[..count].iter().map(place).collect(),
            is_in,
        })
    }

    /// Whether tetrahedron `t` has one of the four far corners: it is outside the points.
    pub fn is_outside(&self, t: usize) -> bool {
        self.tetrahedra[t].iter().any(|&k| k as usize >= self.count)
    }

    /// The middle and the radius of the sphere through the corners of tetrahedron `t`, which is none of
    /// those [outside](Self::is_outside), where the points are `at`: where it was made of, or where it took
    /// them to be. None where they are too flat to say.
    pub fn sphere(&self, t: usize, at: &[[f64; 3]]) -> Option<([f64; 3], f64)> {
        let [a, b, c, d] = self.tetrahedra[t].map(|k| at[k as usize]);
        circumsphere(a, b, c, d)
    }
}

/// The middle and the radius of the sphere through four points; none where they are in a plane.
pub fn circumsphere(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> Option<([f64; 3], f64)> {
    use crate::vector::{add, cross, dot, length, scale, sub};
    let (u, v, w) = (sub(b, a), sub(c, a), sub(d, a));
    let six = dot(u, cross(v, w));
    if six.abs() < 1e-12 {
        return None;
    }
    let by = |p: [f64; 3], q: [f64; 3], of: [f64; 3]| scale(cross(p, q), dot(of, of));
    let sum = add(add(by(v, w, u), by(w, u, v)), by(u, v, w));
    let from = scale(sum, 0.5 / six);
    Some((add(a, from), length(from)))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Points that look like chance, within `wide` Å.
    fn scattered(count: usize, wide: f64, seed: u64) -> Vec<[f64; 3]> {
        let at = |k: usize| {
            std::array::from_fn(|axis| {
                let chance = mixed(seed ^ (k as u64 * 3 + axis as u64 + 1));
                (chance % 1_000_000) as f64 / 1_000_000.0 * wide
            })
        };
        (0..count).map(at).collect()
    }

    /// Whether every tetrahedron is the right way round, the one beyond each face has that face too, and
    /// no point is in a sphere, at the places the points were taken to be.
    fn is_sound(points: &[[f64; 3]]) -> Result<Delaunay, String> {
        use crate::vector::{cross, dot, sub};
        let made = Delaunay::of(points)?;
        let apart = crate::model::distance;
        let mut turned = None;
        for (t, corners) in made.tetrahedra.iter().enumerate() {
            for k in 0..4 {
                let other = made.beyond[t][k];
                if other == NONE {
                    continue;
                }
                let theirs = made.tetrahedra[other as usize];
                let shared = corners.iter().filter(|c| theirs.contains(c)).count();
                if shared != 3 || !made.beyond[other as usize].contains(&(t as u32)) {
                    return Err(format!("{t} and {other} are not on either side of a face"));
                }
            }
            if made.is_outside(t) {
                continue;
            }
            let [a, b, c, d] = corners.map(|k| made.places[k as usize]);
            let six = dot(sub(a, d), cross(sub(b, d), sub(c, d)));
            if six == 0.0 || *turned.get_or_insert(six > 0.0) != (six > 0.0) {
                return Err(format!("{t} is the wrong way round"));
            }
            let Some((middle, radius)) = made.sphere(t, &made.places) else {
                continue;
            };
            let inside = (0..points.len()).filter(|&k| made.is_in[k]);
            let is_in = |&k: &usize| apart(made.places[k], middle) < radius * (1.0 - 1e-7);
            if let Some(k) = inside.clone().find(is_in) {
                return Err(format!("point {k} is in the sphere of {t}"));
            }
        }
        Ok(made)
    }

    #[test]
    fn a_point_is_in_a_sphere_or_out_of_it_exactly() {
        let [a, b, c, d]: [Point; 4] = [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]];
        let turned = if orient(a, b, c, d) > 0 {
            [a, b, c, d]
        } else {
            [b, a, c, d]
        };
        let [a, b, c, d] = turned;
        assert_eq!(orient(a, b, c, d), 1);
        assert_eq!(orient(b, a, c, d), -1);
        assert_eq!(in_sphere(a, b, c, d, [0, 0, 0]), 1);
        assert_eq!(in_sphere(a, b, c, d, [2, 0, 0]), -1);
        assert_eq!(in_sphere(a, b, c, d, [-1, 1, 1]), 0, "on it");
        // Where floating point cannot say: far, and off by one.
        let far = |p: Point| p.map(|v| v * (1 << 21));
        let [a, b, c, d] = [far(a), far(b), far(c), far(d)];
        let on = far([-1, 1, 1]);
        assert_eq!(in_sphere(a, b, c, d, on), 0);
        assert_eq!(in_sphere(a, b, c, d, [on[0] + 1, on[1], on[2]]), 1);
        assert_eq!(in_sphere(a, b, c, d, [on[0] - 1, on[1], on[2]]), -1);
        assert_eq!(orient(a, b, c, [0, 0, 0]), orient(a, b, c, d));
        let in_plane = [a[0] + b[0] - c[0], a[1] + b[1] - c[1], a[2] + b[2] - c[2]];
        assert_eq!(orient(a, b, c, in_plane), 0);
    }

    #[test]
    fn no_point_is_in_the_sphere_of_a_tetrahedron() {
        for (count, wide, seed) in [(5, 3.0, 1), (40, 10.0, 2), (400, 30.0, 3), (1500, 60.0, 4)] {
            let points = scattered(count, wide, seed);
            let made = is_sound(&points).unwrap_or_else(|why| panic!("{count}: {why}"));
            assert!(made.is_in.iter().all(|&is| is));
            let inner = (0..made.tetrahedra.len()).filter(|&t| !made.is_outside(t));
            assert!(inner.count() >= count - 3, "{count}");
        }
    }

    #[test]
    fn points_on_one_sphere_in_one_plane_and_at_one_place_are_taken_all_the_same() {
        // A lattice: every eight are on a sphere, every row on a line.
        let lattice: Vec<[f64; 3]> = (0..216)
            .map(|k| [k % 6, k / 6 % 6, k / 36].map(|v| v as f64 * 1.5))
            .collect();
        let made = is_sound(&lattice).expect("a lattice");
        assert!(made.is_in.iter().all(|&is| is));
        // A ring, flat, and twice.
        let mut ring: Vec<[f64; 3]> = (0..6)
            .map(|k| {
                let turn = k as f64 * std::f64::consts::FRAC_PI_3;
                [1.4 * turn.cos(), 1.4 * turn.sin(), 0.0]
            })
            .collect();
        ring.extend(ring.clone());
        ring.push([0.0, 0.0, 3.0]);
        let made = is_sound(&ring).expect("a ring");
        assert_eq!(made.is_in.iter().filter(|&&is| is).count(), 7);
        // Too few for any, and none.
        for few in [0, 1, 3] {
            let made = is_sound(&lattice[..few]).expect("few");
            assert!((0..made.tetrahedra.len()).all(|t| made.is_outside(t)));
        }
        assert!(Delaunay::of(&[[f64::NAN; 3]]).is_err());
        assert!(Delaunay::of(&[[0.0; 3], [1e6, 0.0, 0.0]]).is_err());
    }

    #[test]
    fn a_sphere_goes_through_its_four_points() {
        let points = scattered(60, 12.0, 9);
        let made = Delaunay::of(&points).expect("made");
        let apart = crate::model::distance;
        for t in (0..made.tetrahedra.len()).filter(|&t| !made.is_outside(t)) {
            let Some((middle, radius)) = made.sphere(t, &made.places) else {
                continue;
            };
            for k in made.tetrahedra[t] {
                let off = apart(middle, made.places[k as usize]) - radius;
                assert!(off.abs() < 1e-6 * radius.max(1.0), "{off}");
            }
        }
        // Each is where it was, to some 10⁻⁵ Å.
        for (place, point) in made.places.iter().zip(&points) {
            assert!(apart(*place, *point) < 2e-4);
        }
        assert_eq!(
            circumsphere([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]),
            None
        );
    }
}
