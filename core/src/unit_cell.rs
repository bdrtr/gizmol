//! The box a simulation, or a crystal, repeats in every direction.

use crate::assembly::Operation;
use crate::vector::{add, cross, dot, length, scale, sub};

/// A periodic box: the three edges it is repeated along, which need not be at right angles.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct UnitCell {
    /// Its edges, Å, from one corner.
    pub edges: [[f64; 3]; 3],
    /// That corner, Å.
    pub corner: [f64; 3],
    /// What the atoms are to it.
    pub filling: Filling,
}

/// What the atoms of a system are to its box.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Filling {
    /// Between its faces, as a simulation has them: each is in one of the box's images, and which is
    /// for the program that wrote it to choose, so a molecule may be in two.
    Box,
    /// As near its middle as any of their images ([`Trajectory::whole`](crate::Trajectory::whole)):
    /// in the shape of the space that is, which of a box at right angles is the box.
    Compact,
    /// A part of what fills it, anywhere: a crystal's, whose symmetry makes the rest.
    Crystal,
}

impl UnitCell {
    /// The box of these edges, from the origin, as a simulation fills it; none where they span no
    /// volume, as files write it that have none.
    pub fn new(edges: [[f64; 3]; 3]) -> Option<UnitCell> {
        let [a, b, c] = edges;
        let spans = dot(cross(a, b), c).abs();
        let sides = length(a) * length(b) * length(c);
        // (a box flat to a thousandth is no box, whatever its size; nor is one not a number)
        (sides.is_finite() && spans > sides * 1e-3).then_some(UnitCell {
            edges,
            corner: [0.0; 3],
            filling: Filling::Box,
        })
    }

    /// The box of sides `a`, `b` and `c`, Å, and of the angles between `b` and `c`, `a` and `c`, and
    /// `a` and `b`, in degrees: the first along x, the second in the plane of x and y.
    pub fn of_sides(sides: [f64; 3], angles: [f64; 3]) -> Option<UnitCell> {
        // A right angle's cosine is 0, not what is left of rounding it to radians.
        let cosine = |degrees: f64| match degrees == 90.0 {
            true => 0.0,
            false => degrees.to_radians().cos(),
        };
        let [alpha, beta, gamma] = angles.map(cosine);
        let [a, b, c] = sides;
        let sine = (1.0 - gamma * gamma).sqrt();
        let y = (alpha - beta * gamma) / sine;
        let z = (1.0 - beta * beta - y * y).sqrt();
        UnitCell::new([
            [a, 0.0, 0.0],
            [b * gamma, b * sine, 0.0],
            [c * beta, c * y, c * z],
        ])
    }

    /// The same with its middle at `middle`.
    pub fn about(self, middle: [f64; 3]) -> UnitCell {
        let corner = add(self.corner, sub(middle, self.middle()));
        UnitCell { corner, ..self }
    }

    /// The same turned and moved.
    pub fn moved(self, by: &Operation) -> UnitCell {
        let corner = by.apply(self.corner);
        let edges = self
            .edges
            .map(|edge| sub(by.apply(add(self.corner, edge)), corner));
        UnitCell {
            edges,
            corner,
            ..self
        }
    }

    /// How far along each edge the point `at` is from the corner, in fractions of the edges.
    #[doc(alias("fractional coordinates"))]
    pub fn fractions(&self, at: [f64; 3]) -> [f64; 3] {
        let [a, b, c] = self.edges;
        let volume = dot(cross(a, b), c);
        let from = [
            at[0] - self.corner[0],
            at[1] - self.corner[1],
            at[2] - self.corner[2],
        ];
        [cross(b, c), cross(c, a), cross(a, b)].map(|row| dot(row, from) / volume)
    }

    /// The same with its atoms so in it.
    pub fn filled(self, filling: Filling) -> UnitCell {
        UnitCell { filling, ..self }
    }

    /// Its middle, Å.
    pub fn middle(&self) -> [f64; 3] {
        let across = self.edges.into_iter().fold([0.0; 3], add);
        add(self.corner, scale(across, 0.5))
    }

    /// Its sides, Å, and the angles between the second and third, the first and third, and the first
    /// and second, in degrees: as [`of_sides`](Self::of_sides) takes them.
    pub fn sides(&self) -> ([f64; 3], [f64; 3]) {
        let [a, b, c] = self.edges;
        let between = |a, b| {
            let cosine = dot(a, b) / length(a) / length(b);
            cosine.clamp(-1.0, 1.0).acos().to_degrees()
        };
        (
            self.edges.map(length),
            [between(b, c), between(a, c), between(a, b)],
        )
    }

    /// The lines it is drawn as, from a point to a point, Å: its edges; of one filled
    /// [compactly](Filling::Compact), those of the space the atoms are in.
    pub fn outline(&self) -> Vec<[[f64; 3]; 2]> {
        let [a, b, c] = self.edges;
        if self.filling == Filling::Compact && !self.is_square() {
            return Lattice::of(self).outline(self.middle());
        }
        let mut lines = Vec::new();
        for (along, [one, other]) in [(a, [b, c]), (b, [a, c]), (c, [a, b])] {
            let nothing = [0.0; 3];
            for corner in [nothing, one, other, add(one, other)] {
                let from = add(self.corner, corner);
                lines.push([from, add(from, along)]);
            }
        }
        lines
    }

    /// Whether its edges are at right angles, to what files round them to.
    fn is_square(&self) -> bool {
        let [a, b, c] = self.edges;
        let right = |a, b| dot(a, b).abs() <= 1e-4 * length(a) * length(b);
        right(a, b) && right(a, c) && right(b, c)
    }
}

/// The places a box repeats a point in, by the shortest edges that do: what the nearest of them is
/// found with.
pub(crate) struct Lattice {
    /// The edges, from the shortest to the longest, none of which another shortens.
    edges: [[f64; 3]; 3],
    /// What tells how many of each edge a vector is: a row for each.
    inverse: [[f64; 3]; 3],
    /// Every step to an image beside a point, where the edges are not at right angles; none where
    /// counting the edges finds the nearest.
    around: Vec<[f64; 3]>,
    /// Shorter than this, squared, a vector is the shortest of its images.
    surely: f64,
}

impl Lattice {
    /// That of `cell`.
    pub fn of(cell: &UnitCell) -> Lattice {
        let edges = shortest(cell.edges);
        let [a, b, c] = edges;
        let volume = dot(cross(a, b), c);
        let inverse = [cross(b, c), cross(c, a), cross(a, b)].map(|row| scale(row, 1.0 / volume));
        Lattice {
            edges,
            inverse,
            around: match cell.is_square() {
                true => Vec::new(),
                false => steps(edges).collect(),
            },
            surely: dot(a, a) / 4.0,
        }
    }

    /// How many of each edge `v` is.
    fn counted(&self, v: [f64; 3]) -> [f64; 3] {
        self.inverse.map(|row| dot(row, v))
    }

    /// `v`, or the one of its images that is shortest.
    #[doc(alias("minimum image"))]
    pub fn nearest(&self, v: [f64; 3]) -> [f64; 3] {
        if dot(v, v) <= self.surely {
            return v;
        }
        let whole = self.counted(v).map(f64::round);
        let v = sub(v, self.sum(whole));
        if self.around.is_empty() || dot(v, v) <= self.surely {
            return v;
        }
        let images = self.around.iter().map(|step| add(v, *step));
        images.fold(v, |nearest, image| {
            // (by more than rounding, so that of two as near the first stays)
            match dot(image, image) < dot(nearest, nearest) - 1e-9 {
                true => image,
                false => nearest,
            }
        })
    }

    /// How far apart its two nearest faces are, Å.
    pub fn narrowest(&self) -> f64 {
        let widths = self.inverse.iter().map(|row| 1.0 / length(*row));
        widths.fold(f64::INFINITY, f64::min)
    }

    /// `points`, each moved into the box, and after them those of their images that are within
    /// `reach` of it; and which point each is of. As many images of each as `reach` is widths of the
    /// box, in each of its three ways: [`narrowest`](Self::narrowest) should not be much less.
    pub fn with_images(&self, points: &[[f64; 3]], reach: f64) -> (Vec<[f64; 3]>, Vec<u32>) {
        let inside = |p: &[f64; 3]| sub(*p, self.sum(self.counted(*p).map(f64::floor)));
        let mut all: Vec<[f64; 3]> = points.iter().map(inside).collect();
        let mut of: Vec<u32> = (0..points.len() as u32).collect();
        for (k, edge) in self.edges.into_iter().enumerate() {
            // How many edges `reach` is, between the faces this one goes from and to.
            let reach = reach * length(self.inverse[k]);
            for i in 0..all.len() {
                let (p, of_which) = (all[i], of[i]);
                let at = dot(self.inverse[k], p);
                let steps = (1..).take_while(|s| f64::from(*s) <= reach + 1.0);
                for step in steps.flat_map(|s| [f64::from(s), -f64::from(s)]) {
                    if (at + step) > -reach && at + step < 1.0 + reach {
                        all.push(add(p, scale(edge, step)));
                        of.push(of_which);
                    }
                }
            }
        }
        (all, of)
    }

    fn sum(&self, counts: [f64; 3]) -> [f64; 3] {
        let [a, b, c] = self.edges;
        let [i, j, k] = counts;
        add(add(scale(a, i), scale(b, j)), scale(c, k))
    }

    /// The edges of the space nearer to `middle` than to any of its images.
    fn outline(&self, middle: [f64; 3]) -> Vec<[[f64; 3]; 2]> {
        // Each image's share ends at the plane half-way to it. A corner is where three planes meet
        // that no other cuts off; an edge is between two corners on the same two planes.
        let halves: Vec<[f64; 3]> = steps(self.edges).map(|step| scale(step, 0.5)).collect();
        let size = length(self.edges[2]);
        let beyond = |p: [f64; 3], half: [f64; 3]| (dot(p, half) - dot(half, half)) / length(half);
        let mut corners: Vec<([f64; 3], Vec<usize>)> = Vec::new();
        for i in 0..halves.len() {
            for j in 0..i {
                for k in 0..j {
                    let planes = [i, j, k].map(|k| halves[k]);
                    let Some(p) = meeting(planes) else { continue };
                    let on = |&k: &usize| beyond(p, halves[k]).abs() < 1e-6 * size;
                    let is_cut_off = halves.iter().any(|half| beyond(p, *half) > 1e-6 * size);
                    let is_new = || {
                        let apart = |(q, _): &([f64; 3], _)| length(sub(p, *q)) > 1e-5 * size;
                        corners.iter().all(apart)
                    };
                    if !is_cut_off && is_new() {
                        corners.push((p, (0..halves.len()).filter(on).collect()));
                    }
                }
            }
        }
        let mut lines = Vec::new();
        for (i, (p, of_p)) in corners.iter().enumerate() {
            for (q, of_q) in &corners[..i] {
                let shared: Vec<[f64; 3]> = {
                    let both = of_p.iter().filter(|plane| of_q.contains(plane));
                    both.map(|&k| halves[k]).collect()
                };
                // (a plane that only touches a corner or an edge bounds nothing: it may be shared
                // beside one that does, so what counts is that two of them are not parallel)
                let crossing = |a: &[f64; 3]| {
                    shared
                        .iter()
                        .any(|b| length(cross(*a, *b)) > 1e-6 * size * size)
                };
                if shared.first().is_some_and(crossing) {
                    lines.push([*p, *q].map(|p| add(middle, p)));
                }
            }
        }
        lines
    }
}

/// Every step of one of `edges`, or of several at once, there or back.
fn steps(edges: [[f64; 3]; 3]) -> impl Iterator<Item = [f64; 3]> {
    let [a, b, c] = edges;
    let each = move |k: i32| [k / 9, k / 3 % 3, k % 3].map(|v| f64::from(v - 1));
    let sum = move |[i, j, k]: [f64; 3]| add(add(scale(a, i), scale(b, j)), scale(c, k));
    (0..27).filter(|k| *k != 13).map(move |k| sum(each(k)))
}

/// Where the planes through each of `points`, across the line to it from the origin, meet, if they
/// do in one point.
fn meeting(points: [[f64; 3]; 3]) -> Option<[f64; 3]> {
    let [a, b, c] = points;
    let volume = dot(cross(a, b), c);
    let sides = length(a) * length(b) * length(c);
    if volume.abs() < 1e-6 * sides {
        return None;
    }
    let part = |across: [f64; 3], of: [f64; 3]| scale(across, dot(of, of) / volume);
    Some(add(
        add(part(cross(b, c), a), part(cross(c, a), b)),
        part(cross(a, b), c),
    ))
}

/// The shortest edges that repeat a point in the same places as `edges`, the shortest first
/// (Minkowski's). Between them and their sums are then all the images nearest to a point.
fn shortest(mut edges: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    // (each turn shortens one; a box skewed past counting is left as it is after some)
    for _ in 0..100 {
        edges.sort_by(|a, b| dot(*a, *a).total_cmp(&dot(*b, *b)));
        let [a, b, c] = edges;
        let less = |v: [f64; 3], along: [f64; 3]| {
            let count = (dot(v, along) / dot(along, along)).round();
            sub(v, scale(along, count))
        };
        let b = less(b, a);
        let (ab, c) = ([add(a, b), sub(a, b)], less(less(c, b), a));
        let shorter = |v: [f64; 3], w: [f64; 3]| dot(w, w) < dot(v, v) * (1.0 - 1e-12);
        let c = ab.into_iter().fold(c, |c, along| {
            let other = less(c, along);
            if shorter(c, other) {
                other
            } else {
                c
            }
        });
        if !shorter(edges[1], b) && !shorter(edges[2], c) {
            break;
        }
        (edges[1], edges[2]) = (b, c);
    }
    edges
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A truncated octahedron of 80 Å as GROMACS writes it, a rhombic dodecahedron, one at right
    /// angles, and one slanted more than it has to be.
    fn boxes() -> [UnitCell; 4] {
        let dodecahedron = [[80.0, 0.0, 0.0], [0.0, 80.0, 0.0], [40.0, 40.0, 56.5685]];
        let octahedron = [
            [80.0, 0.0, 0.0],
            [26.6667, 75.4247, 0.0],
            [-26.6667, 37.7124, 65.3197],
        ];
        let square = [[30.0, 0.0, 0.0], [0.0, 40.0, 0.0], [0.0, 0.0, 55.0]];
        let skewed = [[30.0, 0.0, 0.0], [70.0, 35.0, 0.0], [-65.0, 90.0, 40.0]];
        [octahedron, dodecahedron, square, skewed].map(|e| UnitCell::new(e).expect("a box"))
    }

    /// Points all over and beyond a box, from a fixed sequence.
    fn points(count: usize) -> Vec<[f64; 3]> {
        let part = |k: usize, of: f64| ((k as f64 * of).fract() - 0.5) * 400.0;
        let each = |k| {
            [
                part(k, 0.754_877_666),
                part(k, 0.569_840_29),
                part(k, 0.414_213_562),
            ]
        };
        (1..=count).map(each).collect()
    }

    /// Every image of `v` within some boxes of it.
    fn images(cell: &UnitCell, v: [f64; 3]) -> impl Iterator<Item = [f64; 3]> + '_ {
        let [a, b, c] = cell.edges;
        let counts = || (-4..=4).map(f64::from);
        counts().flat_map(move |i| {
            counts().flat_map(move |j| {
                counts().map(move |k| {
                    let step = add(add(scale(a, i), scale(b, j)), scale(c, k));
                    add(v, step)
                })
            })
        })
    }

    #[test]
    fn a_box_is_of_its_sides_and_angles() {
        let square = UnitCell::of_sides([10.0, 20.0, 30.0], [90.0; 3]).expect("a box");
        let edges = [[10.0, 0.0, 0.0], [0.0, 20.0, 0.0], [0.0, 0.0, 30.0]];
        assert_eq!((square.edges, square.corner), (edges, [0.0; 3]));
        assert_eq!(square.middle(), [5.0, 10.0, 15.0]);
        let asked = ([44.0, 54.0, 80.0], [75.0, 94.0, 110.0]);
        let made = UnitCell::of_sides(asked.0, asked.1).expect("a box").sides();
        let made = [made.0, made.1].concat();
        for (made, asked) in made.iter().zip(asked.0.iter().chain(&asked.1)) {
            assert!((made - asked).abs() < 1e-9, "{made} for {asked}");
        }
    }

    #[test]
    fn what_spans_nothing_is_no_box() {
        assert_eq!(UnitCell::new([[0.0; 3]; 3]), None);
        assert_eq!(UnitCell::of_sides([0.0; 3], [90.0; 3]), None);
        assert_eq!(UnitCell::of_sides([10.0; 3], [0.0; 3]), None);
        assert_eq!(UnitCell::of_sides([10.0; 3], [170.0, 10.0, 10.0]), None);
        assert_eq!(UnitCell::of_sides([f64::NAN, 1.0, 1.0], [90.0; 3]), None);
        let flat = [[10.0, 0.0, 0.0], [0.0, 10.0, 0.0], [5.0, 5.0, 0.0]];
        assert_eq!(UnitCell::new(flat), None);
    }

    #[test]
    fn the_nearest_image_is_the_nearest_of_them_all() {
        for cell in boxes() {
            let lattice = Lattice::of(&cell);
            for v in points(60) {
                let found = lattice.nearest(v);
                let nearer = |image| length(image) < length(found) - 1e-6;
                assert!(!images(&cell, found).any(nearer), "{cell:?}: {v:?}");
                let whole = |count: f64| (count - count.round()).abs() < 1e-6;
                let steps = lattice.counted(sub(v, found));
                assert!(
                    steps.into_iter().all(whole),
                    "{found:?} is no image of {v:?}"
                );
            }
            // The edges it counts by repeat what the box's own do, and no more.
            let [a, b, c] = cell.edges;
            let volume = dot(cross(a, b), c);
            let [d, e, f] = lattice.edges;
            assert!((dot(cross(d, e), f).abs() - volume.abs()).abs() < 1e-6 * volume.abs());
            let whole = |count: f64| (count - count.round()).abs() < 1e-9;
            assert!(cell
                .edges
                .iter()
                .all(|e| lattice.counted(*e).into_iter().all(whole)));
        }
        // What is not a number stays that, and ends.
        let lattice = Lattice::of(&boxes()[0]);
        assert!(lattice.nearest([f64::NAN, 1.0, 2.0])[0].is_nan());
    }

    #[test]
    fn every_image_within_reach_of_the_box_is_among_them() {
        for cell in boxes() {
            let lattice = Lattice::of(&cell);
            let points = points(40);
            let (all, of) = lattice.with_images(&points, 9.0);
            assert_eq!(all.len(), of.len());
            // Of any two points, as near as their nearest images are, where that is within reach.
            for i in 0..points.len() {
                for (j, p) in points.iter().enumerate() {
                    let nearest = length(lattice.nearest(sub(*p, points[i])));
                    let near = |k: &usize| of[*k] as usize == j && *k != i;
                    let apart = |k: usize| length(sub(all[k], all[i]));
                    let found = (0..all.len()).filter(near).map(apart);
                    let found = found.fold(f64::INFINITY, f64::min);
                    if i != j && nearest < 9.0 {
                        assert!((found - nearest).abs() < 1e-6, "{found} for {nearest}");
                    }
                }
            }
        }
    }

    #[test]
    fn a_box_is_drawn_as_the_space_its_atoms_fill() {
        let [octahedron, dodecahedron, square, _] = boxes();
        let lines = |cell: UnitCell| cell.filled(Filling::Compact).outline();
        // Twelve edges as it is; the solids' own number once it is compact, each as long as any.
        assert_eq!(dodecahedron.outline().len(), 12);
        assert_eq!(lines(square), square.outline());
        for (cell, count) in [(dodecahedron, 24), (octahedron, 36)] {
            let lines = lines(cell);
            assert_eq!(lines.len(), count);
            let long = lines.iter().map(|[p, q]| length(sub(*p, *q)));
            let (least, most) = long.fold((f64::INFINITY, 0.0), |(l, m): (f64, f64), v| {
                (l.min(v), m.max(v))
            });
            assert!(most - least < 0.01 * most, "from {least} to {most}");
            // About its middle.
            let sum = lines.iter().flatten().fold([0.0; 3], |sum, p| add(sum, *p));
            let middle = scale(sum, 0.5 / count as f64);
            assert!(length(sub(middle, cell.middle())) < 1e-3);
        }
        let moved = square.about([1.0, 2.0, 3.0]);
        assert_eq!(
            (moved.middle(), moved.edges),
            ([1.0, 2.0, 3.0], square.edges)
        );
    }
}
