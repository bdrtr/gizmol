//! Borders on a molecular surface, drawn where they are. Each vertex of a surface is the atom's
//! nearest to it, so a triangle between two atoms of different colours would have both, blended
//! across it, and the border would run in teeth along the triangles' edges. Here such a triangle
//! is cut along the border itself — where the two atoms' van der Waals spheres are equally near —
//! and each piece is of one side. The surface keeps its shape: the pieces lie in their triangle.

use std::collections::HashMap;

use crate::mesh::TriMesh;
use crate::parallel::in_parallel;
use crate::vector::{add, cross, normalised, scale};

/// Triangles one thread looks at at once.
const BATCH: usize = 8192;

/// `mesh` with each triangle whose corners' owners are of different groups cut where those meet,
/// so that every triangle is of one `group`: the atoms drawn alike, say by colour. `reach` is how
/// far a point, in the mesh's coordinates, is from an atom's sphere ([`crate::surface::reach`]).
///
/// The vertices of `mesh` come first and as they were; a point on a border is there once for each
/// side.
pub fn cut<G: PartialEq>(
    mesh: &TriMesh,
    group: impl Fn(u32) -> G + Sync,
    reach: impl Fn(u32, [f64; 3]) -> f64 + Sync,
) -> TriMesh {
    let batches = in_parallel(mesh.triangles.len().div_ceil(BATCH), |batch| {
        let mut pieces = Pieces {
            mesh,
            reach: &reach,
            made: TriMesh::default(),
            borders: HashMap::new(),
        };
        let from = batch * BATCH;
        for &tri in &mesh.triangles[from..mesh.triangles.len().min(from + BATCH)] {
            let [a, b, c] = tri.map(|v| group(mesh.owner[v as usize]));
            match (a == b, b == c, c == a) {
                (false, false, false) => pieces.three_ways(tri),
                (false, true, false) => pieces.two_ways(tri),
                (false, false, true) => pieces.two_ways([tri[1], tri[2], tri[0]]),
                (true, false, false) => pieces.two_ways([tri[2], tri[0], tri[1]]),
                _ => pieces.made.triangles.push(tri),
            }
        }
        pieces.made
    });
    let mut whole = TriMesh {
        triangles: Vec::with_capacity(batches.iter().map(|b| b.triangles.len()).sum()),
        ..mesh.clone()
    };
    let old = mesh.positions.len() as u32;
    for batch in batches {
        // A batch counts the vertices it made from the last of `mesh`'s on.
        let before = whole.positions.len() as u32 - old;
        let placed = |v: u32| if v < old { v } else { v + before };
        whole
            .triangles
            .extend(batch.triangles.iter().map(|tri| tri.map(placed)));
        whole.positions.extend(batch.positions);
        whole.normals.extend(batch.normals);
        whole.owner.extend(batch.owner);
    }
    whole
}

/// What some triangles of `mesh` are cut into.
struct Pieces<'a, R> {
    mesh: &'a TriMesh,
    reach: &'a R,
    /// The triangles, whose vertices are `mesh`'s and, numbered after those, the ones made here.
    made: TriMesh,
    /// For each edge cut, its lower vertex first, the first of the two vertices made on it: the
    /// lower's side's, then the other's.
    borders: HashMap<[u32; 2], u32>,
}

/// A point on a triangle, and the surface's normal there.
type Spot = ([f32; 3], [f32; 3]);

impl<R: Fn(u32, [f64; 3]) -> f64> Pieces<'_, R> {
    /// Cuts the first corner of `tri` off from the other two, which are of one group.
    fn two_ways(&mut self, tri: [u32; 3]) {
        let [alone, next, last] = tri;
        let [near_next, far_next] = self.border(alone, next);
        let [near_last, far_last] = self.border(alone, last);
        self.made.triangles.extend([
            [alone, near_next, near_last],
            [next, last, far_last],
            [next, far_last, far_next],
        ]);
    }

    /// Cuts `tri`, its corners of three groups, where each two meet, from the point where all do.
    fn three_ways(&mut self, tri: [u32; 3]) {
        // Between each corner and the next, on the side of each.
        let borders = [0, 1, 2].map(|k| self.border(tri[k], tri[(k + 1) % 3]));
        let middle = self.middle(tri, borders.map(|[side, _]| side));
        for (k, corner) in tri.into_iter().enumerate() {
            let middle = self.vertex(middle, corner);
            let (to_next, to_last) = (borders[k][0], borders[(k + 2) % 3][1]);
            self.made
                .triangles
                .extend([[corner, to_next, middle], [corner, middle, to_last]]);
        }
    }

    /// A vertex at `spot`, of the atom `of` is of; its number.
    fn vertex(&mut self, (position, normal): Spot, of: u32) -> u32 {
        let made = self.made.positions.len();
        self.made.positions.push(position);
        self.made.normals.push(normal);
        self.made.owner.push(self.mesh.owner[of as usize]);
        (self.mesh.positions.len() + made) as u32
    }

    /// The vertices where the edge between two passes from the one's atom to the other's, on the
    /// side of each: one pair for the triangles on both sides of it, or, in two batches, two at
    /// the same place to the bit.
    fn border(&mut self, a: u32, b: u32) -> [u32; 2] {
        let edge = [a.min(b), a.max(b)];
        let first = match self.borders.get(&edge) {
            Some(&first) => first,
            None => {
                let spot = self.crossing(edge);
                let first = self.vertex(spot, edge[0]);
                self.vertex(spot, edge[1]);
                self.borders.insert(edge, first);
                first
            }
        };
        if a < b {
            [first, first + 1]
        } else {
            [first + 1, first]
        }
    }

    /// Where along `edge` its two ends' atoms are equally near, the distances taken as straight
    /// along it: on a grid 0.44 Å wide that is a thousandth of an Å off.
    fn crossing(&self, edge: [u32; 2]) -> Spot {
        let [one, other] = edge.map(|v| self.mesh.owner[v as usize]);
        // How much farther the first's atom is than the second's: below 0 at the first.
        let [first, last] = edge.map(|v| {
            let at = self.position(v);
            (self.reach)(one, at) - (self.reach)(other, at)
        });
        let t = zero(first.min(0.0), last.max(0.0));
        self.spot(&edge, &[1.0 - t, t])
    }

    /// Where the three atoms of `tri`'s corners are equally near, or, if that is beyond one of its
    /// edges, the vertex of `borders` on that edge: the one between each corner and the next.
    fn middle(&self, tri: [u32; 3], borders: [u32; 3]) -> Spot {
        let atoms = tri.map(|v| self.mesh.owner[v as usize]);
        let at = tri.map(|v| self.position(v));
        // How much farther the first atom is than each other, at each corner, and taken as straight
        // between them: both are 0 at the weights across the two.
        let than = |other: u32| at.map(|p| (self.reach)(atoms[0], p) - (self.reach)(other, p));
        let weights = cross(than(atoms[1]), than(atoms[2]));
        let weights = scale(weights, 1.0 / weights.iter().sum::<f64>());
        if weights.iter().all(|&w| w >= 0.0) {
            return self.spot(&tri, &weights);
        }
        let least = (0..3).min_by(|&a, &b| weights[a].total_cmp(&weights[b]));
        // The edge across from that corner is the one after it.
        let border = borders[(least.unwrap_or(0) + 1) % 3] as usize - self.mesh.positions.len();
        (self.made.positions[border], self.made.normals[border])
    }

    fn position(&self, v: u32) -> [f64; 3] {
        self.mesh.positions[v as usize].map(f64::from)
    }

    /// The spot whose weights among the vertices `of` are `weights`, which sum to 1.
    fn spot(&self, of: &[u32], weights: &[f64]) -> Spot {
        let sum = |values: &[[f32; 3]]| {
            of.iter()
                .zip(weights)
                .map(|(&v, &w)| scale(values[v as usize].map(f64::from), w))
                .fold([0.0; 3], add)
        };
        let normal = normalised(sum(&self.mesh.normals));
        (
            sum(&self.mesh.positions).map(|v| v as f32),
            normal.map(|v| v as f32),
        )
    }
}

/// Where between 0 and 1 a straight line from `first`, at most 0, to `last`, at least 0, is 0.
fn zero(first: f64, last: f64) -> f64 {
    if last > first {
        -first / (last - first)
    } else {
        0.5
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::polymer::Polymer;
    use crate::surface;
    use crate::vector::{length, sub};

    /// Atoms of radius 1 in a plane.
    const ATOMS: [[f64; 3]; 3] = [[0.1, 0.2, 0.0], [3.0, 0.4, 0.0], [1.3, 2.9, 0.0]];

    fn reach(atom: u32, p: [f64; 3]) -> f64 {
        length(sub(p, ATOMS[atom as usize])) - 1.0
    }

    /// The plane of the atoms in right triangles 0.5 wide, each vertex of the nearest of the first
    /// `atoms`.
    fn plane(atoms: u32) -> TriMesh {
        let mut mesh = TriMesh::default();
        let n = 12;
        for y in 0..=n {
            for x in 0..=n {
                let p = [x as f64 * 0.5 - 1.5, y as f64 * 0.5 - 1.5, 0.0];
                let nearest = (0..atoms).min_by(|&a, &b| reach(a, p).total_cmp(&reach(b, p)));
                mesh.positions.push(p.map(|v| v as f32));
                mesh.normals.push([0.0, 0.0, 1.0]);
                mesh.owner.push(nearest.unwrap());
                if x < n && y < n {
                    let at = (y * (n + 1) + x) as u32;
                    let up = at + n as u32 + 1;
                    mesh.triangles.push([at, at + 1, up + 1]);
                    mesh.triangles.push([at, up + 1, up]);
                }
            }
        }
        mesh
    }

    /// Every triangle of one atom, or of one `group` of them.
    fn is_sorted<G: PartialEq>(mesh: &TriMesh, group: impl Fn(u32) -> G) -> bool {
        mesh.triangles.iter().all(|tri| {
            let [a, b, c] = tri.map(|v| group(mesh.owner[v as usize]));
            a == b && b == c
        })
    }

    /// How many edges no triangle meets from the other side.
    fn open_edges(mesh: &TriMesh) -> usize {
        let edges = mesh.edges();
        let back = |&(a, b): &(usize, usize)| edges.get(&(b, a)).copied().unwrap_or(0);
        edges
            .iter()
            .filter(|(edge, &count)| edge.0 != edge.1 && count > back(edge))
            .count()
    }

    #[test]
    fn a_plane_is_cut_where_its_atoms_are_equally_near() {
        for atoms in [2, 3] {
            let mesh = plane(atoms);
            assert!(!is_sorted(&mesh, |a| a));
            let cut = cut(&mesh, |a| a, reach);
            assert!(is_sorted(&cut, |a| a));
            assert!((cut.area() - mesh.area()).abs() < 1e-4, "{}", cut.area());
            // The pieces meet edge to edge: only the rim is open, an edge of it in two where a
            // border reaches it. Two atoms' border does at both ends; three's, one between each two.
            assert_eq!(open_edges(&cut), open_edges(&mesh) + atoms as usize);
            // Nowhere is another atom nearer than the owner, but by the little a straight line
            // across a triangle leaves the border, most where the three meet.
            for (p, &owner) in cut.positions.iter().zip(&cut.owner) {
                let own = reach(owner, p.map(f64::from));
                let nearest = (0..atoms)
                    .map(|a| reach(a, p.map(f64::from)))
                    .fold(f64::INFINITY, f64::min);
                assert!(own - nearest < 0.03, "{p:?} of {owner}: {own} {nearest}");
            }
            // The old vertices are the first, as they were.
            assert_eq!(
                cut.positions[..mesh.positions.len()],
                mesh.positions[..],
                "{atoms} atoms"
            );
        }
    }

    #[test]
    fn atoms_drawn_alike_have_no_border() {
        let mesh = plane(3);
        assert_eq!(cut(&mesh, |_| 0, reach), mesh);
        // Two of the three alike: cut only about the third.
        let third = |a: u32| a == 2;
        let part = cut(&mesh, third, reach);
        let whole = cut(&mesh, |a| a, reach);
        assert!(is_sorted(&part, third) && !is_sorted(&part, |a| a));
        assert!(mesh.triangles.len() < part.triangles.len());
        assert!(part.triangles.len() < whole.triangles.len());
        assert_eq!(cut(&TriMesh::default(), third, reach), TriMesh::default());
    }

    #[test]
    fn crambin_s_surface_keeps_its_shape_and_has_its_elements_apart() {
        let t = crate::formats::pdb::parse(include_str!("../tests/data/1crn.pdb")).unwrap();
        let spheres = surface::spheres(&t, &Polymer::of(&t).members, 0);
        let origin = t.bounds().0;
        let mesh = surface::around(&spheres, origin, 0.5);
        let element = |atom: u32| t.elements[atom as usize];
        let cut = cut(&mesh, element, surface::reach(&spheres, origin));
        assert!(!is_sorted(&mesh, element) && is_sorted(&cut, element));
        assert_eq!(open_edges(&mesh), 0);
        assert_eq!(open_edges(&cut), 0);
        assert!((cut.area() / mesh.area() - 1.0).abs() < 1e-5);
        assert!((cut.volume() / mesh.volume() - 1.0).abs() < 1e-5);
        for n in &cut.normals[mesh.normals.len()..] {
            assert!((length(n.map(f64::from)) - 1.0).abs() < 1e-5);
        }
    }
}
