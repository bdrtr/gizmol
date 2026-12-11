//! Triangles for a viewer to draw as they are: what the cartoon and the molecular surface are made
//! of, each vertex marked with what it is drawn for, so a viewer can colour it.

use crate::pick::Hit;
use crate::vector::{add, cross, dot, length, normalised, scale, sub};

/// A surface as triangles, positions in Å relative to the origin it was made about.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct TriMesh {
    /// Vertex positions.
    pub positions: Vec<[f32; 3]>,
    /// Unit normals, one per vertex.
    pub normals: Vec<[f32; 3]>,
    /// What each vertex is drawn for, and takes its colour from: in a cartoon, an amino acid or
    /// nucleotide ([`crate::cartoon::ribbons`]); in a surface, an atom ([`crate::surface::around`]).
    pub owner: Vec<u32>,
    /// Triangles as vertex indices, counter-clockwise seen from outside.
    pub triangles: Vec<[u32; 3]>,
}

impl TriMesh {
    /// Whether it has no triangles.
    pub fn is_empty(&self) -> bool {
        self.triangles.is_empty()
    }

    /// The triangles' corners.
    fn corners(&self) -> impl Iterator<Item = [[f64; 3]; 3]> + '_ {
        let at = |v: u32| self.positions[v as usize].map(f64::from);
        self.triangles.iter().map(move |tri| tri.map(at))
    }

    /// The mesh with every vertex moved by `by`, and of its triangles those whose three corners
    /// are drawn for what `keep` says, with no vertex but theirs.
    pub fn part(&self, keep: impl Fn(u32) -> bool, by: [f64; 3]) -> TriMesh {
        let by = by.map(|v| v as f32);
        let mut part = TriMesh::default();
        // Where each vertex is in the part, once one of its triangles has been met.
        let mut places: Vec<Option<u32>> = vec![None; self.positions.len()];
        for tri in &self.triangles {
            if !tri.iter().all(|&v| keep(self.owner[v as usize])) {
                continue;
            }
            part.triangles.push(tri.map(|v| {
                let v = v as usize;
                *places[v].get_or_insert_with(|| {
                    part.positions
                        .push([0, 1, 2].map(|k| self.positions[v][k] + by[k]));
                    part.normals.push(self.normals[v]);
                    part.owner.push(self.owner[v]);
                    part.positions.len() as u32 - 1
                })
            }));
        }
        part
    }

    /// Where a ray first meets the mesh from outside, from `origin` along `direction` (any length
    /// but zero), in the mesh's coordinates: the hit's atom is the owner of the corner nearest to
    /// it. A triangle seen from behind is passed, as it is not drawn.
    pub fn first_hit(&self, origin: [f32; 3], direction: [f32; 3]) -> Option<Hit> {
        let o = origin.map(f64::from);
        let d = normalised(direction.map(f64::from));
        let mut first: Option<Hit> = None;
        for (tri, [a, b, c]) in self.triangles.iter().zip(self.corners()) {
            // Möller and Trumbore's test, of front faces only.
            let (ab, ac) = (sub(b, a), sub(c, a));
            let across = cross(d, ac);
            let facing = dot(ab, across);
            if facing <= 0.0 {
                continue;
            }
            let from = sub(o, a);
            let u = dot(from, across);
            let turned = cross(from, ab);
            let v = dot(d, turned);
            if u < 0.0 || v < 0.0 || u + v > facing {
                continue;
            }
            let t = dot(ac, turned) / facing;
            if t < 0.0 || first.is_some_and(|nearest| nearest.distance <= t) {
                continue;
            }
            let hit = add(o, scale(d, t));
            let apart = [a, b, c].map(|corner| length(sub(corner, hit)));
            let corner = (0..3)
                .min_by(|&i, &j| apart[i].total_cmp(&apart[j]))
                .unwrap_or(0);
            first = Some(Hit {
                distance: t,
                atom: self.owner[tri[corner] as usize],
            });
        }
        first
    }
}

#[cfg(test)]
impl TriMesh {
    /// The triangles' area together, Å².
    pub(crate) fn area(&self) -> f64 {
        self.corners()
            .map(|[a, b, c]| length(cross(sub(b, a), sub(c, a))) / 2.0)
            .sum()
    }

    /// The volume the triangles enclose, Å³: positive when they face out.
    pub(crate) fn volume(&self) -> f64 {
        self.corners()
            .map(|[a, b, c]| dot(a, cross(b, c)) / 6.0)
            .sum()
    }

    /// Vertices at one place made one corner, how many times each edge is crossed each way.
    pub(crate) fn edges(&self) -> std::collections::HashMap<(usize, usize), usize> {
        let mut corner = std::collections::HashMap::new();
        let ids: Vec<usize> = self
            .positions
            .iter()
            .map(|p| {
                let n = corner.len();
                *corner.entry(p.map(f32::to_bits)).or_insert(n)
            })
            .collect();
        let mut edges = std::collections::HashMap::new();
        for tri in &self.triangles {
            let [a, b, c] = tri.map(|v| ids[v as usize]);
            for edge in [(a, b), (b, c), (c, a)] {
                *edges.entry(edge).or_default() += 1;
            }
        }
        edges
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two squares across z, at 0 and at −1, facing +z, each of two triangles, the left corners
    /// drawn for one thing and the right ones for another: 0 and 1, then 2 and 3.
    fn squares() -> TriMesh {
        let mut mesh = TriMesh::default();
        for (z, first) in [(0.0, 0), (-1.0, 2)] {
            let start = mesh.positions.len() as u32;
            for (x, y, side) in [
                (-1.0, -1.0, 0),
                (1.0, -1.0, 1),
                (1.0, 1.0, 1),
                (-1.0, 1.0, 0),
            ] {
                mesh.positions.push([x, y, z]);
                mesh.normals.push([0.0, 0.0, 1.0]);
                mesh.owner.push(first + side);
            }
            mesh.triangles.push([start, start + 1, start + 2]);
            mesh.triangles.push([start, start + 2, start + 3]);
        }
        mesh
    }

    #[test]
    fn a_ray_meets_the_nearest_triangle_facing_it() {
        let mesh = squares();
        let down = [0.0, 0.0, -2.0];
        let hit = mesh.first_hit([0.7, 0.1, 3.0], down).expect("a hit");
        assert_eq!((hit.atom, hit.distance), (1, 3.0));
        assert_eq!(mesh.first_hit([-0.7, 0.1, 3.0], down).unwrap().atom, 0);
        // From between them, the far one; from beneath, neither: both are seen from behind.
        assert_eq!(mesh.first_hit([0.7, 0.1, -0.5], down).unwrap().atom, 3);
        assert_eq!(mesh.first_hit([0.7, 0.1, -3.0], [0.0, 0.0, 1.0]), None);
        assert_eq!(mesh.first_hit([1.1, 0.0, 3.0], down), None);
        assert_eq!(mesh.first_hit([0.0, 0.0, 3.0], [0.0; 3]), None);
    }

    #[test]
    fn a_part_is_the_triangles_wholly_of_what_is_kept() {
        let mesh = squares();
        let lower = mesh.part(|owner| owner >= 2, [0.0, 0.0, 5.0]);
        // The second square alone: its four vertices, moved, and its triangles of them.
        assert_eq!(lower.triangles, [[0, 1, 2], [0, 2, 3]]);
        assert_eq!(lower.positions.len(), 4);
        assert_eq!(lower.positions[0], [-1.0, -1.0, 4.0]);
        assert_eq!(lower.normals, mesh.normals[4..]);
        assert_eq!(lower.owner, mesh.owner[4..]);
        // Each triangle has corners on both sides.
        assert!(mesh.part(|owner| owner == 1, [0.0; 3]).triangles.is_empty());
    }
}
