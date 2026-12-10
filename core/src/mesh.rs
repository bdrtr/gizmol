//! Triangles for a viewer to draw as they are: what the cartoon is made of, each vertex marked with
//! what it is drawn for, so a viewer can colour it.

/// A surface as triangles, positions in Å relative to the origin it was made about.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct TriMesh {
    /// Vertex positions.
    pub positions: Vec<[f32; 3]>,
    /// Unit normals, one per vertex.
    pub normals: Vec<[f32; 3]>,
    /// What each vertex is drawn for, and takes its colour from: in a cartoon, an amino acid or
    /// nucleotide ([`crate::cartoon::ribbons`]).
    pub owner: Vec<u32>,
    /// Triangles as vertex indices, counter-clockwise seen from outside.
    pub triangles: Vec<[u32; 3]>,
}

#[cfg(test)]
impl TriMesh {
    /// The volume the triangles enclose, Å³: positive when they face out.
    pub(crate) fn volume(&self) -> f64 {
        use crate::vector::{cross, dot};
        let corners = |tri: &[u32; 3]| tri.map(|v| self.positions[v as usize].map(f64::from));
        self.triangles
            .iter()
            .map(|tri| {
                let [a, b, c] = corners(tri);
                dot(a, cross(b, c)) / 6.0
            })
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
