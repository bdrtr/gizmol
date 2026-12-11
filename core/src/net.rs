//! The surface where numbers on a grid cross a level, as triangles: the surface net of the grid
//! (S. F. F. Gibson, *MICCAI* 1998), with one vertex in each cell the surface passes through and a
//! quad across each grid edge it crosses. The molecular surface and those of maps are made of it.

use crate::mesh::TriMesh;
use crate::parallel::in_parallel;
use crate::vector::{add, scale};

/// A cell of the grid that the surface passes through.
pub(crate) struct Cell {
    /// Its first corner, as a grid point.
    pub at: [usize; 3],
    /// The numbers at its corners: bit k of a corner's number is whether it is further on axis k.
    pub corners: [f32; 8],
    /// The middle of where the surface crosses its edges, in grid points from the first of them.
    pub middle: [f64; 3],
}

/// The surface's vertex in a cell.
pub(crate) struct Vertex {
    /// Where it is.
    pub position: [f32; 3],
    /// The way out, unit length.
    pub normal: [f32; 3],
    /// What it is drawn for ([`TriMesh::owner`]).
    pub owner: u32,
}

/// A vertex, and what the quads beside it are found by.
struct Made {
    vertex: Vertex,
    /// The cell's place in its layer of cells.
    cell: usize,
    /// Whether the surface crosses the cell's edge along each axis from its first corner, and if so
    /// whether that corner is inside.
    crossed: [Option<bool>; 3],
}

/// The surface of what is over `level` of a grid of `size` points, each with the number `value`
/// gives it: a vertex where `place` puts that of each cell. It is open where it meets the grid's end.
///
/// The triangles come two by two, those of one quad after another.
pub(crate) fn net(
    size: [usize; 3],
    level: f32,
    value: impl Fn([usize; 3]) -> f32 + Sync,
    place: impl Fn(&Cell) -> Vertex + Sync,
) -> TriMesh {
    let mut mesh = TriMesh::default();
    if size.iter().any(|&n| n < 2) {
        return mesh;
    }
    let [nx, ny, nz] = size;
    let layers = in_parallel(nz - 1, |z| layer(size, level, &value, &place, z));
    // Each cell's vertex, in the layer of cells before and in this one. What a cell without one
    // holds is never read: the four cells round a crossed edge each have one, but for those past
    // the grid's end, where there is no quad.
    let mut before = vec![0; nx * ny];
    let mut here = vec![0; nx * ny];
    for (z, layer) in layers.into_iter().enumerate() {
        for made in layer {
            here[made.cell] = mesh.positions.len() as u32;
            mesh.positions.push(made.vertex.position);
            mesh.normals.push(made.vertex.normal);
            mesh.owner.push(made.vertex.owner);
            // A quad across each crossed edge, joining the four cells round it, all made by now:
            // this one and those before it along the other two axes.
            let at = [made.cell % nx, made.cell / nx, z];
            for (axis, inside) in made.crossed.into_iter().enumerate() {
                let Some(inside) = inside else {
                    continue;
                };
                // The other two axes, in the order that turns counter-clockwise about this one.
                let others = [(axis + 1) % 3, (axis + 2) % 3];
                if others.iter().any(|&k| at[k] == 0) {
                    continue;
                }
                let cell = |back: [bool; 2]| {
                    let is = |k: usize| (0..2).any(|o| others[o] == k && back[o]);
                    let row = if is(2) { &before } else { &here };
                    row[made.cell - usize::from(is(0)) - nx * usize::from(is(1))]
                };
                let round = [[false, false], [true, false], [true, true], [false, true]];
                push_quad(&mut mesh, round.map(cell), inside);
            }
        }
        std::mem::swap(&mut before, &mut here);
    }
    mesh
}

/// The vertices in the `z`th layer of cells, in their order.
fn layer(
    size: [usize; 3],
    level: f32,
    value: &impl Fn([usize; 3]) -> f32,
    place: &impl Fn(&Cell) -> Vertex,
    z: usize,
) -> Vec<Made> {
    let [nx, ny, _] = size;
    let mut made = Vec::new();
    for y in 0..ny - 1 {
        // The far side of one cell is the near side of the next.
        let side = |x: usize| {
            let at = |c: usize| value([x, y + (c & 1), z + (c >> 1)]);
            [at(0), at(1), at(2), at(3)]
        };
        let mut near = side(0);
        for x in 0..nx - 1 {
            let far = side(x + 1);
            let corners: [f32; 8] = std::array::from_fn(|c| [near, far][c & 1][c >> 1]);
            near = far;
            let inside = corners.iter().filter(|&&v| v > level).count();
            if inside == 0 || inside == 8 {
                continue;
            }
            let first = corners[0] > level;
            let past = crossing(&corners, f64::from(level));
            let vertex = place(&Cell {
                at: [x, y, z],
                corners,
                middle: add([x as f64, y as f64, z as f64], past),
            });
            made.push(Made {
                vertex,
                cell: y * nx + x,
                crossed: [0, 1, 2]
                    .map(|axis| (first != (corners[1 << axis] > level)).then_some(first)),
            });
        }
    }
    made
}

/// The middle of where the surface crosses the edges of a cell, in cell widths from its first corner.
fn crossing(corners: &[f32; 8], level: f64) -> [f64; 3] {
    let mut sum = [0.0; 3];
    let mut crossings = 0.0;
    for axis in 0..3 {
        for a in (0..8).filter(|c| c >> axis & 1 == 0) {
            let (from, to) = (f64::from(corners[a]), f64::from(corners[a | 1 << axis]));
            if (from > level) == (to > level) {
                continue;
            }
            let mut crossing = [0, 1, 2].map(|k| (a >> k & 1) as f64);
            crossing[axis] = (level - from) / (to - from);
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

/// The sides of the quads of a [`net`], each once, as two of its vertices: the surface as a mesh of
/// lines, where its triangles would have a diagonal in each.
pub(crate) fn sides(mesh: &TriMesh) -> Vec<[u32; 2]> {
    let mut sides = Vec::with_capacity(2 * mesh.triangles.len());
    for &[one, two] in mesh.triangles.as_chunks().0 {
        // What the two triangles share is the diagonal.
        for (tri, other) in [(one, two), (two, one)] {
            for (a, b) in [(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])] {
                if !(other.contains(&a) && other.contains(&b)) {
                    sides.push([a.min(b), a.max(b)]);
                }
            }
        }
    }
    sides.sort_unstable();
    sides.dedup();
    sides
}
