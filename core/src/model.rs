//! What a file holds once read: atoms, and frames of their positions.

use crate::Element;

/// One snapshot of a system: where each atom is.
#[derive(Clone, Debug, PartialEq)]
pub struct Frame {
    /// The frame's caption: an XYZ comment line (a step, an energy), a PDB model and title.
    pub comment: String,
    /// One position per atom, Å, in the order of [`Trajectory::elements`].
    pub positions: Vec<[f64; 3]>,
}

/// A system's atoms and one or more frames of their positions. A single structure is a
/// trajectory of one frame. The atoms are the same in every frame: a file that changes them
/// between frames is refused when read.
#[derive(Clone, Debug, PartialEq)]
pub struct Trajectory {
    /// The atoms, in file order.
    pub elements: Vec<Element>,
    /// At least one frame.
    pub frames: Vec<Frame>,
    /// The bonds the file states, `(i, j)` with `i < j`, sorted, such as PDB's CONECT records.
    /// Empty for a format that states none. [`crate::bonds::of`] adds the ones distances show.
    pub bonds: Vec<(u32, u32)>,
}

impl Trajectory {
    /// A single structure, with no stated bonds.
    pub fn single(
        comment: impl Into<String>,
        elements: Vec<Element>,
        positions: Vec<[f64; 3]>,
    ) -> Trajectory {
        Trajectory {
            elements,
            frames: vec![Frame {
                comment: comment.into(),
                positions,
            }],
            bonds: Vec::new(),
        }
    }

    /// The centre of the box around every atom in every frame, and the radius of the sphere
    /// about it that holds them all, Å: what a camera frames.
    pub fn bounds(&self) -> ([f64; 3], f64) {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for p in self.frames.iter().flat_map(|f| &f.positions) {
            for i in 0..3 {
                lo[i] = lo[i].min(p[i]);
                hi[i] = hi[i].max(p[i]);
            }
        }
        if lo[0] > hi[0] {
            return ([0.0; 3], 0.0);
        }
        let centre = [0, 1, 2].map(|i| (lo[i] + hi[i]) / 2.0);
        let radius = self
            .frames
            .iter()
            .flat_map(|f| &f.positions)
            .map(|p| distance(*p, centre))
            .fold(0.0, f64::max);
        (centre, radius)
    }
}

/// The distance between two points, Å.
pub fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt()
}
