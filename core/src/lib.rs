//! gizmol's model of a molecular system, with no engine in it: elements and their data, the file
//! formats, bonds. Everything here is tested without a window; the viewer (`gizmol`) draws it.
//!
//! Coordinates are Cartesian, in ångström, as `f64`: a trajectory's numbers are kept as the
//! solver wrote them, and only the drawing rounds them to `f32`.

pub mod bonds;
pub mod element;
pub mod samples;
pub mod xyz;

use std::path::Path;

pub use element::Element;

/// One snapshot of a system: where each atom is.
#[derive(Clone, Debug, PartialEq)]
pub struct Frame {
    /// The frame's comment line (XYZ), e.g. a step number or an energy.
    pub comment: String,
    /// One position per atom, Å, in the order of [`Trajectory::elements`].
    pub positions: Vec<[f64; 3]>,
}

/// A system's atoms and one or more frames of their positions. The atoms are the same in every
/// frame: a format that changes them between frames is refused when read.
#[derive(Clone, Debug, PartialEq)]
pub struct Trajectory {
    /// The atoms, in file order.
    pub elements: Vec<Element>,
    /// At least one frame.
    pub frames: Vec<Frame>,
}

impl Trajectory {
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
            .map(|p| {
                (0..3)
                    .map(|i| (p[i] - centre[i]).powi(2))
                    .sum::<f64>()
                    .sqrt()
            })
            .fold(0.0, f64::max);
        (centre, radius)
    }
}

/// Reads a structure or trajectory file, its format chosen by extension. The error names the
/// file and, for a format error, the line.
pub fn read(path: &Path) -> Result<Trajectory, String> {
    let shown = path.display();
    let extension = path
        .extension()
        .and_then(|e| e.to_str())
        .map(str::to_ascii_lowercase);
    match extension.as_deref() {
        Some("xyz") => {
            let text = std::fs::read_to_string(path).map_err(|e| format!("{shown}: {e}"))?;
            xyz::parse(&text).map_err(|e| format!("{shown}: {e}"))
        }
        _ => Err(format!(
            "{shown}: not a format gizmol reads yet (XYZ: .xyz)"
        )),
    }
}
