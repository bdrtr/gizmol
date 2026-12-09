//! Small molecules built from their textbook geometry, for tests and for a first look without a
//! file. Experimental gas-phase values: water r(OH) 0.9572 Å, ∠HOH 104.52°; methane r(CH)
//! 1.087 Å, tetrahedral; benzene r(CC) 1.39 Å, r(CH) 1.09 Å, a regular hexagon.

use crate::{Element, Frame, Trajectory};

fn one_frame(comment: &str, atoms: Vec<(Element, [f64; 3])>) -> Trajectory {
    let (elements, positions) = atoms.into_iter().unzip();
    Trajectory {
        elements,
        frames: vec![Frame {
            comment: comment.to_string(),
            positions,
        }],
    }
}

fn water_at(r: f64, angle_deg: f64) -> Vec<(Element, [f64; 3])> {
    let half = (angle_deg / 2.0).to_radians();
    let (x, y) = (r * half.sin(), r * half.cos());
    vec![
        (Element::O, [0.0, 0.0, 0.0]),
        (Element::H, [x, y, 0.0]),
        (Element::H, [-x, y, 0.0]),
    ]
}

/// H₂O: 3 atoms, 2 bonds.
pub fn water() -> Trajectory {
    one_frame("water", water_at(0.9572, 104.52))
}

/// CH₄: 5 atoms, 4 bonds.
pub fn methane() -> Trajectory {
    let r = 1.087 / 3f64.sqrt();
    let corners = [
        [1.0, 1.0, 1.0],
        [1.0, -1.0, -1.0],
        [-1.0, 1.0, -1.0],
        [-1.0, -1.0, 1.0],
    ];
    let mut atoms = vec![(Element::C, [0.0; 3])];
    atoms.extend(corners.map(|c| (Element::H, c.map(|v: f64| v * r))));
    one_frame("methane", atoms)
}

/// C₆H₆: 12 atoms, 12 bonds (6 C–C, 6 C–H).
pub fn benzene() -> Trajectory {
    let mut atoms = Vec::new();
    for (element, radius) in [(Element::C, 1.39), (Element::H, 1.39 + 1.09)] {
        for k in 0..6 {
            let a = (k as f64 * 60.0).to_radians();
            atoms.push((element, [radius * a.cos(), radius * a.sin(), 0.0]));
        }
    }
    one_frame("benzene", atoms)
}

/// Water's symmetric stretch, `frames` frames over one period, r(OH) 0.9572 ± 0.1 Å: a
/// trajectory to play.
pub fn water_stretch(frames: usize) -> Trajectory {
    let mut t = water();
    t.frames = (0..frames)
        .map(|k| {
            let phase = k as f64 / frames as f64 * std::f64::consts::TAU;
            Frame {
                comment: format!("stretch {k}"),
                positions: water_at(0.9572 + 0.1 * phase.sin(), 104.52)
                    .into_iter()
                    .map(|(_, p)| p)
                    .collect(),
            }
        })
        .collect();
    t
}
