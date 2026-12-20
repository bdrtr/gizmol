//! What is read off the atoms picked: who each is and where, and between them, in the order
//! picked, the distance (two atoms), the angle (three) or the dihedral angle (four).

use std::fmt;

use crate::crystal::Neighbour;
use crate::Trajectory;

/// A measurement between atoms picked in order.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Measure {
    /// From the first atom to the second, Å.
    Distance(f64),
    /// At the second of three atoms, between the first and the third, degrees, 0 to 180.
    Angle(f64),
    /// About the second-to-third bond of four atoms, degrees, −180 to 180: positive when, looking
    /// from the second atom to the third, the first must turn clockwise to cover the fourth
    /// (IUPAC's sign).
    Dihedral(f64),
}

impl Measure {
    /// The measurement between `points`, in the order picked. `None` for fewer than two or more
    /// than four, and where it has no value: an angle at a point that coincides with a neighbour,
    /// a dihedral angle about three points in a line, an atom that is not in the frame.
    pub fn of(points: &[[f64; 3]]) -> Option<Measure> {
        if !points.iter().flatten().all(|v| v.is_finite()) {
            return None;
        }
        match *points {
            [a, b] => Some(Measure::Distance(length(sub(b, a)))),
            [a, b, c] => {
                let (ba, bc) = (sub(a, b), sub(c, b));
                let lengths = length(ba) * length(bc);
                (lengths > 0.0).then(|| {
                    let cos = (dot(ba, bc) / lengths).clamp(-1.0, 1.0);
                    Measure::Angle(cos.acos().to_degrees())
                })
            }
            [a, b, c, d] => {
                let (b1, b2, b3) = (sub(b, a), sub(c, b), sub(d, c));
                let (n1, n2) = (cross(b1, b2), cross(b2, b3));
                if length(n1) == 0.0 || length(n2) == 0.0 {
                    return None;
                }
                let y = length(b2) * dot(b1, n2);
                let x = dot(n1, n2);
                Some(Measure::Dihedral(y.atan2(x).to_degrees()))
            }
            _ => None,
        }
    }
}

impl Measure {
    /// The value, Å or degrees.
    pub fn number(&self) -> f64 {
        match *self {
            Measure::Distance(value) | Measure::Angle(value) | Measure::Dihedral(value) => value,
        }
    }

    /// What is measured between so many atoms, and in what, as a table's heading.
    pub fn heading(atoms: usize) -> &'static str {
        match atoms {
            2 => "distance (Å)",
            3 => "angle (°)",
            _ => "dihedral angle (°)",
        }
    }

    /// The value alone, as it is written on a drawing: `2.05 Å`, `104.5°`.
    pub fn value(&self) -> String {
        match self {
            Measure::Distance(d) => format!("{d:.2} Å"),
            Measure::Angle(a) | Measure::Dihedral(a) => format!("{a:.1}°"),
        }
    }
}

impl fmt::Display for Measure {
    /// As the HUD shows it, the atoms named by the order they were picked in: `distance 1–2:
    /// 0.958 Å`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Measure::Distance(d) => write!(f, "distance 1–2: {d:.3} Å"),
            Measure::Angle(a) => write!(f, "angle 1–2–3: {a:.1}°"),
            Measure::Dihedral(a) => write!(f, "dihedral 1–2–3–4: {a:.1}°"),
        }
    }
}

/// How atom `atom` is named in frame `frame`: its element, who it is if the file says, its number
/// in the file, and where it is, Å — `O  OG1 THR 12 A  #93  (12.351, -3.210, 8.765)`. Of several
/// structures, which one it is of too; and of a crystal's neighbours, what put it there.
pub fn describe(trajectory: &Trajectory, frame: usize, atom: u32) -> String {
    let i = atom as usize;
    let [x, y, z] = trajectory.frames.at(frame).exact()[i];
    let is_here = trajectory.frames.at(frame).has(i);
    let mut line = trajectory.particle(i).named().to_string();
    if trajectory.structures.len() > 1 {
        line += "  ";
        line += &trajectory.structures[trajectory.structure_of(i)].name;
    }
    if let Some(label) = trajectory.labels.get(i) {
        let label = label.to_string();
        if !label.is_empty() {
            line += "  ";
            line += &label;
        }
    }
    line += &format!("  #{}  ", trajectory.number_of(i));
    line += &match is_here {
        true => format!("({x:.3}, {y:.3}, {z:.3})"),
        false => "not in this frame".to_string(),
    };
    if let Some(reference) = trajectory.reference_of(i) {
        line += &format!("  {} {}", reference.protein, reference.position);
        for feature in trajectory.features_at(i, 3) {
            line += &format!("  {feature}");
        }
    }
    let is_of = |n: &&Neighbour| n.atoms.contains(&atom);
    if let Some(neighbour) = trajectory.neighbours.iter().find(is_of) {
        line += &format!("  at {}", neighbour.symmetry);
    }
    if let Some(part) = trajectory.occupancies.get(i).filter(|part| **part != 1.0) {
        line += &format!("  occupancy {part:.2}");
    }
    if let Some(b) = trajectory.b_factors.get(i).filter(|b| b.is_finite()) {
        let what = match trajectory.is_confidence(i) {
            true => "pLDDT",
            false => "B",
        };
        line += &format!("  {what} {b:.2}");
    }
    let charge = trajectory.charges.get(i).filter(|q| q.is_finite());
    if let Some(charge) = charge.filter(|q| **q != 0.0) {
        line += &format!("  charge {}", signed(*charge));
    }
    line
}

/// A charge, e, with its sign: `+1`, `−0.413`.
pub(crate) fn signed(charge: f32) -> String {
    let sign = if charge < 0.0 { "−" } else { "+" };
    let size = charge.abs();
    match size.fract() == 0.0 {
        true => format!("{sign}{size:.0}"),
        false => format!("{sign}{size:.3}"),
    }
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn length(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{samples, AtomLabel};

    fn close(m: Option<Measure>, want: Measure) -> bool {
        match (m, want) {
            (Some(Measure::Distance(a)), Measure::Distance(b))
            | (Some(Measure::Angle(a)), Measure::Angle(b))
            | (Some(Measure::Dihedral(a)), Measure::Dihedral(b)) => (a - b).abs() < 1e-9,
            _ => false,
        }
    }

    #[test]
    fn distance_and_angle() {
        let (a, b, c) = ([0.0, 0.0, 0.0], [3.0, 4.0, 0.0], [3.0, 4.0, 2.0]);
        assert!(close(Measure::of(&[a, b]), Measure::Distance(5.0)));
        // A right angle at b, and the straight one at the middle of a line.
        assert!(close(Measure::of(&[a, b, c]), Measure::Angle(90.0)));
        let middle = [1.5, 2.0, 0.0];
        assert!(close(Measure::of(&[a, middle, b]), Measure::Angle(180.0)));
        // An angle at a point that is also a neighbour has none.
        assert_eq!(Measure::of(&[a, a, b]), None);
        assert_eq!(Measure::of(&[a]), None);
        assert_eq!(Measure::of(&[a; 5]), None);
    }

    #[test]
    fn dihedral_angles_have_iupacs_sign() {
        // About the y axis, from a at +x: d across (trans), alongside (cis), and up or down.
        let (a, b, c) = ([1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let dihedral = |d: [f64; 3]| Measure::of(&[a, b, c, d]);
        assert!(close(dihedral([-1.0, 1.0, 0.0]), Measure::Dihedral(180.0)));
        assert!(close(dihedral([1.0, 1.0, 0.0]), Measure::Dihedral(0.0)));
        // Looking along +y, a at +x turns clockwise to -z: that is +90; to +z is -90.
        assert!(close(dihedral([0.0, 1.0, -1.0]), Measure::Dihedral(90.0)));
        assert!(close(dihedral([0.0, 1.0, 1.0]), Measure::Dihedral(-90.0)));
        // Three points in a line: no plane, no angle.
        assert_eq!(dihedral([0.0, 2.0, 0.0]), None);
    }

    #[test]
    fn as_the_hud_shows_them() {
        assert_eq!(
            Measure::Distance(0.95843).to_string(),
            "distance 1–2: 0.958 Å"
        );
        assert_eq!(Measure::Angle(104.5).to_string(), "angle 1–2–3: 104.5°");
        assert_eq!(
            Measure::Dihedral(-60.04).to_string(),
            "dihedral 1–2–3–4: -60.0°"
        );
    }

    #[test]
    fn an_atom_is_described_by_what_the_file_says() {
        let mut water = samples::water();
        let [x, y, z] = water.frames.at(0).positions[1];
        assert_eq!(
            describe(&water, 0, 1),
            format!("H  #2  ({x:.3}, {y:.3}, {z:.3})")
        );
        water.labels = vec![
            AtomLabel {
                name: "O".into(),
                residue: "HOH".into(),
                number: "301".into(),
                chain: "A".into(),
                alternate: None,
            };
            3
        ];
        assert!(describe(&water, 0, 0).starts_with("O  O HOH 301 A  #1  ("));
    }
}
