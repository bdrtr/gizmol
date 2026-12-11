//! The box a simulation, or a crystal, repeats in every direction.

use crate::vector::{cross, dot, length};

/// A periodic box: the three edges it is repeated along, Å, which need not be at right angles.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct UnitCell {
    /// Its edges, from one corner.
    pub edges: [[f64; 3]; 3],
}

impl UnitCell {
    /// The box of these edges; none where they span no volume, as files write it that have none.
    pub fn new(edges: [[f64; 3]; 3]) -> Option<UnitCell> {
        let [a, b, c] = edges;
        let spans = dot(cross(a, b), c).abs();
        let sides = length(a) * length(b) * length(c);
        // (a box flat to a thousandth is no box, whatever its size; nor is one not a number)
        (sides.is_finite() && spans > sides * 1e-3).then_some(UnitCell { edges })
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
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_box_is_of_its_sides_and_angles() {
        let square = UnitCell::of_sides([10.0, 20.0, 30.0], [90.0; 3]).expect("a box");
        let edges = [[10.0, 0.0, 0.0], [0.0, 20.0, 0.0], [0.0, 0.0, 30.0]];
        assert_eq!(square.edges, edges);
        let (sides, angles) = ([44.0, 54.0, 80.0], [75.0, 94.0, 110.0]);
        let [a, b, c] = UnitCell::of_sides(sides, angles).expect("a box").edges;
        let between = |a, b| (dot(a, b) / length(a) / length(b)).acos().to_degrees();
        let lengths = [length(a), length(b), length(c)];
        let made = [lengths, [between(b, c), between(a, c), between(a, b)]].concat();
        for (made, asked) in made.iter().zip(sides.iter().chain(&angles)) {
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
}
