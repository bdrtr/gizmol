//! Representations: how a trajectory's atoms and bonds become the balls and sticks a viewer
//! draws. A style decides sizes and which shapes there are; colour is the atom's, looked up by
//! the index each shape carries, so how atoms are coloured can change apart from how they are
//! drawn.
//!
//! **Adding a style** is a variant of [`Style`], its line in [`Style::ALL`], and its sizes in
//! [`Style::ball_radius`] and [`Style::stick_radius`].

use crate::model::distance;
use crate::{Element, Trajectory};

/// How atoms and bonds are drawn.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Style {
    /// Balls a quarter of the van der Waals radius, thin sticks: the default for small molecules.
    BallAndStick,
    /// Balls at the van der Waals radius, no sticks: the space each atom takes.
    SpaceFilling,
    /// Sticks, and balls as thick as the sticks to round their joints: the bonds, uncluttered.
    Licorice,
}

impl Style {
    /// Every style, in the order a viewer offers them.
    pub const ALL: [Style; 3] = [Style::BallAndStick, Style::SpaceFilling, Style::Licorice];

    /// The style's name, for a viewer to show.
    pub fn name(self) -> &'static str {
        match self {
            Style::BallAndStick => "ball and stick",
            Style::SpaceFilling => "space filling",
            Style::Licorice => "licorice",
        }
    }

    /// An atom's ball, Å.
    pub fn ball_radius(self, element: Element) -> f32 {
        let vdw = element.vdw_radius() as f32;
        match self {
            Style::BallAndStick => 0.25 * vdw,
            Style::SpaceFilling => vdw,
            Style::Licorice => LICORICE,
        }
    }

    /// A bond's stick, Å; `None` when the style draws no sticks.
    pub fn stick_radius(self) -> Option<f32> {
        match self {
            Style::BallAndStick => Some(0.12),
            Style::SpaceFilling => None,
            Style::Licorice => Some(LICORICE),
        }
    }

    /// The shapes for frame `frame`, positions relative to `origin` (Å).
    ///
    /// Their order is fixed: `balls[i]` is atom `i`; `sticks[2k]` and `sticks[2k + 1]` are bond
    /// `k`'s halves, from its first atom to the middle and from the middle to its second atom.
    /// How many there are and which atom each belongs to depend on the atoms, the bonds and the
    /// style, never on the frame: a viewer makes its shapes once and moves them frame by frame.
    pub fn shapes(
        self,
        trajectory: &Trajectory,
        bonds: &[(u32, u32)],
        frame: usize,
        origin: [f64; 3],
    ) -> Shapes {
        let at = |i: u32| relative(trajectory.frames[frame].positions[i as usize], origin);
        let balls = (0..trajectory.elements.len() as u32)
            .map(|atom| self.ball(trajectory, frame, origin, atom))
            .collect();
        let mut sticks = Vec::new();
        if let Some(radius) = self.stick_radius() {
            sticks.reserve(bonds.len() * 2);
            for &(i, j) in bonds {
                let (a, b) = (at(i), at(j));
                let middle = [0, 1, 2].map(|k| (a[k] + b[k]) / 2.0);
                for (atom, from, to) in [(i, a, middle), (j, middle, b)] {
                    sticks.push(Stick {
                        atom,
                        from,
                        to,
                        radius,
                    });
                }
            }
        }
        Shapes { balls, sticks }
    }
}

impl Style {
    /// Atom `atom`'s ball in frame `frame`, relative to `origin`: the one [`shapes`](Self::shapes)
    /// draws for it.
    pub fn ball(self, trajectory: &Trajectory, frame: usize, origin: [f64; 3], atom: u32) -> Ball {
        Ball {
            atom,
            centre: relative(trajectory.frames[frame].positions[atom as usize], origin),
            radius: self.ball_radius(trajectory.elements[atom as usize]),
        }
    }
}

/// `p` relative to `origin`, as drawn.
fn relative(p: [f64; 3], origin: [f64; 3]) -> [f32; 3] {
    [0, 1, 2].map(|k| (p[k] - origin[k]) as f32)
}

/// The radius of licorice's sticks and balls, Å.
const LICORICE: f32 = 0.2;

/// An atom, drawn as a sphere.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ball {
    /// The atom's index: what colours it.
    pub atom: u32,
    /// Å, relative to the origin [`Style::shapes`] was given.
    pub centre: [f32; 3],
    /// Å.
    pub radius: f32,
}

/// Half a bond, drawn as a cylinder in its atom's colour.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Stick {
    /// The atom whose half this is: what colours it.
    pub atom: u32,
    /// Å, relative to the origin [`Style::shapes`] was given.
    pub from: [f32; 3],
    /// Å, likewise.
    pub to: [f32; 3],
    /// Å.
    pub radius: f32,
}

impl Stick {
    /// Its length, Å.
    pub fn length(&self) -> f32 {
        distance(self.from.map(f64::from), self.to.map(f64::from)) as f32
    }
}

/// What one frame draws, in the order [`Style::shapes`] gives.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Shapes {
    /// One per atom.
    pub balls: Vec<Ball>,
    /// Two per bond, or none.
    pub sticks: Vec<Stick>,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{bonds, samples};

    #[test]
    fn each_style_draws_what_it_says() {
        let water = samples::water();
        let bonds = bonds::of(&water);
        let o = Element::O.vdw_radius() as f32;
        let shapes = |style: Style| style.shapes(&water, &bonds, 0, [0.0; 3]);

        let ball_and_stick = shapes(Style::BallAndStick);
        assert_eq!(
            (ball_and_stick.balls.len(), ball_and_stick.sticks.len()),
            (3, 4)
        );
        assert_eq!(ball_and_stick.balls[0].radius, 0.25 * o);

        let space = shapes(Style::SpaceFilling);
        assert_eq!((space.balls.len(), space.sticks.len()), (3, 0));
        assert_eq!(space.balls[0].radius, o);

        let licorice = shapes(Style::Licorice);
        assert_eq!(licorice.sticks.len(), 4);
        let stick = licorice.sticks[0].radius;
        assert!(licorice.balls.iter().all(|b| b.radius == stick));
    }

    #[test]
    fn a_bond_is_two_halves_that_meet_in_the_middle() {
        let water = samples::water();
        let bonds = bonds::of(&water);
        let origin = [0.5, -1.0, 2.0];
        let shapes = Style::BallAndStick.shapes(&water, &bonds, 0, origin);
        for (k, &(i, j)) in bonds.iter().enumerate() {
            let (first, second) = (shapes.sticks[2 * k], shapes.sticks[2 * k + 1]);
            assert_eq!((first.atom, second.atom), (i, j));
            assert_eq!(first.from, shapes.balls[i as usize].centre);
            assert_eq!(first.to, second.from);
            assert_eq!(second.to, shapes.balls[j as usize].centre);
            let p = &water.frames[0].positions;
            let bond = distance(p[i as usize], p[j as usize]) as f32;
            assert!((first.length() + second.length() - bond).abs() < 1e-5);
        }
        // Relative to the origin: the oxygen at (0, 0, 0) is drawn at −origin.
        assert_eq!(shapes.balls[0].centre, [-0.5, 1.0, -2.0]);
    }

    #[test]
    fn the_frame_moves_shapes_and_changes_nothing_else() {
        let t = samples::water_stretch(8);
        let bonds = bonds::of(&t);
        for style in Style::ALL {
            let first = style.shapes(&t, &bonds, 0, [0.0; 3]);
            let later = style.shapes(&t, &bonds, 3, [0.0; 3]);
            assert_ne!(first, later, "{}", style.name());
            let who = |s: &Shapes| {
                let balls: Vec<_> = s.balls.iter().map(|b| (b.atom, b.radius)).collect();
                let sticks: Vec<_> = s.sticks.iter().map(|b| (b.atom, b.radius)).collect();
                (balls, sticks)
            };
            assert_eq!(who(&first), who(&later), "{}", style.name());
        }
    }
}
