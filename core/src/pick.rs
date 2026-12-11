//! Atoms picked with the pointer: which ball a ray meets first, and how a click changes the atoms
//! picked, which [`crate::measure`] then describes and measures.

use crate::style::Ball;
use crate::vector::dot;

/// What a ray meets first.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Hit {
    /// How far along the ray, in the balls' or the mesh's lengths.
    pub distance: f64,
    /// The atom a ball is, or what a mesh's triangle is drawn for
    /// ([`TriMesh::owner`](crate::mesh::TriMesh::owner)).
    pub atom: u32,
}

/// The atom whose ball a ray meets first, from `origin` along `direction` (any length but zero),
/// in the balls' coordinates. A ball the ray starts inside counts where the ray leaves it.
pub fn first_hit(
    balls: impl IntoIterator<Item = Ball>,
    origin: [f32; 3],
    direction: [f32; 3],
) -> Option<Hit> {
    let o = origin.map(f64::from);
    let d = direction.map(f64::from);
    let length = dot(d, d).sqrt();
    // Zero, or not a number: no direction.
    if !length.is_normal() {
        return None;
    }
    let d = d.map(|x| x / length);
    let mut first: Option<Hit> = None;
    for ball in balls {
        let to_centre = [0, 1, 2].map(|k| f64::from(ball.centre[k]) - o[k]);
        let along = dot(to_centre, d);
        let aside = dot(to_centre, to_centre) - along * along;
        let radius = f64::from(ball.radius);
        if aside > radius * radius {
            continue;
        }
        let half = (radius * radius - aside).sqrt();
        let t = if along - half >= 0.0 {
            along - half
        } else {
            along + half
        };
        if t >= 0.0 && first.is_none_or(|nearest| t < nearest.distance) {
            first = Some(Hit {
                distance: t,
                atom: ball.atom,
            });
        }
    }
    first
}

/// The atoms picked, in the order they were: at most [`Picks::MAX`], the four a dihedral angle
/// needs.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Picks {
    atoms: Vec<u32>,
}

impl Picks {
    /// The most atoms picked at once.
    pub const MAX: usize = 4;

    /// The atoms picked, first picked first.
    pub fn atoms(&self) -> &[u32] {
        &self.atoms
    }

    /// Those of them that a system of `count` atoms has.
    pub fn within(mut self, count: usize) -> Picks {
        self.atoms.retain(|&atom| (atom as usize) < count);
        self
    }

    /// Whether none is picked.
    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty()
    }

    /// A click on `atom`, or on nothing (`None`). An atom not picked is added — after
    /// [`MAX`](Self::MAX), it begins a new set — and a picked one is let go. A click on nothing
    /// lets them all go.
    pub fn click(&mut self, atom: Option<u32>) {
        let Some(atom) = atom else {
            self.atoms.clear();
            return;
        };
        if let Some(at) = self.atoms.iter().position(|&a| a == atom) {
            self.atoms.remove(at);
            return;
        }
        if self.atoms.len() == Self::MAX {
            self.atoms.clear();
        }
        self.atoms.push(atom);
    }

    /// Lets every atom go.
    pub fn clear(&mut self) {
        self.atoms.clear();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The atom hit first.
    fn hit(
        balls: impl IntoIterator<Item = Ball>,
        origin: [f32; 3],
        direction: [f32; 3],
    ) -> Option<u32> {
        first_hit(balls, origin, direction).map(|hit| hit.atom)
    }

    fn ball(atom: u32, centre: [f32; 3], radius: f32) -> Ball {
        Ball {
            atom,
            centre,
            radius,
        }
    }

    #[test]
    fn the_first_ball_along_the_ray_is_hit() {
        // Three balls on the z axis, the ray coming down it from z = 10: the nearest is hit, in any
        // order they are given, and however long the direction is.
        let balls = [
            ball(0, [0.0, 0.0, -4.0], 1.0),
            ball(1, [0.0, 0.0, 3.0], 1.0),
            ball(2, [0.0, 0.0, 0.0], 1.0),
        ];
        assert_eq!(hit(balls, [0.0, 0.0, 10.0], [0.0, 0.0, -1.0]), Some(1));
        assert_eq!(
            hit(
                balls.iter().rev().copied(),
                [0.0, 0.0, 10.0],
                [0.0, 0.0, -7.0]
            ),
            Some(1)
        );
        // Going the other way from between them: what is behind the origin is not hit.
        assert_eq!(hit(balls, [0.0, 0.0, 1.5], [0.0, 0.0, -1.0]), Some(2));
    }

    #[test]
    fn a_ray_past_a_ball_misses_it_and_one_inside_hits_it() {
        let one = [ball(7, [0.0, 0.0, 0.0], 1.0)];
        assert_eq!(hit(one, [1.01, 0.0, 5.0], [0.0, 0.0, -1.0]), None);
        assert_eq!(hit(one, [0.99, 0.0, 5.0], [0.0, 0.0, -1.0]), Some(7));
        assert_eq!(hit(one, [0.0, 0.0, 0.5], [1.0, 0.0, 0.0]), Some(7));
        assert_eq!(hit(one, [0.0, 0.0, 5.0], [0.0, 0.0, 0.0]), None);
        assert_eq!(hit([], [0.0; 3], [1.0, 0.0, 0.0]), None);
    }

    #[test]
    fn a_click_adds_lets_go_starts_over_or_clears() {
        let mut picks = Picks::default();
        for atom in [4, 9, 2] {
            picks.click(Some(atom));
        }
        assert_eq!(picks.atoms(), [4, 9, 2]);
        // A picked atom clicked again is let go, the others keep their order.
        picks.click(Some(9));
        assert_eq!(picks.atoms(), [4, 2]);
        picks.click(Some(5));
        picks.click(Some(6));
        assert_eq!(picks.atoms(), [4, 2, 5, 6]);
        // A fifth begins a new set.
        picks.click(Some(1));
        assert_eq!(picks.atoms(), [1]);
        // A click on nothing, and clear, let them all go.
        picks.click(None);
        assert!(picks.is_empty());
        picks.click(Some(3));
        picks.clear();
        assert!(picks.is_empty());
    }
}
