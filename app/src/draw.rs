//! The engine side of drawing: a style's [`Shapes`] as two Gizmo instance sets — a sphere per
//! ball, a cylinder per stick, each in its atom's colour.
//!
//! A set ([`MeshInstances`]) is one entity drawn as one draw, however many copies it holds: a
//! protein's hundred thousand balls and sticks as an entity each cost the engine more per frame
//! than drawing them, and opening it took most of a minute.
//!
//! What is left is the GPU's: every triangle of every copy, twice a frame (depth, then the
//! G-buffer). So the meshes are as fine as a [budget](TRIANGLE_BUDGET) allows ([`Detail`]): the
//! engine's own sphere for thousands of atoms, coarser ones for tens of thousands — a few pixels
//! across when all of them are in view.

use gizmo::prelude::*;
use gizmol_core::style::{Ball, Shapes, Stick};
use gizmol_core::Element;

/// The two sets that draw a style's shapes, in the shapes' order: `balls` copy `i` is atom `i`,
/// `sticks` copies `2k` and `2k + 1` are bond `k`'s halves.
pub struct Drawing {
    balls: Entity,
    sticks: Entity,
    /// What their meshes are made with.
    detail: Detail,
}

impl Drawing {
    /// Spawns the two sets, empty.
    pub fn new(world: &mut World) -> Self {
        let detail = DETAILS[0];
        let mut set = |mesh: String| {
            world.spawn_bundle((
                Transform::new(Vec3::ZERO),
                GlobalTransform::default(),
                MeshSource(mesh),
                // White: each copy's colour multiplies it.
                MaterialDesc::new().with_pbr(Vec4::ONE, 0.45, 0.0),
                MeshRenderer::new(),
                MeshInstances::default(),
            ))
        };
        Self {
            balls: set(detail.sphere()),
            sticks: set(detail.cylinder()),
            detail,
        }
    }

    /// The spheres' set: a copy per atom.
    pub fn balls(&self) -> Entity {
        self.balls
    }

    /// The cylinders' set: two copies per bond, or none.
    pub fn sticks(&self) -> Entity {
        self.sticks
    }

    /// Draws `shapes`, each in the colour of its atom in `elements`, with meshes as fine as their
    /// number allows.
    pub fn show(&mut self, world: &mut World, shapes: &Shapes, elements: &[Element]) {
        let detail = Detail::for_counts(shapes.balls.len(), shapes.sticks.len());
        if detail != self.detail {
            // A `MeshSource` is made into a mesh where there is none.
            for (set, mesh) in [
                (self.balls, detail.sphere()),
                (self.sticks, detail.cylinder()),
            ] {
                world.remove_component::<Mesh>(set);
                world.add_component(set, MeshSource(mesh));
            }
            self.detail = detail;
        }
        let colour = |atom: u32| colour(elements[atom as usize]);
        let balls: Vec<_> = shapes
            .balls
            .iter()
            .map(|ball| MeshInstance::new(ball_transform(ball)).with_color(colour(ball.atom)))
            .collect();
        let sticks: Vec<_> = shapes
            .sticks
            .iter()
            .map(|stick| MeshInstance::new(stick_transform(stick)).with_color(colour(stick.atom)))
            .collect();
        world.add_component(self.balls, MeshInstances::new(balls));
        world.add_component(self.sticks, MeshInstances::new(sticks));
    }
}

/// How finely the sets' meshes are made: a sphere's stacks and slices, a cylinder's segments.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Detail {
    /// Rings of the sphere, pole to pole.
    pub stacks: u32,
    /// Segments of the sphere round its axis.
    pub slices: u32,
    /// Segments of the cylinder round its axis.
    pub segments: u32,
}

/// From finest to coarsest: the first is the engine's own `sphere` and `cylinder`.
const DETAILS: [Detail; 4] = [
    Detail {
        stacks: 16,
        slices: 16,
        segments: 24,
    },
    Detail {
        stacks: 12,
        slices: 16,
        segments: 12,
    },
    Detail {
        stacks: 8,
        slices: 12,
        segments: 8,
    },
    Detail {
        stacks: 6,
        slices: 8,
        segments: 6,
    },
];

/// Triangles of all copies together, at most, unless even the coarsest is more. Measured on 1AON
/// (59 000 atoms) with a laptop's RTX 3050: a frame took 1.1–1.6 ms a million triangles — 59 ms
/// with the finest meshes (41 million), 10 ms with the coarsest (8.5 million).
const TRIANGLE_BUDGET: u64 = 8_000_000;

impl Detail {
    /// The finest detail whose triangles, `balls` spheres and `sticks` cylinders, fit the budget;
    /// the coarsest when none does.
    pub fn for_counts(balls: usize, sticks: usize) -> Self {
        DETAILS
            .into_iter()
            .find(|d| d.triangles(balls, sticks) <= TRIANGLE_BUDGET)
            .unwrap_or(DETAILS[DETAILS.len() - 1])
    }

    /// About how many triangles the copies are: a sphere is two a stack and slice, a cylinder two a
    /// segment round its side and one at each end.
    fn triangles(&self, balls: usize, sticks: usize) -> u64 {
        balls as u64 * u64::from(2 * self.stacks * self.slices)
            + sticks as u64 * u64::from(4 * self.segments)
    }

    /// The engine's sphere of radius 1, this fine.
    fn sphere(&self) -> String {
        format!("sphere_1_{}_{}", self.stacks, self.slices)
    }

    /// The engine's cylinder of radius 1 and height 2, this fine.
    fn cylinder(&self) -> String {
        format!("cylinder_1_2_{}", self.segments)
    }
}

/// The engine's sphere has radius 1.
fn ball_transform(ball: &Ball) -> Mat4 {
    Mat4::from_scale_rotation_translation(
        Vec3::splat(ball.radius),
        Quat::IDENTITY,
        Vec3::from(ball.centre),
    )
}

/// The engine's cylinder has radius 1 and runs from −1 to 1 on Y: centred on the stick, Y turned
/// along it, stretched to its length.
fn stick_transform(stick: &Stick) -> Mat4 {
    let (from, to) = (Vec3::from(stick.from), Vec3::from(stick.to));
    let along = to - from;
    let length = along.length();
    let rotation = if length > 1e-6 {
        Quat::from_rotation_arc(Vec3::Y, along / length)
    } else {
        Quat::IDENTITY
    };
    Mat4::from_scale_rotation_translation(
        Vec3::new(stick.radius, length / 2.0, stick.radius),
        rotation,
        (from + to) * 0.5,
    )
}

/// sRGB (the element table's) to linear (what a material takes).
fn linear(c: f32) -> f32 {
    if c <= 0.04045 {
        c / 12.92
    } else {
        ((c + 0.055) / 1.055).powf(2.4)
    }
}

/// An element's colour, linear, opaque.
fn colour(element: Element) -> Vec4 {
    let [r, g, b] = element.color().map(linear);
    Vec4::new(r, g, b, 1.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_stick_transform_puts_the_cylinder_ends_on_the_stick_ends() {
        let stick = Stick {
            atom: 0,
            from: [1.0, 2.0, 3.0],
            to: [1.5, 1.0, 4.0],
            radius: 0.1,
        };
        let t = stick_transform(&stick);
        let end = |y: f32| t.transform_point3(Vec3::new(0.0, y, 0.0));
        assert!(end(-1.0).distance(Vec3::from(stick.from)) < 1e-5);
        assert!(end(1.0).distance(Vec3::from(stick.to)) < 1e-5);
        assert!((t.x_axis.truncate().length() - 0.1).abs() < 1e-6);
        assert!((t.z_axis.truncate().length() - 0.1).abs() < 1e-6);
    }

    #[test]
    fn detail_is_the_finest_the_budget_allows() {
        // Crambin, haemoglobin: the engine's own meshes.
        assert_eq!(Detail::for_counts(327, 674), DETAILS[0]);
        assert_eq!(Detail::for_counts(4_779, 9_264), DETAILS[0]);
        // GroEL–GroES: nothing fits, the coarsest.
        assert_eq!(Detail::for_counts(58_870, 117_740), DETAILS[3]);
        // Each step down is coarser, and one in between picks the finest that fits.
        for pair in DETAILS.windows(2) {
            assert!(pair[1].triangles(1, 1) < pair[0].triangles(1, 1));
        }
        let between = Detail::for_counts(20_000, 40_000);
        assert!(between.triangles(20_000, 40_000) <= TRIANGLE_BUDGET);
        let finer = DETAILS[DETAILS.iter().position(|d| *d == between).unwrap() - 1];
        assert!(finer.triangles(20_000, 40_000) > TRIANGLE_BUDGET);
    }

    #[test]
    fn colours_are_made_linear() {
        assert_eq!(linear(0.0), 0.0);
        assert!((linear(1.0) - 1.0).abs() < 1e-6);
        assert!((linear(0.5) - 0.2140).abs() < 1e-4);
    }
}
