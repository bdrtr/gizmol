//! The engine side of drawing: a style's [`Shapes`] as Gizmo entities — a sphere per ball, a
//! cylinder per stick, each in its atom's colour.

use gizmo::prelude::*;
use gizmol_core::style::{Ball, Shapes, Stick};
use gizmol_core::Element;

/// The entities that draw one set of shapes, in the shapes' order.
#[derive(Default)]
pub struct Drawing {
    balls: Vec<Entity>,
    sticks: Vec<Entity>,
}

impl Drawing {
    /// The spheres, one per atom.
    pub fn balls(&self) -> &[Entity] {
        &self.balls
    }

    /// The cylinders, two per bond, or none.
    pub fn sticks(&self) -> &[Entity] {
        &self.sticks
    }

    /// Despawns what was drawn and spawns `shapes`, each in the colour of its atom in `elements`.
    pub fn rebuild(&mut self, world: &mut World, shapes: &Shapes, elements: &[Element]) {
        for entity in self.balls.drain(..).chain(self.sticks.drain(..)) {
            world.despawn(entity);
        }
        let colour = |atom: u32| material(elements[atom as usize]);
        for ball in &shapes.balls {
            let e = spawn(world, "sphere", ball_transform(ball), colour(ball.atom));
            self.balls.push(e);
        }
        for stick in &shapes.sticks {
            let e = spawn(
                world,
                "cylinder",
                stick_transform(stick),
                colour(stick.atom),
            );
            self.sticks.push(e);
        }
    }

    /// Moves the entities to `shapes`: the same atoms, bonds and style as the last
    /// [`rebuild`](Self::rebuild), another frame.
    pub fn place(&self, world: &mut World, shapes: &Shapes) {
        debug_assert_eq!(
            (self.balls.len(), self.sticks.len()),
            (shapes.balls.len(), shapes.sticks.len())
        );
        let mut transforms = world.query_mut::<&mut Transform>();
        for (&e, ball) in self.balls.iter().zip(&shapes.balls) {
            if let Some(mut t) = transforms.get_mut(e) {
                *t = ball_transform(ball);
            }
        }
        for (&e, stick) in self.sticks.iter().zip(&shapes.sticks) {
            if let Some(mut t) = transforms.get_mut(e) {
                *t = stick_transform(stick);
            }
        }
    }
}

fn spawn(world: &mut World, mesh: &str, transform: Transform, material: MaterialDesc) -> Entity {
    world.spawn_bundle((
        transform,
        GlobalTransform::default(),
        MeshSource(mesh.into()),
        material,
        MeshRenderer::new(),
    ))
}

/// The engine's sphere has radius 1.
fn ball_transform(ball: &Ball) -> Transform {
    Transform::new(Vec3::from(ball.centre)).with_scale(Vec3::splat(ball.radius))
}

/// The engine's cylinder has radius 1 and runs from −1 to 1 on Y: centred on the stick, Y turned
/// along it, stretched to its length.
fn stick_transform(stick: &Stick) -> Transform {
    let (from, to) = (Vec3::from(stick.from), Vec3::from(stick.to));
    let along = to - from;
    let length = along.length();
    let rotation = if length > 1e-6 {
        Quat::from_rotation_arc(Vec3::Y, along / length)
    } else {
        Quat::IDENTITY
    };
    Transform::new((from + to) * 0.5)
        .with_rotation(rotation)
        .with_scale(Vec3::new(stick.radius, length / 2.0, stick.radius))
}

/// sRGB (the element table's) to linear (what a material takes).
fn linear(c: f32) -> f32 {
    if c <= 0.04045 {
        c / 12.92
    } else {
        ((c + 0.055) / 1.055).powf(2.4)
    }
}

fn material(element: Element) -> MaterialDesc {
    let [r, g, b] = element.color().map(linear);
    MaterialDesc::new().with_pbr(Vec4::new(r, g, b, 1.0), 0.45, 0.0)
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
        let end = |y: f32| t.position + t.rotation * (Vec3::new(0.0, y, 0.0) * t.scale);
        assert!(end(-1.0).distance(Vec3::from(stick.from)) < 1e-5);
        assert!(end(1.0).distance(Vec3::from(stick.to)) < 1e-5);
        assert_eq!((t.scale.x, t.scale.z), (0.1, 0.1));
    }

    #[test]
    fn colours_are_made_linear() {
        assert_eq!(linear(0.0), 0.0);
        assert!((linear(1.0) - 1.0).abs() < 1e-6);
        assert!((linear(0.5) - 0.2140).abs() < 1e-4);
    }
}
