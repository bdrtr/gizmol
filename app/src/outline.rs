//! The box a simulation is in, or a crystal's unit cell, drawn as lines.

use gizmo::prelude::*;
use gizmol_core::model::distance;
use gizmol_core::style::Stick;
use gizmol_core::{Filling, UnitCell};

use crate::draw::stick_copy;

/// A line's thickness, of the box's longest: a pixel or two with all of it in view.
const THIN: f32 = 0.0016;

/// The box's lines.
pub struct Outline {
    lines: Entity,
}

impl Outline {
    /// None drawn.
    pub fn new(world: &mut World) -> Outline {
        let lines = world.spawn_bundle((
            Transform::new(Vec3::ZERO),
            GlobalTransform::default(),
            MeshSource("cylinder".into()),
            // White: each line's colour multiplies it.
            MaterialDesc::new().with_unlit(Vec4::ONE),
            MeshRenderer::new(),
            MeshInstances::default(),
        ));
        Outline { lines }
    }

    /// The set of its lines, for the self-test.
    pub fn lines(&self) -> Entity {
        self.lines
    }

    /// Draws `cell`, or with none nothing, in `ink`, with `origin` at the origin.
    pub fn show(&self, world: &mut World, cell: Option<&UnitCell>, origin: [f64; 3], ink: Vec4) {
        let lines = cell.map_or(Vec::new(), UnitCell::outline);
        let place = |p: [f64; 3]| [0, 1, 2].map(|k| (p[k] - origin[k]) as f32);
        let across = lines.iter().flatten().map(|p| distance(*p, lines[0][0]));
        let radius = THIN * across.fold(0.0, f64::max) as f32;
        let drawn = lines.iter().map(|&[from, to]| {
            let line = Stick {
                atom: 0,
                from: place(from),
                to: place(to),
                radius,
            };
            stick_copy(&line).with_color(ink.truncate())
        });
        let drawn: Vec<_> = drawn.collect();
        world.add_component(self.lines, MeshInstances::compact(drawn));
    }
}

/// What the HUD says of `cell`, drawn: `box 80 × 80 × 120 Å`, with its angles if they are not
/// right.
pub fn said(cell: &UnitCell) -> String {
    // To as many digits as a file has, and none of what rounding left.
    let short = |v: f64, digits: usize| {
        let text = format!("{v:.digits$}");
        let text = text.trim_end_matches('0').trim_end_matches('.');
        text.to_string()
    };
    let name = match cell.filling {
        Filling::Crystal => "unit cell",
        Filling::Box | Filling::Compact => "box",
    };
    let (sides, angles) = cell.sides();
    let mut text = format!("{name} {} Å", sides.map(|v| short(v, 2)).join(" × "));
    let angles = angles.map(|v| short(v, 2));
    if angles != ["90", "90", "90"] {
        text += &format!(" · {}°", angles.join("°, "));
    }
    text
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_box_is_said_by_its_sides_and_the_angles_that_are_not_right() {
        let of = |sides, angles| UnitCell::of_sides(sides, angles).expect("a box");
        let square = of([80.017, 80.0, 120.5], [90.0; 3]);
        assert_eq!(said(&square), "box 80.02 × 80 × 120.5 Å");
        let crystal = of([40.96, 18.65, 22.52], [90.0, 90.77, 90.0]).filled(Filling::Crystal);
        assert_eq!(
            said(&crystal),
            "unit cell 40.96 × 18.65 × 22.52 Å · 90°, 90.77°, 90°"
        );
    }
}
