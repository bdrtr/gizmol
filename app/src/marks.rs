//! The atoms picked, marked in the picture: a halo round each, drawn over everything so that it is
//! found again behind other atoms once the system is turned, and beside it the number the HUD
//! lists it by.

use gizmo::prelude::*;
use gizmo::renderer::components::{Text, TextAnchor, TextSpace};
use gizmo::renderer::text::FontId;
use gizmol_core::pick::Picks;
use gizmol_core::style::Ball;

/// The halos' colour, linear: a warm yellow, seen through.
const HALO: Vec4 = Vec4::new(1.0, 0.6, 0.05, 0.35);
/// How much larger than its ball a halo is: this factor, then this many Å more.
const HALO_SCALE: f32 = 1.3;
const HALO_MARGIN: f32 = 0.15;
/// The numbers' size, pixels.
const NUMBER_PX: f32 = 22.0;
/// Pixels between a halo's edge and its number.
const NUMBER_GAP: f32 = 4.0;

/// A set of halos and a number for each atom that can be picked at once.
pub struct Marks {
    halos: Entity,
    numbers: [Entity; Picks::MAX],
    /// The balls the halos are round now.
    shown: Vec<Ball>,
}

impl Marks {
    /// Spawns the halos' set, empty, and the numbers, blank.
    pub fn new(world: &mut World, font: FontId) -> Self {
        let halos = world.spawn_bundle((
            Transform::new(Vec3::ZERO),
            GlobalTransform::default(),
            MeshSource("sphere".into()),
            MaterialDesc::new().with_unlit(HALO).with_on_top(true),
            MeshRenderer::new(),
            MeshInstances::default(),
        ));
        let numbers = std::array::from_fn(|_| {
            world
                .spawn_bundle((Text::screen("", font, NUMBER_PX, Vec2::ZERO)
                    .with_anchor(TextAnchor::CenterLeft),))
        });
        Self {
            halos,
            numbers,
            shown: Vec::new(),
        }
    }

    /// The halos' set: a copy per atom picked.
    pub fn halos(&self) -> Entity {
        self.halos
    }

    /// The numbers' texts: number `k + 1` is the `k`-th atom picked, blank when there is none.
    pub fn numbers(&self) -> &[Entity] {
        &self.numbers
    }

    /// Marks `balls`, the picked atoms' in the order they were picked: the halos, when the balls
    /// changed, and every frame the numbers where the balls are in the window now, each just past
    /// its halo on the side `right` points to (the camera's right), in `ink`.
    pub fn show(&mut self, world: &mut World, balls: &[Ball], right: Vec3, ink: Vec4) {
        if balls != self.shown.as_slice() {
            let halos: Vec<MeshInstance> = balls
                .iter()
                .map(|ball| {
                    MeshInstance::new(Mat4::from_scale_rotation_translation(
                        Vec3::splat(halo_radius(ball)),
                        Quat::IDENTITY,
                        Vec3::from(ball.centre),
                    ))
                })
                .collect();
            world.add_component(self.halos, MeshInstances::new(halos));
            self.shown = balls.to_vec();
        }
        let places: Vec<Option<Vec2>> = (0..Picks::MAX)
            .map(|k| {
                let ball = balls.get(k)?;
                let edge = Vec3::from(ball.centre) + right * halo_radius(ball);
                gizmo::pointer::world_to_screen(world, edge)
            })
            .collect();
        let mut texts = world.query_mut::<&mut Text>();
        for (k, (&number, place)) in self.numbers.iter().zip(places).enumerate() {
            let Some(mut text) = texts.get_mut(number) else {
                continue;
            };
            let (content, position) = match place {
                Some(at) => ((k + 1).to_string(), at + Vec2::new(NUMBER_GAP, 0.0)),
                None => (String::new(), Vec2::ZERO),
            };
            let space = TextSpace::Screen { position };
            if text.content != content {
                text.content = content;
            }
            if text.space != space {
                text.space = space;
            }
            if text.color != ink {
                text.color = ink;
            }
        }
    }
}

/// A halo's radius about its ball, Å.
fn halo_radius(ball: &Ball) -> f32 {
    ball.radius * HALO_SCALE + HALO_MARGIN
}
