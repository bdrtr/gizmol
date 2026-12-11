//! The atoms picked, marked in the picture: a halo round each, drawn over everything so that it is
//! found again behind other atoms once the system is turned, and beside it the number the HUD
//! lists it by. And what is selected: a dot on each of its atoms, or on its ribbon.

use gizmo::prelude::*;
use gizmo::renderer::components::{Text, TextAnchor, TextSpace};
use gizmo::renderer::text::FontId;
use gizmol_core::pick::Picks;
use gizmol_core::style::Ball;

use crate::widgets;

/// The halos' colour, linear: a warm yellow, seen through.
const HALO: Vec4 = Vec4::new(1.0, 0.6, 0.05, 0.35);
/// How much larger than its ball a halo is: this factor, then this many Å more.
const HALO_SCALE: f32 = 1.3;
const HALO_MARGIN: f32 = 0.15;
/// What is selected is marked in this colour, linear: a green no style or element is drawn in.
const DOTS: Vec4 = Vec4::new(0.05, 1.0, 0.3, 1.0);
/// The dots' mesh: a few triangles each, since a whole protein can be selected.
const DOT_MESH: &str = "sphere_1_4_8";
/// The numbers' size, pixels.
const NUMBER_PX: f32 = 22.0;
/// Pixels between a halo's edge and its number.
const NUMBER_GAP: f32 = 4.0;

/// A set of halos and a number for each atom that can be picked at once.
pub struct Marks {
    halos: Entity,
    dots: Entity,
    numbers: [Entity; Picks::MAX],
    /// The balls the halos are round now.
    shown: Vec<Option<Ball>>,
}

impl Marks {
    /// Spawns the halos' set, empty, and the numbers, blank.
    pub fn new(world: &mut World, font: FontId) -> Self {
        let mut set = |mesh: &str, colour: Vec4| {
            world.spawn_bundle((
                Transform::new(Vec3::ZERO),
                GlobalTransform::default(),
                MeshSource(mesh.into()),
                MaterialDesc::new().with_unlit(colour).with_on_top(true),
                MeshRenderer::new(),
                MeshInstances::default(),
            ))
        };
        let (dots, halos) = (set(DOT_MESH, DOTS), set("sphere", HALO));
        let numbers = std::array::from_fn(|_| {
            world
                .spawn_bundle((Text::screen("", font, NUMBER_PX, Vec2::ZERO)
                    .with_anchor(TextAnchor::CenterLeft),))
        });
        Self {
            halos,
            dots,
            numbers,
            shown: Vec::new(),
        }
    }

    /// The halos' set: a copy per atom picked.
    pub fn halos(&self) -> Entity {
        self.halos
    }

    /// The dots' set: a copy for each place marked on what is selected.
    pub fn dots(&self) -> Entity {
        self.dots
    }

    /// Marks what is selected with `dots`.
    pub fn show_selected(&self, world: &mut World, dots: &[Ball]) {
        let dots: Vec<MeshInstance> = dots.iter().map(|dot| copy(dot, dot.radius)).collect();
        world.add_component(self.dots, MeshInstances::new(dots));
    }

    /// The numbers' texts: number `k + 1` is the `k`-th atom picked, blank when there is none.
    pub fn numbers(&self) -> &[Entity] {
        &self.numbers
    }

    /// Marks `balls`, the picked atoms' in the order they were picked, none for one that is not in the
    /// frame: the halos, when the balls changed, and every frame the numbers where the balls are in the window now, each just past
    /// its halo on the side `right` points to (the camera's right), in `ink`.
    pub fn show(&mut self, world: &mut World, balls: &[Option<Ball>], right: Vec3, ink: Vec4) {
        if balls != self.shown.as_slice() {
            let here = balls.iter().flatten();
            let halos = here.map(|ball| copy(ball, halo_radius(ball)));
            let halos: Vec<MeshInstance> = halos.collect();
            world.add_component(self.halos, MeshInstances::new(halos));
            self.shown = balls.to_vec();
        }
        let places: Vec<Option<Vec2>> = (0..Picks::MAX)
            .map(|k| {
                let ball = balls.get(k)?.as_ref()?;
                let edge = Vec3::from(ball.centre) + right * halo_radius(ball);
                gizmo::pointer::world_to_screen(world, edge)
            })
            .collect();
        let size = NUMBER_PX * widgets::zoom(world);
        let gap = NUMBER_GAP * widgets::scale(world);
        let mut texts = world.query_mut::<&mut Text>();
        for (k, (&number, place)) in self.numbers.iter().zip(places).enumerate() {
            let Some(mut text) = texts.get_mut(number) else {
                continue;
            };
            let (content, position) = match place {
                Some(at) => ((k + 1).to_string(), at + Vec2::new(gap, 0.0)),
                None => (String::new(), Vec2::ZERO),
            };
            let space = TextSpace::Screen { position };
            if text.content != content {
                text.content = content;
            }
            if text.space != space {
                text.space = space;
            }
            if text.color != ink || text.size_px != size {
                (text.color, text.size_px) = (ink, size);
            }
        }
    }
}

/// A copy of a sphere of radius 1 where `ball` is, of this radius.
fn copy(ball: &Ball, radius: f32) -> MeshInstance {
    MeshInstance::new(Mat4::from_scale_rotation_translation(
        Vec3::splat(radius),
        Quat::IDENTITY,
        Vec3::from(ball.centre),
    ))
}

/// A halo's radius about its ball, Å.
fn halo_radius(ball: &Ball) -> f32 {
    ball.radius * HALO_SCALE + HALO_MARGIN
}
