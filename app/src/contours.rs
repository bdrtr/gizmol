//! The maps' surfaces and lines, made on threads of their own (in a browser, by a worker of the
//! page's: `host::map_surface`) and drawn. What was made last stays
//! on the screen until what is asked for now is: a level that is dragged is followed as fast as its
//! surface can be made, and the window goes on.

use std::sync::Arc;

use gizmo::core::IsHidden;
use gizmo::prelude::*;
use gizmo::renderer::components::MeshData;
use gizmol_core::contour::Shape;
use gizmol_core::map::{Cut, Map, Near};
use gizmol_core::mesh::TriMesh;
use gizmol_core::style::Stick;

use crate::draw::{self, mesh_data, opaque, stick_copy};
use crate::finish::Light;
use crate::host::{self, Pending};
use crate::maps::Which;

/// The most triangles a surface has, and the most lines a mesh of them: a map that has more is drawn
/// of fewer of its points. A line is twelve triangles.
const MOST_TRIANGLES: usize = 1_000_000;
const MOST_LINES: usize = 250_000;

/// A line as the engine's cylinder of radius 1 and height 2, with three sides: it is a pixel wide.
const LINE: &str = "cylinder_1_2_3";

/// What is drawn of a map on one side of zero.
#[derive(Clone)]
pub struct Wanted {
    /// Which map it is, and whether it is the side under zero.
    pub which: (Which, bool),
    /// The map.
    pub map: Arc<Map>,
    /// The level, under zero on that side.
    pub level: f64,
    /// The atoms it is shown near alone, and how near.
    pub near: Option<(Arc<Vec<[f64; 3]>>, f64)>,
    /// As what.
    pub shape: Shape,
    /// Its colour, sRGB.
    pub colour: [f32; 3],
    /// Whether it is shown.
    pub on: bool,
}

impl Wanted {
    /// Whether it is a surface seen through.
    pub fn is_seen_through(&self) -> bool {
        self.shape == Shape::SeeThrough
    }

    /// Whether the same is drawn for both, but for where its origin is, and whether it is seen
    /// through.
    fn is_made_as(&self, other: &Wanted) -> bool {
        let near = match (&self.near, &other.near) {
            (None, None) => true,
            (Some((a, far)), Some((b, wide))) => far == wide && (Arc::ptr_eq(a, b) || a == b),
            _ => false,
        };
        let lines = |of: &Wanted| of.shape == Shape::Lines;
        near && Arc::ptr_eq(&self.map, &other.map)
            && (self.level, self.colour) == (other.level, other.colour)
            && lines(self) == lines(other)
    }
}

/// What was made of a map.
struct Made {
    drawn: Drawn,
    /// Its place: what its positions are relative to, Å.
    origin: [f64; 3],
    /// Which of the map's points it is of: all, every second, every third.
    every: usize,
}

enum Drawn {
    Mesh(MeshData),
    Lines(Vec<[[f32; 3]; 2]>),
}

/// A map's side, as it is drawn.
struct Side {
    surface: Entity,
    lines: Entity,
    /// What was asked for of what is there, and that.
    made: Option<(Wanted, Made)>,
    making: Option<(Wanted, Pending<Made>)>,
    /// How thick its lines were made.
    thick: f32,
    /// How it is shown: whether it is, as lines, and seen through.
    shown: Option<(bool, bool, bool)>,
}

/// All of them.
#[derive(Default)]
pub struct Contours {
    sides: Vec<((Which, bool), Side)>,
    /// The light their surfaces' material is for.
    light: Light,
}

impl Contours {
    /// Draws `wanted` in `light`, about what is drawn at `centre`, with lines `thick` Å across; what is
    /// not made yet, once it is. Call it each frame.
    pub fn show(
        &mut self,
        world: &mut World,
        wanted: &[Wanted],
        light: Light,
        centre: [f64; 3],
        thick: f32,
    ) {
        if self.light != light {
            self.light = light;
            self.sides
                .iter_mut()
                .for_each(|(_, side)| side.shown = None);
        }
        self.sides.retain(|(which, side)| {
            let is_shown = wanted.iter().any(|w| w.which == *which);
            if !is_shown {
                world.despawn(side.surface);
                world.despawn(side.lines);
            }
            is_shown
        });
        for want in wanted {
            let sides = &mut self.sides;
            let at = sides.iter().position(|(which, _)| *which == want.which);
            let at = at.unwrap_or_else(|| {
                sides.push((want.which.clone(), Side::new(world)));
                sides.len() - 1
            });
            sides[at].1.show(world, want, light, centre, thick);
        }
    }

    /// Whether something is being made.
    pub fn is_behind(&self) -> bool {
        self.sides.iter().any(|(_, side)| side.making.is_some())
    }

    /// Returns once what is being made is done: the next [`show`](Self::show) draws it.
    pub fn wait(&self) {
        let is_at_work = |side: &Side| {
            let making = side.making.as_ref();
            making.is_some_and(|(_, work)| !work.is_done())
        };
        while self.sides.iter().any(|(_, side)| is_at_work(side)) {
            std::thread::sleep(std::time::Duration::from_millis(1));
        }
    }

    /// Which of its points `which` is drawn of, once it is: all, every second, every third.
    pub fn every(&self, which: &Which) -> usize {
        let sides = self.sides.iter().filter(|((of, _), _)| of == which);
        let made = sides.filter_map(|(_, side)| side.made.as_ref());
        made.map(|(_, made)| made.every).max().unwrap_or(1)
    }

    /// What draws `which` on the side that is `under` zero or over it, for the self-test: its surface
    /// and its lines.
    pub fn nodes(&self, which: &Which, under: bool) -> Option<[Entity; 2]> {
        let mut sides = self.sides.iter();
        let (_, side) = sides.find(|((of, side), _)| (of, *side) == (which, under))?;
        Some([side.surface, side.lines])
    }
}

impl Side {
    fn new(world: &mut World) -> Side {
        let lines = world.spawn_bundle((
            Transform::new(Vec3::ZERO),
            GlobalTransform::default(),
            MeshSource(LINE.into()),
            // White: each line's colour multiplies it.
            MaterialDesc::new().with_unlit(Vec4::ONE),
            MeshRenderer::new(),
            MeshInstances::default(),
        ));
        Side {
            surface: draw::new_mesh(world),
            lines,
            made: None,
            making: None,
            thick: 0.0,
            shown: None,
        }
    }

    fn show(
        &mut self,
        world: &mut World,
        want: &Wanted,
        light: Light,
        centre: [f64; 3],
        thick: f32,
    ) {
        if let Some((of, work)) = self.making.take_if(|(_, work)| work.is_done()) {
            // Should making it panic, which says why on stderr, there is nothing to show of it: not
            // the same tried again each frame.
            let made = work.finish().unwrap_or_else(|_| Made {
                drawn: Drawn::Lines(Vec::new()),
                origin: centre,
                every: 1,
            });
            self.take_in(world, &made, of.colour, thick);
            self.made = Some((of, made));
            self.shown = None;
        }
        let is_there = |made: &Option<(Wanted, Made)>| {
            let made = made.as_ref();
            made.is_some_and(|(of, _)| of.is_made_as(want))
        };
        if want.on && self.making.is_none() && !is_there(&self.made) {
            let of = want.clone();
            let work = Pending::awaiting(move || async move { make(&of, centre).await });
            self.making = Some((want.clone(), work));
        }
        let Some((of, made)) = &self.made else {
            return;
        };
        if let Drawn::Lines(lines) = &made.drawn {
            if self.thick != thick {
                self.thick = thick;
                world.add_component(self.lines, copies(lines, of.colour, thick));
            }
        }
        let place = Vec3::from([0, 1, 2].map(|k| (made.origin[k] - centre[k]) as f32));
        for node in [self.surface, self.lines] {
            let mut transforms = world.query_mut::<&mut Transform>();
            let moved = transforms.get_mut(node).filter(|t| t.position != place);
            if let Some(mut transform) = moved {
                transform.position = place;
            }
        }
        let are_lines = matches!(made.drawn, Drawn::Lines(_));
        let shown = (want.on, are_lines, want.is_seen_through());
        if self.shown != Some(shown) {
            self.shown = Some(shown);
            for (node, there) in [(self.surface, !are_lines), (self.lines, are_lines)] {
                match there && want.on {
                    true => world.remove_component::<IsHidden>(node),
                    false => world.add_component(node, IsHidden),
                };
            }
            world.add_component(self.surface, draw::surface_material(shown.2, light));
        }
    }

    /// Gives the engine what was made.
    fn take_in(&mut self, world: &mut World, made: &Made, colour: [f32; 3], thick: f32) {
        match &made.drawn {
            Drawn::Mesh(data) => {
                draw::show_mesh(world, self.surface, Some(data.clone()));
                world.add_component(self.lines, MeshInstances::default());
            }
            Drawn::Lines(lines) => {
                draw::show_mesh(world, self.surface, None);
                world.add_component(self.lines, copies(lines, colour, thick));
                self.thick = thick;
            }
        }
    }
}

/// Makes what `want` asks for, ready for the engine, its positions relative to `origin`.
async fn make(want: &Wanted, origin: [f64; 3]) -> Made {
    let (net, every) = net(want, origin).await;
    let drawn = match net {
        Net::Lines(lines) => Drawn::Lines(lines),
        Net::Surface(mesh) => Drawn::Mesh(mesh_data(&mesh, &[want.colour; 2], None).prepared()),
    };
    Made {
        drawn,
        origin,
        every,
    }
}

/// What is made of a map, by itself.
pub enum Net {
    /// Triangles.
    Surface(TriMesh),
    /// The two ends of each line.
    Lines(Vec<[[f32; 3]; 2]>),
}

/// Makes what `want` asks for, its positions relative to `origin`, and says of which of the map's points:
/// all, every second, every third.
pub async fn net(want: &Wanted, origin: [f64; 3]) -> (Net, usize) {
    let near = want.near.as_ref().map(|(points, reach)| Near {
        points,
        reach: *reach,
    });
    let cut = Cut {
        level: want.level,
        near,
        origin,
        most: MOST_TRIANGLES,
    };
    match want.shape {
        Shape::Lines => {
            // (a net has as many lines as triangles, or so)
            let cut = Cut {
                most: MOST_LINES,
                ..cut
            };
            let shown = host::map_lines(&want.map, &cut).await;
            (Net::Lines(shown.drawn), shown.every)
        }
        Shape::Surface | Shape::SeeThrough => {
            let shown = host::map_surface(&want.map, &cut).await;
            (Net::Surface(shown.drawn), shown.every)
        }
    }
}

/// The lines as the engine's copies.
fn copies(lines: &[[[f32; 3]; 2]], colour: [f32; 3], thick: f32) -> MeshInstances {
    let colour = opaque(colour).truncate();
    let copies = lines.iter().map(|&[from, to]| {
        let line = Stick {
            atom: 0,
            from,
            to,
            radius: thick / 2.0,
        };
        stick_copy(&line).with_color(colour)
    });
    MeshInstances::compact(copies.collect::<Vec<_>>())
}
