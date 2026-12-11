//! Very many copies of one shape, a ball or a stick, as the engine's instance sets: one for all of them,
//! or, where there are hundreds of thousands, one for each [part](PART) of the space they fill. The engine
//! draws a part that is in view and leaves out one that is not, and each is made of as many triangles as it
//! is [seen to need](Seen): a virus's two million atoms, all in view, are a few pixels each, and eight
//! triangles are round enough for that; near enough to see that they are not, most of them are out of
//! view.

use std::f32::consts::{PI, TAU};
use std::sync::Arc;

use gizmo::prelude::*;
use gizmo::renderer::Vertex;

use crate::draw::{Detail, DETAILS};

/// What there are copies of: the engine's ball of radius 1, or its cylinder of radius 1 from −1 to 1 on Y.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Form {
    Ball,
    Stick,
}

/// Up to this many copies are one set.
const WHOLE: usize = 200_000;
/// How many copies a part has.
const PART: usize = 8192;
/// How many parts are made anew with another mesh in a frame, at most: each is written to the graphics
/// card again, and the rest wait for the next.
const ANEW: usize = 16;

/// The details after the last of [`DETAILS`], for what is a few pixels across: see [`coarse`].
const ROUGH: usize = DETAILS.len();
const SPECK: usize = ROUGH + 1;
/// The finest a part is made, whatever it is seen as.
const FINEST: usize = 2;
/// How large a copy's radius is seen to be, pixels, from which on each detail is fine enough for it, the
/// finest first.
const FINE_FROM: [(usize, f32); 5] = [(FINEST, 40.0), (3, 20.0), (4, 10.0), (5, 6.0), (ROUGH, 2.5)];
/// Triangles of the parts in view in a window, at most, as far as coarser ones are fewer.
const BUDGET: u64 = 12_000_000;

/// From where it is all seen.
#[derive(Clone, Copy, Debug)]
pub struct Seen {
    /// The camera's place and the way it looks.
    pub eye: Vec3,
    pub forward: Vec3,
    /// How far from that the window's corners are, radians.
    pub corner: f32,
    /// How many pixels what is 1 long at a distance of 1 is.
    pub pixels: f32,
}

/// The copies of one form.
pub struct Copies {
    form: Form,
    material: MaterialDesc,
    parts: Vec<Part>,
    /// Which copy comes when, where there are parts: those near one another together.
    order: Vec<u32>,
    /// Whether they are new, and no one has seen them made of other triangles yet.
    are_new: bool,
}

/// A set, and what is in it.
struct Part {
    entity: Entity,
    /// What its mesh is, of [`DETAILS`], [`ROUGH`] or [`SPECK`].
    detail: usize,
    count: usize,
    /// The sphere its copies are in.
    centre: Vec3,
    reach: f32,
    /// The largest radius of one.
    radius: f32,
}

impl Copies {
    /// None yet, `material` what they will be made of.
    pub fn new(world: &mut World, form: Form, material: MaterialDesc) -> Copies {
        Copies {
            form,
            parts: vec![Part::new(world, form, &material, 0)],
            material,
            order: Vec::new(),
            are_new: true,
        }
    }

    /// The set of all of them, or of the first part.
    pub fn first(&self) -> Entity {
        self.parts[0].entity
    }

    /// Has them made of `material`.
    pub fn set_material(&mut self, world: &mut World, material: MaterialDesc) {
        for part in &self.parts {
            world.add_component(part.entity, material.clone());
        }
        self.material = material;
    }

    /// Draws `copies` and no others, as fine as `detail` while they are one set.
    pub fn show(&mut self, world: &mut World, copies: Vec<MeshInstance>, detail: Detail) {
        let count = match copies.len() {
            0..=WHOLE => 1,
            many => many.div_ceil(PART),
        };
        for part in self.parts.drain(count.min(self.parts.len())..) {
            world.despawn(part.entity);
        }
        if count == 1 {
            self.order = Vec::new();
            let detail = DETAILS.iter().position(|d| *d == detail);
            let part = &mut self.parts[0];
            part.make(world, self.form, detail.unwrap_or(0));
            part.count = copies.len();
            world.add_component(part.entity, MeshInstances::new(copies));
            return;
        }
        // (what moves stays about where it was, and the order as good as it was)
        if self.order.len() != copies.len() {
            self.order = along_a_curve(&copies);
        }
        while self.parts.len() < count {
            let part = Part::new(world, self.form, &self.material, SPECK);
            self.parts.push(part);
        }
        for (part, which) in self.parts.iter_mut().zip(self.order.chunks(PART)) {
            let its: Vec<MeshInstance> = which.iter().map(|&k| copies[k as usize]).collect();
            part.bound(&its);
            world.add_component(part.entity, MeshInstances::new(its));
        }
        self.are_new = true;
    }

    /// Has each part as fine as it is `seen` to need: in a window a few of them a frame, and no finer than
    /// lets it turn; `in_picture`, all of them at once.
    pub fn follow(&mut self, world: &mut World, seen: Seen, in_picture: bool) {
        if self.parts.len() == 1 {
            return;
        }
        let at_once = std::mem::take(&mut self.are_new) || in_picture;
        let form = self.form;
        let in_view = self.parts.iter_mut().filter(|part| part.is_in(seen));
        let mut wanted: Vec<(f32, usize, &mut Part)> = in_view
            .map(|part| {
                let radius = part.seen_from(seen);
                // (one at the edge between two stays what it is, not to change with every breath)
                let detail = match at_once {
                    true => detail_for(radius),
                    false => {
                        (part.detail).clamp(detail_for(radius * 1.2), detail_for(radius / 1.2))
                    }
                };
                (radius, detail, part)
            })
            .collect();
        let triangles = |wanted: &[(f32, usize, &mut Part)]| -> u64 {
            let of = |(_, detail, part): &(f32, usize, &mut Part)| {
                part.count as u64 * triangles(form, *detail)
            };
            wanted.iter().map(of).sum()
        };
        while !in_picture && triangles(&wanted) > BUDGET && wanted.iter().any(|w| w.1 < SPECK) {
            wanted.iter_mut().for_each(|w| w.1 = (w.1 + 1).min(SPECK));
        }
        wanted.retain(|(_, detail, part)| part.detail != *detail);
        wanted.sort_unstable_by(|a, b| b.0.total_cmp(&a.0));
        let count = if at_once { wanted.len() } else { ANEW };
        for (_, detail, part) in wanted.into_iter().take(count) {
            part.make(world, form, detail);
        }
    }
}

impl Part {
    fn new(world: &mut World, form: Form, material: &MaterialDesc, detail: usize) -> Part {
        let entity = world.spawn_bundle((
            Transform::new(Vec3::ZERO),
            GlobalTransform::default(),
            // White: each copy's colour multiplies it.
            material.clone(),
            MeshRenderer::new(),
            MeshInstances::default(),
        ));
        give(world, entity, form, detail);
        Part {
            entity,
            detail,
            count: 0,
            centre: Vec3::ZERO,
            reach: 0.0,
            radius: 0.0,
        }
    }

    /// Has its mesh as fine as `detail`.
    fn make(&mut self, world: &mut World, form: Form, detail: usize) {
        if detail != self.detail {
            give(world, self.entity, form, detail);
            self.detail = detail;
        }
    }

    /// Takes in where `copies` are.
    fn bound(&mut self, copies: &[MeshInstance]) {
        let place = |copy: &MeshInstance| copy.transform.w_axis.truncate();
        let (low, high) = copies.iter().map(place).fold(
            (Vec3::splat(f32::MAX), Vec3::splat(f32::MIN)),
            |(low, high), at| (low.min(at), high.max(at)),
        );
        self.count = copies.len();
        self.centre = (low + high) / 2.0;
        let sides = |copy: &MeshInstance| {
            let t = &copy.transform;
            [t.x_axis, t.y_axis].map(|axis| axis.truncate().length())
        };
        let reach = |copy: &MeshInstance| {
            let [radius, half] = sides(copy);
            place(copy).distance(self.centre) + radius + half
        };
        self.reach = copies.iter().map(reach).fold(0.0, f32::max);
        self.radius = copies.iter().map(|c| sides(c)[0]).fold(0.0, f32::max);
    }

    /// Whether any of it can be in the window.
    fn is_in(&self, seen: Seen) -> bool {
        let to = self.centre - seen.eye;
        let far = to.length();
        if far <= self.reach {
            return true;
        }
        let off = (to.dot(seen.forward) / far).clamp(-1.0, 1.0).acos();
        off - (self.reach / far).asin() < seen.corner
    }

    /// How large the radius of its nearest copy is seen to be at most, pixels.
    fn seen_from(&self, seen: Seen) -> f32 {
        let nearest = self.centre.distance(seen.eye) - self.reach;
        self.radius * seen.pixels / nearest.max(self.radius)
    }
}

/// The coarsest detail that is fine enough for a radius of so many pixels.
fn detail_for(radius: f32) -> usize {
    let is_enough = |&&(_, from): &&(usize, f32)| radius >= from;
    let found = FINE_FROM.iter().find(is_enough);
    found.map_or(SPECK, |(detail, _)| *detail)
}

/// How many triangles one copy is.
fn triangles(form: Form, detail: usize) -> u64 {
    match (form, DETAILS.get(detail)) {
        (Form::Ball, Some(detail)) => detail.ball_triangles(),
        (Form::Stick, Some(detail)) => detail.stick_triangles(),
        (Form::Ball, None) => [20, 8][detail - ROUGH],
        (Form::Stick, None) => [10, 6][detail - ROUGH],
    }
}

/// Gives `entity` the mesh of `form`, as fine as `detail`.
fn give(world: &mut World, entity: Entity, form: Form, detail: usize) {
    // (what it has the engine makes of either is made where there is none)
    world.remove_component::<Mesh>(entity);
    let Some(detail) = DETAILS.get(detail) else {
        world.remove_component::<MeshSource>(entity);
        world.add_component(entity, coarse(form, detail));
        return;
    };
    let named = match form {
        Form::Ball => detail.sphere(),
        Form::Stick => detail.cylinder(),
    };
    world.remove_component::<MeshData>(entity);
    world.add_component(entity, MeshSource(named));
}

/// The coarsest there are: a ball that is an icosahedron or an octahedron, and a stick that is a prism of
/// five sides or three, open at its ends, where others are. Each is as large as the round one is seen to
/// be, on the whole, from every side.
fn coarse(form: Form, detail: usize) -> MeshData {
    let vertex = |position: Vec3, normal: Vec3| Vertex {
        position: position.to_array(),
        normal: normal.to_array(),
        color: [1.0; 4],
        ..Vertex::default()
    };
    let is_speck = detail == SPECK;
    match form {
        Form::Ball => {
            let (corners, faces): (Vec<Vec3>, Vec<[u32; 3]>) = match is_speck {
                true => octahedron(),
                false => icosahedron(),
            };
            // A body without hollows is seen as a fourth of its surface, and the ball as π.
            let area: f32 = faces
                .iter()
                .map(|face| {
                    let [a, b, c] = face.map(|k| corners[k as usize]);
                    (b - a).cross(c - a).length() / 2.0
                })
                .sum();
            let radius = (4.0 * PI / area).sqrt();
            let vertices: Arc<[Vertex]> = corners
                .into_iter()
                .map(|way| vertex(way * radius, way))
                .collect();
            MeshData::changing(vertices).with_indices(faces.into_flattened())
        }
        Form::Stick => {
            let sides = if is_speck { 3 } else { 5 };
            // And a prism as its girth over π, the round one as 2.
            let girth = 2.0 * sides as f32 * (PI / sides as f32).sin();
            let radius = 2.0 * PI / girth;
            let way = |k: u32| {
                let (sin, cos) = (TAU / sides as f32 * k as f32).sin_cos();
                Vec3::new(sin, 0.0, cos)
            };
            let vertices: Arc<[Vertex]> = (0..sides)
                .flat_map(|k| [-1.0, 1.0].map(|y| (way(k), y)))
                .map(|(way, y)| vertex(way * radius + Vec3::Y * y, way))
                .collect();
            let faces = (0..sides).flat_map(|k| {
                let [foot, next] = [2 * k, 2 * ((k + 1) % sides)];
                [foot, next, next + 1, foot, next + 1, foot + 1]
            });
            MeshData::changing(vertices).with_indices(faces.collect::<Vec<u32>>())
        }
    }
}

/// Its corners, 1 from its middle, and its faces, seen from outside counter-clockwise.
fn octahedron() -> (Vec<Vec3>, Vec<[u32; 3]>) {
    let axes = [Vec3::X, Vec3::Y, Vec3::Z];
    let corners: Vec<Vec3> = axes.iter().flat_map(|&axis| [axis, -axis]).collect();
    let faces = hull(&corners);
    (corners, faces)
}

/// The same of an icosahedron.
fn icosahedron() -> (Vec<Vec3>, Vec<[u32; 3]>) {
    let golden = (1.0 + 5.0_f32.sqrt()) / 2.0;
    let mut corners = Vec::new();
    for (one, long) in [
        (1.0, golden),
        (1.0, -golden),
        (-1.0, golden),
        (-1.0, -golden),
    ] {
        corners.push(Vec3::new(0.0, one, long).normalize());
        corners.push(Vec3::new(one, long, 0.0).normalize());
        corners.push(Vec3::new(long, 0.0, one).normalize());
    }
    let faces = hull(&corners);
    (corners, faces)
}

/// The faces of a body with these corners, about the origin, all of whose faces are the same triangle:
/// every three with all the others behind them.
fn hull(corners: &[Vec3]) -> Vec<[u32; 3]> {
    let count = corners.len();
    let mut faces = Vec::new();
    for a in 0..count {
        for b in a + 1..count {
            for c in b + 1..count {
                let across = (corners[b] - corners[a]).cross(corners[c] - corners[a]);
                let out = across * across.dot(corners[a]).signum();
                let is_behind = |d: &Vec3| out.dot(*d - corners[a]) < 1e-4;
                if out.length() > 1e-4 && corners.iter().all(is_behind) {
                    let turned = across.dot(corners[a]) < 0.0;
                    let [b, c] = if turned { [c, b] } else { [b, c] };
                    faces.push([a, b, c].map(|k| k as u32));
                }
            }
        }
    }
    faces
}

/// The copies in an order that has those near one another about together: along a curve through all of the
/// space they are in (Morton's).
fn along_a_curve(copies: &[MeshInstance]) -> Vec<u32> {
    const CELLS: f32 = 1023.0;
    let places = copies.iter().map(|copy| copy.transform.w_axis.truncate());
    let (low, high) = places.clone().fold(
        (Vec3::splat(f32::MAX), Vec3::splat(f32::MIN)),
        |(low, high), at| (low.min(at), high.max(at)),
    );
    let cell = ((high - low).max_element() / CELLS).max(f32::MIN_POSITIVE);
    let spread = |v: f32| {
        // Two zeros before each of the ten digits.
        let v = v as u32;
        let v = (v | v << 16) & 0x0300_00FF;
        let v = (v | v << 8) & 0x0300_F00F;
        let v = (v | v << 4) & 0x030C_30C3;
        (v | v << 2) & 0x0924_9249
    };
    let along = |at: Vec3| {
        let [x, y, z] = ((at - low) / cell).to_array().map(spread);
        x | y << 1 | z << 2
    };
    let mut order: Vec<(u32, u32)> = places.map(along).zip(0..).collect();
    order.sort_unstable();
    order.into_iter().map(|(_, k)| k).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A block of `n`³ balls of radius 1, 3 apart, about the origin.
    fn block(n: i32) -> Vec<MeshInstance> {
        let at = |k: i32| (k as f32 - (n - 1) as f32 / 2.0) * 3.0;
        let places = (0..n * n * n).map(|k| Vec3::new(at(k / n / n), at(k / n % n), at(k % n)));
        let copies = places.map(|at| MeshInstance::new(Mat4::from_translation(at)));
        copies.collect()
    }

    fn from(eye: Vec3) -> Seen {
        Seen {
            eye,
            forward: -eye.normalize(),
            corner: 0.8,
            pixels: 900.0,
        }
    }

    #[test]
    fn the_coarse_ones_are_whole_and_as_large_as_the_round_ones_are_seen() {
        for (form, detail, corners, faces) in [
            (Form::Ball, ROUGH, 12, 20),
            (Form::Ball, SPECK, 6, 8),
            (Form::Stick, ROUGH, 10, 10),
            (Form::Stick, SPECK, 6, 6),
        ] {
            let mesh = coarse(form, detail);
            let place = |k: &u32| Vec3::from(mesh.vertices()[*k as usize].position);
            let indices = mesh.indices().expect("each corner once");
            assert_eq!(mesh.vertices().len(), corners);
            assert_eq!(
                (indices.len() / 3, triangles(form, detail)),
                (faces, faces as u64)
            );
            // Every face looks outwards, and their shadows on a plane are a disc's, or a band's.
            let mut seen = 0.0;
            for face in indices.chunks(3) {
                let [a, b, c] = [0, 1, 2].map(|k| place(&face[k]));
                let across = (b - a).cross(c - a);
                let middle = (a + b + c) / 3.0;
                let out = match form {
                    Form::Ball => middle,
                    Form::Stick => middle - Vec3::Y * middle.y,
                };
                assert!(across.dot(out) > 0.0, "{form:?} {detail}");
                seen += across.length() / 2.0;
            }
            let (seen, round) = match form {
                Form::Ball => (seen / 4.0, PI),
                Form::Stick => (seen / PI, 4.0),
            };
            assert!(
                (seen / round - 1.0).abs() < 1e-4,
                "{form:?} {detail}: {seen}"
            );
        }
    }

    #[test]
    fn what_is_near_is_fine_what_is_far_is_coarse_and_a_few_are_one_set() {
        let mut world = World::new();
        let mut copies = Copies::new(&mut world, Form::Ball, MaterialDesc::new());
        let first = copies.first();
        copies.show(&mut world, block(20), DETAILS[3]);
        assert_eq!((copies.parts.len(), copies.parts[0].detail), (1, 3));
        copies.follow(&mut world, from(Vec3::Z * 1e4), true);
        assert_eq!(copies.parts[0].detail, 3);

        // 216 000 of them, 180 across: every one in a part, and near those that are.
        copies.show(&mut world, block(60), DETAILS[5]);
        let count: usize = copies.parts.iter().map(|part| part.count).sum();
        assert_eq!((copies.parts.len(), count), (27, 216_000));
        let reach: f32 = copies.parts.iter().map(|part| part.reach).sum();
        assert!(reach / 27.0 < 90.0, "{}", reach / 27.0);
        let mut order = copies.order.clone();
        order.sort_unstable();
        assert!(order.into_iter().eq(0..216_000));

        // From far away they are specks; from near, the nearest are fine and the farthest are not, and
        // those behind the camera stay what they were.
        copies.follow(&mut world, from(Vec3::Z * 2000.0), true);
        assert!(copies.parts.iter().all(|part| part.detail == SPECK));
        copies.follow(&mut world, from(Vec3::Z * 100.0), true);
        let finest = copies.parts.iter().map(|part| part.detail).min();
        assert_eq!(finest, Some(FINEST));
        copies.follow(&mut world, from(Vec3::Z * 2000.0), true);
        let away = Seen {
            forward: Vec3::Z,
            ..from(Vec3::Z * 60.0)
        };
        copies.follow(&mut world, away, true);
        let (seen, not): (Vec<&Part>, Vec<&Part>) =
            copies.parts.iter().partition(|p| p.is_in(away));
        assert!(!not.is_empty() && not.iter().all(|part| part.detail == SPECK));
        assert!(!seen.is_empty() && seen.iter().all(|part| part.detail < SPECK));

        // In a window, once they have been seen, a few at a time, and not more than the budget.
        copies.follow(&mut world, from(Vec3::Z * 2000.0), true);
        copies.are_new = false;
        copies.follow(&mut world, from(Vec3::Z * 250.0), false);
        let changed = |copies: &Copies| copies.parts.iter().filter(|p| p.detail != SPECK).count();
        assert_eq!(changed(&copies), ANEW);
        (0..4).for_each(|_| copies.follow(&mut world, from(Vec3::Z * 250.0), false));
        assert!(changed(&copies) > ANEW);
        let all = copies
            .parts
            .iter()
            .map(|p| p.count as u64 * triangles(Form::Ball, p.detail));
        assert!(all.sum::<u64>() <= BUDGET);

        // Few again: the one set there was, and no other left in the world.
        copies.show(&mut world, block(3), DETAILS[0]);
        assert_eq!((copies.parts.len(), copies.first()), (1, first));
        assert_eq!(copies.parts[0].detail, 0);
        assert_eq!(world.query::<&MeshInstances>().iter().count(), 1);
    }
}
