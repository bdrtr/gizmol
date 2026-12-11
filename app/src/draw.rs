//! The engine side of drawing: the [`Shapes`] as two Gizmo instance sets — a sphere per
//! ball, a cylinder per stick, each in its atom's colour — and a cartoon's and each
//! surface's [`TriMesh`], each vertex in its amino acid's or its atom's. The colours are a
//! [`gizmol_core::colour::Colouring`]'s.
//!
//! A set ([`MeshInstances`]) is one entity drawn as one draw, however many copies it holds: a
//! protein's hundred thousand balls and sticks as an entity each cost the engine more per frame
//! than drawing them, and opening it took most of a minute.
//!
//! What is left is the GPU's: every triangle of every copy, twice a frame (depth, then the
//! G-buffer). So the meshes are as fine as a [budget](TRIANGLE_BUDGET) allows ([`Detail`]): round
//! to the last pixel for a small molecule, which fills a figure with a few atoms, the
//! engine's own sphere for thousands of atoms, coarser ones for tens of thousands — a few pixels
//! across when all of them are in view.

use std::sync::Arc;

use gizmo::core::IsHidden;
use gizmo::prelude::*;
use gizmo::renderer::gpu_types::CompactVertex;
use gizmol_core::cartoon::Resolution;
use gizmol_core::mesh::TriMesh;
use gizmol_core::sky::Sky;
use gizmol_core::style::{Ball, Shapes, Stick};

use crate::copies::{Copies, Form, Seen};
use crate::finish::{self, Light};
use crate::skin::Skin;

/// The sets that draw what is balls and sticks, in the [`Shapes`]' order while each is one — `balls` copy
/// `i` is the shapes' ball `i`, `sticks` copy `i` its stick `i` — and the cartoon's and the surfaces'
/// meshes.
pub struct Drawing {
    balls: Copies,
    sticks: Copies,
    ribbons: Entity,
    /// One for each surface drawn at once so far, and one at least.
    surfaces: Vec<Surface>,
    /// The light their materials are for.
    light: Light,
    /// The atoms' colours as they were last given, and as a copy takes them: a run that plays moves
    /// its atoms and colours none, and turning a hundred thousand colours linear takes longer than
    /// placing them.
    colours: (Vec<[f32; 3]>, Vec<Vec4>),
}

/// A mesh that draws a surface, or is hidden.
struct Surface {
    entity: Entity,
    /// What it was last given. It stays the GPU's while it is hidden: a large one takes longer to
    /// upload than a frame lasts.
    given: Option<Arc<TriMesh>>,
}

/// How much of what is inside a see-through surface it hides.
const VEIL: f32 = 0.4;

/// A surface's material, white: each vertex's colour multiplies it.
///
/// See-through, its nearest layer alone is drawn over what is inside: its far side and its inner
/// walls would cover that up again, and the triangles of one mesh come in no order to blend.
pub fn surface_material(see_through: bool, light: Light) -> MaterialDesc {
    let opacity = if see_through { VEIL } else { 1.0 };
    MaterialDesc {
        is_transparent: see_through,
        albedo: Vec4::new(1.0, 1.0, 1.0, opacity),
        ..solid(0.5, light).with_single_layer(see_through)
    }
}

/// A white solid's material, `roughness` rough in a lamp's light. In the others it does not shine: a
/// highlight is a lamp's.
///
/// Drawn once (`drawn_once`): the engine would otherwise draw every triangle twice, the first time for
/// its depth alone, so that the second shades each pixel once. A molecule's triangles are many, small
/// and cheap to shade, and that took longer than it saved: the HIV-1 capsid's balls and sticks 77.5 →
/// 46.9 ms of the graphics card's a frame, its ribbons 12.6 → 8.9, its surface 30.8 → 23.5.
fn solid(roughness: f32, light: Light) -> MaterialDesc {
    let white = MaterialDesc::new().with_drawn_once(true);
    match light {
        Light::Standard => white.with_pbr(Vec4::ONE, roughness, 0.0),
        Light::Soft | Light::Flat => white
            .with_pbr(Vec4::ONE, 1.0, 0.0)
            .with_specular_tint(Vec3::ZERO),
    }
}

/// How rough balls and sticks are.
const ROUGHNESS: f32 = 0.45;

impl Drawing {
    /// Spawns the two sets, empty.
    pub fn new(world: &mut World) -> Self {
        let mut set = |form| Copies::new(world, form, solid(ROUGHNESS, Light::default()));
        Self {
            balls: set(Form::Ball),
            sticks: set(Form::Stick),
            ribbons: new_mesh(world),
            surfaces: vec![Surface::new(world)],
            light: Light::default(),
            colours: Default::default(),
        }
    }

    /// The cartoon's mesh: a `MeshData` while it is drawn.
    pub fn ribbons(&self) -> Entity {
        self.ribbons
    }

    /// The surfaces' meshes: each a `MeshData` once one was drawn, hidden (`IsHidden`) while none
    /// is. One surface alone is the first's.
    pub fn surfaces(&self) -> Vec<Entity> {
        self.surfaces.iter().map(|s| s.entity).collect()
    }

    /// Has all that is drawn from now on lit by `light`.
    pub fn set_light(&mut self, world: &mut World, light: Light) {
        if self.light == light {
            return;
        }
        self.light = light;
        for set in [&mut self.balls, &mut self.sticks] {
            set.set_material(world, solid(ROUGHNESS, light));
        }
        world.add_component(self.ribbons, surface_material(false, light));
    }

    /// Draws the cartoon's `mesh`, if it has triangles, each of its vertices in its owner's colour of
    /// `colours` (sRGB), and as dark as it lies deep under `sky`, if there is one.
    pub fn show_ribbons(
        &self,
        world: &mut World,
        mesh: &TriMesh,
        colours: &[[f32; 3]],
        sky: Option<&Sky>,
    ) {
        let open = sky.map(|sky| sky.of_mesh(mesh));
        let data = (!mesh.is_empty()).then(|| mesh_data(mesh, colours, open.as_deref()));
        show_mesh(world, self.ribbons, data);
    }

    /// Draws `skins`, and no other surface; each that is see-through, over what is inside it.
    pub fn show_surfaces(&mut self, world: &mut World, skins: &[(Skin, bool)]) {
        // Each in the mesh that has it already, if one has; the rest in those left over.
        let mut free: Vec<usize> = (0..self.surfaces.len()).collect();
        let mut left = Vec::new();
        let light = self.light;
        for (skin, see_through) in skins.iter().filter(|(s, _)| !s.data.is_empty()) {
            let has = |&k: &usize| {
                let given = self.surfaces[k].given.as_ref();
                given.is_some_and(|mesh| Arc::ptr_eq(mesh, &skin.mesh))
            };
            match free.iter().position(has) {
                Some(at) => self.surfaces[free.remove(at)].show(world, *see_through, light),
                None => left.push((skin, *see_through)),
            }
        }
        for (skin, see_through) in left {
            let k = if free.is_empty() {
                self.surfaces.push(Surface::new(world));
                self.surfaces.len() - 1
            } else {
                free.remove(0)
            };
            let surface = &mut self.surfaces[k];
            world.add_component(surface.entity, skin.data.clone());
            surface.given = Some(skin.mesh.clone());
            surface.show(world, see_through, light);
        }
        for k in free {
            world.add_component(self.surfaces[k].entity, IsHidden);
        }
    }

    /// The spheres' set: a copy per atom.
    pub fn balls(&self) -> Entity {
        self.balls.first()
    }

    /// The cylinders' set: two copies per line of each bond, or none.
    pub fn sticks(&self) -> Entity {
        self.sticks.first()
    }

    /// Has very many balls and sticks as fine as they are `seen` to need, in a window or `in_picture`.
    pub fn follow(&mut self, world: &mut World, seen: Seen, in_picture: bool) {
        self.balls.follow(world, seen, in_picture);
        self.sticks.follow(world, seen, in_picture);
    }

    /// Draws `shapes`, each in the colour of its atom in `colours` (sRGB), and as dark as it lies deep
    /// under `sky`, if there is one; with meshes as fine as their number allows.
    pub fn show(
        &mut self,
        world: &mut World,
        shapes: &Shapes,
        colours: &[[f32; 3]],
        sky: Option<&Sky>,
    ) {
        let detail = Detail::for_counts(shapes.balls.len(), shapes.sticks.len());
        if self.colours.0 != colours {
            self.colours = (
                colours.to_vec(),
                colours.iter().copied().map(opaque).collect(),
            );
        }
        let open_balls = sky.map(|sky| sky.of_balls(&shapes.balls));
        let open_sticks = sky.map(|sky| {
            let middles: Vec<Ball> = shapes.sticks.iter().map(Stick::middle).collect();
            sky.of_balls(&middles)
        });
        let colour = |atom: u32, open: &Option<Vec<f32>>, k: usize| {
            let light = open
                .as_ref()
                .map_or(1.0, |open| finish::shade_of_ball(open[k]));
            self.colours.1[atom as usize].truncate() * light
        };
        let balls = shapes.balls.iter().enumerate().map(|(k, ball)| {
            let colour = colour(ball.atom, &open_balls, k);
            ball_copy(ball, ball.radius).with_color(colour)
        });
        let balls: Vec<_> = balls.collect();
        let sticks = shapes.sticks.iter().enumerate().map(|(k, stick)| {
            let colour = colour(stick.atom, &open_sticks, k);
            stick_copy(stick).with_color(colour)
        });
        let sticks: Vec<_> = sticks.collect();
        self.balls.show(world, balls, detail);
        self.sticks.show(world, sticks, detail);
    }
}

impl Surface {
    fn new(world: &mut World) -> Surface {
        Surface {
            entity: new_mesh(world),
            given: None,
        }
    }

    fn show(&self, world: &mut World, see_through: bool, light: Light) {
        world.add_component(self.entity, surface_material(see_through, light));
        world.remove_component::<IsHidden>(self.entity);
    }
}

/// An entity for a mesh, with none yet, of the material ribbons and surfaces not seen through have.
pub fn new_mesh(world: &mut World) -> Entity {
    world.spawn_bundle((
        Transform::new(Vec3::ZERO),
        GlobalTransform::default(),
        surface_material(false, Light::default()),
        MeshRenderer::new(),
    ))
}

/// Draws `mesh` as `entity`, or, with `None` or one of no triangles, nothing.
pub fn show_mesh(world: &mut World, entity: Entity, mesh: Option<MeshData>) {
    if let Some(mesh) = mesh.filter(|m| !m.is_empty()) {
        world.add_component(entity, mesh);
    } else {
        world.remove_component::<MeshData>(entity);
        world.remove_component::<Mesh>(entity);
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

/// From finest to coarsest; the third is the engine's own `sphere` and `cylinder`.
pub const DETAILS: [Detail; 6] = [
    Detail {
        stacks: 48,
        slices: 64,
        segments: 48,
    },
    Detail {
        stacks: 24,
        slices: 32,
        segments: 32,
    },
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
        balls as u64 * self.ball_triangles() + sticks as u64 * self.stick_triangles()
    }

    /// Those of one sphere.
    pub fn ball_triangles(&self) -> u64 {
        u64::from(2 * self.stacks * self.slices)
    }

    /// Those of one cylinder.
    pub fn stick_triangles(&self) -> u64 {
        u64::from(4 * self.segments)
    }

    /// The engine's sphere of radius 1, this fine.
    pub fn sphere(&self) -> String {
        format!("sphere_1_{}_{}", self.stacks, self.slices)
    }

    /// The engine's cylinder of radius 1 and height 2, this fine.
    pub fn cylinder(&self) -> String {
        format!("cylinder_1_2_{}", self.segments)
    }
}

/// How finely ribbons are made, from finest to coarsest.
const RESOLUTIONS: [Resolution; 4] = [
    Resolution {
        sections: 8,
        sides: 16,
    },
    Resolution {
        sections: 6,
        sides: 12,
    },
    Resolution {
        sections: 4,
        sides: 8,
    },
    Resolution {
        sections: 3,
        sides: 6,
    },
];

/// Triangles of a cartoon, at most, unless even the coarsest is more.
const RIBBON_BUDGET: u64 = 1_000_000;

/// The finest resolution whose ribbons for `residues` amino acids (or as many triangles' worth of
/// nucleotides) fit the budget; the coarsest when none does.
pub fn resolution_for(residues: usize) -> Resolution {
    RESOLUTIONS
        .into_iter()
        .find(|r| r.triangles(residues) <= RIBBON_BUDGET)
        .unwrap_or(RESOLUTIONS[RESOLUTIONS.len() - 1])
}

/// Triangles of a molecular surface, at most, unless even the coarsest is more.
///
/// What a surface costs the window once it is made is its vertices written out and uploaded, some
/// tens of milliseconds for this many; with twice as many it was no smoother to the eye (4HHB and
/// 1AON side by side, 2026-12-10).
const SURFACE_BUDGET: f64 = 500_000.0;

/// How far apart the points of a surface's grid are, Å: the finest and the coarsest. A water
/// molecule is 2.8 Å across, and no dent it makes is narrower than what is left of that between
/// two atoms: coarser than its radius, pockets would be lost.
const SPACINGS: (f64, f64) = (0.3, 1.4);

/// The grid spacing for the surface of `atoms` atoms: the finest whose triangles fit the budget,
/// within [`SPACINGS`]. A surface is about three triangles a spacing squared, and 6–7 Å² an atom
/// (measured on crambin and 1AON, hydrogens not in the file).
pub fn spacing_for(atoms: usize) -> f64 {
    let (finest, coarsest) = SPACINGS;
    (22.0 * atoms as f64 / SURFACE_BUDGET)
        .sqrt()
        .clamp(finest, coarsest)
}

/// `mesh` as the engine takes it: its vertices, each in its owner's colour of `colours` (sRGB, in
/// the order [`TriMesh::owner`] numbers them), and its triangles as places among them. Each is the
/// darker the less of the light from all around reaches it, where `open` says how much does.
///
/// Kept and uploaded as it is (`MeshData::compact`), each vertex once and in 28 bytes: its place, its
/// normal and its colour are all it has. The analysis the engine gives a lasting mesh — a coarser copy
/// for the distance, whether it closes — took 0.55 s for 1AON's 516 000 triangles and would be redone
/// whenever a trajectory's frame changes. Nor is it a flat list of triangles, with six of each vertex:
/// that took three times as long to upload.
pub fn mesh_data(mesh: &TriMesh, colours: &[[f32; 3]], open: Option<&[f32]>) -> MeshData {
    // Converted once for each owner, not for each of its vertices.
    let colours: Vec<[f32; 3]> = colours.iter().map(|c| c.map(linear)).collect();
    coloured(mesh, open, |v| colours[mesh.owner[v] as usize])
}

/// The same, each vertex in its own of `colours` (sRGB), which blend between them.
pub fn blended_mesh_data(mesh: &TriMesh, colours: &[[f32; 3]], open: Option<&[f32]>) -> MeshData {
    coloured(mesh, open, |v| colours[v].map(linear))
}

/// A mesh for the engine, each vertex in what `colour` says, linear, and as dark as `open` has it.
fn coloured(mesh: &TriMesh, open: Option<&[f32]>, colour: impl Fn(usize) -> [f32; 3]) -> MeshData {
    // Made in place: a list of known length, shared as it is, not copied into an `Arc` after.
    let vertices: Arc<[CompactVertex]> = (0..mesh.positions.len())
        .map(|v| {
            let light = open.map_or(1.0, |open| finish::shade_of_place(open[v]));
            let [red, green, blue] = colour(v).map(|c| c * light);
            let (place, normal) = (mesh.positions[v].into(), mesh.normals[v].into());
            CompactVertex::new(place, normal).with_color(Vec4::new(red, green, blue, 1.0))
        })
        .collect();
    MeshData::compact(vertices).with_indices(mesh.triangles.as_flattened())
}

/// The engine's sphere, whose radius is 1, where `ball` is and of this `radius`.
pub fn ball_copy(ball: &Ball, radius: f32) -> CompactInstance {
    CompactInstance::new(Vec3::splat(radius), Quat::IDENTITY, Vec3::from(ball.centre))
}

/// The engine's cylinder has radius 1 and runs from −1 to 1 on Y: centred on the stick, Y turned
/// along it, stretched to its length.
pub fn stick_copy(stick: &Stick) -> CompactInstance {
    let (from, to) = (Vec3::from(stick.from), Vec3::from(stick.to));
    let along = to - from;
    let length = along.length();
    let rotation = if length > 1e-6 {
        Quat::from_rotation_arc(Vec3::Y, along / length)
    } else {
        Quat::IDENTITY
    };
    CompactInstance::new(
        Vec3::new(stick.radius, length / 2.0, stick.radius),
        rotation,
        (from + to) * 0.5,
    )
}

/// sRGB (the element table's) to linear (what a material takes).
pub(crate) fn linear(c: f32) -> f32 {
    if c <= 0.04045 {
        c / 12.92
    } else {
        ((c + 0.055) / 1.055).powf(2.4)
    }
}

/// An sRGB colour, linear (what a material takes), opaque.
pub(crate) fn opaque(colour: [f32; 3]) -> Vec4 {
    let [r, g, b] = colour.map(linear);
    Vec4::new(r, g, b, 1.0)
}

/// An sRGB colour with an alpha, linear: what the UI's fills and text take.
pub(crate) fn translucent([r, g, b, a]: [f32; 4]) -> Vec4 {
    let [r, g, b] = [r, g, b].map(linear);
    Vec4::new(r, g, b, a)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_stick_s_copy_puts_the_cylinder_s_ends_on_its_own() {
        let stick = Stick {
            atom: 0,
            from: [1.0, 2.0, 3.0],
            to: [1.5, 1.0, 4.0],
            radius: 0.1,
        };
        // To a thousandth of a bond: a copy's scale is a 16-bit float.
        let t = stick_copy(&stick).transform();
        let end = |y: f32| t.transform_point3(Vec3::new(0.0, y, 0.0));
        assert!(end(-1.0).distance(Vec3::from(stick.from)) < 1e-3);
        assert!(end(1.0).distance(Vec3::from(stick.to)) < 1e-3);
        assert!((t.x_axis.truncate().length() - 0.1).abs() < 1e-4);
        assert!((t.z_axis.truncate().length() - 0.1).abs() < 1e-4);
    }

    #[test]
    fn detail_is_the_finest_the_budget_allows() {
        // Crambin: the finest; haemoglobin: the engine's own meshes.
        assert_eq!(Detail::for_counts(327, 674), DETAILS[0]);
        assert_eq!(Detail::for_counts(4_779, 9_264), DETAILS[2]);
        // GroEL–GroES: nothing fits, the coarsest.
        assert_eq!(Detail::for_counts(58_870, 117_740), DETAILS[5]);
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
    fn surfaces_are_as_fine_as_the_budget_allows() {
        // Crambin, hemoglobin, GroEL.
        assert_eq!(spacing_for(327), SPACINGS.0);
        assert!((0.4..0.5).contains(&spacing_for(4384)));
        assert_eq!(spacing_for(58_870), SPACINGS.1);
    }

    #[test]
    fn ribbons_are_as_fine_as_the_budget_allows() {
        // Crambin: the finest; GroEL–GroES, 8 015 amino acids: coarser, within the budget.
        assert_eq!(resolution_for(46), RESOLUTIONS[0]);
        let large = resolution_for(8_015);
        assert!(large.triangles(8_015) <= RIBBON_BUDGET && large != RESOLUTIONS[0]);
        assert_eq!(resolution_for(10_000_000), RESOLUTIONS[3]);
    }

    #[test]
    fn colours_are_made_linear() {
        assert_eq!(linear(0.0), 0.0);
        assert!((linear(1.0) - 1.0).abs() < 1e-6);
        assert!((linear(0.5) - 0.2140).abs() < 1e-4);
    }
}
