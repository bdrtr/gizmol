//! The engine side of drawing: the [`Shapes`] as two Gizmo instance sets — a sphere per
//! ball, a cylinder per stick, each in its atom's colour — and a cartoon's and each
//! surface's [`TriMesh`], each vertex in its amino acid's or its atom's. The colours are a
//! [`gizmol_core::colour::Colouring`]'s.
//!
//! A set ([`MeshInstances`]) is one entity drawn as one draw, however many copies it holds: a
//! protein's hundred thousand balls and sticks as an entity each cost the engine more per frame
//! than drawing them, and opening it took most of a minute.
//!
//! And each copy is drawn as the round shape it stands for, not as triangles (an impostor): four
//! corners, and each pixel within them the ball or the stick where that pixel's ray meets it. Round to
//! the last pixel in a figure of a few atoms, and a virus's two million no dearer than a few pixels
//! each.

use std::sync::Arc;

use gizmo::core::IsHidden;
use gizmo::prelude::*;
use gizmo::renderer::gpu_types::CompactVertex;
use gizmol_core::cartoon::Resolution;
pub(crate) use gizmol_core::colour::linear;
use gizmol_core::mesh::TriMesh;
use gizmol_core::sky::Sky;
use gizmol_core::style::{Ball, Shapes, Stick};

use crate::copies::{Copies, Form};
use crate::finish::{self, Light};
use crate::skin::Skin;

/// The sets that draw what is balls and sticks, in the [`Shapes`]' order while each is one — `balls` copy
/// `i` is the shapes' ball `i`, `sticks` copy `i` its stick `i` — and the cartoon's and the surfaces'
/// meshes.
pub struct Drawing {
    balls: Copies,
    sticks: Copies,
    /// What fills the pockets drawn: a ball for each of their alpha spheres.
    rooms: Copies,
    /// The arrows of a motion.
    arrows: Entity,
    /// The polyhedra about atoms: their faces, which are seen through.
    polyhedra: Entity,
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

/// How much of what is behind it a surface hides.
pub fn opacity(see_through: bool) -> f32 {
    if see_through {
        VEIL
    } else {
        1.0
    }
}

/// A surface's material, white: each vertex's colour multiplies it.
///
/// See-through, its nearest layer alone is drawn over what is inside: its far side and its inner
/// walls would cover that up again, and the triangles of one mesh come in no order to blend.
pub fn surface_material(see_through: bool, light: Light) -> MaterialDesc {
    let opacity = opacity(see_through);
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
            rooms: set(Form::Ball),
            ribbons: new_mesh(world),
            arrows: new_mesh(world),
            polyhedra: new_veil(world),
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
        for set in [&mut self.balls, &mut self.sticks, &mut self.rooms] {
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

    /// Draws `arrows`, if it has triangles, all in `colour` (sRGB).
    pub fn show_arrows(&self, world: &mut World, arrows: &TriMesh, colour: [f32; 3]) {
        let owners = arrows
            .owner
            .iter()
            .max()
            .map_or(0, |last| *last as usize + 1);
        let colours = vec![colour; owners];
        let data = (!arrows.is_empty()).then(|| mesh_data(arrows, &colours, None));
        show_mesh(world, self.arrows, data);
    }

    /// Draws `polyhedra`, if it has triangles, each solid in its own of `colours` (sRGB).
    pub fn show_polyhedra(&self, world: &mut World, polyhedra: &TriMesh, colours: &[[f32; 3]]) {
        let data = (!polyhedra.is_empty()).then(|| mesh_data(polyhedra, colours, None));
        show_mesh(world, self.polyhedra, data);
    }

    /// The polyhedra's mesh: a `MeshData` while some are drawn.
    pub fn polyhedra(&self) -> Entity {
        self.polyhedra
    }

    /// The arrows' mesh: a `MeshData` while some are drawn.
    pub fn arrows(&self) -> Entity {
        self.arrows
    }

    /// Draws `rooms`, the balls that fill the pockets, each in its colour (sRGB), and no others.
    pub fn show_rooms(&mut self, world: &mut World, rooms: &[(Ball, [f32; 3])]) {
        let copies = rooms.iter().map(|(ball, colour)| {
            ball_copy(ball, ball.radius).with_color(opaque(*colour).truncate())
        });
        self.rooms.show(world, copies.collect(), !rooms.is_empty());
    }

    /// The set of those balls.
    pub fn rooms(&self) -> Entity {
        self.rooms.first()
    }

    /// The cylinders' set: two copies per line of each bond, or none.
    pub fn sticks(&self) -> Entity {
        self.sticks.first()
    }

    /// Draws `shapes`, each in the colour of its atom in `colours` (sRGB), and as dark as it lies deep
    /// under `sky`, if there is one.
    pub fn show(
        &mut self,
        world: &mut World,
        shapes: &Shapes,
        colours: &[[f32; 3]],
        sky: Option<&Sky>,
    ) {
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
        self.balls.show(world, balls, crowded(&shapes.balls));
        self.sticks.show(world, sticks, false);
    }
}

/// Balls this big on average (Å) or more hide most of one another: atoms drawn space-filling are,
/// at van der Waals' radii of 1.2 to 2 — not those of balls and sticks, a quarter as big, or
/// licorice's, as thick as a stick, which show between one another, as sticks do.
const CROWDED: f32 = 1.0;

/// Whether `balls` are so big that most hide behind others: then the graphics card is asked to
/// leave out those that are hidden, as it can find them (`Copies::show`), which costs it more than
/// it spares where most show.
fn crowded(balls: &[Ball]) -> bool {
    let sum: f32 = balls.iter().map(|ball| ball.radius).sum();
    !balls.is_empty() && sum >= CROWDED * balls.len() as f32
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

/// A mesh that is seen through, as a see-through surface is: its nearest layer over what is inside.
pub fn new_veil(world: &mut World) -> Entity {
    world.spawn_bundle((
        Transform::new(Vec3::ZERO),
        GlobalTransform::default(),
        surface_material(true, Light::default()),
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
    fn atoms_space_filling_are_crowded_and_balls_and_sticks_are_not() {
        use gizmol_core::element::Element;
        use gizmol_core::style::Style;
        let balls = |style: Style, atoms: &[Element]| -> Vec<Ball> {
            let ball = |(k, &atom): (usize, &Element)| {
                let particle = gizmol_core::Particle::Atom(atom);
                style.ball(particle, [k as f64, 0.0, 0.0], [0.0; 3], k as u32)
            };
            atoms.iter().enumerate().map(ball).collect()
        };
        let protein = [
            Element::H,
            Element::C,
            Element::N,
            Element::O,
            Element::H,
            Element::C,
        ];
        assert!(crowded(&balls(Style::SpaceFilling, &protein)));
        // Hydrogens alone, the smallest there are.
        assert!(crowded(&balls(Style::SpaceFilling, &[Element::H; 4])));
        for style in [Style::BallAndStick, Style::Licorice, Style::Cartoon] {
            assert!(!crowded(&balls(style, &protein)), "{style:?}");
        }
        assert!(!crowded(&[]));
    }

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
