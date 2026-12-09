//! The viewer: a trajectory drawn as balls and sticks, played frame by frame, and read again
//! whenever its file changes — so a running simulation can be watched as it writes.

use std::path::{Path, PathBuf};

use gizmo::app::hot_data::{poll_resource, HotData};
use gizmo::core::input::{mouse, Input};
use gizmo::prelude::*;
use gizmo::renderer::components::{Text, TextAnchor};
use gizmo::renderer::text::FontId;
use gizmo::simple::{sync_transforms, SimpleSceneState};
use gizmol_core::{bonds, Element, Trajectory};

use crate::orbit::Orbit;

/// A ball's radius as a fraction of its element's van der Waals radius.
pub const BALL: f32 = 0.25;
/// A stick's radius, Å.
pub const STICK: f32 = 0.12;
/// Frames played per second.
pub const PLAY_FPS: f32 = 30.0;

/// What is shown.
#[derive(Clone)]
pub enum Source {
    /// A file, watched: read again when it changes.
    File(PathBuf),
    /// A built-in molecule, under a name.
    Sample(&'static str, Trajectory),
}

/// The scene, kept as a resource.
pub struct View {
    /// The file's name, or the sample's.
    pub name: String,
    /// What is drawn.
    pub trajectory: Trajectory,
    /// Found in the first frame and kept for the others: a trajectory's topology does not change
    /// when an atom strays, and a bond that flickered in and out from frame to frame would hide
    /// what the atoms are doing.
    pub bonds: Vec<(u32, u32)>,
    /// One ball per atom, in file order.
    pub atoms: Vec<Entity>,
    /// Two sticks per bond: the half at its first atom, then the half at its second.
    pub sticks: Vec<Entity>,
    /// The frame shown, from 0.
    pub frame: usize,
    /// Whether the frames advance by themselves.
    pub playing: bool,
    /// The camera's place.
    pub orbit: Orbit,
    /// The camera.
    pub camera: Entity,
    centre: [f64; 3],
    radius: f32,
    clock: f32,
    placed: Option<usize>,
    sun: Entity,
    hud: Entity,
    watching: bool,
}

fn linear(c: f32) -> f32 {
    if c <= 0.04045 {
        c / 12.92
    } else {
        ((c + 0.055) / 1.055).powf(2.4)
    }
}

/// An element's colour (sRGB in the table) as the linear albedo a material takes.
fn material(element: Element) -> MaterialDesc {
    let [r, g, b] = element.color().map(linear);
    MaterialDesc::new().with_pbr(Vec4::new(r, g, b, 1.0), 0.45, 0.0)
}

fn shape(world: &mut World, mesh: &str, element: Element) -> Entity {
    world.spawn_bundle((
        Transform::new(Vec3::ZERO),
        GlobalTransform::default(),
        MeshSource(mesh.into()),
        material(element),
        MeshRenderer::new(),
    ))
}

/// Spawns the balls and sticks of `view.trajectory`, despawning any from before.
fn build(world: &mut World, view: &mut View) {
    for entity in view.atoms.drain(..).chain(view.sticks.drain(..)) {
        world.despawn(entity);
    }
    let t = &view.trajectory;
    view.bonds = bonds::detect(&t.elements, &t.frames[0].positions);
    let (centre, radius) = t.bounds();
    (view.centre, view.radius) = (centre, radius as f32);
    for &element in &t.elements {
        view.atoms.push(shape(world, "sphere", element));
    }
    for &(i, j) in &view.bonds {
        for k in [i, j] {
            view.sticks
                .push(shape(world, "cylinder", t.elements[k as usize]));
        }
    }
    view.frame = view.frame.min(t.frames.len() - 1);
    view.placed = None;
}

/// Moves the balls and sticks to the frame shown, if they are not there already.
fn place(world: &mut World, view: &mut View) {
    if view.placed == Some(view.frame) {
        return;
    }
    let t = &view.trajectory;
    let c = view.centre;
    let positions: Vec<Vec3> = t.frames[view.frame]
        .positions
        .iter()
        .map(|p| {
            Vec3::new(
                (p[0] - c[0]) as f32,
                (p[1] - c[1]) as f32,
                (p[2] - c[2]) as f32,
            )
        })
        .collect();
    let mut transforms = world.query_mut::<&mut Transform>();
    for ((&entity, element), &p) in view.atoms.iter().zip(&t.elements).zip(&positions) {
        if let Some(mut tr) = transforms.get_mut(entity) {
            tr.position = p;
            tr.scale = Vec3::splat(element.vdw_radius() as f32 * BALL);
        }
    }
    for (k, &(i, j)) in view.bonds.iter().enumerate() {
        let (a, b) = (positions[i as usize], positions[j as usize]);
        let mid = (a + b) * 0.5;
        for (half, (from, to)) in [(a, mid), (mid, b)].into_iter().enumerate() {
            let Some(mut tr) = transforms.get_mut(view.sticks[2 * k + half]) else {
                continue;
            };
            // The cylinder is 2 long on +Y: centre it on the half, turn +Y along it, stretch it.
            let along = to - from;
            let length = along.length();
            tr.position = (from + to) * 0.5;
            tr.rotation = if length > 1e-6 {
                Quat::from_rotation_arc(Vec3::Y, along / length)
            } else {
                Quat::IDENTITY
            };
            tr.scale = Vec3::new(STICK, length / 2.0, STICK);
        }
    }
    view.placed = Some(view.frame);
}

/// Puts the camera on its orbit, and the light just above and beside it: what faces the viewer
/// is lit, however the system is turned.
fn aim(world: &mut World, view: &View) {
    let rotation = view.orbit.rotation();
    let mut transforms = world.query_mut::<&mut Transform>();
    if let Some(mut t) = transforms.get_mut(view.camera) {
        t.position = view.orbit.eye();
        t.rotation = rotation;
    }
    if let Some(mut t) = transforms.get_mut(view.sun) {
        t.rotation = rotation * Quat::from_rotation_y(0.35) * Quat::from_rotation_x(-0.45);
    }
}

fn hud_text(world: &World, view: &View) -> String {
    let t = &view.trajectory;
    let n = t.frames.len();
    let mut text = format!(
        "{} · {} atoms · {} bonds",
        view.name,
        t.elements.len(),
        view.bonds.len()
    );
    if n > 1 {
        let playing = if view.playing { " (playing)" } else { "" };
        text += &format!(" · frame {}/{n}{playing}", view.frame + 1);
    }
    let comment = &t.frames[view.frame].comment;
    if !comment.is_empty() {
        text += &format!("\n{comment}");
    }
    let mut missing: Vec<&str> = t
        .elements
        .iter()
        .filter(|e| !e.has_data())
        .map(|e| e.symbol())
        .collect();
    missing.sort_unstable();
    missing.dedup();
    if !missing.is_empty() {
        text += &format!(
            "\nno radii or colour for {} yet: drawn magenta",
            missing.join(", ")
        );
    }
    let refused = world
        .get_resource::<HotData<Trajectory>>()
        .and_then(|d| d.error().map(str::to_owned));
    if let Some(error) = refused {
        text += &format!("\nthe file was refused; showing what was last read:\n{error}");
    }
    text += "\ndrag: turn · wheel: zoom · R: reset view";
    if n > 1 {
        text += " · space: play · left/right: step · Home/End";
    }
    text
}

fn file_name(path: &Path) -> String {
    path.file_name().map_or_else(
        || path.display().to_string(),
        |n| n.to_string_lossy().into_owned(),
    )
}

/// Builds the scene for `source`. A file that cannot be read is an error; once read, it is
/// watched, and a later version that cannot be read leaves the last one shown.
pub fn setup(world: &mut World, font: FontId, source: Source) -> Result<(), String> {
    let (name, trajectory, watching) = match source {
        Source::File(path) => {
            let data = HotData::load([path.clone()], |paths: &[PathBuf]| {
                gizmol_core::read(&paths[0])
            })?;
            let trajectory = data.get().clone();
            world.insert_resource(data);
            (file_name(&path), trajectory, true)
        }
        Source::Sample(name, trajectory) => (name.to_string(), trajectory, false),
    };
    let camera = world.spawn_bundle(CameraBundle {
        primary: true,
        ..Default::default()
    });
    let sun = world.spawn_bundle((
        Transform::new(Vec3::ZERO),
        GlobalTransform::default(),
        DirectionalLight::new(Vec3::ONE, 3.0, LightRole::Sun),
    ));
    let hud = world.spawn_bundle((Text::pinned(
        "",
        font,
        18.0,
        TextAnchor::TopLeft,
        Vec2::new(16.0, 16.0),
    ),));
    let (_, radius) = trajectory.bounds();
    let mut view = View {
        name,
        trajectory,
        bonds: Vec::new(),
        atoms: Vec::new(),
        sticks: Vec::new(),
        frame: 0,
        playing: false,
        orbit: Orbit::framing(radius as f32),
        camera,
        centre: [0.0; 3],
        radius: radius as f32,
        clock: 0.0,
        placed: None,
        sun,
        hud,
        watching,
    };
    build(world, &mut view);
    draw(world, &mut view);
    world.insert_resource(view);
    sync_transforms(world);
    Ok(())
}

/// Moves the drawing to the view: the frame shown, the camera, the text.
fn draw(world: &mut World, view: &mut View) {
    place(world, view);
    aim(world, view);
    let text = hud_text(world, view);
    if let Some(mut hud) = world.query_mut::<&mut Text>().get_mut(view.hud) {
        if hud.content != text {
            hud.content = text;
        }
    }
}

/// One frame: a reloaded file, the keys, the mouse, the playback, then the drawing moved.
pub fn update(world: &mut World, _state: &mut SimpleSceneState, dt: f32, input: &Input) {
    let Some(mut view) = world.remove_resource::<View>() else {
        return;
    };
    if view.watching && poll_resource::<Trajectory>(world, dt).is_some() {
        let fresh = world
            .get_resource::<HotData<Trajectory>>()
            .filter(|d| d.error().is_none())
            .map(|d| d.get().clone());
        if let Some(trajectory) = fresh {
            // At the last frame, stay at the last: a simulation appending frames is followed.
            let following = view.frame + 1 == view.trajectory.frames.len();
            view.trajectory = trajectory;
            if following {
                view.frame = view.trajectory.frames.len() - 1;
            }
            build(world, &mut view);
        }
    }

    let n = view.trajectory.frames.len();
    let key = |k: KeyCode| input.is_key_just_pressed(k as u32);
    if key(KeyCode::Space) && n > 1 {
        view.playing = !view.playing;
        view.clock = 0.0;
    }
    let step = [
        (KeyCode::ArrowRight, (view.frame + 1).min(n - 1)),
        (KeyCode::ArrowLeft, view.frame.saturating_sub(1)),
        (KeyCode::Home, 0),
        (KeyCode::End, n - 1),
    ]
    .into_iter()
    .find(|&(k, _)| key(k));
    if let Some((_, frame)) = step {
        view.playing = false;
        view.frame = frame;
    }
    if key(KeyCode::KeyR) {
        view.orbit = Orbit::framing(view.radius);
    }
    if view.playing {
        view.clock += dt;
        let period = 1.0 / PLAY_FPS;
        while view.clock >= period {
            view.clock -= period;
            view.frame = (view.frame + 1) % n;
        }
    }
    if input.is_mouse_button_pressed(mouse::LEFT) {
        let (dx, dy) = input.mouse_delta();
        view.orbit.drag(dx, dy);
    }
    let notches = input.mouse_scroll();
    if notches != 0.0 {
        view.orbit.zoom(notches);
    }

    draw(world, &mut view);
    world.insert_resource(view);
    sync_transforms(world);
}
