//! The viewer's state and its frame: a trajectory drawn in a style, played frame by frame, and
//! read again whenever its file changes — so a running simulation can be watched as it writes.
//!
//! Each frame [`update`] takes in what changed (a reloaded file, keys, the mouse), then
//! [`refresh`] brings the drawing up to date when the atoms, bonds, style or frame changed. A
//! click picks the atom under the cursor; the picked atoms are marked ([`Marks`]) and measured in
//! the HUD.

use std::path::{Path, PathBuf};

use gizmo::app::hot_data::{poll_resource, HotData};
use gizmo::core::input::{mouse, Input};
use gizmo::prelude::*;
use gizmo::renderer::components::{Text, TextAnchor};
use gizmo::renderer::text::FontId;
use gizmo::simple::{sync_transforms, SimpleSceneState};
use gizmol_core::colour::Colouring;
use gizmol_core::pick::{self, Picks};
use gizmol_core::polymer::Polymer;
use gizmol_core::secondary::{self, Secondary};
use gizmol_core::style::{Ball, Style};
use gizmol_core::{bonds, cartoon, Trajectory};

use crate::controls::{Action, BINDINGS};
use crate::draw::{self, Drawing};
use crate::hud;
use crate::marks::Marks;
use crate::orbit::Orbit;

/// Frames played per second.
pub const PLAY_FPS: f32 = 30.0;

/// How far, in pixels, the mouse may move between a press and its release for them to be a click
/// rather than a drag.
const CLICK_TRAVEL: f32 = 4.0;

/// How a system is first shown, where the command line says: a style in place of the one chosen
/// for it, and a colouring.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Look {
    /// The style, if not the default for what is shown ([`Style::default_for`]).
    pub style: Option<Style>,
    /// The colouring.
    pub colouring: Colouring,
}

/// Shows the view in `world` as `look` says, from the next frame.
pub fn show_as(world: &mut World, look: Look) {
    if let Some(mut view) = world.get_resource_mut::<View>() {
        view.style = look.style.unwrap_or(view.style);
        view.colouring = look.colouring;
        view.stale = true;
    }
}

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
    /// The bonds drawn: [`bonds::of`] the trajectory.
    pub bonds: Vec<(u32, u32)>,
    /// Its proteins.
    pub polymer: Polymer,
    /// Their amino acids' structure in the frame drawn, while the cartoon is: as the file states
    /// it, else from hydrogen bonds. Empty in other styles.
    pub structure: Vec<Vec<Secondary>>,
    /// How atoms and bonds are drawn.
    pub style: Style,
    /// How they are coloured.
    pub colouring: Colouring,
    /// The instance sets drawing them.
    pub drawing: Drawing,
    /// The atoms picked, to be described and measured.
    pub picks: Picks,
    /// Their halos and numbers.
    pub marks: Marks,
    /// The frame shown, from 0.
    pub frame: usize,
    /// Whether the frames advance by themselves.
    pub playing: bool,
    /// The camera's place.
    pub orbit: Orbit,
    /// The camera.
    pub camera: Entity,
    /// What is drawn at the origin: the centre of the trajectory's bounds.
    centre: [f64; 3],
    /// The trajectory's bounding radius, Å: what [`Orbit::framing`] frames.
    radius: f32,
    clock: f32,
    /// Whether the drawing must be made again: new atoms, bonds or style.
    stale: bool,
    /// The frame the drawing shows.
    placed: Option<usize>,
    /// The light, turned with the camera so the side in view is always lit.
    light: Entity,
    hud: Entity,
    /// Whether the text is shown: not in an image (`--image`).
    pub text: bool,
    watching: bool,
    /// How far the mouse has moved since the left button went down, pixels.
    travel: f32,
}

impl View {
    /// Takes `trajectory` in: its bonds and bounds, and the drawing made again. The frame is
    /// kept if the new trajectory has it.
    fn load(&mut self, trajectory: Trajectory) {
        // The picks stay through a file read again with the same atoms, as a running simulation's
        // is, so its measurements are followed; other atoms let them go.
        if trajectory.elements != self.trajectory.elements {
            self.picks.clear();
        }
        self.bonds = bonds::of(&trajectory);
        self.polymer = Polymer::of(&trajectory);
        let (centre, radius) = trajectory.bounds();
        (self.centre, self.radius) = (centre, radius as f32);
        self.frame = self.frame.min(trajectory.frames.len() - 1);
        self.trajectory = trajectory;
        self.stale = true;
    }

    fn act(&mut self, action: Action) {
        let last = self.trajectory.frames.len() - 1;
        if action.needs_frames() && last == 0 {
            return;
        }
        match action {
            Action::TogglePlay => {
                self.playing = !self.playing;
                self.clock = 0.0;
                return;
            }
            Action::Next => self.frame = (self.frame + 1).min(last),
            Action::Previous => self.frame = self.frame.saturating_sub(1),
            Action::First => self.frame = 0,
            Action::Last => self.frame = last,
            Action::ResetView => self.orbit = Orbit::framing(self.radius),
            Action::Style(style) => {
                self.stale |= style != self.style;
                self.style = style;
            }
            Action::ClearPicks => self.picks.clear(),
            Action::NextColouring => {
                self.colouring = self.colouring.next();
                self.stale = true;
            }
        }
        if action.needs_frames() {
            self.playing = false;
        }
    }

    /// Atom `atom`'s ball as it is drawn now: this frame, this style.
    pub fn ball(&self, atom: u32) -> Ball {
        self.style
            .ball(&self.trajectory, self.frame, self.centre, atom)
    }

    /// What the style draws of this frame as balls and sticks, and the atoms it lets be picked.
    pub fn shapes(&self) -> gizmol_core::style::Shapes {
        self.style.shapes(
            &self.trajectory,
            &self.bonds,
            &self.polymer,
            self.frame,
            self.centre,
        )
    }

    /// The text in the corner.
    pub fn hud(&self) -> Entity {
        self.hud
    }

    fn play(&mut self, dt: f32) {
        if !self.playing {
            return;
        }
        self.clock += dt;
        let period = 1.0 / PLAY_FPS;
        while self.clock >= period {
            self.clock -= period;
            self.frame = (self.frame + 1) % self.trajectory.frames.len();
        }
    }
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
            })
            .map_err(|e| e.to_string())?;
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
    // Not the engine's sun: a molecule is read better without cast shadows, which darken the atoms
    // behind others without saying anything about where they are (the engine's ambient occlusion
    // does that). A `Generic` light casts none, so the shadow passes are not drawn at all.
    let light = world.spawn_bundle((
        Transform::new(Vec3::ZERO),
        GlobalTransform::default(),
        DirectionalLight::new(Vec3::ONE, 3.0, LightRole::Generic),
    ));
    let hud = world.spawn_bundle((Text::pinned(
        "",
        font,
        18.0,
        TextAnchor::TopLeft,
        Vec2::new(16.0, 16.0),
    ),));
    let mut view = View {
        name,
        trajectory: Trajectory::single("", Vec::new(), Vec::new()),
        bonds: Vec::new(),
        polymer: Polymer::default(),
        structure: Vec::new(),
        style: Style::BallAndStick,
        colouring: Colouring::Standard,
        drawing: Drawing::new(world),
        picks: Picks::default(),
        marks: Marks::new(world, font),
        frame: 0,
        playing: false,
        orbit: Orbit::framing(0.0),
        camera,
        centre: [0.0; 3],
        radius: 0.0,
        clock: 0.0,
        stale: true,
        placed: None,
        light,
        hud,
        text: true,
        watching,
        travel: 0.0,
    };
    view.load(trajectory);
    view.style = Style::default_for(&view.polymer);
    view.orbit = Orbit::framing(view.radius);
    refresh(world, &mut view);
    world.insert_resource(view);
    sync_transforms(world);
    Ok(())
}

/// One frame: a reloaded file, the keys, the mouse, the playback, then the drawing.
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
            view.load(trajectory);
            if following {
                view.frame = view.trajectory.frames.len() - 1;
            }
        }
    }

    for binding in BINDINGS {
        if input.is_key_just_pressed(binding.key as u32) {
            view.act(binding.action);
        }
    }
    view.play(dt);
    if input.is_mouse_button_just_pressed(mouse::LEFT) {
        view.travel = 0.0;
    }
    if input.is_mouse_button_pressed(mouse::LEFT) {
        let (dx, dy) = input.mouse_delta();
        view.orbit.drag(dx, dy);
        view.travel += dx.abs() + dy.abs();
    }
    // A press let go about where it began is a click: it picks the atom under the cursor, or,
    // on nothing, lets the picked ones go.
    if input.is_mouse_button_just_released(mouse::LEFT) && view.travel < CLICK_TRAVEL {
        let atom = pointed(world, &view);
        view.picks.click(atom);
    }
    let notches = input.mouse_scroll();
    if notches != 0.0 {
        view.orbit.zoom(notches);
    }

    refresh(world, &mut view);
    world.insert_resource(view);
    sync_transforms(world);
}

/// Brings the drawing, the camera and the text up to the view.
fn refresh(world: &mut World, view: &mut View) {
    if view.stale || view.placed != Some(view.frame) {
        let shapes = view.shapes();
        let t = &view.trajectory;
        let colours = view.colouring.atoms(t, &view.polymer);
        view.drawing.show(world, &shapes, &colours);
        if view.style == Style::Cartoon {
            view.structure = secondary::assign(t, &view.polymer, view.frame);
            // A nucleotide counted twice: its stretch of tube, and its rung, which is at most as
            // many triangles again.
            let monomers = view.polymer.residue_count() + 2 * view.polymer.nucleotide_count();
            let resolution = draw::resolution_for(monomers);
            let ribbons = cartoon::ribbons(
                t,
                &view.polymer,
                &view.structure,
                view.frame,
                view.centre,
                resolution,
            );
            let colours = view.colouring.residues(t, &view.polymer, &view.structure);
            view.drawing.show_ribbons(world, Some(&ribbons), &colours);
        } else {
            view.structure.clear();
            view.drawing.show_ribbons(world, None, &[]);
        }
        (view.stale, view.placed) = (false, Some(view.frame));
    }
    aim(world, view);
    let picked: Vec<Ball> = view.picks.atoms().iter().map(|&a| view.ball(a)).collect();
    view.marks
        .show(world, &picked, view.orbit.rotation() * Vec3::X);
    let text = if view.text {
        hud::text(world, view)
    } else {
        String::new()
    };
    hud::show(world, view.hud, text);
}

/// The atom under the cursor, as drawn: the first ball the ray from the camera through it meets,
/// or, in a cartoon, the alpha carbon its ribbon passes through there.
fn pointed(world: &World, view: &View) -> Option<u32> {
    let ray = gizmo::pointer::cursor_ray(world)?;
    let shapes = view.shapes();
    pick::first_hit(
        shapes.pickable(),
        ray.origin.to_array(),
        ray.direction.to_array(),
    )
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
    if let Some(mut t) = transforms.get_mut(view.light) {
        t.rotation = rotation * Quat::from_rotation_y(0.35) * Quat::from_rotation_x(-0.45);
    }
}
