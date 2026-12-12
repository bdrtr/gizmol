//! Where the view is seen from: the camera on its orbit, the point it turns about, what the whole
//! view frames, and the lamp that turns with it.

use super::*;

/// How fast the keys held turn the camera, radians a second; move it, of the window's height; and take it
/// nearer, notches of the wheel.
const SPIN: f32 = 1.6;
const SLIDE: f32 = 0.5;
const NOTCHES: f32 = 8.0;

/// The nearest the camera's near plane comes, Å: the engine's default.
const NEAREST: f32 = 0.1;

/// Room left before and behind what the camera holds, Å: a ball's radius, and some.
const CLIP_MARGIN: f32 = 2.5;

/// Where the view is seen from.
#[derive(Clone, Debug)]
pub struct Eye {
    /// The camera's place.
    pub orbit: Orbit,
    /// What the camera turns about, and is drawn at the origin when the drawing is next made: the
    /// middle of what was drawn first, until the view is moved or centred on something.
    pub(super) centre: [f64; 3],
    /// What the whole view frames: the middle of what was drawn when the atoms were read or R was
    /// last pressed, and the radius about it that holds that, Å.
    pub(super) framed: ([f64; 3], f32),
    /// The middle of every atom, drawn or not, and the radius that holds them all, Å.
    extent: ([f64; 3], f32),
    /// How far from the eye what is held begins and ends, along the way it looks: what is far fades
    /// between them.
    pub depths: (f32, f32),
    /// The camera.
    camera: Entity,
    /// The lamp, turned with the camera so the side in view is always lit.
    lamp: Entity,
}

impl Eye {
    /// A camera and a lamp for `world`, before anything is framed.
    pub(super) fn new(world: &mut World) -> Eye {
        let camera = world.spawn_bundle(CameraBundle {
            primary: true,
            ..Default::default()
        });
        // Not the engine's sun: a molecule is read better without cast shadows, which darken the atoms
        // behind others without saying anything about where they are (the engine's ambient occlusion
        // does that). A `Generic` light casts none, so the shadow passes are not drawn at all.
        let lamp = world.spawn_bundle((
            Transform::new(Vec3::ZERO),
            GlobalTransform::default(),
            DirectionalLight::new(Vec3::ONE, Light::default().lamp(), LightRole::Generic),
        ));
        Eye {
            orbit: Orbit::framing(0.0),
            centre: [0.0; 3],
            framed: ([0.0; 3], 0.0),
            extent: ([0.0; 3], 0.0),
            depths: (0.0, 1.0),
            camera,
            lamp,
        }
    }

    /// The camera's entity.
    pub fn camera(&self) -> Entity {
        self.camera
    }

    /// Takes in what the whole view frames now, and the bounds of every atom. A view centred on
    /// what it framed goes with it; one centred elsewhere, `on_site` or by hand, stays there.
    pub(super) fn reframe(&mut self, [framed, extent]: [([f64; 3], f32); 2], on_site: bool) {
        if !on_site && self.centre == self.framed.0 {
            self.centre = framed.0;
        }
        (self.framed, self.extent) = (framed, extent);
    }

    /// Holds all that the whole view frames, from the side it is seen from.
    pub(super) fn hold_all(&mut self) {
        self.centre = self.framed.0;
        self.orbit.distance = Orbit::framing(self.framed.1).distance;
    }

    /// The whole view as a view begins: centred on what it frames, from the first side.
    pub(super) fn frame_all(&mut self) {
        self.centre = self.framed.0;
        self.orbit = Orbit::framing(self.framed.1);
    }

    /// Turns the camera about the middle of a sphere, near enough to hold it.
    pub(super) fn turn_about(&mut self, (centre, radius): ([f64; 3], f32)) {
        self.centre = centre;
        self.orbit.distance = Orbit::framing(radius).distance;
    }

    /// Takes in places the frame shown reaches, for the far plane to hold: of a run read as it is
    /// played, what the camera holds was found in the first frame.
    pub(super) fn reach(&mut self, points: impl Iterator<Item = [f64; 3]>) {
        let (middle, reach) = &mut self.extent;
        let farthest = points.map(|p| distance(p, *middle)).fold(0.0, f64::max);
        *reach = reach.max(farthest as f32);
    }

    /// Moves the view with a drag of the cursor from `from` to `to`, window pixels: what is as far
    /// away as the point turned about stays under it. The molecule is drawn at `place`.
    pub(super) fn slide(&mut self, world: &World, place: Place, from: (f32, f32), to: (f32, f32)) {
        let forward = self.orbit.rotation() * Vec3::NEG_Z;
        let held = |at| {
            let along = Vec3::from(gizmo::pointer::screen_ray(world, at)?.direction);
            Some(along * (self.orbit.away(place) / along.dot(forward)))
        };
        let Some((from, to)) = held(from).zip(held(to)) else {
            return;
        };
        let moved = (to - from).to_array();
        self.centre = [0, 1, 2].map(|k| self.centre[k] - f64::from(moved[k]));
    }
}

impl View {
    /// Turns the camera about the site, near enough to hold it; with none, about everything.
    pub(super) fn turn_about_site(&mut self) {
        let sphere = match &self.plan.site {
            Some(site) => (site.centre, site.radius as f32),
            None => self.eye.framed,
        };
        self.eye.turn_about(sphere);
    }

    /// Turns the camera, moves it and takes it nearer and farther for `dt` seconds, by the keys held.
    pub(super) fn steer(&mut self, world: &World, input: &Input, dt: f32) {
        let is_held = |key: KeyCode| input.is_key_pressed(key as u32);
        let (command, shift) = (commanding(input), shifting(input));
        let zoom = controls::ZOOMING.into_iter().filter(|_| !command);
        let zoom = zoom.filter(|&(key, _)| is_held(key));
        let nearer: f32 = zoom.map(|(_, nearer)| nearer).sum();
        let ways = controls::TURNING.into_iter().filter(|_| command || shift);
        let ways = ways.filter(|&(key, _)| is_held(key)).map(|(_, way)| way);
        let [right, up] = ways.fold([0.0; 2], |sum, way| [0, 1].map(|k| sum[k] + way[k]));
        if [nearer, right, up] == [0.0; 3] {
            return;
        }
        self.trip = None;
        self.eye.orbit.zoom(nearer * NOTCHES * dt);
        if command {
            let [wide, high] = window_pixels(world);
            let (from, by) = ((wide / 2.0, high / 2.0), SLIDE * high * dt);
            let to = (from.0 + right * by, from.1 - up * by);
            self.eye.slide(world, self.room.place, from, to);
        } else {
            self.eye.orbit.turn(-right * SPIN * dt, -up * SPIN * dt);
        }
    }

    /// Has the camera hold everything drawn, from the side it is on; on a site, it stays there.
    pub(super) fn hold_all(&mut self) {
        self.frame_drawn();
        if self.plan.site.is_none() {
            self.eye.hold_all();
        }
    }

    /// Has the whole view frame what is drawn now. A view centred elsewhere, on a site or by hand,
    /// stays there.
    pub(super) fn frame_drawn(&mut self) {
        let bounds = self.bounds();
        self.eye.reframe(bounds, self.plan.site.is_some());
    }

    /// The middle and the radius of what is drawn now, and of everything there is.
    pub(super) fn bounds(&self) -> [([f64; 3], f32); 2] {
        let drawn = self.plan.drawn(&self.polymer);
        let no_atoms = self.trajectory.elements.is_empty();
        let maps = self.mapped.corners(no_atoms);
        let of_map = || self.mapped.bounds().filter(|_| no_atoms);
        let (centre, radius) = match drawn.contains(&true) {
            true => self.trajectory.bounds_of(&drawn),
            false => of_map().unwrap_or_else(|| self.trajectory.bounds()),
        };
        let whole = of_map().unwrap_or_else(|| self.trajectory.bounds());
        // The box's corners too, which may be far from a crystal's atoms.
        let cell = self.trajectory.frames.first().cell.filter(|_| self.boxed);
        let corners: Vec<[f64; 3]> = cell.map_or(Vec::new(), |c| c.outline().concat());
        let (centre, radius) = with_points((centre, radius), &corners);
        let (middle, reach) = with_points(whole, &[corners, maps].concat());
        [(centre, radius as f32), (middle, reach as f32)]
    }

    /// Takes in how far the frame shown reaches: of a run read as it is played, what the camera holds
    /// was found in the first.
    pub(super) fn reach_out(&mut self) {
        let now = self.trajectory.frames.at(self.frame());
        let cell = now.cell.filter(|_| self.boxed);
        let corners = cell.map_or(Vec::new(), |cell| cell.outline().concat());
        self.eye
            .reach(now.positions.iter().chain(&corners).copied());
    }
}

/// Puts the camera on its orbit, and the light just above and beside it: what faces the viewer
/// is lit, however the system is turned.
pub(super) fn aim(world: &mut World, view: &mut View) {
    let eye = &view.eye;
    let rotation = eye.orbit.rotation();
    // About the point the view is centred on, wherever that is in the drawing on the screen.
    let drawn = view.on_screen().centre;
    let about = Vec3::from([0, 1, 2].map(|k| (eye.centre[k] - drawn[k]) as f32));
    {
        let mut transforms = world.query_mut::<&mut Transform>();
        if let Some(mut t) = transforms.get_mut(eye.camera) {
            t.position = about + eye.orbit.eye_for(view.room.place);
            t.rotation = rotation;
        }
        if let Some(mut t) = transforms.get_mut(eye.lamp) {
            t.rotation = rotation * Quat::from_rotation_y(0.35) * Quat::from_rotation_x(-0.45);
        }
        let mut lights = world.query_mut::<&mut DirectionalLight>();
        if let Some(mut light) = lights.get_mut(eye.lamp) {
            light.intensity = view.light_drawn().lamp();
        }
    }
    // The near plane just before what is held — a site, else everything — so a site deep in a
    // protein is seen through the ribbons in front of it, as PyMOL's and Mol*'s clipping does;
    // for everything nothing is in front, and depth is finer for it. The far plane behind it
    // all, however far the camera is drawn back, and wherever the view was moved.
    let forward = rotation * Vec3::NEG_Z;
    let depth = |point: [f64; 3]| {
        let from_centre = Vec3::from([0, 1, 2].map(|k| (point[k] - eye.centre[k]) as f32));
        eye.orbit.away(view.room.place) + from_centre.dot(forward)
    };
    let site = view.plan.site.as_ref();
    let (held, reach) = site.map_or(eye.extent, |s| (s.centre, s.radius as f32));
    let near = (depth(held) - reach - CLIP_MARGIN).max(NEAREST);
    let far = depth(eye.extent.0) + eye.extent.1 + CLIP_MARGIN;
    let depths = (near + CLIP_MARGIN, depth(held) + reach);
    if let Some(mut camera) = world.query_mut::<&mut Camera>().get_mut(eye.camera) {
        camera.near = near;
        camera.far = far.max(near + 1.0);
        camera.exposure = EXPOSURE;
        camera.clear_color = Some(view.background.clear());
    }
    view.eye.depths = depths;
}

/// The sphere `(centre, radius)`, or where it does not hold all of `points`, one that does.
fn with_points((centre, radius): ([f64; 3], f64), points: &[[f64; 3]]) -> ([f64; 3], f64) {
    let farthest = |from: [f64; 3]| {
        let apart = points.iter().map(|p| distance(*p, from));
        apart.fold(0.0, f64::max)
    };
    if farthest(centre) <= radius {
        return (centre, radius);
    }
    let sum = points
        .iter()
        .fold([0.0; 3], |sum, p| [0, 1, 2].map(|k| sum[k] + p[k]));
    let middle = sum.map(|v| v / points.len() as f64);
    let reach = farthest(middle).max(distance(middle, centre) + radius);
    (middle, reach)
}
