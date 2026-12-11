//! The camera circles a point, the system's centre until the view is moved: a drag turns it, the
//! wheel brings it nearer or farther.

use gizmo::prelude::*;

/// Radians turned per pixel dragged.
const TURN: f32 = 0.008;
/// Distance kept per wheel notch towards the centre.
const ZOOM: f32 = 0.88;

/// How far past an atom's centre its ball may reach, Å: a carbon's van der Waals radius, so that a
/// molecule of a few atoms is all in view filling space.
const BALL: f32 = 1.7;

/// Where the camera is on the sphere about the centre.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Orbit {
    /// About +Y, radians; 0 looks down −Z.
    pub yaw: f32,
    /// Above the centre's horizon, radians, within ±1.5.
    pub pitch: f32,
    /// From the centre, Å.
    pub distance: f32,
}

impl Orbit {
    /// A view from up and to the side that holds a sphere of `radius` Å — the atoms' centres —
    /// plus their balls and a margin, for the default 60° field of view.
    pub fn framing(radius: f32) -> Orbit {
        let half_fov = std::f32::consts::FRAC_PI_6;
        Orbit {
            yaw: 0.6,
            pitch: 0.35,
            distance: (radius + BALL) / half_fov.sin() * 1.05,
        }
    }

    /// Turns by a drag of `(dx, dy)` pixels: right drags the near side right, up tips it back.
    pub fn drag(&mut self, dx: f32, dy: f32) {
        self.yaw -= dx * TURN;
        self.pitch = (self.pitch + dy * TURN).clamp(-1.5, 1.5);
    }

    /// Moves by `notches` of the wheel, positive nearer.
    pub fn zoom(&mut self, notches: f32) {
        self.distance = (self.distance * ZOOM.powf(notches)).clamp(0.5, 5000.0);
    }

    /// The camera's position.
    pub fn eye(&self) -> Vec3 {
        let (sy, cy) = self.yaw.sin_cos();
        let (sp, cp) = self.pitch.sin_cos();
        Vec3::new(cp * sy, sp, cp * cy) * self.distance
    }

    /// The camera's rotation: looking at the centre, +Y up.
    pub fn rotation(&self) -> Quat {
        Camera::looking_at(self.eye(), Vec3::ZERO).unwrap_or(Quat::IDENTITY)
    }
}
