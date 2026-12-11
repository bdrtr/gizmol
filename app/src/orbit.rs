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

/// Half the field of view, up and down: the engine's default, 60° in all.
const HALF_FOV: f32 = std::f32::consts::FRAC_PI_6;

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
        Orbit {
            yaw: 0.6,
            pitch: 0.35,
            distance: (radius + BALL) / HALF_FOV.sin() * 1.05,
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

    /// The camera's position where panels cover this part of the window from its foot: what it looks at
    /// is in the middle of the rest, as large in that as it would be in all of the window.
    pub fn eye_over(&self, covered: f32) -> Vec3 {
        let away = self.away(covered);
        // Half of what is covered, as high as it is at the centre.
        let down = covered * away * HALF_FOV.tan();
        self.eye() * (away / self.distance) - self.rotation() * Vec3::Y * down
    }

    /// How far the plane through the centre is from the camera then, Å.
    pub fn away(&self, covered: f32) -> f32 {
        self.distance / (1.0 - covered)
    }

    /// The camera's position with nothing over the window.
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

#[cfg(test)]
mod tests {
    use super::*;

    /// How far up the window `point` is seen, of its height: 0 at its foot.
    fn up(orbit: &Orbit, covered: f32, point: Vec3) -> f32 {
        let from = orbit.rotation().inverse() * (point - orbit.eye_over(covered));
        0.5 + from.y / -from.z / HALF_FOV.tan() / 2.0
    }

    #[test]
    fn what_is_looked_at_is_in_the_middle_of_what_no_panel_covers() {
        let orbit = Orbit::framing(20.0);
        assert!((orbit.eye_over(0.0) - orbit.eye()).length() < 1e-4);
        for covered in [0.0, 0.13, 0.35, 0.6] {
            let centre = up(&orbit, covered, Vec3::ZERO);
            assert!((centre - (1.0 + covered) / 2.0).abs() < 1e-5, "{centre}");
            // All of it, balls too, over the panel and under the window's upper edge.
            for k in 0..360 {
                let angle = (k as f32).to_radians();
                let (along, over) = (angle.cos(), angle.sin());
                let towards = orbit.rotation() * Vec3::new(0.0, over, along);
                let seen = up(&orbit, covered, towards * (20.0 + BALL));
                assert!((covered..=1.0).contains(&seen), "{covered}, {k}°: {seen}");
            }
        }
    }
}
