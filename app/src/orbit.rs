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
pub const HALF_FOV: f32 = std::f32::consts::FRAC_PI_6;

/// Where in the window the drawing is: what is looked at is in the middle of that, and as large in it
/// as it would be in all of the window.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Place {
    /// Its middle from the window's, right and up, of the window's height.
    pub at: [f32; 2],
    /// Its height, of the window's.
    pub tall: f32,
}

impl Default for Place {
    /// All of the window.
    fn default() -> Place {
        Place {
            at: [0.0; 2],
            tall: 1.0,
        }
    }
}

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

/// The nearest and the farthest from the centre, Å.
pub const NEAREST: f32 = 0.5;
pub const FARTHEST: f32 = 5000.0;

impl Default for Orbit {
    /// That of a single point.
    fn default() -> Orbit {
        Orbit::framing(0.0)
    }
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

    /// The camera turned `yaw` and `pitch`, `distance` from `centre`, as a session or a script says;
    /// or why there can be none: a number that is none, or a distance not over 0. Before, a session's
    /// such view was taken in and nothing was drawn. (How large a number is, is not looked at: a
    /// session of format 1 has a centre 10²¹ Å away, and opens.) A pitch past ±1.5 is the nearest
    /// within.
    pub fn placed(
        yaw: f32,
        pitch: f32,
        distance: f32,
        centre: [f64; 3],
    ) -> Result<(Orbit, [f64; 3]), String> {
        if !(yaw.is_finite() && pitch.is_finite()) {
            return Err(format!(
                "turned {yaw:?} {pitch:?}: give two numbers, radians"
            ));
        }
        if !(distance.is_finite() && distance > 0.0) {
            return Err(format!("distance {distance:?}: give a number over 0, Å"));
        }
        if !centre.iter().all(|v| v.is_finite()) {
            let [x, y, z] = centre;
            return Err(format!("centre {x:?} {y:?} {z:?}: give three numbers, Å"));
        }
        let pitch = pitch.clamp(-1.5, 1.5);
        Ok((
            Orbit {
                yaw,
                pitch,
                distance,
            },
            centre,
        ))
    }

    /// Turns by a drag of `(dx, dy)` pixels: right drags the near side right, up tips it back.
    pub fn drag(&mut self, dx: f32, dy: f32) {
        self.turn(-dx * TURN, dy * TURN);
    }

    /// Turns by so many radians about the vertical, and up.
    pub fn turn(&mut self, about: f32, up: f32) {
        self.yaw += about;
        self.pitch = (self.pitch + up).clamp(-1.5, 1.5);
    }

    /// Moves by `notches` of the wheel, positive nearer.
    pub fn zoom(&mut self, notches: f32) {
        self.distance = (self.distance * ZOOM.powf(notches)).clamp(NEAREST, FARTHEST);
    }

    /// The camera's position for the drawing to be at `place` in the window.
    pub fn eye_for(&self, place: Place) -> Vec3 {
        let away = self.away(place);
        // How high the window is at the centre.
        let high = 2.0 * away * HALF_FOV.tan();
        let [right, up] = place.at.map(|off| off * high);
        self.eye() * (away / self.distance) - self.rotation() * Vec3::new(right, up, 0.0)
    }

    /// How far the plane through the centre is from the camera then, Å.
    pub fn away(&self, place: Place) -> f32 {
        self.distance / place.tall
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

    /// Where `point` is seen, from the window's middle, right and up, of its height.
    fn seen(orbit: &Orbit, place: Place, point: Vec3) -> [f32; 2] {
        let from = orbit.rotation().inverse() * (point - orbit.eye_for(place));
        [from.x, from.y].map(|off| off / -from.z / HALF_FOV.tan() / 2.0)
    }

    #[test]
    fn a_camera_is_placed_by_numbers_and_not_by_others() {
        let placed =
            |yaw, pitch, distance, centre| Orbit::placed(yaw, pitch, distance, centre).ok();
        let orbit = |pitch| Orbit {
            yaw: 0.6,
            pitch,
            distance: 80.0,
        };
        assert_eq!(
            placed(0.6, 0.35, 80.0, [1.0, 2.0, 3.0]),
            Some((orbit(0.35), [1.0, 2.0, 3.0]))
        );
        assert_eq!(
            placed(0.6, 3.0, 80.0, [0.0; 3]),
            Some((orbit(1.5), [0.0; 3]))
        );
        for (yaw, distance, x) in [
            (f32::NAN, 80.0, 0.0),
            (0.6, 0.0, 0.0),
            (0.6, -1.0, 0.0),
            (0.6, f32::INFINITY, 0.0),
            (0.6, 80.0, f64::NAN),
            (0.6, 80.0, f64::NEG_INFINITY),
        ] {
            assert_eq!(
                placed(yaw, 0.35, distance, [x, 0.0, 0.0]),
                None,
                "{yaw} {distance} {x}"
            );
        }
    }

    #[test]
    fn what_is_looked_at_is_in_the_middle_of_its_place_and_all_of_it_is_in_that() {
        let orbit = Orbit::framing(20.0);
        assert!((orbit.eye_for(Place::default()) - orbit.eye()).length() < 1e-4);
        for (at, tall) in [
            ([0.0, 0.0], 1.0),
            ([0.0, 0.065], 0.87),
            ([0.0, 0.3], 0.4),
            ([0.25, 0.0], 0.8),
            ([-0.4, -0.2], 0.35),
        ] {
            let place = Place { at, tall };
            let centre = seen(&orbit, place, Vec3::ZERO);
            assert!((centre[0] - at[0]).abs() < 1e-5, "{centre:?}");
            assert!((centre[1] - at[1]).abs() < 1e-5, "{centre:?}");
            // All of it, balls too, as far as it is seen from the side or from above.
            for k in 0..360 {
                let angle = (k as f32).to_radians();
                let (along, over) = (angle.cos(), angle.sin());
                for (axis, towards) in [(0, Vec3::X), (1, Vec3::Y)] {
                    let towards = orbit.rotation() * (towards * over + Vec3::Z * along);
                    let edge = seen(&orbit, place, towards * (20.0 + BALL));
                    let off = (edge[axis] - at[axis]).abs();
                    // (what is aside is seen a little larger)
                    assert!(off <= tall / 2.0 * 1.1, "{place:?}, {k}°: {off}");
                }
            }
        }
    }
}
