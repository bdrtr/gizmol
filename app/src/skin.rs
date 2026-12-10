//! The molecular surface of what a view shows, made on a thread of its own: GroEL–GroES's takes a
//! second, and the window goes on meanwhile. The last one made is kept, so what does not move its
//! atoms — a colouring, a site, another style and back — does not make it again.

use std::thread::JoinHandle;

use gizmol_core::mesh::TriMesh;
use gizmol_core::surface::{self, Sphere};

/// What a surface is of: the same atoms in the same places have the same one.
#[derive(Clone, Debug, PartialEq)]
pub struct Of {
    /// The trajectory, by how many were loaded before it.
    pub loaded: u64,
    /// Its frame.
    pub frame: usize,
    /// Whether each atom is hidden: the surface is made without those.
    pub hidden: Vec<bool>,
}

/// A surface made.
pub struct Skin {
    of: Of,
    /// What its positions are relative to.
    pub origin: [f64; 3],
    /// The whole of it.
    pub mesh: TriMesh,
}

/// The surface last made, and the one being made.
#[derive(Default)]
pub struct Skins {
    made: Option<Skin>,
    making: Option<Making>,
}

struct Making {
    of: Of,
    origin: [f64; 3],
    thread: JoinHandle<TriMesh>,
}

impl Skins {
    /// The surface of `of`, if it is made. If it is not, it is being made from then on, of what
    /// `spheres` gives, relative to `origin`, on a grid `spacing` Å apart: ask again next frame.
    ///
    /// One is made at a time, and not stopped midway: asked for another, this finishes the one it
    /// is at first.
    pub fn get(
        &mut self,
        of: &Of,
        spheres: impl FnOnce() -> Vec<Sphere>,
        origin: [f64; 3],
        spacing: f64,
    ) -> Option<&Skin> {
        let is_made = |made: &Option<Skin>| made.as_ref().is_some_and(|skin| skin.of == *of);
        if let Some(done) = self.making.take_if(|m| m.thread.is_finished()) {
            // One no longer asked for does not take the place of the one that is.
            if !is_made(&self.made) {
                self.made = Some(Skin {
                    of: done.of,
                    origin: done.origin,
                    // Should making it panic, which says why on stderr, there is none: an empty
                    // one, not the same tried again each frame.
                    mesh: done.thread.join().unwrap_or_default(),
                });
            }
        }
        if !is_made(&self.made) && self.making.is_none() {
            let spheres = spheres();
            self.making = Some(Making {
                of: of.clone(),
                origin,
                thread: std::thread::spawn(move || surface::around(&spheres, origin, spacing)),
            });
        }
        self.made.as_ref().filter(|skin| skin.of == *of)
    }

    /// Returns once the surface being made, if one is, is done: the next [`get`](Self::get) has it.
    pub fn wait(&self) {
        while self
            .making
            .as_ref()
            .is_some_and(|m| !m.thread.is_finished())
        {
            std::thread::sleep(std::time::Duration::from_millis(1));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn of(frame: usize) -> Of {
        Of {
            loaded: 1,
            frame,
            hidden: Vec::new(),
        }
    }

    /// An atom of radius 1 at `x`, and how many times it was asked for.
    fn ask(skins: &mut Skins, frame: usize, asked: &mut usize) -> Option<usize> {
        let atom = || {
            *asked += 1;
            vec![Sphere {
                atom: frame as u32,
                centre: [frame as f64, 0.0, 0.0],
                radius: 1.0,
            }]
        };
        let skin = skins.get(&of(frame), atom, [0.0; 3], 0.5)?;
        assert!(skin.mesh.owner.iter().all(|&a| a == frame as u32));
        Some(skin.mesh.triangles.len())
    }

    /// Asks until it is made.
    fn wait(skins: &mut Skins, frame: usize, asked: &mut usize) {
        for _ in 0..5000 {
            if ask(skins, frame, asked).is_some_and(|triangles| triangles > 0) {
                return;
            }
            std::thread::sleep(std::time::Duration::from_millis(1));
        }
        panic!("no surface of frame {frame}");
    }

    #[test]
    fn a_surface_is_made_once_and_kept() {
        let (mut skins, mut asked) = (Skins::default(), 0);
        assert_eq!(ask(&mut skins, 3, &mut asked), None);
        wait(&mut skins, 3, &mut asked);
        assert!(ask(&mut skins, 3, &mut asked).is_some());
        assert_eq!(asked, 1);
    }

    #[test]
    fn another_asked_for_meanwhile_is_made_after_and_the_kept_one_not_lost() {
        let (mut skins, mut asked) = (Skins::default(), 0);
        ask(&mut skins, 1, &mut asked);
        // Frame 2 wanted before frame 1's is done: never frame 1's for it.
        wait(&mut skins, 2, &mut asked);
        assert_eq!(asked, 2);
        // Frame 5 begun, then frame 2 wanted again: there at once, and still once 5's is done.
        assert_eq!(ask(&mut skins, 5, &mut asked), None);
        assert!(ask(&mut skins, 2, &mut asked).is_some());
        while skins.making.is_some() {
            assert!(ask(&mut skins, 2, &mut asked).is_some());
        }
        assert!(ask(&mut skins, 2, &mut asked).is_some());
        assert_eq!(asked, 3);
    }
}
