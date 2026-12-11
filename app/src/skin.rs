//! The molecular surface of what a view shows, made on a thread of its own: GroEL–GroES's takes a
//! second, and the window goes on meanwhile. What is drawn of it is made there too — coloured, cut
//! along the borders between its colours, down to a site, and readied for the GPU, so that the frame
//! that brings it has only to copy it there — but from the surface last made where that is of the
//! same atoms in the same places: another colouring or a site makes no other.

use std::sync::Arc;
use std::thread::JoinHandle;

use gizmo::renderer::components::MeshData;
use gizmol_core::borders;
use gizmol_core::colour::Colouring;
use gizmol_core::mesh::TriMesh;
use gizmol_core::surface::{self, Sphere};

use crate::draw;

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

/// How a surface is drawn.
#[derive(Clone, Debug, PartialEq)]
pub struct Paint {
    /// What gives its atoms their colours.
    pub colouring: Colouring,
    /// Whether each atom's part of it is drawn; `None`, all of it.
    pub site: Option<Vec<bool>>,
    /// What is drawn at the origin.
    pub centre: [f64; 3],
}

/// A surface as it is drawn.
#[derive(Clone, Debug)]
pub struct Skin {
    /// Its triangles, each of one colour.
    pub mesh: Arc<TriMesh>,
    /// The same for the engine.
    pub data: MeshData,
}

/// A whole surface, before it is drawn one way or another.
struct Bare {
    of: Of,
    spheres: Vec<Sphere>,
    /// What its positions are relative to.
    origin: [f64; 3],
    mesh: TriMesh,
}

impl Bare {
    /// As it is drawn with `paint`, each atom in its colour of `colours`.
    fn drawn(&self, paint: &Paint, colours: &[[f32; 3]]) -> Skin {
        let shown = |atom: u32| paint.site.as_ref().is_none_or(|s| s[atom as usize]);
        let alike = |atom: u32| shown(atom).then(|| colours[atom as usize]);
        let reach = surface::reach(&self.spheres, self.origin);
        let by = [0, 1, 2].map(|k| self.origin[k] - paint.centre[k]);
        let mesh = borders::cut(&self.mesh, alike, reach).part(shown, by);
        Skin {
            data: draw::mesh_data(&mesh, colours).prepared(),
            mesh: Arc::new(mesh),
        }
    }
}

/// The surface last made, as it was last drawn, and the one being made.
#[derive(Default)]
pub struct Skins {
    bare: Option<Arc<Bare>>,
    drawn: Option<(Of, Paint, Skin)>,
    making: Option<Making>,
}

struct Making {
    of: Of,
    paint: Paint,
    thread: JoinHandle<(Arc<Bare>, Skin)>,
}

impl Skins {
    /// The surface of `of` drawn with `paint`, if it is made. If it is not, it is being made from
    /// then on: of what `spheres` gives, on a grid `spacing` Å apart, unless the last was of the
    /// same; in what `colours` gives its atoms. Ask again next frame.
    ///
    /// One is made at a time, and not stopped midway: asked for another, this finishes the one it
    /// is at first.
    pub fn get(
        &mut self,
        of: &Of,
        paint: &Paint,
        spheres: impl FnOnce() -> Vec<Sphere>,
        colours: impl FnOnce() -> Vec<[f32; 3]>,
        spacing: f64,
    ) -> Option<Skin> {
        if let Some(done) = self.making.take_if(|m| m.thread.is_finished()) {
            // Should making it panic, which says why on stderr, there is none: an empty one, not
            // the same tried again each frame.
            let (bare, skin) = match done.thread.join() {
                Ok((bare, skin)) => (Some(bare), skin),
                Err(_) => (None, no_atoms()),
            };
            // One no longer asked for does not take the place of the one that is.
            if self.bare.as_ref().is_none_or(|b| b.of != *of) {
                self.bare = bare;
            }
            if self.made(of, paint).is_none() {
                self.drawn = Some((done.of, done.paint, skin));
            }
        }
        let made = self.made(of, paint);
        if made.is_none() && self.making.is_none() {
            let bare = self.bare.clone().filter(|b| b.of == *of);
            let spheres = bare.is_none().then(spheres).unwrap_or_default();
            let (of, paint, colours) = (of.clone(), paint.clone(), colours());
            self.making = Some(Making {
                of: of.clone(),
                paint: paint.clone(),
                thread: std::thread::spawn(move || {
                    let bare = bare.unwrap_or_else(|| {
                        Arc::new(Bare {
                            mesh: surface::around(&spheres, paint.centre, spacing),
                            of,
                            spheres,
                            origin: paint.centre,
                        })
                    });
                    let skin = bare.drawn(&paint, &colours);
                    (bare, skin)
                }),
            });
        }
        made
    }

    /// What was last drawn, if it is of `of` and with `paint`.
    fn made(&self, of: &Of, paint: &Paint) -> Option<Skin> {
        let (made, with, skin) = self.drawn.as_ref()?;
        (made == of && with == paint).then(|| skin.clone())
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

/// The surface of no atoms.
fn no_atoms() -> Skin {
    let mesh = TriMesh::default();
    Skin {
        data: draw::mesh_data(&mesh, &[]),
        mesh: Arc::new(mesh),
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

    const WHOLE: Paint = Paint {
        colouring: Colouring::Standard,
        site: None,
        centre: [0.0; 3],
    };

    /// Asks for two atoms of radius 1 at `frame`, 1 Å apart, and counts how many times they are
    /// asked for in turn.
    fn ask(skins: &mut Skins, frame: usize, paint: &Paint, asked: &mut usize) -> Option<Skin> {
        let atoms = || {
            *asked += 1;
            let atom = |atom: u32| Sphere {
                atom,
                centre: [frame as f64 + f64::from(atom), 0.0, 0.0],
                radius: 1.0,
            };
            vec![atom(0), atom(1)]
        };
        let colours = || vec![[1.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
        let skin = skins.get(&of(frame), paint, atoms, colours, 0.5)?;
        // It is of this frame's atoms.
        let middle = frame as f64 + 0.5 - paint.centre[0];
        assert!(!skin.mesh.positions.is_empty());
        for p in &skin.mesh.positions {
            assert!((f64::from(p[0]) - middle).abs() < 1.8, "{p:?}");
        }
        Some(skin)
    }

    /// Asks until it is made.
    fn wait(skins: &mut Skins, frame: usize, paint: &Paint, asked: &mut usize) -> Skin {
        for _ in 0..3 {
            if let Some(skin) = ask(skins, frame, paint, asked) {
                return skin;
            }
            skins.wait();
        }
        panic!("no surface of frame {frame}");
    }

    #[test]
    fn a_surface_is_made_once_and_kept() {
        let (mut skins, mut asked) = (Skins::default(), 0);
        assert!(ask(&mut skins, 3, &WHOLE, &mut asked).is_none());
        wait(&mut skins, 3, &WHOLE, &mut asked);
        assert!(ask(&mut skins, 3, &WHOLE, &mut asked).is_some());
        assert_eq!(asked, 1);
    }

    #[test]
    fn another_asked_for_meanwhile_is_made_after_and_the_kept_one_not_lost() {
        let (mut skins, mut asked) = (Skins::default(), 0);
        ask(&mut skins, 1, &WHOLE, &mut asked);
        // Frame 2 wanted before frame 1's is done: never frame 1's for it.
        wait(&mut skins, 2, &WHOLE, &mut asked);
        assert_eq!(asked, 2);
        // Frame 5 begun, then frame 2 wanted again: there at once, and still once 5's is done.
        assert!(ask(&mut skins, 5, &WHOLE, &mut asked).is_none());
        assert!(ask(&mut skins, 2, &WHOLE, &mut asked).is_some());
        while skins.making.is_some() {
            assert!(ask(&mut skins, 2, &WHOLE, &mut asked).is_some());
        }
        assert!(ask(&mut skins, 2, &WHOLE, &mut asked).is_some());
        assert_eq!(asked, 3);
    }

    #[test]
    fn drawn_another_way_it_is_the_same_surface() {
        let (mut skins, mut asked) = (Skins::default(), 0);
        let whole = wait(&mut skins, 3, &WHOLE, &mut asked);
        // The second atom's part, about another point: cut where the two meet, halfway.
        let part = Paint {
            site: Some(vec![false, true]),
            centre: [4.0, 0.0, 0.0],
            ..WHOLE
        };
        let half = wait(&mut skins, 3, &part, &mut asked);
        assert!(half.mesh.owner.iter().all(|&atom| atom == 1));
        let least = half.mesh.positions.iter().map(|p| p[0]);
        let least = least.fold(f32::INFINITY, f32::min);
        assert!((least + 0.5).abs() < 0.01, "{least}");
        assert!(half.mesh.triangles.len() < whole.mesh.triangles.len());
        assert_eq!(half.data.vertices().len(), half.mesh.positions.len());
        assert_eq!(asked, 1, "the surface itself is made once");
    }
}
