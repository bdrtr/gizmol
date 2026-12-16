//! The molecular surfaces of what a view shows, made on threads of their own (in a browser, by a
//! worker of the page's: `host::surface`): GroEL–GroES's takes a second, and the window goes on
//! meanwhile. What is drawn of one is made there too — coloured, cut
//! along the borders between its colours, down to the atoms shown, and readied for the GPU, so that
//! the frame that brings it has only to copy it there — but from a surface made before where there
//! is one round the same atoms in the same places: another colouring or a site makes no other.

use std::sync::Arc;

use gizmo::renderer::components::MeshData;
use gizmol_core::borders;
use gizmol_core::colour::{by_potential, Colouring};
use gizmol_core::map::Map;
use gizmol_core::mesh::TriMesh;
use gizmol_core::sky::Sky;
use gizmol_core::solid::by_owner;
use gizmol_core::surface::{self, Sphere};

use crate::draw;
use crate::host::{self, Pending};

/// How many surfaces are kept where fewer are drawn: one no longer drawn is there at once when it
/// is again.
const KEPT: usize = 4;

/// What a surface is of: the same atoms in the same places have the same one.
#[derive(Clone, Debug, PartialEq)]
pub struct Of {
    /// The trajectory, by how many were loaded before it.
    pub loaded: u64,
    /// Its frame.
    pub frame: usize,
    /// Whether each atom is one it is made round.
    pub round: Vec<bool>,
}

/// A potential to colour a surface by.
#[derive(Clone, Debug)]
pub struct Potential {
    /// Its map.
    pub map: Arc<Map>,
    /// How far on either side of zero the colours go.
    pub ends: f64,
}

impl PartialEq for Potential {
    fn eq(&self, other: &Potential) -> bool {
        Arc::ptr_eq(&self.map, &other.map) && self.ends == other.ends
    }
}

/// How a surface is drawn.
#[derive(Clone, Debug, PartialEq)]
pub struct Paint {
    /// What gives its atoms their colours.
    pub colouring: Colouring,
    /// What gives its places theirs instead, if that is a potential.
    pub potential: Option<Potential>,
    /// How many times what its atoms are coloured by had changed, if gizmol works that out itself.
    pub worked_out: u64,
    /// Whether each atom's part of it is drawn; `None`, all of it.
    pub shown: Option<Vec<bool>>,
    /// Whether each place is as dark as it lies deep ([`gizmol_core::sky`]).
    pub shaded: bool,
    /// What is drawn at the origin.
    pub centre: [f64; 3],
}

/// A surface asked for.
#[derive(Clone, Debug, PartialEq)]
pub struct Wanted {
    /// What it is of.
    pub of: Of,
    /// How it is drawn.
    pub paint: Paint,
}

/// A surface as it is drawn.
#[derive(Clone, Debug)]
pub struct Skin {
    /// Its triangles, each of one colour.
    pub mesh: Arc<TriMesh>,
    /// The same for the engine.
    pub data: MeshData,
    /// Whether some of it is where the potential that colours it is not known.
    pub is_beyond: bool,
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
    /// That round `spheres`, on a grid `spacing` Å apart.
    async fn of(of: Of, spheres: Vec<Sphere>, origin: [f64; 3], spacing: f64) -> Bare {
        Bare {
            mesh: host::surface(&spheres, origin, spacing).await,
            of,
            spheres,
            origin,
        }
    }

    /// What `paint` shows of it, cut along the borders between its atoms' `colours`.
    fn cut(&self, paint: &Paint, colours: &[[f32; 3]]) -> TriMesh {
        let shown = |atom: u32| paint.shown.as_ref().is_none_or(|s| s[atom as usize]);
        // (a potential's colours go over it as they come: there are no borders but what is shown's)
        let by_place = paint.potential.as_ref();
        let colour = |atom: u32| by_place.map_or_else(|| colours[atom as usize], |_| [0.0; 3]);
        let alike = |atom: u32| shown(atom).then(|| colour(atom));
        let reach = surface::reach(&self.spheres, self.origin);
        let by = [0, 1, 2].map(|k| self.origin[k] - paint.centre[k]);
        borders::cut(&self.mesh, alike, reach).part(shown, by)
    }

    /// As it is drawn with `paint`, each atom in its colour of `colours`.
    fn drawn(&self, paint: &Paint, colours: &[[f32; 3]]) -> Skin {
        let mesh = self.cut(paint, colours);
        let open = paint.shaded.then(|| {
            // Its atoms alone are in the way: what else is drawn is seldom deep in it.
            let shown = |atom: u32| paint.shown.as_ref().is_none_or(|s| s[atom as usize]);
            let seen = self.spheres.iter().filter(|sphere| shown(sphere.atom));
            let balls: Vec<_> = seen.map(|sphere| sphere.about(paint.centre)).collect();
            Sky::over(&balls, &TriMesh::default()).of_mesh(&mesh)
        });
        let open = open.as_deref();
        let (data, is_beyond) = match &paint.potential {
            Some(Potential { map, ends }) => {
                let (colours, is_beyond) = by_potential(&mesh, paint.centre, map, *ends);
                (draw::blended_mesh_data(&mesh, &colours, open), is_beyond)
            }
            None => (draw::mesh_data(&mesh, colours, open), false),
        };
        Skin {
            data: data.prepared(),
            mesh: Arc::new(mesh),
            is_beyond,
        }
    }
}

/// The surfaces `wanted` by themselves, each vertex in its colour (sRGB), as light from no side changes it:
/// made now, round what `spheres` gives, on a grid `spacing` Å apart, in what `colours` gives the atoms.
pub async fn bare(
    wanted: &[&Wanted],
    spheres: impl Fn(&Of) -> Vec<Sphere>,
    colours: impl Fn(&Paint) -> Vec<[f32; 3]>,
    spacing: f64,
) -> Vec<(TriMesh, Vec<[f32; 3]>)> {
    let mut made = Vec::with_capacity(wanted.len());
    let mut last: Option<Bare> = None;
    for Wanted { of, paint } in wanted {
        // (two patches of one surface, each another part's, are beside one another)
        let bare = match last.take().filter(|bare| bare.of == *of) {
            Some(bare) => bare,
            None => Bare::of(of.clone(), spheres(of), paint.centre, spacing).await,
        };
        let of_atoms = colours(paint);
        let mesh = bare.cut(paint, &of_atoms);
        let colours = match &paint.potential {
            Some(Potential { map, ends }) => by_potential(&mesh, paint.centre, map, *ends).0,
            None => by_owner(&mesh, &of_atoms),
        };
        made.push((mesh, colours));
        last = Some(bare);
    }
    made
}

/// The surfaces last made, and those being made.
#[derive(Default)]
pub struct Skins {
    places: Vec<Place>,
}

impl Skins {
    /// The surfaces `wanted`, in their order, once all are made. Those that are not are being made
    /// from then on: round what `spheres` gives, on a grid `spacing` Å apart, unless one round the
    /// same atoms is there; in what `colours` gives the atoms. Ask again next frame.
    pub fn get(
        &mut self,
        wanted: &[Wanted],
        spheres: impl Fn(&Of) -> Vec<Sphere>,
        colours: impl Fn(&Paint) -> Vec<[f32; 3]>,
        spacing: f64,
    ) -> Option<Vec<Skin>> {
        let places = self.places_for(wanted);
        let mut made = Vec::with_capacity(wanted.len());
        for (want, &k) in wanted.iter().zip(&places) {
            self.places[k].take_in(want);
            let mut bares = self.places.iter().filter_map(|p| p.bare.as_ref());
            let bare = bares.find(|b| b.of == want.of).cloned();
            // One round the same atoms being made for another is waited for, not made twice.
            let others = self.places.iter().enumerate().filter(|(i, _)| *i != k);
            let mut making = others.filter_map(|(_, p)| p.making.as_ref());
            let is_coming = bare.is_none() && making.any(|m| m.want.of == want.of);
            let place = &mut self.places[k];
            let skin = place.made(want);
            if skin.is_none() && place.making.is_none() && !is_coming {
                let spheres = bare.is_none().then(|| spheres(&want.of));
                place.make(
                    want,
                    bare,
                    spheres.unwrap_or_default(),
                    colours(&want.paint),
                    spacing,
                );
            }
            made.push(skin);
        }
        let made: Vec<Skin> = made.into_iter().collect::<Option<_>>()?;
        while self.places.len() > KEPT.max(wanted.len()) {
            let oldest = (0..self.places.len()).min_by_key(|&i| self.places[i].asked);
            self.places.remove(oldest.expect("there are places"));
        }
        Some(made)
    }

    /// A place for each of `wanted`: the one that has it, or it coming, or one round its atoms;
    /// else the least lately asked of those left, though it be at work on what is no longer asked
    /// for; else a new one.
    fn places_for(&mut self, wanted: &[Wanted]) -> Vec<usize> {
        let mut places: Vec<Option<usize>> = vec![None; wanted.len()];
        let fits: [fn(&Place, &Wanted) -> bool; 3] = [
            |place, want| place.made(want).is_some(),
            |place, want| place.making.as_ref().is_some_and(|m| m.want == *want),
            |place, want| place.is_round(&want.of),
        ];
        for fits in fits {
            for (k, want) in wanted.iter().enumerate() {
                if places[k].is_none() {
                    places[k] = (0..self.places.len())
                        .find(|i| !places.contains(&Some(*i)) && fits(&self.places[*i], want));
                }
            }
        }
        for k in 0..wanted.len() {
            if places[k].is_none() {
                let free = (0..self.places.len()).filter(|i| !places.contains(&Some(*i)));
                let oldest = free.min_by_key(|&i| self.places[i].asked);
                places[k] = oldest.or_else(|| {
                    self.places.push(Place::default());
                    Some(self.places.len() - 1)
                });
            }
        }
        let places: Vec<usize> = places.into_iter().flatten().collect();
        let now = 1 + self.places.iter().map(|p| p.asked).max().unwrap_or(0);
        places.iter().for_each(|&i| self.places[i].asked = now);
        places
    }

    /// Returns once the surfaces being made are done: the next [`get`](Self::get) has them.
    pub fn wait(&self) {
        let is_at_work = |p: &Place| p.making.as_ref().is_some_and(|m| !m.work.is_done());
        while self.places.iter().any(is_at_work) {
            std::thread::sleep(std::time::Duration::from_millis(1));
        }
    }
}

/// A surface last made, as it was last drawn, and the one being made in its place.
#[derive(Default)]
struct Place {
    bare: Option<Arc<Bare>>,
    drawn: Option<(Wanted, Skin)>,
    making: Option<Making>,
    /// When it was last asked for: later is greater.
    asked: u64,
}

struct Making {
    want: Wanted,
    work: Pending<(Arc<Bare>, Skin)>,
}

impl Place {
    /// Takes in what was being made, once it is done; `want` is what is asked for now.
    ///
    /// One is made at a time, and not stopped midway: asked for another, this finishes the one it
    /// is at first.
    fn take_in(&mut self, want: &Wanted) {
        let Some(done) = self.making.take_if(|m| m.work.is_done()) else {
            return;
        };
        // Should making it panic, which says why on stderr, there is none: an empty one, not the
        // same tried again each frame.
        let (bare, skin) = match done.work.finish() {
            Ok((bare, skin)) => (Some(bare), skin),
            Err(_) => (None, no_atoms()),
        };
        // One no longer asked for does not take the place of the one that is.
        if self.bare.as_ref().is_none_or(|b| b.of != want.of) {
            self.bare = bare;
        }
        if self.made(want).is_none() {
            self.drawn = Some((done.want, skin));
        }
    }

    /// Makes `want` on a thread of its own: from `bare`, if that is there, else round `spheres`.
    fn make(
        &mut self,
        want: &Wanted,
        bare: Option<Arc<Bare>>,
        spheres: Vec<Sphere>,
        colours: Vec<[f32; 3]>,
        spacing: f64,
    ) {
        let Wanted { of, paint } = want.clone();
        let work = Pending::awaiting(move || async move {
            let bare = match bare {
                Some(bare) => bare,
                None => Arc::new(Bare::of(of, spheres, paint.centre, spacing).await),
            };
            let skin = bare.drawn(&paint, &colours);
            (bare, skin)
        });
        self.making = Some(Making {
            want: want.clone(),
            work,
        });
    }

    /// What was last drawn, if it is `want`.
    fn made(&self, want: &Wanted) -> Option<Skin> {
        let (made, skin) = self.drawn.as_ref()?;
        (made == want).then(|| skin.clone())
    }

    /// Whether its surface, there or being made, is of `of`.
    fn is_round(&self, of: &Of) -> bool {
        let making = self.making.as_ref().is_some_and(|m| m.want.of == *of);
        making || self.bare.as_ref().is_some_and(|b| b.of == *of)
    }
}

/// The surface of no atoms.
fn no_atoms() -> Skin {
    let mesh = TriMesh::default();
    Skin {
        data: draw::mesh_data(&mesh, &[], None),
        mesh: Arc::new(mesh),
        is_beyond: false,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn of(frame: usize) -> Of {
        Of {
            loaded: 1,
            frame,
            round: vec![true; 2],
        }
    }

    const WHOLE: Paint = Paint {
        colouring: Colouring::Standard,
        potential: None,
        worked_out: 0,
        shown: None,
        shaded: false,
        centre: [0.0; 3],
    };

    /// Asks for two atoms of radius 1 at `frame`, 1 Å apart, and counts how many times they are
    /// asked for in turn.
    fn ask(skins: &mut Skins, frame: usize, paint: &Paint, asked: &mut usize) -> Option<Skin> {
        let skins = ask_all(skins, &[(frame, paint.clone())], asked)?;
        skins.into_iter().next()
    }

    /// The same, of several at once.
    fn ask_all(
        skins: &mut Skins,
        wanted: &[(usize, Paint)],
        asked: &mut usize,
    ) -> Option<Vec<Skin>> {
        let asked = std::cell::Cell::from_mut(asked);
        let atoms = |of: &Of| {
            asked.set(asked.get() + 1);
            let atom = |atom: u32| Sphere {
                atom,
                centre: [of.frame as f64 + f64::from(atom), 0.0, 0.0],
                radius: 1.0,
            };
            vec![atom(0), atom(1)]
        };
        let colours = |_: &Paint| vec![[1.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
        let want = |(frame, paint): &(usize, Paint)| Wanted {
            of: of(*frame),
            paint: paint.clone(),
        };
        let all: Vec<Wanted> = wanted.iter().map(want).collect();
        let made = skins.get(&all, atoms, colours, 0.5)?;
        // Each is of its frame's atoms.
        assert_eq!(made.len(), wanted.len());
        for (skin, (frame, paint)) in made.iter().zip(wanted) {
            let middle = *frame as f64 + 0.5 - paint.centre[0];
            assert!(!skin.mesh.positions.is_empty());
            for p in &skin.mesh.positions {
                assert!((f64::from(p[0]) - middle).abs() < 1.8, "{p:?}");
            }
        }
        Some(made)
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
        while skins.places.iter().any(|p| p.making.is_some()) {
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
            shown: Some(vec![false, true]),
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

    #[test]
    fn several_are_made_at_once_and_one_of_the_same_atoms_not_twice() {
        let (mut skins, mut asked) = (Skins::default(), 0);
        let first = Paint {
            shown: Some(vec![true, false]),
            ..WHOLE
        };
        let both = [(1, WHOLE), (7, WHOLE), (1, first)];
        for _ in 0..3 {
            if ask_all(&mut skins, &both, &mut asked).is_some() {
                break;
            }
            skins.wait();
        }
        assert!(ask_all(&mut skins, &both, &mut asked).is_some());
        assert_eq!(asked, 2, "frame 1's and frame 7's");
        // In another order, or fewer of them, they are there at once.
        let turned = [both[2].clone(), both[0].clone(), both[1].clone()];
        assert!(ask_all(&mut skins, &turned, &mut asked).is_some());
        assert!(ask_all(&mut skins, &both[1..2], &mut asked).is_some());
        assert!(ask_all(&mut skins, &both, &mut asked).is_some());
        assert_eq!(asked, 2);
    }
}
