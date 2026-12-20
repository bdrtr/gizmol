//! Files written for other programs, on a thread of their own while the window goes on: atoms as PDB or
//! mmCIF ([`gizmol_core::writing`]), what is drawn as a 3D model ([`gizmol_core::solid`]), and where atoms
//! are through a run as a map ([`gizmol_core::density`]).

use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, PoisonError};

use gizmol_core::displaced::Like;
use gizmol_core::formats::dx;
use gizmol_core::morph::Way;
use gizmol_core::polymer::Polymer;
use gizmol_core::solid;
use gizmol_core::writing::{self, Format, Written};
use gizmol_core::{Frame, Trajectory};

use crate::host::Pending;
use crate::measuring;
use crate::modelling::Drawn;
use crate::script::Said;

/// What is written: those of the atoms shown that are marked, in a frame.
pub struct Shown {
    pub trajectory: Arc<Trajectory>,
    pub polymer: Polymer,
    pub bonds: Vec<(u32, u32)>,
    pub marked: Vec<bool>,
    pub frame: usize,
}

/// What is written of the way from each structure shown to the next.
pub struct Morphed {
    pub trajectory: Arc<Trajectory>,
    pub polymer: Polymer,
    pub bonds: Vec<(u32, u32)>,
    pub likes: Arc<Vec<Like>>,
    pub frame: usize,
    /// How many steps there are from one to the next.
    pub steps: usize,
}

/// What is counted through a run, for a map of where it is.
pub struct Dense {
    /// The run, as its frames are drawn.
    pub run: Arc<Trajectory>,
    /// The atoms counted, and whether they are all the oxygens of water.
    pub atoms: Vec<u32>,
    pub is_water: bool,
    /// Whether it is not they that are counted, but where the pockets between them are.
    pub rooms: bool,
    /// How wide the cells are, Å.
    pub cell: f64,
    /// What the file says of it before its numbers, a line each.
    pub about: Vec<String>,
    /// What is said once it is written of what its numbers are worth, if they may be worth little.
    pub but: Option<String>,
}

/// What is written of a run along one of its motions.
pub struct Swung {
    /// The run, and what its motions are by.
    pub moved: measuring::Moved,
    /// Which of them, from 0, and in how many steps from one end to the other.
    pub mode: usize,
    pub steps: usize,
}

/// Whether the name of `out` says that it is a map as gizmol writes one: OpenDX.
pub fn is_map(out: &Path) -> bool {
    let extension = out.extension();
    extension.is_some_and(|extension| extension.eq_ignore_ascii_case("dx"))
}

/// A file being written.
pub struct Writing {
    work: Pending<Result<Said, String>>,
    /// How far it is, where that takes long enough to be said.
    doing: Arc<Mutex<Option<String>>>,
}

impl Writing {
    /// What `work` writes, which says nothing of how far it is.
    fn of(work: Pending<Result<Said, String>>) -> Writing {
        Writing {
            work,
            doing: Arc::default(),
        }
    }

    /// How far it is, for the HUD, if it says.
    pub fn doing(&self) -> Option<String> {
        let doing = self.doing.lock().unwrap_or_else(PoisonError::into_inner);
        doing.clone()
    }

    /// Starts counting where what `dense` has is through its run, and writing that into `out`, a map.
    pub fn start_density(dense: Dense, out: PathBuf) -> Writing {
        let begun = if dense.rooms {
            "pockets: finding…"
        } else {
            "density: counting…"
        };
        let doing = Arc::new(Mutex::new(Some(begun.to_string())));
        let says = doing.clone();
        let work = Pending::awaiting(move || async move {
            let Dense {
                run,
                atoms,
                is_water,
                rooms,
                cell,
                mut about,
                but,
            } = dense;
            let all = run.frames.count();
            let what = if rooms {
                "pockets: found"
            } else {
                "density: counted"
            };
            let say = |through: usize| {
                let said = format!("{what} in {through} of {all} frames so far…");
                *says.lock().unwrap_or_else(PoisonError::into_inner) = Some(said);
            };
            let counts = measuring::counted(&run, (&atoms, rooms), cell, say).await;
            let counts = counts.map_err(not_written)?;
            let map = match rooms {
                true => counts.map_of_rooms(),
                false => counts.map(is_water),
            };
            let map = map.map_err(|why| match rooms {
                true => not_written("there is no pocket in any frame".into()),
                false => not_written(why),
            })?;
            let (count, frames) = (atoms.len(), counts.frames());
            let counted = match rooms {
                true => format!("the pockets between {count} atoms found in {frames} frames, in cells of {cell} Å"),
                false => format!("{count} atoms counted in {frames} frames, in cells of {cell} Å"),
            };
            about.push(counted.clone());
            let written = dx::write(&map, &about);
            let wrote = crate::host::write(&out, written.as_bytes());
            wrote.map_err(|e| not_written(e.to_string()))?;
            // (a browser's page has no files but those it is given)
            #[cfg(target_arch = "wasm32")]
            gizmol_core::files::give(out.clone(), written.into_bytes());
            let mut said = format!("written: {}, {counted}", out.display());
            if frames < all {
                said += &format!("; {} frames could not be read", all - frames);
            }
            but.iter().for_each(|but| said += &format!(" · {but}"));
            Ok(Said::Note(said))
        });
        Writing { work, doing }
    }

    /// Starts finding the motions that `swung` has and writing the frames that lie along one of them into
    /// `out`, as `format` has it: all the atoms of the run but water, each frame laid as the motions were
    /// found.
    pub fn start_swing(swung: Swung, out: PathBuf, format: Format) -> Writing {
        let doing = Arc::new(Mutex::new(Some(
            "motions: going through the frames…".to_string(),
        )));
        let work = Pending::awaiting(move || async move {
            let Swung { moved, mode, steps } = swung;
            let found = measuring::whole(&moved).await.map_err(not_written)?;
            let modes = found
                .modes
                .as_ref()
                .ok_or_else(|| not_written("its frames were not read".into()))?;
            if mode >= modes.each.len() {
                let count = modes.each.len();
                return Err(not_written(format!(
                    "it has {count} motions worked out, and this is number {}",
                    mode + 1
                )));
            }
            let run = moved.0.run().fitted(&found.fit);
            let polymer = Polymer::of(&run);
            let bonds = gizmol_core::bonds::of(&run);
            let is_water = |i: usize| {
                run.labels
                    .get(i)
                    .is_some_and(|l| gizmol_core::polymer::is_water(&l.residue))
            };
            let marked: Vec<bool> = (0..run.elements.len()).map(|i| !is_water(i)).collect();
            let mut frames = Vec::new();
            for k in modes.swing(mode, steps) {
                measuring::have_frame(&run, k).await;
                frames.push(run.frames.get(k).map_err(not_written)?);
                crate::host::pause(std::time::Duration::ZERO).await;
            }
            let frames: Vec<&Frame> = frames.iter().map(|frame| &**frame).collect();
            let written = writing::write_frames(&run, &polymer, &bonds, &marked, &frames, format);
            let written = written.map_err(not_written)?;
            let wrote = crate::host::write(&out, written.text.as_bytes());
            wrote.map_err(|e| not_written(e.to_string()))?;
            // (a browser's page has no files but those it is given)
            #[cfg(target_arch = "wasm32")]
            gizmol_core::files::give(out.clone(), written.text.as_bytes().to_vec());
            let (what, count) = (about(&written), frames.len());
            let share = 100.0 * modes.share(mode);
            let out = out.display();
            Ok(Said::Note(format!(
                "written: {out}, {count} frames of {what} along motion {}, {share:.1} % of all",
                mode + 1
            )))
        });
        Writing { work, doing }
    }

    /// Starts writing `shown` into `out`, as `format` has it.
    pub fn start(shown: Shown, out: PathBuf, format: Format) -> Writing {
        Writing::of(Pending::awaiting(move || async move {
            let Shown {
                trajectory,
                polymer,
                bonds,
                marked,
                frame,
            } = shown;
            measuring::have_frame(&trajectory, frame).await;
            let written = writing::write(&trajectory, &polymer, &bonds, &marked, frame, format);
            let written = written.map_err(not_written)?;
            let wrote = crate::host::write(&out, written.text.as_bytes());
            wrote.map_err(|e| not_written(e.to_string()))?;
            let what = about(&written);
            Ok(Said::Note(format!("written: {}, {what}", out.display())))
        }))
    }

    /// Starts writing the way that `morphed` has into `out`, as `format` has it: a frame for each step.
    pub fn start_morph(morphed: Morphed, out: PathBuf, format: Format) -> Writing {
        Writing::of(Pending::awaiting(move || async move {
            let Morphed {
                trajectory: t,
                polymer,
                bonds,
                likes,
                frame,
                steps,
            } = morphed;
            measuring::have_frame(&t, frame).await;
            let way = Way::through(&t, &polymer, &likes, &bonds, frame, steps);
            let way = way.map_err(not_written)?;
            let frames = frames_of(&way).await;
            let frames: Vec<&Frame> = frames.iter().collect();
            let written =
                writing::write_frames(&t, &polymer, &bonds, &way.marked(), &frames, format);
            let written = written.map_err(not_written)?;
            let wrote = crate::host::write(&out, written.text.as_bytes());
            wrote.map_err(|e| not_written(e.to_string()))?;
            // (a browser's page has no files but those it is given)
            #[cfg(target_arch = "wasm32")]
            gizmol_core::files::give(out.clone(), written.text.as_bytes().to_vec());
            let (what, count) = (about(&written), frames.len());
            let out = out.display();
            Ok(Said::Note(format!(
                "written: {out}, {count} frames of {what}"
            )))
        }))
    }

    /// Starts writing what is `drawn` into `out`, a 3D model as `format` has it.
    pub fn start_model(drawn: Drawn, out: PathBuf, format: solid::Format) -> Writing {
        Writing::of(Pending::awaiting(move || async move {
            let model = drawn.model().await.map_err(not_written)?;
            let written = model.write(format).map_err(not_written)?;
            let wrote = crate::host::write(&out, &written);
            wrote.map_err(|e| not_written(e.to_string()))?;
            let mut said = format!(
                "written: {}, {} triangles",
                out.display(),
                model.triangles()
            );
            if format == solid::Format::Stl && !model.lines.is_empty() {
                said += "; a map's lines are in no STL file: they are left out";
            }
            Ok(Said::Note(said))
        }))
    }

    pub fn is_done(&self) -> bool {
        self.work.is_done()
    }

    /// What came of it.
    pub fn finish(self) -> Result<Said, String> {
        let stopped = || Err(not_written("it stopped".into()));
        self.work.finish().unwrap_or_else(|_| stopped())
    }
}

/// The frames of `way`: one after another in a browser, for its page to go on between them.
async fn frames_of(way: &Way) -> Vec<Frame> {
    #[cfg(target_arch = "wasm32")]
    {
        let mut frames = Vec::new();
        for k in 0..way.count() {
            frames.push(way.frame(k));
            crate::host::pause(std::time::Duration::ZERO).await;
        }
        frames
    }
    #[cfg(not(target_arch = "wasm32"))]
    way.frames()
}

fn not_written(why: String) -> String {
    format!("not written: {why}")
}

/// How many atoms were `written`, and the first few that have another name there.
fn about(written: &Written) -> String {
    const FEW: usize = 4;
    let renamed = &written.renamed;
    let mut said = format!("{} atoms", written.atoms);
    for named in renamed.iter().take(FEW) {
        said += &format!("; {named}");
    }
    if renamed.len() > FEW {
        said += &format!("; and {} more renamed", renamed.len() - FEW);
    }
    said
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_first_few_renamed_are_said() {
        let of = |count: usize| Written {
            text: String::new(),
            atoms: 10,
            renamed: (0..count).map(|k| format!("chain {k} is B")).collect(),
        };
        assert_eq!(about(&of(0)), "10 atoms");
        assert_eq!(about(&of(1)), "10 atoms; chain 0 is B");
        assert!(about(&of(6)).ends_with("chain 3 is B; and 2 more renamed"));
    }
}
