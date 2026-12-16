//! Files written for other programs, on a thread of their own while the window goes on: atoms as PDB or
//! mmCIF ([`gizmol_core::writing`]), and what is drawn as a 3D model ([`gizmol_core::solid`]).

use std::path::PathBuf;
use std::sync::Arc;

use gizmol_core::displaced::Like;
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

/// A file being written.
pub struct Writing(Pending<Result<Said, String>>);

impl Writing {
    /// Starts writing `shown` into `out`, as `format` has it.
    pub fn start(shown: Shown, out: PathBuf, format: Format) -> Writing {
        Writing(Pending::awaiting(move || async move {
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
        Writing(Pending::awaiting(move || async move {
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
        Writing(Pending::awaiting(move || async move {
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
        self.0.is_done()
    }

    /// What came of it.
    pub fn finish(self) -> Result<Said, String> {
        let stopped = || Err(not_written("it stopped".into()));
        self.0.finish().unwrap_or_else(|_| stopped())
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
