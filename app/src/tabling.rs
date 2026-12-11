//! Tables of what a run does and of the atoms, made on a thread of their own while the window goes on:
//! into a file, or as an answer to whoever asked ([`crate::script`]).

use std::path::PathBuf;
use std::sync::Arc;
use std::thread::JoinHandle;

use gizmol_core::area::Open;
use gizmol_core::measure::Measure;
use gizmol_core::motion::followed;
use gizmol_core::notes::Measured;
use gizmol_core::select::Selection;
use gizmol_core::{tables, Trajectory};

use crate::measuring::{self, Of, SHARE};
use crate::script::Said;

/// What there is a table of.
#[derive(Clone, Debug, PartialEq)]
pub enum Table {
    /// How far each frame is from the one the others are laid over, by this.
    Rmsd(Selection),
    /// How much each residue of this moves about its mean place.
    Rmsf(Selection),
    /// What is between atoms in each frame.
    Followed(Measured),
    /// The atoms of this, in the frame shown.
    Atoms(Selection),
    /// The area of each residue of this, in the frame shown.
    Areas(Bare),
    /// The area of this in each frame.
    AreaFollowed(Bare),
}

/// What the area is of that water can touch, as if there were nothing else but what is `beside` it.
#[derive(Clone, Debug, PartialEq)]
pub struct Bare {
    pub of: Selection,
    pub beside: Option<Selection>,
}

/// The same, found in what is shown.
pub enum Source {
    Rmsd(Of),
    Rmsf(Of, Arc<Trajectory>),
    Followed(Arc<Trajectory>, Vec<u32>),
    Atoms(Arc<Trajectory>, Vec<bool>, usize),
    Areas(Arc<Trajectory>, Vec<bool>, Open, usize),
    AreaFollowed(Arc<Trajectory>, Open),
}

impl Source {
    fn table(&self) -> Result<String, String> {
        Ok(match self {
            Source::Rmsd(of) => measuring::whole(of)?.rmsd_table(),
            Source::Rmsf(of, run) => measuring::whole(of)?.rmsf_table(run),
            Source::Followed(of, atoms) => {
                let (values, times) = followed(of, atoms, SHARE);
                tables::over_frames(Measure::heading(atoms.len()), &values, &times)
            }
            Source::Atoms(of, marked, frame) => tables::atoms(of, marked, *frame),
            Source::Areas(of, marked, open, frame) => {
                tables::areas(of, marked, &open.of_atoms(of, *frame))
            }
            Source::AreaFollowed(of, open) => {
                let (areas, times) = open.followed(of, SHARE);
                tables::over_frames("area (Å²)", &areas, &times)
            }
        })
    }
}

/// A table being made.
pub struct Tabling(JoinHandle<Result<Said, String>>);

impl Tabling {
    /// Starts making the table of `source`, to be written into `out` or to be the answer.
    pub fn start(source: Source, out: Option<PathBuf>) -> Tabling {
        Tabling(std::thread::spawn(move || {
            let table = source.table()?;
            let Some(out) = out else {
                return Ok(Said::Answer(table.trim_end().into()));
            };
            let written = std::fs::write(&out, table);
            written.map_err(|e| format!("no table: {}: {e}", out.display()))?;
            Ok(Said::Note(format!("table: {}", out.display())))
        }))
    }

    pub fn is_done(&self) -> bool {
        self.0.is_finished()
    }

    /// What came of it.
    pub fn finish(self) -> Result<Said, String> {
        let stopped = || Err("no table: its making stopped".into());
        self.0.join().unwrap_or_else(|_| stopped())
    }
}
