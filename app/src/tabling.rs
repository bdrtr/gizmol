//! Tables of what a run does and of the atoms, made on a thread of their own while the window goes on:
//! into a file, or as an answer to whoever asked ([`crate::script`]).

use std::path::PathBuf;
use std::sync::Arc;

use gizmol_core::area::Open;
use gizmol_core::contact_map::{ContactMap, Row};
use gizmol_core::contacts::Chemistry;
use gizmol_core::displaced::Like;
use gizmol_core::interface::{self, Interface};
use gizmol_core::map::Map;
use gizmol_core::measure::Measure;
use gizmol_core::motion::followed_in;
use gizmol_core::notes::Measured;
use gizmol_core::polymer::Polymer;
use gizmol_core::select::Selection;
use gizmol_core::{
    base_pairs, gyration, map_fit, pockets, rotamers, secondary, tables, Trajectory,
};

use crate::host::Pending;
use crate::measuring::{self, Alike, Counted, Moved, Of, SHARE};

/// How many of a run's motions a table has each frame along.
const FOLLOWED: usize = 5;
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
    /// The cluster of the run that each frame is in.
    Clusters(Grouping),
    /// How the backbone of each amino acid of this is bent, in the frame shown.
    Backbone(Selection),
    /// And its side chain.
    SideChains(Selection),
    /// Which residues touch those of this, in the frame shown.
    Touching(Selection),
    /// The pockets between something's atoms, in the frame shown.
    Pockets(Selection),
    /// The residues at the interface of something with something else, in the frame shown.
    Interface(Selection, Selection),
    /// The contacts that cross it.
    Crossing(Selection, Selection),
    /// Every interface between two chains of something that touch, in the frame shown.
    Interfaces(Selection),
    /// The base pairs of something's DNA and RNA, in the frame shown.
    BasePairs(Selection),
    /// Where the residues of something are in the proteins of UniProt's that its chains are of.
    Proteins(Selection),
    /// What UniProt says of the proteins that something is of.
    Features(Selection),
    /// The domains of the proteins that something is of.
    Domains(Selection),
    /// The variants UniProt knows of the proteins that something is of, with the residues there.
    Variants(Selection),
    /// What the wwPDB's validation report says of the residues of something.
    Validation(Selection),
    /// The polyhedra drawn.
    Polyhedra,
    /// How the molecule vibrates, as its file has it.
    Vibrations,
    /// How compact something is in every frame: its radius of gyration.
    Gyration(Selection),
    /// Which of its amino acids are in a helix or a strand in every frame.
    Folds(Selection),
    /// The motions a run mostly makes, by something: how much of all its motion each is.
    Modes(Selection),
    /// Where each frame is along the first of those.
    ModesFollowed(Selection),
    /// How well each residue of this fits the density shown, in the frame shown.
    QScores(Selection),
    /// How far each residue of this lies from its like in the first structure, in the frame shown.
    Displacements(Selection),
    /// The area of each residue of this, in the frame shown.
    Areas(Bare),
    /// The contacts of this with the rest, and in how much of the run each is there.
    Contacts(Selection),
    /// The area of this in each frame.
    AreaFollowed(Bare),
}

/// What the clusters of a run are by: the atoms whose places are compared, and how near the frames of one
/// are to one of them, Å; with none, that is found.
#[derive(Clone, Debug, PartialEq)]
pub struct Grouping {
    pub of: Selection,
    pub within: Option<f64>,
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
    Clusters(Alike, Option<f64>),
    Backbone(Arc<Trajectory>, Arc<Polymer>, Vec<bool>, usize),
    SideChains(Arc<Trajectory>, Vec<bool>, usize),
    Touching(Arc<Trajectory>, Arc<Vec<Row>>, Vec<bool>, usize),
    QScores(Arc<Trajectory>, Arc<Map>, Vec<bool>, usize),
    Displacements(Arc<Trajectory>, Arc<Vec<Like>>, Vec<bool>, usize),
    Areas(Arc<Trajectory>, Vec<bool>, Open, usize),
    AreaFollowed(Arc<Trajectory>, Open),
    Contacts(Counted),
    /// The pockets between these atoms of this, in a frame.
    Pockets(Arc<Trajectory>, Vec<bool>, usize),
    /// The interface of these atoms of this with those, in a frame.
    Interface(Arc<Trajectory>, [Vec<bool>; 2], usize),
    /// What crosses it, by this chemistry.
    Crossing(Arc<Trajectory>, Arc<Chemistry>, [Vec<bool>; 2], usize),
    /// The interfaces between the chains of this that have one of these atoms, in a frame.
    Interfaces(
        Arc<Trajectory>,
        Arc<Polymer>,
        Arc<Chemistry>,
        Vec<bool>,
        usize,
    ),
    /// The vibrations of this.
    Vibrations(Arc<Trajectory>),
    /// These polyhedra of this, in a frame.
    Polyhedra(
        Arc<Trajectory>,
        Vec<gizmol_core::polyhedra::Polyhedron>,
        usize,
    ),
    /// What this report says of the residues of this that have one of these atoms.
    Validation(
        Arc<gizmol_core::validation::Report>,
        Arc<Trajectory>,
        Vec<bool>,
    ),
    /// The variants of the proteins that these atoms of this are of.
    Variants(Arc<Trajectory>, Vec<bool>),
    /// The domains of the proteins that these atoms of this are of.
    Domains(Arc<Trajectory>, Vec<bool>),
    /// What UniProt says of the proteins that these atoms of this are of.
    Features(Arc<Trajectory>, Vec<bool>),
    /// Where the residues of this with one of these atoms are in their proteins.
    Proteins(Arc<Trajectory>, Vec<bool>),
    /// The base pairs of this that have one of these atoms, in a frame.
    BasePairs(Arc<Trajectory>, Arc<Polymer>, Vec<bool>, usize),
    /// The radius of gyration of these atoms of this, each with its mass, in every frame.
    Gyration(Arc<Trajectory>, Vec<(u32, f64)>),
    /// The helices and strands of this in every frame, of the amino acids with one of these atoms.
    Folds(Arc<Trajectory>, Arc<Polymer>, Vec<bool>),
    /// The motions this mostly makes, or where each frame is along the first of them.
    Modes(Moved, bool),
}

impl Source {
    async fn table(&self) -> Result<String, String> {
        Ok(match self {
            Source::Rmsd(of) => measuring::whole(of).await?.rmsd_table(),
            Source::Rmsf(of, run) => measuring::whole(of).await?.rmsf_table(run),
            Source::Followed(of, atoms) => {
                let measure = |frames: &[usize]| followed_in(of, atoms, frames, SHARE);
                let (values, times): (Vec<_>, Vec<_>) =
                    measuring::each_frame(of, measure).await.into_iter().unzip();
                tables::over_frames(Measure::heading(atoms.len()), &values, &times)
            }
            Source::Atoms(of, marked, frame) => {
                measuring::have_frame(of, *frame).await;
                tables::atoms(of, marked, *frame)
            }
            Source::Clusters(of, within) => {
                let found = measuring::whole(of).await?;
                let clusters = found.clusters(*within).ok_or("its frames were not read")?;
                let distances = found.distances.as_ref().ok_or("its frames were not read")?;
                tables::clusters(distances, &clusters)
            }
            Source::Backbone(of, polymer, marked, frame) => {
                measuring::have_frame(of, *frame).await;
                let now = of.frames.at(*frame);
                let bends = gizmol_core::ramachandran::bends(of, polymer, now.exact());
                tables::backbone(of, marked, &bends)
            }
            Source::SideChains(of, marked, frame) => {
                measuring::have_frame(of, *frame).await;
                let now = of.frames.at(*frame);
                tables::side_chains(of, marked, &rotamers::side_chains(of, now.exact()))
            }
            Source::Touching(of, rows, marked, frame) => {
                measuring::have_frame(of, *frame).await;
                let now = of.frames.at(*frame);
                let map = ContactMap::new(of, rows.clone(), now.exact());
                tables::touching(of, marked, &map)
            }
            Source::QScores(of, map, marked, frame) => {
                measuring::have_frame(of, *frame).await;
                let q = map_fit::of_atoms(of, map, *frame, marked);
                if map_fit::mean(&q).is_nan() {
                    return Err(format!("none of its atoms is in {}", map.name));
                }
                tables::q_scores(of, &q)
            }
            Source::Displacements(of, likes, marked, frame) => {
                measuring::have_frame(of, *frame).await;
                let now = of.frames.at(*frame);
                tables::displacements(of, marked, likes, now.exact())
            }
            Source::Areas(of, marked, open, frame) => {
                measuring::have_frame(of, *frame).await;
                tables::areas(of, marked, &open.of_atoms(of, *frame))
            }
            Source::Contacts(of) => measuring::whole(of).await?.table(&of.run, &of.joining),
            Source::Modes(of, followed) => {
                let found = measuring::whole(of).await?;
                let modes = found.modes.as_ref().ok_or("its frames were not read")?;
                match followed {
                    true => modes.followed(FOLLOWED),
                    false => modes.table(),
                }
            }
            Source::Folds(of, polymer, marked) => {
                let measure = |frames: &[usize]| secondary::followed_in(of, polymer, frames, SHARE);
                let found = measuring::each_frame(of, measure).await;
                tables::folds(polymer, marked, &found)
            }
            Source::Gyration(of, weighed) => {
                let measure = |frames: &[usize]| gyration::followed_in(of, weighed, frames, SHARE);
                let (radii, times): (Vec<_>, Vec<_>) =
                    measuring::each_frame(of, measure).await.into_iter().unzip();
                tables::over_frames(measuring::GYRATION, &radii, &times)
            }
            Source::Proteins(of, marked) => gizmol_core::proteins::table(of, marked),
            Source::Features(of, marked) => gizmol_core::features::table(of, marked)?,
            Source::Domains(of, marked) => gizmol_core::domains::table(of, marked)?,
            Source::Variants(of, marked) => gizmol_core::features::variants(of, marked)?,
            Source::Validation(report, of, marked) => report.table_of(of, marked),
            Source::Vibrations(of) => gizmol_core::vibrations::table(of),
            Source::Polyhedra(of, polyhedra, frame) => {
                measuring::have_frame(of, *frame).await;
                gizmol_core::polyhedra::table(of, polyhedra, *frame)
            }
            Source::BasePairs(of, polymer, marked, frame) => {
                measuring::have_frame(of, *frame).await;
                let pairs = base_pairs::of(of, polymer, of.frames.at(*frame).exact());
                base_pairs::table(of, marked, &pairs)
            }
            Source::Interfaces(of, polymer, chemistry, marked, frame) => {
                measuring::have_frame(of, *frame).await;
                let chains = interface::chains(of, polymer, marked);
                let found = interface::between_all(of, &chains, chemistry, *frame);
                interface::list_table(&chains, &found)
            }
            Source::Crossing(of, chemistry, [first, second], frame) => {
                measuring::have_frame(of, *frame).await;
                let found = Interface::of(of, first, second, *frame)?;
                let crossing = found.crossing(chemistry, of.frames.at(*frame).exact());
                interface::crossing_table(of, &crossing)
            }
            Source::Interface(of, [first, second], frame) => {
                measuring::have_frame(of, *frame).await;
                Interface::of(of, first, second, *frame)?.table(of)
            }
            Source::Pockets(of, marked, frame) => {
                measuring::have_frame(of, *frame).await;
                let now = of.frames.at(*frame);
                let atoms = pockets::atoms_of(of, marked);
                pockets::table(of, &pockets::of(of, now.exact(), &atoms)?)
            }
            Source::AreaFollowed(of, open) => {
                let measure = |frames: &[usize]| open.followed_in(of, frames, SHARE);
                let (areas, times): (Vec<_>, Vec<_>) =
                    measuring::each_frame(of, measure).await.into_iter().unzip();
                tables::over_frames("area (Å²)", &areas, &times)
            }
        })
    }
}

/// A table being made.
pub struct Tabling(Pending<Result<Said, String>>);

impl Tabling {
    /// Starts making the table of `source`, to be written into `out` or to be the answer.
    pub fn start(source: Source, out: Option<PathBuf>) -> Tabling {
        Tabling(Pending::awaiting(move || async move {
            let table = source.table().await?;
            let Some(out) = out else {
                return Ok(Said::Answer(table.trim_end().into()));
            };
            crate::host::write(&out, table.as_bytes()).map_err(|e| format!("no table: {e}"))?;
            Ok(Said::Note(format!("table: {}", out.display())))
        }))
    }

    pub fn is_done(&self) -> bool {
        self.0.is_done()
    }

    /// What came of it.
    pub fn finish(self) -> Result<Said, String> {
        let stopped = || Err("no table: its making stopped".into());
        self.0.finish().unwrap_or_else(|_| stopped())
    }
}
