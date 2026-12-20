//! The structures shown: each read from its file and watched, as the file lists it or as one of the
//! assemblies it states, and the others laid over the first if that was asked for. What is drawn is
//! all of them as one system ([`Trajectory::together`]).

use std::path::{Path, PathBuf};
use std::sync::Arc;

use gizmo::app::hot_data::{HotData, Reload};
use gizmol_core::assembly::{Assembly, Operation};
use gizmol_core::conformations::Conformations;
use gizmol_core::crystal::Around;
use gizmol_core::domains::Domain;
use gizmol_core::ensemble::Ensemble;
use gizmol_core::features::Known;
use gizmol_core::formats;
use gizmol_core::motion::{representatives, Fit, Representatives};
use gizmol_core::polymer::Polymer;
use gizmol_core::select::Selection;
use gizmol_core::superpose::{By, Laid, Posed};
use gizmol_core::together::free_name;
use gizmol_core::values::{Given, Table};
use gizmol_core::whole::Unmade;
use gizmol_core::{Filling, Trajectory};

use crate::record::Own;
use crate::widgets::shortened;
use crate::{console, fetch, host};

/// The most atoms an assembly may have to be made: past it, what the file lists is shown. A virus's
/// shell of 60 copies is a few hundred thousand; the largest there are, tens of millions, would be
/// more than most machines can hold.
const MOST_ATOMS: usize = 3_000_000;

/// A file read, and read again when it changes.
pub type Watched = HotData<Arc<Trajectory>>;

/// What a structure is read from: the file that says who its atoms are and, if a simulation's
/// trajectory is open over it, those that say where they are.
#[derive(Clone, Debug, PartialEq)]
pub struct Files {
    /// The structure's file.
    pub structure: PathBuf,
    /// The files of the run, one after another; none where the structure's own has its frames.
    pub run: Vec<PathBuf>,
    /// Which of its residues' conformations are read: with a run, whose frames are of one, the
    /// first.
    pub conformations: Conformations,
}

impl From<PathBuf> for Files {
    fn from(structure: PathBuf) -> Files {
        Files {
            structure,
            run: Vec::new(),
            conformations: Conformations::First,
        }
    }
}

impl Files {
    /// The structures among `paths`, in their order, each with the run that is named after it; one
    /// named before any is the first's, as files dropped together come in any order. An error is a
    /// run with no structure among them. A structure named right after a topology is where its
    /// atoms are, the first of its run: a PDB file after a PSF.
    pub fn among(paths: &[PathBuf]) -> Result<Vec<Files>, Vec<PathBuf>> {
        let mut each: Vec<Files> = Vec::new();
        let mut before = Vec::new();
        for path in paths {
            let places = |files: &Files| {
                files.run.is_empty()
                    && formats::is_placeless(&files.structure)
                    && !formats::is_placeless(path)
            };
            match (is_of_run(path), each.last_mut()) {
                (false, Some(files)) if places(files) => files.run.push(path.clone()),
                (false, _) => each.push(path.clone().into()),
                (true, Some(files)) => files.run.push(path.clone()),
                (true, None) => before.push(path.clone()),
            }
        }
        match each.first_mut() {
            Some(first) => {
                first.run.splice(..0, before);
                Ok(each)
            }
            None if before.is_empty() => Ok(each),
            None => Err(before),
        }
    }

    /// What they are called: `md.gro`, `md.gro + md.xtc`, `md.gro + 3 files`.
    pub fn name(&self) -> String {
        let name = file_name(&self.structure);
        match &self.run[..] {
            [] => name,
            [one] => format!("{name} + {}", file_name(one)),
            several => format!("{name} + {} files", several.len()),
        }
    }
}

/// Whether the file at `path` is of frames alone, by its name.
pub fn is_of_run(path: &Path) -> bool {
    formats::motion_for_path(path).is_some()
}

/// Where a structure is from.
pub enum Source {
    /// Files, watched: read again when one changes.
    File(Files),
    /// The same, read already ([`load`]).
    Read(Files, Box<Watched>),
    /// A trajectory held in memory, under a name: the built-in molecule, or a copy of what a
    /// window shows, for its picture.
    Memory(String, Box<Trajectory>),
}

/// Reads `files`, to be watched.
pub fn load(files: &Files) -> Result<Watched, String> {
    let conformations = files.conformations;
    let read = move |paths: &[PathBuf]| {
        let read = match (conformations, paths) {
            (Conformations::All, [alone]) => formats::read_all(alone),
            _ => formats::read_over(&paths[0], &paths[1..]),
        };
        read.map(|mut read| {
            // Which proteins the chains of an entry of the PDB's are, as SIFTS said when it was fetched: the
            // file's own numbers are as old as the file.
            if let Some(stretches) = crate::fetch::proteins_of(&paths[0]) {
                read.proteins = stretches;
                read.own_its_chains();
            }
            Arc::new(read)
        })
    };
    let structure = std::iter::once(crate::fetch::found(&files.structure));
    let paths = structure.chain(files.run.iter().cloned());
    HotData::load(paths, read).map_err(|e| e.to_string())
}

/// How the frames of a run are laid over one of them, as it was asked for.
#[derive(Clone, Debug, PartialEq)]
pub struct Onto {
    /// The frame, from 0; past the last, the last.
    pub frame: usize,
    /// What of the system they are laid by: the alpha carbons and C4′s of it, or its atoms where it
    /// has too few ([`representatives`]).
    pub by: Selection,
}

impl Onto {
    /// How it lays the frames of `trajectory`, and by which atoms; or why it cannot.
    pub fn fit(&self, trajectory: &Trajectory) -> Result<(Fit, Representatives), String> {
        let polymer = Polymer::of(trajectory);
        let frame = self.frame.min(trajectory.frames.count() - 1);
        let by = stand_for(&self.by, trajectory, &polymer, frame)?;
        Ok((Fit::new(trajectory, &by.atoms, frame)?, by))
    }
}

/// What stands for `of` in `trajectory`, whose distances are measured in `frame`; or why nothing
/// does.
pub fn stand_for(
    of: &Selection,
    trajectory: &Trajectory,
    polymer: &Polymer,
    frame: usize,
) -> Result<Representatives, String> {
    let said = |e: String| format!("{}: {e}", of.text());
    let atoms = of.atoms(trajectory, polymer, frame);
    let atoms = atoms.map_err(|e| said(e.to_string()))?;
    let among = representatives(trajectory, polymer, |atom| atoms[atom as usize]);
    match among.atoms.is_empty() {
        true => Err(said("there is none of it here".into())),
        false => Ok(among),
    }
}

/// `atoms`, which stand for `what`, in words: `30 alpha carbons of chain A`.
pub fn said_of(atoms: &Representatives, what: &Selection) -> String {
    match what.is_all() {
        true => atoms.to_string(),
        false => format!("{atoms} of {}", shortened(what.text(), (30, 20))),
    }
}

/// A structure shown.
pub struct Model {
    /// Its files' name ([`Files::name`]), or the sample's.
    pub name: String,
    /// What it is called among the others, in selections too: the file's name without its ending,
    /// and with a number where another has that.
    pub called: String,
    from: Held,
    /// The assembly asked for, from 0; none for the atoms as the file lists them.
    pub assembly: Option<usize>,
    /// Whether a simulation's molecules are to be whole, and not as its box breaks them. One from no
    /// file is as it was given.
    pub whole: bool,
    /// How many frames before and after each are in the mean that is drawn of it
    /// ([`Trajectory::smoothed`]); none, each as it is.
    pub beside: usize,
    /// Why they are not, where that was asked for and there is a box to break them.
    unmade: Option<Unmade>,
    /// Which of its crystal's molecules are to be beside it ([`Arranged::around`]).
    around: Option<Around>,
    /// Why they are not, where that was asked for.
    alone: Option<String>,
    /// How the frames of its run are to be laid over one another, if they are.
    pub onto: Option<Onto>,
    /// How they are laid, or why they are not, where that was asked for.
    fitted: Option<Result<(Fit, Representatives), String>>,
    /// What is shown of it before its frames are laid so.
    moving: Arc<Trajectory>,
    /// Which of its frames are to be drawn at once ([`Arranged::ensemble`]).
    ensemble: Option<Ensemble>,
    /// Why they are not, where that was asked for.
    unspread: Option<String>,
    /// What is shown of it a frame at a time, where its file has it.
    posed: Arc<Trajectory>,
    /// What is shown of it: that, or its frames at once.
    drawn: Arc<Trajectory>,
    /// How it lies over the first, or why it does not, where that was asked for.
    pub laid: Option<Result<Laid, String>>,
}

enum Held {
    File(Files, Box<Watched>),
    Memory(Arc<Trajectory>),
}

impl Held {
    /// What it holds.
    fn trajectory(&self) -> &Arc<Trajectory> {
        match self {
            Held::File(_, data) => data.get(),
            Held::Memory(trajectory) => trajectory,
        }
    }
}

/// Where a structure is from, kept to show it again: of files their paths alone, so that the atoms of
/// one closed are not.
#[derive(Clone)]
pub enum Origin {
    /// Files.
    File(Files),
    /// A trajectory held in memory.
    Memory(Arc<Trajectory>),
}

impl PartialEq for Origin {
    /// Whether it is the same file, or the very same trajectory.
    fn eq(&self, other: &Origin) -> bool {
        match (self, other) {
            (Origin::File(a), Origin::File(b)) => a == b,
            (Origin::Memory(a), Origin::Memory(b)) => Arc::ptr_eq(a, b),
            _ => false,
        }
    }
}

/// A structure as it is shown: what is needed to show it so again.
#[derive(Clone, PartialEq)]
pub struct Shown {
    /// The file's name, or the sample's.
    pub name: String,
    /// What it is called among the others ([`Model::called`]).
    pub called: String,
    /// Where it is from.
    pub from: Origin,
    /// The assembly asked for ([`Model::assembly`]).
    pub assembly: Option<usize>,
    /// Whether its molecules are to be whole ([`Model::whole`]).
    pub whole: bool,
    /// Of how many frames on either side each is drawn the mean ([`Model::beside`]).
    pub beside: usize,
    /// How its frames are to be laid over one another ([`Model::onto`]).
    pub onto: Option<Onto>,
}

/// The structures shown, in their order, and whether the others are laid over the first.
#[derive(Clone, Default, PartialEq)]
pub struct Arranged {
    /// Each of them.
    pub each: Vec<Shown>,
    /// What the others are laid over the first by, if they are.
    pub superposed: Option<By>,
    /// Which of the molecules that crystals' symmetry puts beside them are shown, if any are.
    pub around: Option<Around>,
    /// Which frames of each run are drawn at once, if any are.
    pub ensemble: Option<Ensemble>,
    /// Where the values that residues are coloured by are from, if there are any.
    pub values: Option<Given>,
}

impl Model {
    /// The structure `source` names, or why it cannot be read. Of a file, the first assembly: what
    /// the authors say the molecule is, where they say it.
    pub fn new(source: Source) -> Result<Model, String> {
        let (name, from) = match source {
            Source::File(files) => {
                let data = Box::new(load(&files)?);
                (files.name(), Held::File(files, data))
            }
            Source::Read(files, data) => (files.name(), Held::File(files, data)),
            Source::Memory(name, trajectory) => (name, Held::Memory(Arc::from(trajectory))),
        };
        let is_file = matches!(from, Held::File(..));
        let mut model = Model {
            called: String::new(),
            name,
            assembly: is_file.then_some(0),
            whole: is_file,
            beside: 0,
            unmade: None,
            around: None,
            alone: None,
            onto: None,
            fitted: None,
            moving: from.trajectory().clone(),
            ensemble: None,
            unspread: None,
            posed: from.trajectory().clone(),
            drawn: from.trajectory().clone(),
            laid: None,
            from,
        };
        model.called = model.own_name();
        model.make();
        Ok(model)
    }

    /// What it is called where no other is called so: what its file says, or that file's name.
    fn own_name(&self) -> String {
        let own = self.file().structures.first();
        own.map_or_else(|| self.name.clone(), |s| s.name.clone())
    }

    /// What a script has to know of it.
    pub fn own(&self) -> Own {
        Own {
            name: self.own_name(),
            has_box: self.has_box(),
            has_run: self.has_run(),
            has_several: self.conformations().is_some(),
        }
    }

    /// The structure as `shown` and `arranged` say, read from its file; or why it cannot be.
    fn again(shown: &Shown, arranged: &Arranged) -> Result<Model, String> {
        let from = match &shown.from {
            Origin::File(files) => Held::File(files.clone(), Box::new(load(files)?)),
            Origin::Memory(trajectory) => Held::Memory(trajectory.clone()),
        };
        let mut model = Model {
            name: shown.name.clone(),
            called: shown.called.clone(),
            assembly: shown.assembly,
            whole: shown.whole,
            beside: shown.beside,
            unmade: None,
            around: arranged.around.clone(),
            alone: None,
            onto: shown.onto.clone(),
            fitted: None,
            moving: from.trajectory().clone(),
            ensemble: arranged.ensemble.clone(),
            unspread: None,
            posed: from.trajectory().clone(),
            drawn: from.trajectory().clone(),
            laid: None,
            from,
        };
        model.make();
        Ok(model)
    }

    /// It as it is shown.
    fn shown(&self) -> Shown {
        Shown {
            name: self.name.clone(),
            called: self.called.clone(),
            from: match &self.from {
                Held::File(files, _) => Origin::File(files.clone()),
                Held::Memory(trajectory) => Origin::Memory(trajectory.clone()),
            },
            assembly: self.assembly,
            whole: self.whole,
            beside: self.beside,
            onto: self.onto.clone(),
        }
    }

    /// What is shown of it before its frames are laid over one another.
    pub fn moving(&self) -> &Arc<Trajectory> {
        &self.moving
    }

    /// How its frames are laid over one another, and what is said of by what; none where they are not.
    pub fn laid_over(&self) -> Option<(&Onto, &Fit, String)> {
        let (fit, by) = self.fitted.as_ref()?.as_ref().ok()?;
        let onto = self.onto.as_ref()?;
        Some((onto, fit, said_of(by, &onto.by)))
    }

    /// Whether it has several frames, all of the same atoms: not a library of molecules, one a frame.
    pub fn has_run(&self) -> bool {
        self.moving.frames.count() > 1 && !self.moving.is_of_several()
    }

    /// What the file holds, whichever of its assemblies is shown.
    pub fn file(&self) -> &Arc<Trajectory> {
        self.from.trajectory()
    }

    /// Its files, if it is from some.
    pub fn files(&self) -> Option<&Files> {
        match &self.from {
            Held::File(files, _) => Some(files),
            Held::Memory(_) => None,
        }
    }

    /// Its own file, if it is from one.
    pub fn path(&self) -> Option<&Path> {
        self.files().map(|files| files.structure.as_path())
    }

    /// Whether `path` is one of its files.
    pub fn is_of(&self, path: &Path) -> bool {
        let whole = |path: &Path| std::fs::canonicalize(path).or_else(|_| host::absolute(path));
        let asked = whole(path).ok();
        self.files().is_some_and(|files| {
            let mut its = std::iter::once(&files.structure).chain(&files.run);
            asked.is_some() && its.any(|file| whole(file).ok() == asked)
        })
    }

    /// Opens `run` over it, `after` the run that is open or in its place; or says why it cannot be,
    /// and changes nothing.
    fn follow(&mut self, run: &[PathBuf], after: bool) -> Result<(), String> {
        let Some(own) = self.files() else {
            return Err(no_structure(run));
        };
        let mut files = own.clone();
        if !after {
            files.run.clear();
        }
        files.run.extend_from_slice(run);
        files.conformations = Conformations::First;
        let data = Box::new(load(&files)?);
        self.name = files.name();
        self.from = Held::File(files, data);
        if !after {
            self.onto = None;
        }
        self.make();
        Ok(())
    }

    /// Which of its residues' conformations are shown, where its file has several of some and no run
    /// is open over it.
    fn conformations(&self) -> Option<Conformations> {
        let files = self.files()?;
        let has_several = self.file().alternates > 0 && files.run.is_empty();
        has_several.then_some(files.conformations)
    }

    /// Reads its file again for `conformations`, or says why it cannot be, and changes nothing.
    fn show_conformations(&mut self, conformations: Conformations) -> Result<(), String> {
        let Some(own) = self.files() else {
            return Ok(());
        };
        let files = Files {
            conformations,
            ..own.clone()
        };
        let data = Box::new(load(&files)?);
        self.from = Held::File(files, data);
        self.make();
        Ok(())
    }

    /// What the HUD says of them.
    pub fn conformations_shown(&self) -> Option<String> {
        let shown = self.conformations()?;
        let residues = match self.file().alternates {
            1 => "1 residue".to_string(),
            several => format!("{several} residues"),
        };
        Some(match shown {
            Conformations::First => {
                format!("{residues} in several conformations, the first of each · 0: all of them")
            }
            Conformations::All => {
                format!("{residues} in all their conformations · 0: the first of each")
            }
        })
    }

    /// Why the file, since it changed, was not read again, if it was not.
    pub fn error(&self) -> Option<&str> {
        match &self.from {
            Held::File(_, data) => data.error(),
            Held::Memory(_) => None,
        }
    }

    /// Makes the assembly asked for, if the file has it and it is not too large ([`MOST_ATOMS`]);
    /// else what is shown is what the file lists, a simulation's molecules whole if they are to be.
    /// Beside it, what its crystal's symmetry puts there, if that is asked for.
    fn make(&mut self) {
        let file = self.file().clone();
        let count = file.elements.len();
        let asked = self.assembly.filter(|&k| {
            let assembly = file.assemblies.get(k);
            assembly.is_some_and(|a| !a.is_as_listed(count) && !is_too_large(a))
        });
        self.moving = match asked {
            Some(k) => Arc::new(file.assembled(k)),
            None => file.clone(),
        };
        self.alone = None;
        if let Some(around) = &self.around {
            // (a selection can say which structure it is of, by what that is called here)
            let is_called = file.structures.iter().all(|s| s.name == self.called);
            let named = match is_called || file.crystal.is_none() {
                true => file.clone(),
                false => Arc::new((*file).clone().named(self.called.clone())),
            };
            match named.with_neighbours(&file.parts_shown(asked), around, MOST_ATOMS) {
                Ok(made) if made.neighbours.is_empty() => {
                    self.alone = Some(format!("its crystal has nothing {}", around.said()));
                }
                Ok(made) => self.moving = Arc::new(made),
                Err(why) => self.alone = Some(why),
            }
        }
        self.unmade = None;
        let cell = self.moving.frames.first().cell;
        if self.whole && cell.is_some_and(|cell| cell.filling == Filling::Box) {
            match self.moving.whole() {
                Ok(whole) => self.moving = Arc::new(whole),
                Err(why) => self.unmade = Some(why),
            }
        }
        self.finish();
    }

    /// Calls what is shown what it is called, lays its frames over one another if they are to be, and
    /// smooths them then: what turns is smaller in the mean of its frames.
    fn finish(&mut self) {
        if let [alone] = &self.moving.structures[..] {
            if alone.name != self.called {
                Arc::make_mut(&mut self.moving).structures[0].name = self.called.clone();
            }
        }
        let onto = self.onto.as_ref().filter(|_| self.has_run());
        self.fitted = onto.map(|onto| onto.fit(&self.moving));
        self.posed = match &self.fitted {
            Some(Ok((fit, _))) => Arc::new(self.moving.fitted(fit)),
            _ => self.moving.clone(),
        };
        if self.beside > 0 && self.has_run() {
            self.posed = Arc::new(self.posed.smoothed(self.beside));
        }
        self.spread();
    }

    /// Has its frames at once, if they are to be.
    fn spread(&mut self) {
        let wanted = self.ensemble.as_ref();
        let made = wanted.map(|which| self.posed.ensemble(which, MOST_ATOMS));
        (self.drawn, self.unspread) = match made {
            Some(Ok(made)) => (Arc::new(made), None),
            Some(Err(why)) => (self.posed.clone(), Some(why)),
            None => (self.posed.clone(), None),
        };
    }

    /// Whether frames of its run are drawn at once.
    pub fn is_ensemble(&self) -> bool {
        self.ensemble.is_some() && self.unspread.is_none()
    }

    /// What the HUD says of them, where that was asked for.
    pub fn ensemble_shown(&self) -> Option<String> {
        let which = self.ensemble.as_ref().filter(|_| self.has_run())?;
        Some(match &self.unspread {
            Some(why) => format!("one frame at a time: {why}"),
            None => {
                let (some, all) = (self.drawn.structures.len(), self.posed.frames.count());
                let which = match some == all {
                    true => String::new(),
                    false => format!(", {which}"),
                };
                format!("{some} of {all} frames at once{which} · Ctrl+G: one at a time")
            }
        })
    }

    /// How many atoms are shown of it.
    pub fn atom_count(&self) -> usize {
        self.drawn.elements.len()
    }

    /// Calls it `name` from now on.
    pub fn call(&mut self, name: String) {
        self.called = name;
        self.finish();
    }

    /// What the HUD says of how its frames lie, where they are to be laid over one another.
    pub fn fit_shown(&self) -> Option<String> {
        let onto = self.onto.as_ref()?;
        let frame = onto.frame.min(self.moving.frames.count() - 1) + 1;
        Some(match self.fitted.as_ref()? {
            Ok((_, by)) => {
                let by = said_of(by, &onto.by);
                format!("every frame laid over frame {frame} by {by} · G: as they move")
            }
            Err(why) => format!("the frames are not laid over frame {frame}: {why}"),
        })
    }

    /// Whether it is in a simulation's box, which its molecules may be broken across.
    fn has_box(&self) -> bool {
        let cell = self.drawn.frames.first().cell;
        cell.is_some_and(|cell| cell.filling != Filling::Crystal)
    }

    /// What the HUD says of them, where there is a box.
    pub fn whole_shown(&self) -> Option<String> {
        let said = match (self.whole, self.unmade) {
            _ if !self.has_box() => return None,
            (_, Some(why)) => why.to_string(),
            (true, None) => {
                "molecules whole, what they surround at the middle of the box · J: as the file has \
                 them"
                    .into()
            }
            (false, None) => {
                "molecules as the file has them, broken across its box · J: whole".into()
            }
        };
        Some(said)
    }

    /// Shows assembly `which`, or with none the atoms as the file lists them.
    pub fn show_assembly(&mut self, which: Option<usize>) {
        self.assembly = which;
        self.make();
    }

    /// Whether something is shown beside it that its crystal has there.
    pub fn has_neighbours(&self) -> bool {
        !self.moving.neighbours.is_empty()
    }

    /// What the HUD says of them, where they were asked for and its file is a crystal's.
    pub fn neighbours_shown(&self) -> Option<String> {
        let around = self.around.as_ref()?;
        self.file().crystal.as_ref()?;
        Some(match &self.alone {
            Some(why) => format!("no neighbours: {why}"),
            None => {
                let count = self.moving.neighbours.len();
                let are = if count == 1 {
                    "neighbour"
                } else {
                    "neighbours"
                };
                let there = around.said();
                format!("{count} {are} in its crystal, {there} · Ctrl+B: without")
            }
        })
    }

    /// The file's next assembly after the one shown, and after the last the atoms as it lists them;
    /// or why there is no other.
    pub fn next_assembly(&self) -> Result<Option<usize>, &'static str> {
        let showings = self.file().showings();
        if showings.len() < 2 {
            return Err(match self.file().assemblies.len() {
                0 => "the file states no assemblies",
                _ => "the one assembly the file states is what it lists",
            });
        }
        let at = showings.iter().position(|s| *s == self.assembly);
        Ok(showings[at.map_or(0, |k| (k + 1) % showings.len())])
    }

    /// What the HUD says of how it lies over the `first`, where that was asked for.
    pub fn laid_out(&self, first: &str, by: &By) -> Option<String> {
        let by = match by {
            By::Chains => String::new(),
            By::Selected(of) => format!(" by {}", shortened(of.text(), (30, 20))),
        };
        Some(match self.laid.as_ref()? {
            Ok(laid) => format!("{} over {first}{by}: {laid}", self.called),
            Err(why) => format!("{} is not laid over {first}: {why}", self.called),
        })
    }

    /// What the HUD says of the assembly shown, where there is more than one thing to show, and of
    /// A, if that `goes_on` to its next.
    pub fn assembly_shown(&self, goes_on: bool) -> Option<String> {
        let file = self.file();
        if file.showings().len() < 2 {
            return None;
        }
        let count = file.assemblies.len();
        let stated = self
            .assembly
            .and_then(|k| Some((k, file.assemblies.get(k)?)));
        let Some((k, assembly)) = stated else {
            let hint = match (goes_on, count) {
                (false, _) => "",
                (true, 1) => " · A: the assembly it states",
                (true, _) => " · A: the assemblies it states",
            };
            return Some(format!("the atoms as the file lists them{hint}"));
        };
        let mut line = format!("assembly {} of {count}", k + 1);
        if !assembly.details.is_empty() {
            line += &format!(", {}", assembly.details);
        }
        if is_too_large(assembly) {
            line += &format!(
                ": its {} atoms are too many to draw; these are the file's",
                assembly.atom_count()
            );
        }
        Some(line + if goes_on { " · A: the next" } else { "" })
    }
}

/// All that are shown, in the order they were opened: one at least.
pub struct Models {
    each: Vec<Model>,
    /// Whether the others are laid over the first.
    superposed: Option<By>,
    /// What each has beside it that its crystal's symmetry puts there ([`Arranged::around`]).
    around: Option<Around>,
    /// Which frames of each run are drawn at once ([`Arranged::ensemble`]).
    ensemble: Option<Ensemble>,
    /// The values given for their residues, if any are.
    valued: Option<Valued>,
    /// What UniProt says of proteins, as far as it was read: of those that are shown, the system has it.
    known: Vec<Arc<Known>>,
    /// The domains of proteins, likewise.
    domains: Vec<Domain>,
}

/// Values for the residues of what is shown, out of a table.
struct Valued {
    from: Given,
    table: Table,
    /// Why none of what is shown has one, where none has.
    amiss: Option<String>,
}

impl Valued {
    fn read(from: &Given) -> Result<Valued, String> {
        Ok(Valued {
            table: from.read()?,
            from: from.clone(),
            amiss: None,
        })
    }

    fn give(&self, to: &Trajectory) -> Result<Trajectory, String> {
        to.with_values(&self.table, &self.from.name(), self.from.ends)
    }
}

impl Models {
    /// What `sources` name, in their order; or why one cannot be read.
    pub fn read(sources: impl IntoIterator<Item = Source>) -> Result<Models, String> {
        let models = sources.into_iter().map(Model::new);
        let mut models = models.collect::<Result<Vec<Model>, String>>()?.into_iter();
        let first = models.next().ok_or("there is nothing to show")?;
        Ok(Models::new(first, models.collect()))
    }

    /// What `arranged` says; or why one of them cannot be read.
    pub fn of(arranged: &Arranged) -> Result<Models, String> {
        let mut models = Models {
            each: Vec::new(),
            superposed: None,
            around: None,
            ensemble: None,
            valued: None,
            known: Vec::new(),
            domains: Vec::new(),
        };
        models.arrange(arranged)?;
        Ok(models)
    }

    /// `first`, and what is shown beside it.
    pub fn new(first: Model, others: Vec<Model>) -> Models {
        let mut models = Models {
            each: vec![first],
            superposed: None,
            around: None,
            ensemble: None,
            valued: None,
            known: Vec::new(),
            domains: Vec::new(),
        };
        others.into_iter().for_each(|model| models.add(model));
        models
    }

    /// Each of them.
    pub fn each(&self) -> &[Model] {
        &self.each
    }

    /// The one in place `k`.
    pub fn get_mut(&mut self, k: usize) -> &mut Model {
        &mut self.each[k]
    }

    /// Whether they are from files, not the molecule built in.
    pub fn are_files(&self) -> bool {
        self.each.iter().any(|m| m.path().is_some())
    }

    /// Their names.
    pub fn names(&self) -> String {
        let names = self.each.iter().map(|m| m.name.as_str());
        names.collect::<Vec<_>>().join(", ")
    }

    /// Opens the files of `run` over the structure in place `on` or, with none asked for, over the
    /// last whose atoms they are of; `after` the run that is open there, or in its place. Says which
    /// it is, or why there is none.
    pub fn follow(
        &mut self,
        run: &[PathBuf],
        on: Option<usize>,
        after: bool,
    ) -> Result<usize, String> {
        let candidates = match on {
            Some(k) => k..k + 1,
            None => 0..self.each.len(),
        };
        let mut refused = None;
        for k in candidates.rev() {
            match self.each[k].follow(run, after) {
                Ok(()) => return Ok(k),
                Err(e) => refused = refused.or(Some(e)),
            }
        }
        Err(refused.unwrap_or_else(|| no_structure(run)))
    }

    /// Shows `model` beside the others.
    pub fn add(&mut self, mut model: Model) {
        let others = || self.each.iter().map(|m| &m.called);
        let taken = |name: &str| others().any(|other| other.eq_ignore_ascii_case(name));
        let name = free_name(&model.called, taken);
        let beside = self.beside();
        if name != model.called || beside != model.beside {
            model.beside = beside;
            model.call(name);
        }
        if model.around != self.around {
            model.around = self.around.clone();
            model.make();
        }
        if model.ensemble != self.ensemble {
            model.ensemble = self.ensemble.clone();
            model.spread();
        }
        self.each.push(model);
    }

    /// Shows the one in place `k` no more, unless it is alone.
    pub fn remove(&mut self, k: usize) {
        if self.each.len() > 1 {
            self.each.remove(k);
        }
    }

    /// What is shown, to be shown again.
    pub fn arranged(&self) -> Arranged {
        Arranged {
            each: self.each.iter().map(Model::shown).collect(),
            superposed: self.superposed.clone(),
            around: self.around.clone(),
            ensemble: self.ensemble.clone(),
            values: self.valued.as_ref().map(|valued| valued.from.clone()),
        }
    }

    /// Shows what `arranged` says, reading from their files those that are not shown now. An error
    /// says which cannot be read, and what is shown stays.
    pub fn arrange(&mut self, arranged: &Arranged) -> Result<(), String> {
        let is = |model: &Model, shown: &Shown| {
            let now = model.shown();
            now.from == shown.from && now.called == shown.called
        };
        let is_here = |shown: &&Shown| self.each.iter().any(|model| is(model, shown));
        let missing = arranged.each.iter().filter(|shown| !is_here(shown));
        let read: Result<Vec<Model>, String> =
            missing.map(|shown| Model::again(shown, arranged)).collect();
        let mut at_hand = read?;
        let is_given = |from: &Given| self.valued.as_ref().is_some_and(|is| is.from == *from);
        match &arranged.values {
            Some(from) if is_given(from) => {}
            Some(from) => self.valued = Some(Valued::read(from)?),
            None => self.valued = None,
        }
        at_hand.append(&mut self.each);
        for shown in &arranged.each {
            let here = at_hand.iter().position(|model| is(model, shown));
            let mut model = at_hand.swap_remove(here.expect("it was here, or was read"));
            let is_as_before = (model.assembly, model.whole) == (shown.assembly, shown.whole);
            if !is_as_before || model.around != arranged.around {
                model.around = arranged.around.clone();
                model.ensemble = arranged.ensemble.clone();
                (model.whole, model.onto) = (shown.whole, shown.onto.clone());
                model.beside = shown.beside;
                model.show_assembly(shown.assembly);
            } else if (&model.onto, model.beside) != (&shown.onto, shown.beside) {
                (model.onto, model.beside) = (shown.onto.clone(), shown.beside);
                model.ensemble = arranged.ensemble.clone();
                model.finish();
            } else if model.ensemble != arranged.ensemble {
                model.ensemble = arranged.ensemble.clone();
                model.spread();
            }
            self.each.push(model);
        }
        self.superposed = arranged.superposed.clone();
        self.around = arranged.around.clone();
        self.ensemble = arranged.ensemble.clone();
        Ok(())
    }

    /// Whether every conformation is shown of the residues that have several; none where none has.
    pub fn has_every_conformation(&self) -> Option<bool> {
        let shown = self.each.iter().filter_map(Model::conformations);
        shown
            .map(|shown| shown == Conformations::All)
            .reduce(|a, b| a && b)
    }

    /// Shows every conformation of the residues that have several, or the first of each; or says
    /// why a file cannot be read so.
    pub fn show_every_conformation(&mut self, every: bool) -> Result<(), String> {
        let wanted = match every {
            true => Conformations::All,
            false => Conformations::First,
        };
        for model in &mut self.each {
            if model.conformations().is_some_and(|shown| shown != wanted) {
                model.show_conformations(wanted)?;
            }
        }
        Ok(())
    }

    /// Which of the models the structure in place `structure` of the system is of: one whose frames are
    /// drawn at once has several.
    pub fn model_of(&self, structure: usize) -> usize {
        let mut end = 0;
        let is_past = |model: &Model| {
            end += model.drawn.structures.len().max(1);
            structure < end
        };
        let found = self.each.iter().position(is_past);
        found.unwrap_or(self.each.len() - 1)
    }

    /// The first atom of the system that is of the one in place `k`.
    pub fn start_of(&self, k: usize) -> u32 {
        let before = self.each[..k].iter().map(Model::atom_count);
        before.sum::<usize>() as u32
    }

    /// Which frames are to be drawn at once, if any are.
    pub fn ensemble(&self) -> Option<&Ensemble> {
        self.ensemble.as_ref()
    }

    /// Whether frames of a run are.
    pub fn has_ensemble(&self) -> bool {
        self.each.iter().any(Model::is_ensemble)
    }

    /// How many frames the longest run has; 1 where there is none.
    pub fn longest(&self) -> usize {
        let runs = self.each.iter().filter(|model| model.has_run());
        runs.map(|model| model.moving.frames.count())
            .max()
            .unwrap_or(1)
    }

    /// Draws the frames `which` of every run at once, or with none one at a time; or says why none can
    /// be, and what is shown stays.
    pub fn show_ensemble(&mut self, which: Option<Ensemble>) -> Result<(), String> {
        let before = std::mem::replace(&mut self.ensemble, which);
        self.spread();
        if self.ensemble.is_none() || self.has_ensemble() {
            return Ok(());
        }
        let told = self.each.iter().find(|model| model.has_run());
        let told = told.or(self.each.first());
        let why = told.and_then(|model| model.unspread.clone());
        self.ensemble = before;
        self.spread();
        Err(why.unwrap_or_default())
    }

    /// Has each with the frames that are to be drawn at once.
    fn spread(&mut self) {
        for model in &mut self.each {
            if model.ensemble != self.ensemble {
                model.ensemble = self.ensemble.clone();
                model.spread();
            }
        }
    }

    /// Which of their crystals' molecules are to be beside them, if any are.
    pub fn around(&self) -> Option<&Around> {
        self.around.as_ref()
    }

    /// Whether any of those is there.
    pub fn have_neighbours(&self) -> bool {
        self.each.iter().any(Model::has_neighbours)
    }

    /// Shows beside each structure what its crystal's symmetry puts where `around` says, or with none
    /// nothing; or says why there is none of it, and what is shown stays.
    pub fn show_neighbours(&mut self, around: Option<Around>) -> Result<(), String> {
        let before = std::mem::replace(&mut self.around, around);
        self.surround();
        if self.around.is_none() || self.have_neighbours() {
            return Ok(());
        }
        let is_one = |model: &&Model| model.file().crystal.is_some();
        let told = self.each.iter().find(is_one).or(self.each.first());
        let why = told.and_then(|model| model.alone.clone());
        self.around = before;
        self.surround();
        Err(why.unwrap_or_default())
    }

    /// Has each with what is to be around it.
    fn surround(&mut self) {
        for model in &mut self.each {
            if model.around != self.around {
                model.around = self.around.clone();
                model.make();
            }
        }
    }

    /// Whether the molecules of those in a simulation's box are whole; none where none is in one.
    pub fn are_whole(&self) -> Option<bool> {
        let mut boxed = self.each.iter().filter(|model| model.has_box()).peekable();
        boxed.peek()?;
        Some(boxed.all(|model| model.whole))
    }

    /// Has a simulation's molecules whole, or as its file has them.
    pub fn show_whole(&mut self, whole: bool) {
        for model in self.each.iter_mut().filter(|model| model.has_box()) {
            model.whole = whole;
            model.make();
        }
    }

    /// How many frames on either side are in the mean drawn of each run ([`Model::beside`]).
    pub fn beside(&self) -> usize {
        let runs = self.each.iter().filter(|model| model.has_run());
        runs.map(|model| model.beside).max().unwrap_or(0)
    }

    /// Why there is nothing to lay frame over frame, to measure or to smooth; none where there is.
    pub fn no_run(&self) -> Option<&'static str> {
        let has_several = |model: &Model| model.moving.frames.count() > 1;
        match self.each.iter().any(Model::has_run) {
            true => None,
            false if self.each.iter().any(has_several) => {
                Some("each frame is of another molecule, and not a step of one run")
            }
            false => Some("one frame is shown: open a run over it"),
        }
    }

    /// Draws each frame of every run as the mean of it and of `beside` on either side.
    pub fn smooth(&mut self, beside: usize) {
        for model in &mut self.each {
            model.beside = beside;
            model.finish();
        }
    }

    /// How many are to be laid over a frame by what they do not have.
    pub fn unfitted(&self) -> usize {
        let fitted = self.each.iter().filter_map(|model| model.fitted.as_ref());
        fitted.filter(|fitted| fitted.is_err()).count()
    }

    /// Whether the frames of a run are laid over one another.
    pub fn are_fitted(&self) -> bool {
        self.each.iter().any(|model| model.fitted.is_some())
    }

    /// Lays the frames of every run shown over one of them, as `onto` says; a run with none of what
    /// that lays them by stays as it is. With none, all are as they move. An error says why not one
    /// could be laid so, and nothing is changed.
    pub fn lay_frames(&mut self, onto: Option<&Onto>) -> Result<(), String> {
        let runs = self.each.iter_mut().filter(|model| model.has_run());
        let Some(onto) = onto else {
            runs.for_each(|model| {
                model.onto = None;
                model.finish();
            });
            return Ok(());
        };
        let mut refused = None;
        let mut laid = false;
        for model in runs {
            match onto.fit(&model.moving) {
                Ok(_) => {
                    model.onto = Some(onto.clone());
                    model.finish();
                    laid = true;
                }
                Err(why) if !laid => refused = Some(why),
                Err(_) => {}
            }
        }
        match refused.or(self.no_run().map(String::from)) {
            Some(why) if !laid => Err(why),
            _ => Ok(()),
        }
    }

    /// What the others are laid over the first by, if they are.
    pub fn superposed(&self) -> Option<&By> {
        self.superposed.as_ref()
    }

    /// Whether any of the others lies over the first.
    pub fn is_any_laid(&self) -> bool {
        self.each
            .iter()
            .any(|model| matches!(model.laid, Some(Ok(_))))
    }

    /// How many of the others are to be laid over the first and are not.
    pub fn not_laid(&self) -> usize {
        let laid = self.each.iter().filter_map(|model| model.laid.as_ref());
        laid.filter(|laid| laid.is_err()).count()
    }

    /// Has the others laid over the first by this, or left where their files have them. Or says why none
    /// goes on it by what is selected, and leaves them as they are.
    pub fn superpose(&mut self, by: Option<By>) -> Result<(), String> {
        let before = std::mem::replace(&mut self.superposed, by);
        self.lay_out();
        let is_by_selected = matches!(self.superposed, Some(By::Selected(_)));
        if !is_by_selected || self.each.len() < 2 || self.not_laid() + 1 < self.each.len() {
            return Ok(());
        }
        let mut laid = self.each.iter().filter_map(|model| model.laid.as_ref());
        let why = laid.find_map(|laid| laid.as_ref().err().cloned());
        self.superposed = before;
        self.lay_out();
        Err(why.unwrap_or_default())
    }

    /// Reads again those whose files changed, looking once in a while; whether any was.
    pub fn poll(&mut self, dt: f32) -> bool {
        let mut changed = false;
        for model in &mut self.each {
            if let Held::File(_, data) = &mut model.from {
                if matches!(data.poll(dt), Some(Reload::Reloaded)) {
                    model.make();
                    changed = true;
                }
            }
        }
        changed
    }

    /// All of them as one system, laid out as asked, with the values given for its residues.
    pub fn system(&mut self) -> Arc<Trajectory> {
        let together = self.together();
        let is_shown = |known: &&Arc<Known>| {
            let mut proteins = together.proteins.iter();
            proteins.any(|stretch| stretch.protein == known.accession)
        };
        let known: Vec<Arc<Known>> = self.known.iter().filter(is_shown).cloned().collect();
        let is_of_one = |domain: &&Domain| {
            let mut proteins = together.proteins.iter();
            proteins.any(|stretch| stretch.protein == domain.protein)
        };
        let domains: Vec<Domain> = self.domains.iter().filter(is_of_one).cloned().collect();
        let together = match known.is_empty() && domains.is_empty() {
            true => together,
            false => Arc::new(Trajectory {
                known,
                domains,
                ..(*together).clone()
            }),
        };
        let Some(valued) = &mut self.valued else {
            return together;
        };
        match valued.give(&together) {
            Ok(with) => {
                valued.amiss = None;
                with.into()
            }
            Err(why) => {
                valued.amiss = Some(why);
                together
            }
        }
    }

    /// Takes in what UniProt says of some proteins, in place of what was read of them before; the next
    /// [`system`](Self::system) has it.
    pub fn know(&mut self, known: Vec<Arc<Known>>) {
        let is_new = |old: &Arc<Known>| !known.iter().any(|k| k.accession == old.accession);
        self.known.retain(is_new);
        self.known.extend(known);
    }

    /// Takes in the domains of some proteins, in place of those of the same proteins that were read before;
    /// the next [`system`](Self::system) has them.
    pub fn know_domains(&mut self, domains: Vec<Domain>) {
        let is_other = |old: &Domain| !domains.iter().any(|d| d.protein == old.protein);
        self.domains.retain(is_other);
        self.domains.extend(domains);
    }

    /// Gives `system`, which is all of them, the values that a table has for its residues, or takes those
    /// it has away; or says why there are none, and then nothing changes.
    pub fn give_values(
        &mut self,
        from: Option<&Given>,
        system: &Trajectory,
    ) -> Result<Trajectory, String> {
        let Some(from) = from else {
            self.valued = None;
            return Ok(Trajectory {
                values: None,
                ..system.clone()
            });
        };
        let valued = Valued::read(from)?;
        let with = valued.give(system);
        let with = with.map_err(|why| format!("{}: {why}", from.file.display()))?;
        self.valued = Some(valued);
        Ok(with)
    }

    /// Why nothing shown has a value, where a table of them was given.
    pub fn without_values(&self) -> Option<String> {
        let valued = self.valued.as_ref()?;
        let why = valued.amiss.as_ref()?;
        Some(format!("{}: {why}", file_name(&valued.from.file)))
    }

    fn together(&mut self) -> Arc<Trajectory> {
        self.lay_out();
        if let [one] = &self.each[..] {
            return one.drawn.clone();
        }
        let place = |m: &Model| match &m.laid {
            Some(Ok(laid)) => laid.operation,
            _ => Operation::IDENTITY,
        };
        let placed: Vec<(&Trajectory, Operation)> =
            self.each.iter().map(|m| (&*m.drawn, place(m))).collect();
        Arc::new(Trajectory::together(&placed))
    }

    /// Lays the others over the first, in their first frames, if that was asked for.
    fn lay_out(&mut self) {
        let superposed = self.superposed.clone();
        let Some((first, others)) = self.each.split_first_mut() else {
            return;
        };
        first.laid = None;
        let Some(by) = superposed else {
            others.iter_mut().for_each(|m| m.laid = None);
            return;
        };
        let first = (&*first.posed, Polymer::of(&first.posed));
        for model in others {
            let polymer = Polymer::of(&model.posed);
            let posed = |trajectory, polymer| Posed {
                trajectory,
                polymer,
                frame: 0,
            };
            let onto = posed(first.0, &first.1);
            model.laid = Some(by.lay(posed(&model.posed, &polymer), onto));
        }
    }
}

/// How many frames on either side there are in a mean of `count`, the one between included; none
/// where they are not as many on both.
pub fn beside_of(count: usize) -> Option<usize> {
    (count % 2 == 1).then_some(count / 2)
}

/// What is said of a run with no structure from a file to open it over.
fn no_structure(run: &[PathBuf]) -> String {
    let names: Vec<String> = run.iter().map(|path| file_name(path)).collect();
    format!(
        "{}: it says where atoms are and not who they are: open the structure they are of first, or \
         with it, such as a GRO or PDB file",
        names.join(", ")
    )
}

fn is_too_large(assembly: &Assembly) -> bool {
    assembly.atom_count() > MOST_ATOMS
}

/// What the file at `path` is called.
pub fn file_name(path: &Path) -> String {
    path.file_name().map_or_else(
        || path.display().to_string(),
        |n| n.to_string_lossy().into_owned(),
    )
}

/// The folder a file is in, where its pictures go and the file dialog opens: `.` for a bare name,
/// [`own_folder`] for a fetched one, kept where no one would look for a picture, and for none.
pub fn folder_of(path: Option<&Path>) -> PathBuf {
    match path.map(Path::parent) {
        None => own_folder(),
        Some(Some(folder)) if folder == fetch::folder() => own_folder(),
        Some(Some(folder)) if !folder.as_os_str().is_empty() => folder.to_path_buf(),
        _ => PathBuf::from("."),
    }
}

/// Where the pictures of what is in no file of the user's go: the folder gizmol was started from in
/// a terminal, else — by a click, from a folder no one chose — the user's pictures, or their home.
fn own_folder() -> PathBuf {
    let users = crate::host::pictures_folder();
    let users = users.filter(|folder| !console::is_there() && folder.is_dir());
    users.unwrap_or_else(|| PathBuf::from("."))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn paths(names: &[&str]) -> Vec<PathBuf> {
        names.iter().map(PathBuf::from).collect()
    }

    #[test]
    fn a_structure_named_right_after_a_topology_is_where_its_atoms_are() {
        let among = |names: &[&str]| Files::among(&paths(names)).expect("structures");
        let opened = among(&["a.psf", "a.pdb", "a.dcd", "b.pdb"]);
        assert_eq!(opened.len(), 2);
        assert_eq!(opened[0].run, paths(&["a.pdb", "a.dcd"]));
        assert_eq!(opened[1].structure, PathBuf::from("b.pdb"));
        // Structures alone are each its own; so is one after a topology's run.
        assert_eq!(among(&["a.pdb", "b.pdb"]).len(), 2);
        let opened = among(&["a.prmtop", "a.nc", "b.pdb"]);
        assert_eq!(opened[0].run, paths(&["a.nc"]));
        assert_eq!(opened[1].structure, PathBuf::from("b.pdb"));
        // Nor is a topology a topology's places.
        assert_eq!(among(&["a.psf", "b.prmtop"]).len(), 2);
    }
}
