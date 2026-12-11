//! The structures shown: each read from its file and watched, as the file lists it or as one of the
//! assemblies it states, and the others laid over the first if that was asked for. What is drawn is
//! all of them as one system ([`Trajectory::together`]).

use std::path::{Path, PathBuf};
use std::sync::Arc;

use gizmo::app::hot_data::{HotData, Reload};
use gizmol_core::assembly::{Assembly, Operation};
use gizmol_core::polymer::Polymer;
use gizmol_core::superpose::{self, Laid, Posed};
use gizmol_core::together::free_name;
use gizmol_core::Trajectory;

use crate::{console, fetch};

/// The most atoms an assembly may have to be made: past it, what the file lists is shown. A virus's
/// shell of 60 copies is a few hundred thousand; the largest there are, tens of millions, would be
/// more than most machines can hold.
const MOST_ATOMS: usize = 3_000_000;

/// A file read, and read again when it changes.
pub type Watched = HotData<Arc<Trajectory>>;

/// Where a structure is from.
pub enum Source {
    /// A file, watched: read again when it changes.
    File(PathBuf),
    /// The same, read already ([`load`]).
    Read(PathBuf, Box<Watched>),
    /// A trajectory held in memory, under a name: the built-in molecule, or a copy of what a
    /// window shows, for its picture.
    Memory(String, Box<Trajectory>),
}

/// Reads the file at `path`, to be watched.
pub fn load(path: &Path) -> Result<Watched, String> {
    let read = |paths: &[PathBuf]| gizmol_core::read(&paths[0]).map(Arc::new);
    HotData::load([path.to_path_buf()], read).map_err(|e| e.to_string())
}

/// A structure shown.
pub struct Model {
    /// The file's name, or the sample's.
    pub name: String,
    /// What it is called among the others, in selections too: the file's name without its ending,
    /// and with a number where another has that.
    pub called: String,
    from: From,
    /// The assembly asked for, from 0; none for the atoms as the file lists them.
    pub assembly: Option<usize>,
    /// What is shown of it, where its file has it.
    drawn: Arc<Trajectory>,
    /// How it lies over the first, or why it does not, where that was asked for.
    pub laid: Option<Result<Laid, String>>,
}

enum From {
    File(PathBuf, Box<Watched>),
    Memory(Arc<Trajectory>),
}

impl From {
    /// What it holds.
    fn trajectory(&self) -> &Arc<Trajectory> {
        match self {
            From::File(_, data) => data.get(),
            From::Memory(trajectory) => trajectory,
        }
    }
}

/// Where a structure is from, kept to show it again: of a file its path alone, so that the atoms of
/// one closed are not.
#[derive(Clone)]
pub enum Origin {
    /// A file.
    File(PathBuf),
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
}

/// The structures shown, in their order, and whether the others are laid over the first.
#[derive(Clone, Default, PartialEq)]
pub struct Arranged {
    /// Each of them.
    pub each: Vec<Shown>,
    /// Whether the others are laid over the first.
    pub superposed: bool,
}

impl Model {
    /// The structure `source` names, or why it cannot be read. Of a file, the first assembly: what
    /// the authors say the molecule is, where they say it.
    pub fn new(source: Source) -> Result<Model, String> {
        let (name, from) = match source {
            Source::File(path) => {
                let data = Box::new(load(&path)?);
                (file_name(&path), From::File(path, data))
            }
            Source::Read(path, data) => (file_name(&path), From::File(path, data)),
            Source::Memory(name, trajectory) => (name, From::Memory(Arc::from(trajectory))),
        };
        let assembly = matches!(from, From::File(..)).then_some(0);
        let mut model = Model {
            called: String::new(),
            name,
            assembly,
            drawn: from.trajectory().clone(),
            laid: None,
            from,
        };
        let own = model.file().structures.first();
        model.called = own.map_or_else(|| model.name.clone(), |s| s.name.clone());
        model.make();
        Ok(model)
    }

    /// The structure as `shown` says, read from its file; or why it cannot be.
    fn again(shown: &Shown) -> Result<Model, String> {
        let from = match &shown.from {
            Origin::File(path) => From::File(path.clone(), Box::new(load(path)?)),
            Origin::Memory(trajectory) => From::Memory(trajectory.clone()),
        };
        let mut model = Model {
            name: shown.name.clone(),
            called: shown.called.clone(),
            assembly: shown.assembly,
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
                From::File(path, _) => Origin::File(path.clone()),
                From::Memory(trajectory) => Origin::Memory(trajectory.clone()),
            },
            assembly: self.assembly,
        }
    }

    /// What the file holds, whichever of its assemblies is shown.
    pub fn file(&self) -> &Arc<Trajectory> {
        self.from.trajectory()
    }

    /// Its file, if it is from one.
    pub fn path(&self) -> Option<&Path> {
        match &self.from {
            From::File(path, _) => Some(path),
            From::Memory(_) => None,
        }
    }

    /// Why the file, since it changed, was not read again, if it was not.
    pub fn error(&self) -> Option<&str> {
        match &self.from {
            From::File(_, data) => data.error(),
            From::Memory(_) => None,
        }
    }

    /// Makes the assembly asked for, if the file has it and it is not too large ([`MOST_ATOMS`]);
    /// else what is shown is what the file lists.
    fn make(&mut self) {
        let file = self.file().clone();
        let count = file.elements.len();
        let asked = self.assembly.filter(|&k| {
            let assembly = file.assemblies.get(k);
            assembly.is_some_and(|a| !a.is_as_listed(count) && !is_too_large(a))
        });
        self.drawn = match asked {
            Some(k) => Arc::new(file.assembled(k)),
            None => file,
        };
        if let [alone] = &self.drawn.structures[..] {
            if alone.name != self.called {
                Arc::make_mut(&mut self.drawn).structures[0].name = self.called.clone();
            }
        }
    }

    /// Calls it `name` from now on.
    fn call(&mut self, name: String) {
        self.called = name;
        self.make();
    }

    /// Shows assembly `which`, or with none the atoms as the file lists them.
    pub fn show_assembly(&mut self, which: Option<usize>) {
        self.assembly = which;
        self.make();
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
    pub fn laid_out(&self, first: &str) -> Option<String> {
        Some(match self.laid.as_ref()? {
            Ok(laid) => format!("{} over {first}: {laid}", self.called),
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
    superposed: bool,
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
            superposed: false,
        };
        models.arrange(arranged)?;
        Ok(models)
    }

    /// `first`, and what is shown beside it.
    pub fn new(first: Model, others: Vec<Model>) -> Models {
        let mut models = Models {
            each: vec![first],
            superposed: false,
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

    /// Shows `model` beside the others.
    pub fn add(&mut self, mut model: Model) {
        let others = || self.each.iter().map(|m| &m.called);
        let taken = |name: &str| others().any(|other| other.eq_ignore_ascii_case(name));
        let name = free_name(&model.called, taken);
        if name != model.called {
            model.call(name);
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
            superposed: self.superposed,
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
        let read: Result<Vec<Model>, String> = missing.map(Model::again).collect();
        let mut at_hand = read?;
        at_hand.append(&mut self.each);
        for shown in &arranged.each {
            let here = at_hand.iter().position(|model| is(model, shown));
            let mut model = at_hand.swap_remove(here.expect("it was here, or was read"));
            if model.assembly != shown.assembly {
                model.show_assembly(shown.assembly);
            }
            self.each.push(model);
        }
        self.superposed = arranged.superposed;
        Ok(())
    }

    /// Whether the others are laid over the first.
    pub fn are_superposed(&self) -> bool {
        self.superposed
    }

    /// Has the others laid over the first, or left where their files have them.
    pub fn superpose(&mut self, superposed: bool) {
        self.superposed = superposed;
    }

    /// Reads again those whose files changed, looking once in a while; whether any was.
    pub fn poll(&mut self, dt: f32) -> bool {
        let mut changed = false;
        for model in &mut self.each {
            if let From::File(_, data) = &mut model.from {
                if matches!(data.poll(dt), Some(Reload::Reloaded)) {
                    model.make();
                    changed = true;
                }
            }
        }
        changed
    }

    /// All of them as one system, laid out as asked.
    pub fn system(&mut self) -> Arc<Trajectory> {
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
        let superposed = self.superposed;
        let Some((first, others)) = self.each.split_first_mut() else {
            return;
        };
        first.laid = None;
        if !superposed {
            others.iter_mut().for_each(|m| m.laid = None);
            return;
        }
        let first = (&*first.drawn, Polymer::of(&first.drawn));
        for model in others {
            let polymer = Polymer::of(&model.drawn);
            let posed = |trajectory, polymer| Posed {
                trajectory,
                polymer,
                frame: 0,
            };
            let onto = posed(first.0, &first.1);
            model.laid = Some(superpose::lay(posed(&model.drawn, &polymer), onto));
        }
    }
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
    let users = || dirs::picture_dir().or_else(dirs::home_dir);
    let users = users().filter(|folder| !console::is_there() && folder.is_dir());
    users.unwrap_or_else(|| PathBuf::from("."))
}
