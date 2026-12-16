//! How far a prediction trusts where its parts lie to one another, shown: its predicted aligned error,
//! found beside its file or fetched, and held to the residues it is of as what is shown changes.

use gizmol_core::aligned_error::{self, AlignedError};

use super::*;
use crate::pairs::Residues;

/// The predicted aligned error that is shown, for the panel of [`crate::trust`].
pub struct Trust {
    /// It, as its file has it.
    pub error: Arc<AlignedError>,
    /// Its residues, by the atoms of the system that stand for them.
    pub residues: Residues,
    /// The name of the structure it is of, and the file of that.
    of: (String, Option<PathBuf>),
    /// The count of loads its atoms were found at.
    found: u64,
}

/// The residues that `atoms` stand for.
fn residues_at(atoms: Vec<u32>) -> Residues {
    Residues {
        atoms,
        likes: Vec::new(),
    }
}

impl View {
    /// Shows the predicted aligned error of the structure selected in the list or, with none, of the first
    /// prediction; or shows it no more. It is in a file beside the structure's, or the database's, fetched
    /// unless it is kept; else, where there `is_a_window`, the file is asked for.
    pub(super) fn toggle_trust(&mut self, is_a_window: bool) -> Result<(), String> {
        if self.trust.take().is_some() {
            return Ok(());
        }
        let chosen = self.chosen_structure();
        let models = self.models.each().iter().enumerate();
        let asked = models.filter(|(k, _)| chosen.is_none_or(|chosen| chosen == *k));
        let paths: Vec<&Path> = asked.filter_map(|(_, model)| model.path()).collect();
        let beside = paths.iter().flat_map(|path| aligned_error::beside(path));
        if let Some(file) = beside.into_iter().find(|file| crate::host::is_there(file)) {
            return self.show_trust(&file);
        }
        let mut entries = paths.iter().filter_map(|path| crate::fetch::entry_at(path));
        let protein = entries.find_map(|entry| match entry {
            Entry::AlphaFold(protein) => Some(protein),
            _ => None,
        });
        match protein {
            Some(protein) => self.fetch_trust(protein),
            None if is_a_window => {
                let folder = &self.folder;
                let dialog = || Choosing::of_aligned_error(folder);
                self.errands.choose(dialog, Then::Trust);
                Ok(())
            }
            None => Err(
                "no predicted aligned error is beside its file: name the one it has, pae FILE"
                    .into(),
            ),
        }
    }

    /// Shows the predicted aligned error in the file at `path`, or of the protein of AlphaFold's database
    /// that it names.
    pub(super) fn show_trust_of(&mut self, path: &Path) -> Result<(), String> {
        let name = path.file_name().and_then(|name| name.to_str());
        match name.and_then(Entry::parse) {
            Some(Entry::AlphaFold(protein)) if !crate::host::is_there(path) => {
                self.fetch_trust(protein)
            }
            _ => self.show_trust(path),
        }
    }

    /// Shows what AlphaFold's database has for `protein`, once it is fetched.
    fn fetch_trust(&mut self, protein: String) -> Result<(), String> {
        let entry = Entry::AlignedError(protein);
        let kept = crate::fetch::path_of(&entry);
        if crate::host::is_there(&kept) {
            return self.show_trust(&kept);
        }
        if self.errands.is_fetching() {
            return Err("other entries are being fetched: one at a time".into());
        }
        self.errands.fetch(vec![entry], Then::Trust);
        Ok(())
    }

    /// Shows the predicted aligned error in the file at `path`: of the structure selected in the list or,
    /// with none, of the first that it can be of.
    pub(super) fn show_trust(&mut self, path: &Path) -> Result<(), String> {
        let error = AlignedError::read(path)?;
        let each: Vec<usize> = match self.chosen_structure() {
            Some(k) => vec![k],
            None => (0..self.models.each().len()).collect(),
        };
        let mut wrong = None;
        for k in each {
            let model = &self.models.each()[k];
            match self.fit_of(&error, k) {
                Ok(atoms) => {
                    let called = model.called.clone();
                    let path = model.path().map(Path::to_path_buf);
                    self.clear_corner();
                    self.trust = Some(Trust {
                        error: Arc::new(error),
                        residues: residues_at(atoms),
                        of: (called, path),
                        found: self.loaded,
                    });
                    return Ok(());
                }
                Err(why) => drop(wrong.get_or_insert(format!("{}: {why}", model.called))),
            }
        }
        Err(wrong.unwrap_or_else(|| "there is no structure".into()))
    }

    /// The atoms that stand for the residues of `error` in the structure in place `k`.
    fn fit_of(&self, error: &AlignedError, k: usize) -> Result<Vec<u32>, String> {
        let system = &self.trajectory;
        let start = self.models.start_of(k);
        // (of a run whose frames are drawn at once, the first)
        let structure = system.structures.get(system.structure_of(start as usize));
        let atoms = structure.map_or(0..system.elements.len() as u32, |s| s.atoms.clone());
        error.fit(system, &self.polymer, atoms)
    }

    /// Finds its residues anew where what is shown was loaded anew; shows it no more where its structure
    /// is not, or no longer has them.
    pub(super) fn follow_trust(&mut self) {
        let Some(mut trust) = self.trust.take() else {
            return;
        };
        if trust.found != self.loaded {
            let mut models = self.models.each().iter();
            let is_it = |m: &Model| m.called == trust.of.0 && m.path() == trust.of.1.as_deref();
            let Some(k) = models.position(is_it) else {
                return;
            };
            let Ok(atoms) = self.fit_of(&trust.error, k) else {
                return;
            };
            (trust.residues, trust.found) = (residues_at(atoms), self.loaded);
        }
        self.trust = Some(trust);
    }
}
