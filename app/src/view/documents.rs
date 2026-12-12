//! The documents of a window: each what was opened in place of what was shown before, numbered
//! from 1, with the session file it was saved in or opened from, and where the camera was when its
//! files were opened. Undo goes back to one before, and Ctrl+S must not write it over the session
//! of the next.

use super::*;

/// The documents of a window, and which is shown.
#[derive(Default)]
pub(super) struct Documents {
    /// The one shown; 0 before the first.
    shown: u64,
    /// How many there were.
    count: u64,
    /// The session file each is in.
    saved: BTreeMap<u64, PathBuf>,
    /// The files each showed when they were opened, and where the camera was then: a script that
    /// opens them begins there.
    opened: BTreeMap<u64, (Vec<PathBuf>, record::Camera)>,
}

impl Documents {
    /// The one shown.
    pub(super) fn shown(&self) -> u64 {
        self.shown
    }

    /// Takes in that something else was opened in place of what was shown: a new document.
    pub(super) fn begin(&mut self) {
        self.count += 1;
        self.shown = self.count;
    }

    /// Goes back to document `k`, or on to it again.
    pub(super) fn go_to(&mut self, k: u64) {
        self.shown = k;
    }

    /// The session file the one shown is in, if it was saved in one or opened from it.
    pub(super) fn saved_in(&self) -> Option<&Path> {
        self.saved.get(&self.shown).map(PathBuf::as_path)
    }

    /// Takes in that the one shown is in the session at `path` from now on.
    pub(super) fn save_in(&mut self, path: PathBuf) {
        self.saved.insert(self.shown, path);
    }

    /// Takes in that the one shown has `files` open, the camera at `camera` as they were opened.
    pub(super) fn note_opened(&mut self, files: Vec<PathBuf>, camera: record::Camera) {
        self.opened.insert(self.shown, (files, camera));
    }

    /// Where the camera was when the one shown opened `files`, if they are what it opened.
    pub(super) fn opened_with(&self, files: &[PathBuf]) -> Option<record::Camera> {
        let opened = self.opened.get(&self.shown);
        opened
            .filter(|(of, _)| of == files)
            .map(|(_, camera)| *camera)
    }
}
