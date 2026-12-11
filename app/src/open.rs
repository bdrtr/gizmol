//! O and D: files chosen in the platform's file dialog, to be opened in place of what is shown, or
//! beside it ([`crate::view::View::open`]).
//!
//! The dialog is the platform's own (`rfd`: the desktop portal on Linux, Windows' and macOS's
//! own), shown from a thread of its own so the window goes on drawing while it is open; on macOS
//! `rfd` hands it to the main thread, which the window's loop keeps turning. It lists the files
//! gizmol reads, gzipped ones too.

use std::path::{Path, PathBuf};
use std::thread::JoinHandle;

use gizmol_core::formats::FORMATS;

/// A file dialog, open on a thread of its own.
pub struct Choosing {
    choosing: JoinHandle<Option<Vec<PathBuf>>>,
}

impl Choosing {
    /// Opens the dialog, in `folder`; it says whether what is chosen is shown `beside` the rest.
    pub fn start(folder: &Path, beside: bool) -> Choosing {
        let folder = std::fs::canonicalize(folder).unwrap_or_else(|_| folder.to_path_buf());
        let choosing = std::thread::spawn(move || {
            rfd::FileDialog::new()
                .set_title(match beside {
                    true => "Add structures to what is shown",
                    false => "Open structures or trajectories",
                })
                .set_directory(folder)
                .add_filter("Structures and trajectories", &extensions())
                .pick_files()
        });
        Choosing { choosing }
    }

    /// Whether the dialog is closed.
    pub fn is_done(&self) -> bool {
        self.choosing.is_finished()
    }

    /// The files chosen: none if the dialog was cancelled, or could not be shown. Waits for the
    /// dialog to close.
    pub fn finish(self) -> Option<Vec<PathBuf>> {
        self.choosing.join().ok().flatten()
    }
}

/// The extensions the dialog lists: every format's, and `gz`, each in lower and upper case (a
/// desktop portal matches them as written).
pub fn extensions() -> Vec<String> {
    let names = FORMATS
        .iter()
        .flat_map(|f| f.extensions.iter().copied())
        .chain(["gz"]);
    names
        .flat_map(|e| [e.to_string(), e.to_ascii_uppercase()])
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_dialog_lists_what_gizmol_reads() {
        let listed = extensions();
        for name in [
            "1crn.pdb",
            "1AON.CIF",
            "run.xyz",
            "pdb1crn.ent.gz",
            "4hhb.cif.GZ",
        ] {
            let extension = Path::new(name).extension().and_then(|e| e.to_str());
            assert!(
                extension.is_some_and(|e| listed.iter().any(|l| l == e)),
                "{name}"
            );
        }
        assert!(!listed.iter().any(|l| l == "mol2"));
    }
}
