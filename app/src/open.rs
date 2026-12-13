//! O and D: files chosen in the platform's file dialog, to be opened in place of what is shown, or
//! beside it ([`crate::view::View::open`]); and one chosen there to save a session in.
//!
//! The dialog is the platform's own (`rfd`: the desktop portal on Linux, Windows' and macOS's
//! own), shown from a thread of its own so the window goes on drawing while it is open; on macOS
//! `rfd` hands it to the main thread, which the window's loop keeps turning. It lists the files
//! gizmol reads, gzipped ones too.

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use std::thread::JoinHandle;

use gizmol_core::formats::{FORMATS, MAPS, MOTIONS};

use crate::script;
use crate::session;

/// A file dialog, open on a thread of its own.
pub struct Choosing {
    choosing: JoinHandle<Option<Vec<PathBuf>>>,
}

impl Choosing {
    /// Opens the dialog, in `folder`; it says whether what is chosen is shown `beside` the rest.
    pub fn start(folder: &Path, beside: bool) -> Choosing {
        let dialog = match beside {
            true => dialog(folder, "Add structures or maps to what is shown")
                .add_filter("Structures, trajectories and maps", &extensions(&[])),
            false => dialog(
                folder,
                "Open structures, trajectories, maps, a session or a script",
            )
            .add_filter(
                "Structures, trajectories, maps, sessions and scripts",
                &extensions(&[session::EXTENSION, script::EXTENSION]),
            ),
        };
        let choosing = std::thread::spawn(move || dialog.pick_files());
        Choosing { choosing }
    }

    /// Opens the dialog, in `folder`, for a file to save a session in, `name` unless another is
    /// given.
    pub fn to_save(folder: &Path, name: &str) -> Choosing {
        let dialog = dialog(folder, "Save what is shown as a session")
            .set_file_name(format!("{name}.{}", session::EXTENSION))
            .add_filter("gizmol's sessions", &[session::EXTENSION]);
        let choosing = std::thread::spawn(move || Some(vec![dialog.save_file()?]));
        Choosing { choosing }
    }

    /// The same for a script.
    pub fn to_save_script(folder: &Path, name: &str) -> Choosing {
        let dialog = dialog(folder, "Save what was done as a script")
            .set_file_name(format!("{name}.{}", script::EXTENSION))
            .add_filter("gizmol's scripts", &[script::EXTENSION]);
        let choosing = std::thread::spawn(move || Some(vec![dialog.save_file()?]));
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

fn dialog(folder: &Path, title: &str) -> rfd::FileDialog {
    let folder = std::fs::canonicalize(folder).unwrap_or_else(|_| folder.to_path_buf());
    rfd::FileDialog::new()
        .set_title(title)
        .set_directory(folder)
}

/// The extensions the dialog lists: every format's, `gz` and `more`, each in lower and upper case
/// (a desktop portal matches them as written).
fn extensions(more: &[&'static str]) -> Vec<String> {
    let names = FORMATS
        .iter()
        .flat_map(|f| f.extensions.iter().copied())
        .chain(["gz"])
        .chain(MOTIONS.iter().flat_map(|m| m.extensions.iter().copied()))
        .chain(MAPS.iter().flat_map(|m| m.extensions.iter().copied()))
        .chain(more.iter().copied());
    // (a cube is a structure and a map)
    let names: BTreeSet<&str> = names.collect();
    names
        .into_iter()
        .flat_map(|e| [e.to_string(), e.to_ascii_uppercase()])
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_dialog_lists_what_gizmol_reads() {
        let listed = extensions(&[session::EXTENSION]);
        for name in [
            "1crn.pdb",
            "1AON.CIF",
            "run.xyz",
            "pdb1crn.ent.gz",
            "4hhb.cif.GZ",
            "md.gro",
            "md.tpr",
            "md.xtc",
            "MD.DCD",
            "system.prmtop",
            "md.nc",
            "md.rst7",
            "system.psf",
            "system.coor",
            "system.data",
            "md.lammpstrj",
            "1iep.ccp4",
            "emd_1234.map.gz",
            "homo.cube",
            "figure.gizmol",
        ] {
            let extension = Path::new(name).extension().and_then(|e| e.to_str());
            assert!(
                extension.is_some_and(|e| listed.iter().any(|l| l == e)),
                "{name}"
            );
        }
        assert!(!listed.iter().any(|l| l == "cml"));
    }
}
