//! O and D: files chosen in the platform's file dialog, to be opened in place of what is shown, or
//! beside it ([`crate::view::View::open`]); and one chosen there to save a session in, or atoms.
//!
//! The dialog is the platform's own (`rfd`: the desktop portal on Linux, Windows' and macOS's
//! own), shown from a thread of its own so the window goes on drawing while it is open; on macOS
//! `rfd` hands it to the main thread, which the window's loop keeps turning. It lists the files
//! gizmol reads, gzipped ones too.
//!
//! A browser's is its own too, and lists every file: it goes by extensions, and LAMMPS's files go by
//! the start of their names (`data.peptide`). What is saved there is downloaded under the name
//! gizmol would give it, with no dialog (`crate::host::write`).

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

use gizmol_core::formats::{FORMATS, MAPS, MOTIONS};

use gizmol_core::solid;
use gizmol_core::writing::Format;

use crate::host::Pending;
use crate::script;
use crate::session;

/// A file dialog, open on a thread of its own.
pub struct Choosing {
    choosing: Pending<Option<Vec<PathBuf>>>,
}

impl Choosing {
    /// Opens the dialog, in `folder`; it says whether what is chosen is shown `beside` the rest.
    pub fn start(folder: &Path, beside: bool) -> Choosing {
        let (title, filter, more): (_, _, &[_]) = match beside {
            true => (
                "Add structures or maps to what is shown",
                "Structures, trajectories and maps",
                &[],
            ),
            false => (
                "Open structures, trajectories, maps, a session or a script",
                "Structures, trajectories, maps, sessions and scripts",
                &[session::EXTENSION, script::EXTENSION],
            ),
        };
        Choosing {
            choosing: to_open(folder, title, filter, extensions(more)),
        }
    }

    /// Opens the dialog, in `folder`, for a table of values.
    pub fn of_values(folder: &Path) -> Choosing {
        let (title, filter) = ("Colour by the values in a table", "Tables");
        let listed = in_both_cases(["csv", "tsv", "txt", "dat"]);
        Choosing {
            choosing: to_open(folder, title, filter, listed),
        }
    }

    /// Opens the dialog, in `folder`, for a prediction's predicted aligned error.
    pub fn of_aligned_error(folder: &Path) -> Choosing {
        let (title, filter) = ("Show a predicted aligned error", "Predicted aligned errors");
        Choosing {
            choosing: to_open(folder, title, filter, in_both_cases(["json"])),
        }
    }

    /// Opens the dialog, in `folder`, for a file to save a session in, `name` unless another is
    /// given.
    pub fn to_save(folder: &Path, name: &str) -> Choosing {
        let (title, filter) = ("Save what is shown as a session", "gizmol's sessions");
        let name = format!("{name}.{}", session::EXTENSION);
        Choosing {
            choosing: to_save(folder, title, filter, &name, &[session::EXTENSION]),
        }
    }

    /// The same for a script.
    pub fn to_save_script(folder: &Path, name: &str) -> Choosing {
        let (title, filter) = ("Save what was done as a script", "gizmol's scripts");
        let name = format!("{name}.{}", script::EXTENSION);
        Choosing {
            choosing: to_save(folder, title, filter, &name, &[script::EXTENSION]),
        }
    }

    /// The same for atoms, as PDB or as mmCIF; `usual` is the one they are offered as.
    pub fn to_write(folder: &Path, name: &str, usual: Format) -> Choosing {
        let (title, filter) = ("Save atoms as PDB or mmCIF", "PDB and mmCIF");
        let name = format!("{name}.{}", usual.extensions()[0]);
        let extensions = [Format::Pdb, Format::Mmcif].map(Format::extensions);
        Choosing {
            choosing: to_save(folder, title, filter, &name, &extensions.concat()),
        }
    }

    /// The same for what is drawn, as a 3D model.
    pub fn to_export(folder: &Path, name: &str) -> Choosing {
        let (title, filter) = ("Save what is drawn as a 3D model", "GLB and STL");
        let [usual, other] = [solid::Format::Glb, solid::Format::Stl].map(solid::Format::extension);
        let name = format!("{name}.{usual}");
        Choosing {
            choosing: to_save(folder, title, filter, &name, &[usual, other]),
        }
    }

    /// Whether the dialog is closed.
    pub fn is_done(&self) -> bool {
        self.choosing.is_done()
    }

    /// The files chosen: none if the dialog was cancelled, or could not be shown. Waits for the
    /// dialog to close.
    pub fn finish(self) -> Option<Vec<PathBuf>> {
        self.choosing.finish().ok().flatten()
    }
}

/// The files chosen in the dialog titled `title`, which lists those `filter` says: the ones with the
/// extensions `listed`.
#[cfg(not(target_arch = "wasm32"))]
fn to_open(
    folder: &Path,
    title: &str,
    filter: &str,
    listed: Vec<String>,
) -> Pending<Option<Vec<PathBuf>>> {
    let dialog = dialog(folder, title).add_filter(filter, &listed);
    Pending::work(move || dialog.pick_files())
}

/// The file chosen in the dialog titled `title` to save in, `name` unless another is given, which
/// lists the files of these `extensions` that `filter` says.
#[cfg(not(target_arch = "wasm32"))]
fn to_save(
    folder: &Path,
    title: &str,
    filter: &str,
    name: &str,
    extensions: &[&str],
) -> Pending<Option<Vec<PathBuf>>> {
    let dialog = dialog(folder, title)
        .set_file_name(name)
        .add_filter(filter, extensions);
    Pending::work(move || Some(vec![dialog.save_file()?]))
}

/// In a browser: what is chosen in its dialog, which lists every file.
#[cfg(target_arch = "wasm32")]
fn to_open(_: &Path, _: &str, _: &str, _: Vec<String>) -> Pending<Option<Vec<PathBuf>>> {
    Pending::wait_for(crate::host::browser::choose(true))
}

/// In a browser: the file `name` in `folder`, as if it were chosen, to be downloaded.
#[cfg(target_arch = "wasm32")]
fn to_save(
    folder: &Path,
    _: &str,
    _: &str,
    name: &str,
    _: &[&str],
) -> Pending<Option<Vec<PathBuf>>> {
    let path = folder.join(name);
    Pending::work(move || Some(vec![path]))
}

#[cfg(not(target_arch = "wasm32"))]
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
    in_both_cases(names)
}

fn in_both_cases<'a>(extensions: impl IntoIterator<Item = &'a str>) -> Vec<String> {
    let extensions = extensions.into_iter();
    extensions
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
