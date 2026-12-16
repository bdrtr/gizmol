//! The maps shown: their files, read once and again when they change, and how each map of them is
//! drawn. A file is kept while something of it is shown; a step undone reads it again.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use gizmo::app::hot_data::{HotData, Reload};
use gizmol_core::contour::{Asked, Contour, Shape};
use gizmol_core::formats;
use gizmol_core::map::{Kind, Map};

/// The maps of a file.
type Read = Vec<Arc<Map>>;

/// Which map: its file, and which of those in it, from 0.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Which {
    /// The file.
    pub file: PathBuf,
    /// Its place among the file's.
    pub number: usize,
}

/// A map shown, and how.
#[derive(Clone, Debug, PartialEq)]
pub struct Shown {
    /// Which.
    pub which: Which,
    /// How.
    pub contour: Contour,
}

/// The files of the maps shown.
#[derive(Default)]
pub struct Maps {
    files: Vec<(PathBuf, Held)>,
}

enum Held {
    /// Watched, and read again when it changes.
    File(Box<HotData<Read>>),
    /// As they were, for a picture.
    Still(Read),
}

impl Held {
    fn maps(&self) -> &[Arc<Map>] {
        match self {
            Held::File(data) => data.get(),
            Held::Still(maps) => maps,
        }
    }
}

impl Maps {
    /// The maps of `file`, read unless they were.
    pub fn read(&mut self, file: &Path) -> Result<&[Arc<Map>], String> {
        let at = match self.files.iter().position(|(path, _)| path == file) {
            Some(at) => at,
            None => {
                let read = |paths: &[PathBuf]| {
                    let maps = formats::read_maps(&paths[0])?;
                    Ok::<_, formats::ReadError>(maps.into_iter().map(Arc::new).collect())
                };
                let data = HotData::load([file.to_path_buf()], read).map_err(|e| e.to_string())?;
                self.files.push((file.into(), Held::File(Box::new(data))));
                self.files.len() - 1
            }
        };
        Ok(self.files[at].1.maps())
    }

    /// The map `which` is, if its file was read and has it still.
    pub fn get(&self, which: &Which) -> Option<&Arc<Map>> {
        let mut files = self.files.iter();
        let (_, held) = files.find(|(path, _)| *path == which.file)?;
        held.maps().get(which.number)
    }

    /// Reads what of `shown` was not yet; or says why one cannot be.
    pub fn read_all(&mut self, shown: &[Shown]) -> Result<(), String> {
        for Shown { which, .. } in shown {
            let (file, number) = (&which.file, which.number);
            if self.read(file)?.len() <= number {
                return Err(format!("{}: it has no map {}", file.display(), number + 1));
            }
        }
        Ok(())
    }

    /// Lets go of the files nothing of `shown` is in.
    pub fn keep(&mut self, shown: &[Shown]) {
        self.files
            .retain(|(path, _)| shown.iter().any(|s| s.which.file == *path));
    }

    /// The same maps as they are now, for a picture drawn on another thread.
    pub fn still(&self) -> Maps {
        let files = self.files.iter();
        let still = |(path, held): &(PathBuf, Held)| {
            let maps = held.maps().to_vec();
            (path.clone(), Held::Still(maps))
        };
        Maps {
            files: files.map(still).collect(),
        }
    }

    /// Reads again what changed; `dt` is how long the last frame was. Says whether anything did.
    pub fn poll(&mut self, dt: f32) -> bool {
        let mut changed = false;
        for (_, held) in &mut self.files {
            if let Held::File(data) = held {
                changed |= matches!(data.poll(dt), Some(Reload::Reloaded));
            }
        }
        changed
    }

    /// What is wrong with a file that changed: its maps are the ones last read.
    pub fn errors(&self) -> impl Iterator<Item = &str> {
        self.files.iter().filter_map(|(_, held)| match held {
            Held::File(data) => data.error(),
            Held::Still(_) => None,
        })
    }

    /// How the maps of the files at `paths` are shown, each as `asked` says in their order or, past
    /// those, as is usual; or why one cannot be read. Of a file with several the first alone is on:
    /// orbitals over one another are none.
    pub fn open(&mut self, opened: &Opened, asked: &[Asked]) -> Result<Vec<Shown>, String> {
        let mut asked = asked.iter();
        let mut shown = Vec::new();
        for file in &opened.maps {
            for (number, map) in self.read(file)?.iter().enumerate() {
                let mut asked = asked.next().cloned().unwrap_or_default();
                asked.level = asked.level.or(crate::fetch::advised_level(file));
                if opened.are_alone && map.kind == Kind::Volume {
                    // There is nothing in it to be seen through it.
                    asked.shape = asked.shape.or(Some(Shape::Surface));
                }
                let mut contour = Contour::asked(map, &asked);
                contour.on = number == 0;
                let file = file.clone();
                shown.push(Shown {
                    which: Which { file, number },
                    contour,
                });
            }
        }
        Ok(shown)
    }
}

/// What is opened.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Opened {
    /// The files that have maps.
    pub maps: Vec<PathBuf>,
    /// Those that have atoms, or frames: a Gaussian cube is in both.
    pub others: Vec<PathBuf>,
    /// Whether the maps are all there is to show. The first's file is then in `others` too, as a
    /// structure of no atoms.
    pub are_alone: bool,
}

/// What there is of maps and of others among `paths`; with no others, and `nothing_there` already
/// for the maps to be laid on, they are alone.
pub fn among(paths: &[PathBuf], nothing_there: bool) -> Opened {
    let has_map = |path: &&PathBuf| formats::map_for_path(path).is_some();
    let has_atoms = |path: &&PathBuf| {
        formats::map_for_path(path).is_none() || formats::for_path(path).is_some()
    };
    let maps: Vec<PathBuf> = paths.iter().filter(has_map).cloned().collect();
    let mut others: Vec<PathBuf> = paths.iter().filter(has_atoms).cloned().collect();
    let are_alone = others.is_empty() && nothing_there && !maps.is_empty();
    if are_alone {
        others.extend(maps.first().cloned());
    }
    Opened {
        maps,
        others,
        are_alone,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_cube_is_a_structure_too_and_a_map_alone_stands_for_one() {
        let paths = |names: &[&str]| -> Vec<PathBuf> { names.iter().map(PathBuf::from).collect() };
        let all = paths(&["a.pdb", "a.ccp4", "b.cube", "a.xtc", "c.map.gz"]);
        let opened = among(&all, true);
        assert_eq!(opened.maps, paths(&["a.ccp4", "b.cube", "c.map.gz"]));
        assert_eq!(opened.others, paths(&["a.pdb", "b.cube", "a.xtc"]));
        assert!(!opened.are_alone);
        let maps = paths(&["c.map.gz", "d.mrc"]);
        let opened = among(&maps, true);
        assert!(opened.are_alone && opened.maps == maps);
        assert_eq!(opened.others, paths(&["c.map.gz"]));
        let opened = among(&maps, false);
        assert!(!opened.are_alone && opened.others.is_empty());
    }
}
