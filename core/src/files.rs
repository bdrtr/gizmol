//! Where the bytes of a file come from: the computer's files, by their paths; or those that were
//! given ([`give`]), under the path they were given as. A browser has no files of its own: a page
//! running gizmol gives it what was dropped on it, chosen or fetched, and every reader reads them as
//! the files of those names, so that none of them knows where it is.
//!
//! A file larger than a page may hold is given as what reads a piece of it ([`give_reader`]), which
//! only a page's worker can; and the run in it, to the page, as frames that worker reads
//! ([`give_run`]).
//!
//! A file given is found before one on the disk of the same path. Only a page gives any.

use std::collections::HashMap;
use std::io;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, PoisonError};

use crate::formats::Run;

/// The files given, by path.
static GIVEN: Mutex<Option<HashMap<PathBuf, Given>>> = Mutex::new(None);

/// What a file was given as.
#[derive(Clone)]
enum Given {
    Bytes(Arc<[u8]>),
    Reader(Arc<dyn ReadAt>),
    Run(Opens),
}

/// What opens a run given, each time it is opened.
pub type Opens = Arc<dyn Fn() -> Result<Run, String> + Send + Sync>;

/// A file that is read a piece at a time, from where one asks.
pub trait ReadAt: Send + Sync {
    /// How many bytes it has.
    fn size(&self) -> u64;

    /// Fills `piece` with its bytes from `start`.
    fn read_at(&self, start: u64, piece: &mut [u8]) -> io::Result<()>;
}

fn given_as(path: &Path) -> Option<Given> {
    let given = GIVEN.lock().unwrap_or_else(PoisonError::into_inner);
    given.as_ref()?.get(path).cloned()
}

fn give_as(path: PathBuf, what: Given) {
    let mut given = GIVEN.lock().unwrap_or_else(PoisonError::into_inner);
    given.get_or_insert_default().insert(path, what);
}

/// Has `bytes` read as the file at `path` from now on, in place of any there was.
pub fn give(path: impl Into<PathBuf>, bytes: Vec<u8>) {
    give_as(path.into(), Given::Bytes(bytes.into()));
}

/// Has the file at `path` read from now on by `reader`, a piece at a time.
pub fn give_reader(path: impl Into<PathBuf>, reader: Arc<dyn ReadAt>) {
    give_as(path.into(), Given::Reader(reader));
}

/// Has the run in the file at `path` opened from now on by `open`, its frames read elsewhere
/// ([`formats::run`](crate::formats::run)): no reader reads the file itself.
pub fn give_run(path: impl Into<PathBuf>, open: Opens) {
    give_as(path.into(), Given::Run(open));
}

/// The bytes given as the file at `path`, if they were: all of them, where it was given to be read a
/// piece at a time.
pub fn given(path: &Path) -> Option<Arc<[u8]>> {
    match given_as(path)? {
        Given::Bytes(bytes) => Some(bytes),
        Given::Reader(reader) => {
            let mut bytes = vec![0; usize::try_from(reader.size()).ok()?];
            reader.read_at(0, &mut bytes).ok()?;
            Some(bytes.into())
        }
        Given::Run(_) => None,
    }
}

/// What reads the file at `path` a piece at a time, if it was given so.
pub(crate) fn given_reader(path: &Path) -> Option<Arc<dyn ReadAt>> {
    match given_as(path)? {
        Given::Reader(reader) => Some(reader),
        _ => None,
    }
}

/// What opens the run in the file at `path`, if it was given so.
pub(crate) fn given_run(path: &Path) -> Option<Opens> {
    match given_as(path)? {
        Given::Run(open) => Some(open),
        _ => None,
    }
}

/// Has the file at `path` read from the disk again, if it was given: what was given is let go of.
pub fn take_back(path: &Path) {
    let mut given = GIVEN.lock().unwrap_or_else(PoisonError::into_inner);
    if let Some(given) = given.as_mut() {
        given.remove(path);
    }
}

/// The bytes of the file at `path`.
pub fn read(path: &Path) -> io::Result<Vec<u8>> {
    match given(path) {
        Some(bytes) => Ok(bytes.to_vec()),
        None => std::fs::read(path),
    }
}

/// The text of the file at `path`.
pub fn read_to_string(path: &Path) -> io::Result<String> {
    match given(path) {
        Some(bytes) => String::from_utf8(bytes.to_vec())
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e)),
        None => std::fs::read_to_string(path),
    }
}

/// Whether there is a file at `path`, or why not.
pub fn is_there(path: &Path) -> io::Result<()> {
    match given_as(path) {
        Some(_) => Ok(()),
        None => std::fs::metadata(path).map(drop),
    }
}

/// The file at `path`, to be read from the start.
pub(crate) fn open(path: &Path) -> io::Result<Box<dyn io::Read>> {
    Ok(match given(path) {
        Some(bytes) => Box::new(io::Cursor::new(bytes)),
        None => Box::new(io::BufReader::new(std::fs::File::open(path)?)),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_file_given_is_read_in_place_of_the_disk_s() {
        let path = Path::new("files test: not on any disk.xyz");
        assert!(read(path).is_err() && is_there(path).is_err());
        give(path, b"given".to_vec());
        assert_eq!(read(path).expect("given"), b"given");
        assert_eq!(read_to_string(path).expect("given"), "given");
        assert!(is_there(path).is_ok());
        let mut opened = String::new();
        io::Read::read_to_string(&mut open(path).expect("given"), &mut opened).expect("read");
        assert_eq!(opened, "given");
        give(path, b"again".to_vec());
        assert_eq!(read(path).expect("given"), b"again");
        take_back(path);
        assert!(read(path).is_err());
    }
}
