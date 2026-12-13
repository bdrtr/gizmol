//! Where the bytes of a file come from: the computer's files, by their paths; or those that were
//! given ([`give`]), under the path they were given as. A browser has no files of its own: a page
//! running gizmol gives it what was dropped on it, chosen or fetched, and every reader reads them as
//! the files of those names, so that none of them knows where it is.
//!
//! A file given is found before one on the disk of the same path. Only a page gives any.

use std::collections::HashMap;
use std::io;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, PoisonError};

/// The files given, by path.
static GIVEN: Mutex<Option<HashMap<PathBuf, Arc<[u8]>>>> = Mutex::new(None);

/// Has `bytes` read as the file at `path` from now on, in place of any there was.
pub fn give(path: impl Into<PathBuf>, bytes: Vec<u8>) {
    let mut given = GIVEN.lock().unwrap_or_else(PoisonError::into_inner);
    given
        .get_or_insert_default()
        .insert(path.into(), bytes.into());
}

/// The bytes given as the file at `path`, if they were.
pub fn given(path: &Path) -> Option<Arc<[u8]>> {
    let given = GIVEN.lock().unwrap_or_else(PoisonError::into_inner);
    given.as_ref()?.get(path).cloned()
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
    match given(path) {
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
