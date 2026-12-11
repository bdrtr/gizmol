//! The file formats gizmol reads, one module each, all listed in [`FORMATS`].
//!
//! **Adding a format** is a module here with a `parse(&str) -> Result<Trajectory, ParseError>`
//! and a line in [`FORMATS`]; [`read`] then opens it by extension and the viewer shows it. The
//! readers share one rule: lenient where writers differ, strict where a mistake would be drawn as
//! if it were data — a refused file names the line, so the person who wrote it can fix it.
//!
//! A file compressed with gzip, `.gz` after its own extension (`1aon.cif.gz`, as the PDB serves
//! its entries), is read as the file inside.

pub mod cif;
mod common;
pub mod mmcif;
pub mod pdb;
pub mod xyz;

use std::fmt;
use std::io::Read;
use std::path::{Path, PathBuf};

use crate::Trajectory;

/// A file format gizmol reads.
#[derive(Clone, Copy, Debug)]
pub struct Format {
    /// Its name, as messages give it.
    pub name: &'static str,
    /// The file extensions that mean it, lower case, without the dot.
    pub extensions: &'static [&'static str],
    /// Reads a whole file's text.
    pub parse: fn(&str) -> Result<Trajectory, ParseError>,
}

/// Every format gizmol reads.
pub const FORMATS: &[Format] = &[
    Format {
        name: "XYZ",
        extensions: &["xyz"],
        parse: xyz::parse,
    },
    Format {
        name: "PDB",
        extensions: &["pdb", "ent"],
        parse: pdb::parse,
    },
    Format {
        name: "mmCIF",
        extensions: &["cif", "mmcif"],
        parse: mmcif::parse,
    },
];

/// The format a path's extension names, in any case; for a gzipped file, the extension before
/// `.gz`.
pub fn for_path(path: &Path) -> Option<&'static Format> {
    let inner = if is_gzipped(path) {
        Path::new(path.file_stem()?)
    } else {
        path
    };
    let extension = inner.extension()?.to_str()?.to_ascii_lowercase();
    FORMATS
        .iter()
        .find(|f| f.extensions.contains(&extension.as_str()))
}

/// Whether the path ends in `.gz`, in any case.
fn is_gzipped(path: &Path) -> bool {
    path.extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("gz"))
}

/// Why a file was refused, and where.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ParseError {
    /// 1-based line number.
    pub line: usize,
    /// What was wrong there.
    pub message: String,
}

impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "line {}: {}", self.line, self.message)
    }
}

impl std::error::Error for ParseError {}

/// A [`ParseError`] at `line`.
pub(crate) fn error(line: usize, message: impl Into<String>) -> ParseError {
    ParseError {
        line,
        message: message.into(),
    }
}

/// Why [`read`] failed.
#[derive(Debug)]
pub enum ReadError {
    /// No format in [`FORMATS`] has the file's extension.
    UnknownFormat(PathBuf),
    /// The file could not be read.
    Io(PathBuf, std::io::Error),
    /// The file was read and refused.
    Parse(PathBuf, &'static Format, ParseError),
}

impl fmt::Display for ReadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ReadError::UnknownFormat(path) => {
                let known: Vec<String> = FORMATS
                    .iter()
                    .map(|f| format!("{}: .{}", f.name, f.extensions.join(", .")))
                    .collect();
                write!(
                    f,
                    "{}: not a format gizmol reads yet ({}; any of them gzipped, .gz)",
                    path.display(),
                    known.join("; ")
                )
            }
            ReadError::Io(path, e) => write!(f, "{}: {e}", path.display()),
            ReadError::Parse(path, format, e) => {
                write!(f, "{} ({}): {e}", path.display(), format.name)
            }
        }
    }
}

impl std::error::Error for ReadError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            ReadError::UnknownFormat(_) => None,
            ReadError::Io(_, e) => Some(e),
            ReadError::Parse(_, _, e) => Some(e),
        }
    }
}

/// Reads a structure or trajectory file, its format chosen by extension, unzipped first if it is
/// gzipped. It is called what the file is, its extensions left out ([`name_of`]).
pub fn read(path: &Path) -> Result<Trajectory, ReadError> {
    let format = for_path(path).ok_or_else(|| ReadError::UnknownFormat(path.to_path_buf()))?;
    let text = text(path).map_err(|e| ReadError::Io(path.to_path_buf(), e))?;
    let read = (format.parse)(&text);
    let read = read.map_err(|e| ReadError::Parse(path.to_path_buf(), format, e))?;
    Ok(read.named(name_of(path)))
}

/// What the structure in the file at `path` is called: `4hhb` for `4hhb.cif.gz`.
pub fn name_of(path: &Path) -> String {
    let stem = |path: &Path| path.file_stem().map(PathBuf::from);
    let mut name = stem(path).unwrap_or_default();
    if is_gzipped(path) {
        name = stem(&name).unwrap_or(name);
    }
    name.display().to_string()
}

/// A file's text, unzipped if its name ends in `.gz`. Several gzip members one after another (as
/// `bgzip` and `cat a.gz b.gz` make) are one text.
fn text(path: &Path) -> std::io::Result<String> {
    if !is_gzipped(path) {
        return std::fs::read_to_string(path);
    }
    let file = std::fs::File::open(path)?;
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(std::io::BufReader::new(file)).read_to_string(&mut text)?;
    Ok(text)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn each_extension_names_one_format() {
        let mut seen = Vec::new();
        for format in FORMATS {
            for &e in format.extensions {
                assert_eq!(e, e.to_ascii_lowercase(), "{}", format.name);
                assert!(!e.starts_with('.'), "{}", format.name);
                assert!(!seen.contains(&e), ".{e} is claimed twice");
                seen.push(e);
            }
        }
    }

    #[test]
    fn the_extension_chooses_in_any_case() {
        let name = |p: &str| for_path(Path::new(p)).map(|f| f.name);
        assert_eq!(name("a/b/benzene.xyz"), Some("XYZ"));
        assert_eq!(name("1CRN.PDB"), Some("PDB"));
        assert_eq!(name("pdb1crn.ent"), Some("PDB"));
        assert_eq!(name("1crn.cif"), Some("mmCIF"));
        assert_eq!(name("benzene.mol2"), None);
        assert_eq!(name("xyz"), None);
        // Gzipped: the extension inside.
        assert_eq!(name("1aon.cif.gz"), Some("mmCIF"));
        assert_eq!(name("pdb1crn.ent.GZ"), Some("PDB"));
        assert_eq!(name("structures.tar.gz"), None);
        assert_eq!(name("x.gz"), None);
    }

    #[test]
    fn a_gzipped_file_reads_as_the_file_inside() {
        use flate2::write::GzEncoder;
        use std::io::Write;

        let dir = std::env::temp_dir().join(format!("gizmol-gz-{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("a temporary directory");
        let plain = dir.join("water.xyz");
        let text = crate::formats::xyz::write(&crate::samples::water());
        std::fs::write(&plain, &text).expect("written");
        // In two members, as `cat a.gz b.gz` makes: the halves are one text.
        let (a, b) = text.split_at(text.len() / 2);
        let mut zipped = Vec::new();
        for half in [a, b] {
            let mut encoder = GzEncoder::new(Vec::new(), flate2::Compression::default());
            encoder.write_all(half.as_bytes()).expect("compressed");
            zipped.extend(encoder.finish().expect("finished"));
        }
        let gz = dir.join("water.xyz.gz");
        std::fs::write(&gz, &zipped).expect("written");
        assert_eq!(
            read(&gz).expect("it reads"),
            read(&plain).expect("it reads")
        );
        // A name ending in .gz on a file that is not gzip: refused as unreadable, not misread.
        let fake = dir.join("fake.xyz.gz");
        std::fs::write(&fake, &text).expect("written");
        assert!(matches!(read(&fake), Err(ReadError::Io(..))));
        std::fs::remove_dir_all(&dir).ok();
    }
}
