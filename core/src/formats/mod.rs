//! The file formats gizmol reads, one module each, all listed in [`FORMATS`].
//!
//! **Adding a format** is a module here with a `parse(&str) -> Result<Trajectory, ParseError>`, or
//! `parse(&[u8])` for one that is not text, and a line in [`FORMATS`]; [`read`] then opens it by
//! extension and the viewer shows it. The
//! readers share one rule: lenient where writers differ, strict where a mistake would be drawn as
//! if it were data — a refused file names the line, so the person who wrote it can fix it.
//!
//! A file compressed with gzip, `.gz` after its own extension (`1aon.cif.gz`, as the PDB serves
//! its entries), is read as the file inside.
//!
//! A simulation's trajectory says where the atoms are and not who they are: its formats are in
//! [`MOTIONS`], and [`read_over`] opens one over the structure of its atoms. Its frames are read as
//! they are asked for; **adding such a format** is a module here that opens a file as a
//! [`Source`], and a line in [`MOTIONS`]. A topology, such as Amber's, says who the atoms are and
//! not where: it is in [`FORMATS`], of no [`places`](Format::places), and opened with frames over it.
//!
//! A map is numbers on a grid: its formats are in [`MAPS`], and [`read_maps`] opens one. A Gaussian
//! cube is in both lists, being a molecule and what surrounds it.

mod amber;
pub mod bcif;
mod ccp4;
pub mod cif;
mod common;
pub mod crystals;
pub mod cube;
mod dcd;
pub mod dx;
pub mod gro;
mod lammps;
pub mod mmcif;
pub mod mol2;
pub mod molden;
mod molecules;
mod msgpack;
mod namdbin;
mod netcdf;
pub mod pdb;
mod prmtop;
mod psf;
mod rows;
pub mod sdf;
mod stored;
mod tpr;
mod trr;
pub mod vasp;
mod xtc;
pub mod xyz;

use std::fmt;
use std::io::Read;
use std::path::{Path, PathBuf};

pub use stored::Stored;

use crate::conformations::Conformations;
use crate::files;
use crate::frames::{Frames, Joined, Source};
use crate::map::{Kind, Map, Unit};
use crate::Frame;
use crate::{Trajectory, FARTHEST};

/// What reads a whole file.
#[derive(Clone, Copy, Debug)]
pub enum Parse {
    /// One of text.
    Text(fn(&str) -> Result<Trajectory, ParseError>),
    /// One that is not.
    Bytes(fn(&[u8]) -> Result<Trajectory, ParseError>),
}

/// A file format gizmol reads.
#[derive(Clone, Copy, Debug)]
pub struct Format {
    /// Its name, as messages give it.
    pub name: &'static str,
    /// The file extensions that mean it, lower case, without the dot.
    pub extensions: &'static [&'static str],
    /// Reads a whole file: of residues in several conformations, the first.
    pub parse: Parse,
    /// The same with all of their conformations, for a format that has several.
    pub parse_all: Option<Parse>,
    /// Whether it says where the atoms are. A topology says who they are alone, and is opened with
    /// a file of frames after it ([`read_over`]).
    pub places: bool,
}

/// Every format gizmol reads.
pub const FORMATS: &[Format] = &[
    Format {
        name: "XYZ",
        extensions: &["xyz"],
        parse: Parse::Text(xyz::parse),
        parse_all: None,
        places: true,
    },
    Format {
        name: "PDB",
        extensions: &["pdb", "ent"],
        parse: Parse::Text(pdb::parse),
        parse_all: Some(Parse::Text(pdb::parse_all)),
        places: true,
    },
    Format {
        name: "mmCIF",
        extensions: &["cif", "mmcif"],
        parse: Parse::Text(mmcif::parse),
        parse_all: Some(Parse::Text(mmcif::parse_all)),
        places: true,
    },
    Format {
        name: "BinaryCIF",
        extensions: &["bcif"],
        parse: Parse::Bytes(bcif::parse),
        parse_all: Some(Parse::Bytes(bcif::parse_all)),
        places: true,
    },
    Format {
        name: "GRO",
        extensions: &["gro"],
        parse: Parse::Text(gro::parse),
        parse_all: None,
        places: true,
    },
    Format {
        name: "GROMACS run input",
        extensions: &["tpr"],
        parse: Parse::Bytes(tpr::parse),
        parse_all: None,
        places: true,
    },
    Format {
        name: "SDF",
        extensions: &["sdf", "sd", "mol"],
        parse: Parse::Text(sdf::parse),
        parse_all: None,
        places: true,
    },
    Format {
        name: "MOL2",
        extensions: &["mol2"],
        parse: Parse::Text(mol2::parse),
        parse_all: None,
        places: true,
    },
    Format {
        name: "Gaussian cube",
        extensions: &["cube", "cub"],
        parse: Parse::Text(cube::parse),
        parse_all: None,
        places: true,
    },
    Format {
        name: "Amber topology",
        extensions: &["prmtop", "parm7"],
        parse: Parse::Text(prmtop::parse),
        parse_all: None,
        places: false,
    },
    Format {
        name: "LAMMPS data",
        extensions: &["data", "lmp"],
        parse: Parse::Text(lammps::parse),
        parse_all: None,
        places: true,
    },
    Format {
        name: "Molden",
        extensions: &["molden", "mold", "molden_normal_modes"],
        parse: Parse::Text(molden::parse),
        parse_all: None,
        places: true,
    },
    Format {
        name: "VASP POSCAR",
        extensions: &["vasp", "poscar"],
        parse: Parse::Text(vasp::parse),
        parse_all: None,
        places: true,
    },
    Format {
        name: "PSF",
        extensions: &["psf"],
        parse: Parse::Text(psf::parse),
        parse_all: None,
        places: false,
    },
];

/// A format of maps: numbers on a grid.
#[derive(Clone, Copy, Debug)]
pub struct MapFormat {
    /// Its name, as messages give it.
    pub name: &'static str,
    /// The file extensions that mean it, lower case, without the dot.
    pub extensions: &'static [&'static str],
    /// Reads a file's maps, one or more; or says why there are none.
    pub read: fn(Stored) -> Result<Vec<Map>, String>,
}

/// Every such format gizmol reads.
pub const MAPS: &[MapFormat] = &[
    MapFormat {
        name: "CCP4/MRC",
        extensions: &["ccp4", "map", "mrc"],
        read: ccp4::read,
    },
    MapFormat {
        name: "Gaussian cube",
        extensions: &["cube", "cub"],
        read: cube::read,
    },
    MapFormat {
        name: "OpenDX",
        extensions: &["dx"],
        read: dx::read,
    },
];

/// A format of frames alone: where atoms are as time goes on, and not who they are.
#[derive(Clone, Copy, Debug)]
pub struct Motion {
    /// Its name, as messages give it.
    pub name: &'static str,
    /// The file extensions that mean it, lower case, without the dot.
    pub extensions: &'static [&'static str],
    /// The frames of a file, found and not yet read; or why there are none.
    pub open: fn(Stored) -> Result<Run, String>,
}

/// A file of frames alone, open.
pub struct Run {
    /// How many atoms each frame is of.
    pub atoms: usize,
    /// The frames.
    pub frames: Box<dyn Source>,
}

/// Every such format gizmol reads.
pub const MOTIONS: &[Motion] = &[
    Motion {
        name: "XTC",
        extensions: &["xtc"],
        open: xtc::open,
    },
    Motion {
        name: "TRR",
        extensions: &["trr"],
        open: trr::open,
    },
    Motion {
        name: "DCD",
        extensions: &["dcd"],
        open: dcd::open,
    },
    Motion {
        name: "Amber NetCDF",
        extensions: &["nc", "ncdf", "netcdf"],
        open: amber::open,
    },
    // (text or NetCDF, as the file's first bytes say)
    Motion {
        name: "Amber restart",
        extensions: &["rst7", "ncrst", "inpcrd", "restrt", "rst"],
        open: amber::open,
    },
    Motion {
        name: "LAMMPS dump",
        extensions: &["lammpstrj", "lammpsdump"],
        open: lammps::open,
    },
    Motion {
        name: "NAMD binary coordinates",
        extensions: &["coor"],
        open: namdbin::open,
    },
];

/// The format of frames alone that a path's extension names, in any case, or its name as LAMMPS's
/// examples name a dump (`dump.peptide`). Such a file is read from where its frames are, so none is
/// gzipped.
pub fn motion_for_path(path: &Path) -> Option<&'static Motion> {
    let extension = path.extension()?.to_str()?.to_ascii_lowercase();
    let is_it = |m: &&Motion| m.extensions.contains(&extension.as_str());
    let named = || {
        let dump = |m: &&Motion| m.name == "LAMMPS dump";
        lammps_named(path, "dump.")
            .then(|| MOTIONS.iter().find(dump))
            .flatten()
    };
    MOTIONS.iter().find(is_it).or_else(named)
}

/// Whether a file's name begins as LAMMPS's examples begin theirs: `data.peptide`, `dump.peptide`.
fn lammps_named(path: &Path, begins: &str) -> bool {
    let name = path.file_name().and_then(|n| n.to_str()).unwrap_or("");
    name.to_ascii_lowercase().starts_with(begins) && name.len() > begins.len()
}

/// Whether the file at `path` is a topology, by its name: of who atoms are and not where, which a
/// file named after it says.
pub fn is_placeless(path: &Path) -> bool {
    for_path(path).is_some_and(|format| !format.places)
}

/// The format a path's extension names, in any case; for a gzipped file, the extension before
/// `.gz`; or its name, as LAMMPS's examples name a data file (`data.peptide`).
pub fn for_path(path: &Path) -> Option<&'static Format> {
    let extension = inner_extension(path).unwrap_or_default();
    let is_it = |f: &&Format| f.extensions.contains(&extension.as_str());
    let named = || {
        // (VASP's files have no ending at all: POSCAR, CONTCAR)
        let name = path.file_name().and_then(|n| n.to_str()).unwrap_or("");
        let of = match (lammps_named(path, "data."), vasp::is_named(name)) {
            (true, _) => "LAMMPS data",
            (_, true) => "VASP POSCAR",
            _ => return None,
        };
        FORMATS.iter().find(|f| f.name == of)
    };
    FORMATS.iter().find(is_it).or_else(named)
}

/// The format of maps that a path's extension names, as [`for_path`] finds a structure's.
pub fn map_for_path(path: &Path) -> Option<&'static MapFormat> {
    let extension = inner_extension(path)?;
    let is_it = |f: &&MapFormat| f.extensions.contains(&extension.as_str());
    MAPS.iter().find(is_it)
}

/// A path's extension, lower case, or the one before `.gz`.
fn inner_extension(path: &Path) -> Option<String> {
    let inner = if is_gzipped(path) {
        Path::new(path.file_stem()?)
    } else {
        path
    };
    Some(inner.extension()?.to_str()?.to_ascii_lowercase())
}

/// Whether the path ends in `.gz`, in any case.
fn is_gzipped(path: &Path) -> bool {
    path.extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("gz"))
}

/// Why a file was refused, and where.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ParseError {
    /// 1-based line number; 0 where there is none to name, as in a file that is not text.
    pub line: usize,
    /// What was wrong there.
    pub message: String,
}

impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.line {
            0 => f.write_str(&self.message),
            line => write!(f, "line {line}: {}", self.message),
        }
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
    /// No format in [`MOTIONS`] has the file's extension, and frames alone were asked for.
    NotFrames(PathBuf),
    /// The file is of frames alone, and no structure was named that they are of.
    Alone(PathBuf, &'static Motion),
    /// The file is a topology, of who the atoms are, and no frames were named of where they are.
    Placeless(PathBuf, &'static Format),
    /// The file of frames was refused, or cannot be laid over the structure.
    Motion(PathBuf, &'static Motion, String),
    /// The structure's file named after a topology, for where its atoms are, is of other atoms.
    Placed(PathBuf, &'static Format, String),
    /// No format in [`MAPS`] has the file's extension, and a map was asked for.
    NotMap(PathBuf),
    /// The file of a map was refused.
    Map(PathBuf, &'static MapFormat, String),
}

/// Formats with their extensions, as a message lists them.
fn listed(formats: impl Iterator<Item = (&'static str, &'static [&'static str])>) -> String {
    let one = |(name, extensions): (&str, &[&str])| format!("{name}: .{}", extensions.join(", ."));
    formats.map(one).collect::<Vec<_>>().join("; ")
}

fn motions() -> String {
    listed(MOTIONS.iter().map(|m| (m.name, m.extensions)))
}

fn maps() -> String {
    listed(MAPS.iter().map(|m| (m.name, m.extensions)))
}

impl fmt::Display for ReadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ReadError::UnknownFormat(path) => {
                let known = FORMATS.iter().map(|f| (f.name, f.extensions));
                write!(
                    f,
                    "{}: not a format gizmol reads yet ({}; any of them gzipped, .gz; over one of \
                     them {}; and maps, {})",
                    path.display(),
                    listed(known),
                    motions(),
                    maps()
                )
            }
            ReadError::Io(path, e) => write!(f, "{}: {e}", path.display()),
            ReadError::Parse(path, format, e) => {
                write!(f, "{} ({}): {e}", path.display(), format.name)
            }
            ReadError::NotFrames(path) => {
                write!(f, "{}: not frames alone ({})", path.display(), motions())
            }
            ReadError::Alone(path, motion) => write!(
                f,
                "{} ({}): it says where atoms are and not who they are: name the structure they \
                 are of before it, such as a GRO, PDB, PSF or Amber topology file",
                path.display(),
                motion.name
            ),
            ReadError::Placeless(path, format) => write!(
                f,
                "{} ({}): it says who atoms are and not where they are: name a file of where they \
                 are after it ({}), or a structure's file of them, such as a PDB file",
                path.display(),
                format.name,
                motions()
            ),
            ReadError::Motion(path, motion, why) => {
                write!(f, "{} ({}): {why}", path.display(), motion.name)
            }
            ReadError::Placed(path, format, why) => {
                write!(f, "{} ({}): {why}", path.display(), format.name)
            }
            ReadError::NotMap(path) => {
                write!(f, "{}: not a map ({})", path.display(), maps())
            }
            ReadError::Map(path, format, why) => {
                write!(f, "{} ({}): {why}", path.display(), format.name)
            }
        }
    }
}

impl std::error::Error for ReadError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            ReadError::UnknownFormat(_)
            | ReadError::NotFrames(_)
            | ReadError::Alone(..)
            | ReadError::Placeless(..)
            | ReadError::Motion(..)
            | ReadError::Placed(..)
            | ReadError::NotMap(_)
            | ReadError::Map(..) => None,
            ReadError::Io(_, e) => Some(e),
            ReadError::Parse(_, _, e) => Some(e),
        }
    }
}

/// Reads a structure or trajectory file, its format chosen by extension, unzipped first if it is
/// gzipped. It is called what the file is, its extensions left out ([`name_of`]). Of a residue in
/// several conformations the first is read; [`read_all`] reads every one.
///
/// A map's file is a structure of no atoms: what there is to see where nothing else is opened with it
/// ([`read_maps`]).
pub fn read(path: &Path) -> Result<Trajectory, ReadError> {
    read_with(path, Conformations::First)
}

/// The same with every conformation of its residues ([`crate::conformations`]).
pub fn read_all(path: &Path) -> Result<Trajectory, ReadError> {
    read_with(path, Conformations::All)
}

fn read_with(path: &Path, conformations: Conformations) -> Result<Trajectory, ReadError> {
    let read = read_any(path, conformations)?;
    match for_path(path) {
        Some(format) if !format.places => Err(ReadError::Placeless(path.to_path_buf(), format)),
        _ => Ok(read),
    }
}

/// [`read_with`], of a topology too: its atoms in no place.
fn read_any(path: &Path, conformations: Conformations) -> Result<Trajectory, ReadError> {
    let unknown = || match motion_for_path(path) {
        Some(motion) => ReadError::Alone(path.to_path_buf(), motion),
        None => ReadError::UnknownFormat(path.to_path_buf()),
    };
    if for_path(path).is_none() && map_for_path(path).is_some() {
        let io = |e| ReadError::Io(path.to_path_buf(), e);
        files::is_there(path).map_err(io)?;
        return Ok(Trajectory::single("", Vec::new(), Vec::new()).named(name_of(path)));
    }
    let format = for_path(path).ok_or_else(unknown)?;
    let io = |e| ReadError::Io(path.to_path_buf(), e);
    let parse = match conformations {
        Conformations::First => format.parse,
        Conformations::All => format.parse_all.unwrap_or(format.parse),
    };
    let read = match parse {
        Parse::Text(parse) => parse(&text(path).map_err(io)?),
        Parse::Bytes(parse) => parse(&bytes(path).map_err(io)?),
    };
    let refused = |e| ReadError::Parse(path.to_path_buf(), format, e);
    let read = within_reach(read.map_err(refused)?).map_err(refused)?;
    Ok(read.named(name_of(path)))
}

/// `read`, or why it cannot be drawn: an atom of it is farther from the origin than [`FARTHEST`].
/// It is the number the file has, and no reader looks at it: so this looks for all of them. (One
/// that is no number is [`NOWHERE`](crate::model::NOWHERE): not in that frame.)
fn within_reach(read: Trajectory) -> Result<Trajectory, ParseError> {
    let frames = read.frames.at_hand();
    for (k, frame) in frames.iter().enumerate() {
        let far = |p: &[f64; 3]| p.iter().any(|v| v.abs() > FARTHEST);
        let Some(i) = frame.positions.iter().position(far) else {
            continue;
        };
        let mut who = format!("atom #{}", read.number_of(i));
        if let Some(label) = read
            .labels
            .get(i)
            .map(ToString::to_string)
            .filter(|l| !l.is_empty())
        {
            who += &format!(" ({label})");
        }
        let when = match frames.len() {
            1 => String::new(),
            _ => format!(" in frame {}", k + 1),
        };
        let at = place_written(frame.positions[i]);
        return Err(error(0, format!("{who} is at {at}{when}: {FAR}")));
    }
    Ok(read)
}

/// Why a place is not drawn that is too far.
const FAR: &str = "farther than a millimetre (10⁷ Å), which no model of molecules reaches";

/// Where `p` is, as a message says it: `(1.000, -1.000e308, 0.000) Å`.
fn place_written(p: [f64; 3]) -> String {
    let written = |v: f64| match v.abs() < 1e5 {
        true => format!("{v:.3}"),
        false => format!("{v:.3e}"),
    };
    format!("({}) Å", p.map(written).join(", "))
}

/// A run's frames, each refused that has a place that is no number, or is farther from the origin than
/// [`FARTHEST`]: what a simulation that blew up writes. Its file cannot leave an atom out of a frame.
struct Reached(Box<dyn Source>);

impl Source for Reached {
    fn count(&self) -> usize {
        self.0.count()
    }

    fn is_there(&self, k: usize) -> bool {
        self.0.is_there(k)
    }

    fn ask_for(&self, k: usize) {
        self.0.ask_for(k);
    }

    fn read(&self, k: usize) -> Result<Frame, String> {
        let frame = self.0.read(k)?;
        let is_drawn = |p: &[f64; 3]| p.iter().all(|v| v.abs() <= FARTHEST);
        let Some(i) = frame.positions.iter().position(|p| !is_drawn(p)) else {
            return Ok(frame);
        };
        let p = frame.positions[i];
        let why = match p.iter().all(|v| v.is_finite()) {
            true => FAR,
            false => "a place that is no number",
        };
        Err(format!(
            "frame {}: atom #{} is at {}: {why}",
            k + 1,
            i + 1,
            place_written(p)
        ))
    }
}

/// Reads the structure at `path` and opens `runs` over it, the parts of one simulation in their
/// order: its atoms where they have them and not where its own file does. The frames are read as
/// they are asked for. With no `runs` it is [`read`]. Over a topology, a run may be a structure's
/// file, whose frames are then its atoms' places, as a PDB file's after a PSF.
pub fn read_over(path: &Path, runs: &[PathBuf]) -> Result<Trajectory, ReadError> {
    let Some(last) = runs.last() else {
        return read(path);
    };
    let structure = read_any(path, Conformations::First)?;
    let mut parts: Vec<Box<dyn Source>> = Vec::with_capacity(runs.len());
    for run in runs {
        let placed = for_path(run).filter(|f| f.places && motion_for_path(run).is_none());
        if let Some(format) = placed.filter(|_| is_placeless(path)) {
            let placed = read(run)?;
            let (theirs, own) = (placed.elements.len(), structure.elements.len());
            if theirs != own {
                let why = format!("it is of {theirs} atoms, and {} of {own}", path.display());
                return Err(ReadError::Placed(run.clone(), format, why));
            }
            parts.push(Box::new(Placed(placed.frames)));
            continue;
        }
        let mut part = self::run(run)?;
        let motion = motion_for_path(run).expect("it was read");
        let refused = |why| ReadError::Motion(run.clone(), motion, why);
        part.frames = Box::new(Reached(part.frames));
        // (each part, and not the first alone)
        let theirs = part.atoms;
        let own = structure.elements.len();
        if theirs != own {
            let why = format!("it is of {theirs} atoms, and {} of {own}", path.display());
            return Err(refused(why));
        }
        parts.push(part.frames);
    }
    let refused = |why| match (motion_for_path(last), for_path(last)) {
        (Some(motion), _) => ReadError::Motion(last.clone(), motion, why),
        (None, Some(format)) => ReadError::Placed(last.clone(), format, why),
        (None, None) => unreachable!("it was read"),
    };
    let frames = Frames::read(Box::new(Joined::of(parts))).map_err(refused)?;
    structure.over(frames).map_err(refused)
}

/// The run in the file at `path`, of a format of [`MOTIONS`]: its frames read as they are asked
/// for, where the file is or where a page has it ([`files::give_run`]).
pub fn run(path: &Path) -> Result<Run, ReadError> {
    let unknown = || ReadError::NotFrames(path.to_path_buf());
    let motion = motion_for_path(path).ok_or_else(unknown)?;
    let refused = |why| ReadError::Motion(path.to_path_buf(), motion, why);
    if let Some(open) = files::given_run(path) {
        return open().map_err(refused);
    }
    let stored = Stored::open(path).map_err(|e| ReadError::Io(path.to_path_buf(), e))?;
    (motion.open)(stored).map_err(refused)
}

/// The frames of a structure's file, as a run's.
struct Placed(Frames);

impl Source for Placed {
    fn count(&self) -> usize {
        self.0.count()
    }

    fn read(&self, k: usize) -> Result<Frame, String> {
        Ok(Frame::clone(&self.0.at(k)))
    }

    fn is_there(&self, k: usize) -> bool {
        self.0.is_ready(k)
    }

    fn ask_for(&self, k: usize) {
        self.0.ask_for(k);
    }
}

/// Reads the maps in the file at `path`, unzipped first if it is gzipped. Each is called what the file
/// is, and, if it has several, which it is of them.
pub fn read_maps(path: &Path) -> Result<Vec<Map>, ReadError> {
    let unknown = || ReadError::NotMap(path.to_path_buf());
    let format = map_for_path(path).ok_or_else(unknown)?;
    let io = |e| ReadError::Io(path.to_path_buf(), e);
    let stored = match is_gzipped(path) {
        false => Stored::open(path).map_err(io)?,
        true => Stored::held(bytes(path).map_err(io)?),
    };
    let maps = (format.read)(stored);
    let mut maps = maps.map_err(|why| ReadError::Map(path.to_path_buf(), format, why))?;
    for map in &mut maps {
        // Where a cube does not say what is in it, its name may.
        let is_unsaid = matches!(map.kind, Kind::Electrons | Kind::Orbital) && map.name.is_empty();
        if is_unsaid && cube::is_potential(&name_of(path)) {
            map.kind = Kind::Potential(Unit::Atomic);
        }
        map.name = match map.name.as_str() {
            "" => name_of(path),
            which => format!("{}, {which}", name_of(path)),
        };
    }
    Ok(maps)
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
        return files::read_to_string(path);
    }
    let mut text = String::new();
    unzipped(path)?.read_to_string(&mut text)?;
    Ok(text)
}

/// The same of a file that is not text.
fn bytes(path: &Path) -> std::io::Result<Vec<u8>> {
    if !is_gzipped(path) {
        return files::read(path);
    }
    let mut bytes = Vec::new();
    unzipped(path)?.read_to_end(&mut bytes)?;
    Ok(bytes)
}

/// What is in the gzipped file at `path`.
fn unzipped(path: &Path) -> std::io::Result<impl Read> {
    Ok(flate2::read::MultiGzDecoder::new(files::open(path)?))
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
        assert_eq!(name("1CRN.bcif.gz"), Some("BinaryCIF"));
        assert_eq!(name("poses.sdf.gz"), Some("SDF"));
        assert_eq!(name("benzene.mol2"), Some("MOL2"));
        assert_eq!(name("benzene.cml"), None);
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
        // An atom farther than a model reaches: refused, the atom named. A placeholder's 9999 is read.
        let far = dir.join("far.xyz");
        let elements = crate::samples::water().elements;
        let water = |p: [f64; 3]| {
            Trajectory::single("", elements.clone(), vec![p, [0.0; 3], [1.0, 0.0, 0.0]])
        };
        std::fs::write(&far, xyz::write(&water([0.0, 9999.999, 0.0]))).expect("written");
        assert!(read(&far).is_ok());
        std::fs::write(&far, xyz::write(&water([0.0, -1e308, 0.0]))).expect("written");
        let refused = read(&far).expect_err("it is refused").to_string();
        assert!(refused.ends_with("atom #1 is at (0.000, -1.000e308, 0.000) Å: farther than a millimetre (10⁷ Å), which no model of molecules reaches"), "{refused}");
        // A name ending in .gz on a file that is not gzip: refused as unreadable, not misread.
        let fake = dir.join("fake.xyz.gz");
        std::fs::write(&fake, &text).expect("written");
        assert!(matches!(read(&fake), Err(ReadError::Io(..))));
        std::fs::remove_dir_all(&dir).ok();
    }
}
