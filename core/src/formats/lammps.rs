//! LAMMPS's files: its data file, of a system's atoms, their types, charges, molecules and bonds,
//! and its box; and its dump as text, of where the atoms are, frame after frame.
//!
//! A data file is a title, a header of counts and of the box, then sections, each a name, a blank
//! line and its lines: `Masses`, each type's mass; `Atoms`, each atom's columns, those of the atom
//! style its name says after a `#` (`Atoms # full`) or, where it says none, as many as the file has;
//! `Bonds`; and those of the force field, not read. An atom has a number, a type, and in most styles
//! a molecule and a charge; no name and no element. Its element is its type's mass's, or the one of
//! the name the file gives its type, where it gives one (`Atom Type Labels`, or after a `#` beside
//! its mass), as their mass decides ([`weighed`]); its name is that name, or its type's number. A
//! molecule is drawn as a residue. The atoms are in the order of their numbers, whatever the file's.
//! Lengths are in ångström, as with `units real` and `units metal`, or in the units the title says,
//! where LAMMPS wrote it (`units = nano`).
//!
//! A dump (`.lammpstrj`, `dump.*`) is frames, each `ITEM: TIMESTEP` and the step, `ITEM: NUMBER OF
//! ATOMS`, `ITEM: BOX BOUNDS` and the box, then `ITEM: ATOMS`, the columns' names, and a line to an
//! atom. Where an atom is, columns `x y z` say, or `xu yu zu` unwrapped, or `xs ys zs` in parts of the
//! box's edges, as the dump style `atom` writes them. A frame's atoms are put in the order of their
//! numbers, as the data file's are. A frame is found where the one before it ended and as long, give
//! or take, as frames of as many atoms are; and if it is not, by reading on.

use std::collections::HashMap;

use super::common::{guessed, weighed};
use super::stored::Stored;
use super::{error, ParseError, Run};
use crate::frames::{Frames, Source};
use crate::{AtomLabel, Element, Frame, Trajectory, UnitCell};

/// The columns of an atom style's line in a data file: of the molecule, type, charge and x, and how
/// many there are, but for the three of the box's images after them.
struct Columns {
    molecule: Option<usize>,
    kind: usize,
    charge: Option<usize>,
    x: usize,
    count: usize,
}

/// Those of an atom style that LAMMPS names so.
fn columns(style: &str) -> Option<Columns> {
    let columns = |molecule, kind, charge, x, count| Columns {
        molecule,
        kind,
        charge,
        x,
        count,
    };
    Some(match style {
        "full" => columns(Some(1), 2, Some(3), 4, 7),
        "molecular" | "bond" | "angle" => columns(Some(1), 2, None, 3, 6),
        "charge" => columns(None, 1, Some(2), 3, 6),
        "atomic" => columns(None, 1, None, 2, 5),
        "sphere" => columns(None, 1, None, 4, 7),
        _ => return None,
    })
}

/// A section of a data file: the line of its name, what it says after a `#`, and its lines, each
/// with its number and what it says after a `#`.
struct Section<'a> {
    line: usize,
    said: &'a str,
    lines: Vec<(usize, &'a str, &'a str)>,
}

/// Reads a LAMMPS data file.
pub fn parse(text: &str) -> Result<Trajectory, ParseError> {
    let mut lines = text.lines().enumerate().map(|(i, l)| (i + 1, l));
    let (_, title) = lines.next().ok_or_else(|| error(1, "the file is empty"))?;
    let scale = scale_of(title);
    let mut header: Vec<(usize, &str)> = Vec::new();
    let mut sections: HashMap<&str, Section> = HashMap::new();
    let mut current: Option<&str> = None;
    for (n, line) in lines {
        let (line, said) = line.split_once('#').unwrap_or((line, ""));
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        if line.starts_with(|c: char| c.is_ascii_alphabetic()) {
            let section = Section {
                line: n,
                said: said.trim(),
                lines: Vec::new(),
            };
            if sections.insert(line, section).is_some() {
                return Err(error(n, format!("it has two sections {line}")));
            }
            current = Some(line);
            continue;
        }
        match current {
            None => header.push((n, line)),
            Some(name) => {
                sections
                    .get_mut(name)
                    .expect("it was put in")
                    .lines
                    .push((n, line, said.trim()))
            }
        }
    }

    // The header: counts, each before what it counts, and the box.
    let mut count: HashMap<String, usize> = HashMap::new();
    let (mut lo, mut hi, mut tilt) = ([0.0; 3], [0.0; 3], [0.0; 3]);
    let mut general: [Option<[f64; 3]>; 4] = [None; 4];
    let mut sides = [false; 3];
    for &(n, line) in &header {
        let words: Vec<&str> = line.split_whitespace().collect();
        let numbers: Vec<f64> = words.iter().map_while(|w| w.parse().ok()).collect();
        let what = words[numbers.len()..].join(" ");
        let number = |k: usize| {
            numbers
                .get(k)
                .copied()
                .ok_or_else(|| error(n, format!("{what} wants more numbers")))
        };
        match what.as_str() {
            "xlo xhi" | "ylo yhi" | "zlo zhi" => {
                let axis = usize::from(what.as_bytes()[0] - b'x');
                (lo[axis], hi[axis], sides[axis]) = (number(0)?, number(1)?, true);
            }
            "xy xz yz" => tilt = [number(0)?, number(1)?, number(2)?],
            "avec" | "bvec" | "cvec" | "abc origin" => {
                let k = ["avec", "bvec", "cvec", "abc origin"]
                    .iter()
                    .position(|w| *w == what)
                    .expect("one of them");
                general[k] = Some([number(0)?, number(1)?, number(2)?]);
            }
            _ => {
                let counted = number(0)?;
                if counted.fract() != 0.0 || counted < 0.0 {
                    return Err(error(n, format!("{counted} is no count of {what}")));
                }
                count.insert(what, counted as usize);
            }
        }
    }
    let atoms = count.get("atoms").copied().unwrap_or(0);
    if atoms == 0 {
        return Err(error(1, "it is of no atoms"));
    }
    let cell = match general {
        [Some(a), Some(b), Some(c), Some(origin)] => {
            UnitCell::new([a, b, c].map(|v| v.map(|x| x * scale))).map(|cell| UnitCell {
                corner: origin.map(|x| x * scale),
                ..cell
            })
        }
        _ if sides.contains(&false) => None,
        _ => {
            let [xy, xz, yz] = tilt;
            let edges = [
                [hi[0] - lo[0], 0.0, 0.0],
                [xy, hi[1] - lo[1], 0.0],
                [xz, yz, hi[2] - lo[2]],
            ];
            UnitCell::new(edges.map(|v| v.map(|x| x * scale))).map(|cell| UnitCell {
                corner: lo.map(|x| x * scale),
                ..cell
            })
        }
    };

    // Each type's number, as its name in the file may stand for it.
    let mut named: HashMap<&str, &str> = HashMap::new();
    let mut numbered: HashMap<&str, &str> = HashMap::new();
    if let Some(section) = sections.get("Atom Type Labels") {
        for &(n, line, _) in &section.lines {
            let mut words = line.split_whitespace();
            let (Some(kind), Some(name)) = (words.next(), words.next()) else {
                return Err(error(n, "a type's label is its number and its name"));
            };
            named.insert(kind, name);
            numbered.insert(name, kind);
        }
    }
    let kind_of =
        |word: &'_ str| -> String { numbered.get(word).copied().unwrap_or(word).to_string() };
    let mut masses: HashMap<String, (f64, &str)> = HashMap::new();
    if let Some(section) = sections.get("Masses") {
        for &(n, line, said) in &section.lines {
            let words: Vec<&str> = line.split_whitespace().collect();
            let mass = words.get(1).and_then(|w| w.parse::<f64>().ok());
            let mass = mass.ok_or_else(|| error(n, "a mass is its type and the mass"))?;
            let name = said.split_whitespace().next().unwrap_or("");
            masses.insert(kind_of(words[0]), (mass, name));
        }
    }

    // The atoms.
    let section = sections
        .get("Atoms")
        .ok_or_else(|| error(0, "it has no section Atoms"))?;
    let has_bonds = count.get("bonds").is_some_and(|&b| b > 0);
    let style = match section.said.split_whitespace().next() {
        Some(style) => columns(style).ok_or_else(|| {
            error(
                section.line,
                format!("its atoms are of the style {style}, which is not read"),
            )
        })?,
        // Where it says none, the style its columns are as many as.
        None => {
            let words = section
                .lines
                .first()
                .map_or(0, |(_, line, _)| line.split_whitespace().count());
            let style = match words {
                7 | 10 => "full",
                5 | 8 => "atomic",
                6 | 9 if has_bonds => "molecular",
                6 | 9 => "charge",
                _ => {
                    let why = format!("its atoms have {words} columns, of no style it reads");
                    return Err(error(section.line, why));
                }
            };
            columns(style).expect("a style it reads")
        }
    };
    let mut listed = Vec::with_capacity(atoms);
    for &(n, line, _) in &section.lines {
        let words: Vec<&str> = line.split_whitespace().collect();
        if words.len() != style.count && words.len() != style.count + 3 {
            let why = format!(
                "an atom has {} columns, and not {}",
                words.len(),
                style.count
            );
            return Err(error(n, why));
        }
        let real = |k: usize| {
            words[k]
                .parse::<f64>()
                .ok()
                .filter(|v| v.is_finite())
                .ok_or_else(|| error(n, format!("{} is no number", words[k])))
        };
        let id = words[0]
            .parse::<u64>()
            .map_err(|_| error(n, format!("{} is no atom's number", words[0])))?;
        let place = [real(style.x)?, real(style.x + 1)?, real(style.x + 2)?];
        let charge = style.charge.map(real).transpose()?.unwrap_or(0.0);
        let molecule = style.molecule.map_or("", |k| words[k]);
        listed.push((
            id,
            kind_of(words[style.kind]),
            molecule,
            charge,
            place.map(|x| x * scale),
        ));
    }
    if listed.len() != atoms {
        let why = format!("it has {} atoms, and its header says {atoms}", listed.len());
        return Err(error(section.line, why));
    }
    listed.sort_unstable_by_key(|atom| atom.0);
    if let Some(twice) = listed.windows(2).find(|w| w[0].0 == w[1].0) {
        let why = format!("two atoms are numbered {}", twice[0].0);
        return Err(error(section.line, why));
    }
    let ids: Vec<u64> = listed.iter().map(|atom| atom.0).collect();

    let mut elements = Vec::with_capacity(atoms);
    let mut labels = Vec::with_capacity(atoms);
    for (_, kind, molecule, _, _) in &listed {
        let name = named.get(kind.as_str()).copied().or_else(|| {
            masses
                .get(kind)
                .map(|&(_, name)| name)
                .filter(|n| !n.is_empty())
        });
        elements.push(match (masses.get(kind).map(|&(mass, _)| mass), name) {
            (Some(mass), Some(name)) => weighed(name, "", mass),
            (Some(mass), None) => Element::of_weight(mass).unwrap_or(Element::UNKNOWN),
            (None, Some(name)) => guessed(name, ""),
            (None, None) => Element::UNKNOWN,
        });
        labels.push(AtomLabel {
            name: name.unwrap_or(kind).into(),
            number: (*molecule).into(),
            ..AtomLabel::default()
        });
    }

    let mut bonds = Vec::new();
    if let Some(section) = sections.get("Bonds").filter(|_| has_bonds) {
        for &(n, line, _) in &section.lines {
            let words: Vec<&str> = line.split_whitespace().collect();
            let atom = |k: usize| {
                let id = words.get(k).and_then(|w| w.parse::<u64>().ok());
                let found = id.and_then(|id| ids.binary_search(&id).ok());
                found.ok_or_else(|| error(n, "a bond is of an atom there is not"))
            };
            let (i, j) = (atom(2)?, atom(3)?);
            if i != j {
                bonds.push((i.min(j) as u32, i.max(j) as u32));
            }
        }
    }
    bonds.sort_unstable();
    bonds.dedup();

    let charges: Vec<f32> = listed.iter().map(|atom| atom.3 as f32).collect();
    let positions: Vec<[f64; 3]> = listed.iter().map(|atom| atom.4).collect();
    let title = title.trim();
    Ok(Trajectory {
        labels,
        charges: match charges.iter().all(|&q| q == 0.0) {
            true => Vec::new(),
            false => charges,
        },
        bonds,
        states_bonds: has_bonds,
        frames: Frames::held(vec![Frame {
            comment: title.to_string(),
            positions: positions.clone(),
            cell,
            ..Frame::default()
        }]),
        ..Trajectory::single(title, elements, positions)
    })
}

/// How many ångström a length in the file is, by the units its title says LAMMPS wrote it in;
/// one where it says none, as of `units real` and `units metal`, or of `units lj`, whose lengths
/// are of no unit.
fn scale_of(title: &str) -> f64 {
    let units = title
        .split(',')
        .filter_map(|part| part.trim().strip_prefix("units"))
        .find_map(|rest| rest.trim_start().strip_prefix('='))
        .map(str::trim);
    match units {
        Some("nano") => 10.0,
        Some("si") => 1e10,
        Some("cgs") => 1e8,
        Some("micro") => 1e4,
        Some("electron") => 0.529_177_210_544,
        _ => 1.0,
    }
}

/// What begins a frame of a dump.
const MARK: &[u8] = b"ITEM: TIMESTEP";
/// How much of a dump is read at a time, looking for a frame, bytes.
const CHUNK: u64 = 1 << 20;

/// The frames of a dump.
pub(super) fn open(stored: Stored) -> Result<Run, String> {
    let starts = starts(&stored)?;
    let dump = Dump {
        stored,
        starts,
        atoms: 0,
    };
    let atoms = dump.read(0)?.positions.len();
    Ok(Run {
        atoms,
        frames: Box::new(Dump { atoms, ..dump }),
    })
}

/// A dump, its frames found: where each begins.
struct Dump {
    stored: Stored,
    starts: Vec<u64>,
    /// How many atoms each frame is of; 0 before the first is read.
    atoms: usize,
}

impl Source for Dump {
    fn count(&self) -> usize {
        self.starts.len()
    }

    fn read(&self, k: usize) -> Result<Frame, String> {
        let start = self.starts[k];
        let end = self
            .starts
            .get(k + 1)
            .copied()
            .unwrap_or(self.stored.size());
        let bytes = self.stored.at(start, (end - start) as usize)?;
        let frame = frame(&String::from_utf8_lossy(&bytes))?;
        match self.atoms == 0 || frame.positions.len() == self.atoms {
            true => Ok(frame),
            false => Err(format!(
                "frame {} is of {} atoms, and the first of {}",
                k + 1,
                frame.positions.len(),
                self.atoms
            )),
        }
    }
}

/// Where each frame of a dump begins. After two, each is looked for where the last ended, as far
/// on as it was long, give or take a sixteenth; where it is not there, by reading on.
fn starts(stored: &Stored) -> Result<Vec<u64>, String> {
    let size = stored.size();
    let opening = stored.at(0, size.min(MARK.len() as u64) as usize)?;
    let first = match opening == MARK {
        true => Some(0),
        false => next(stored, 0, size)?,
    };
    let mut at = first.ok_or("it has no frame: no line ITEM: TIMESTEP")?;
    let mut starts = vec![at];
    loop {
        let guessed = match starts.len() {
            1 => None,
            k => {
                let long = starts[k - 1] - starts[k - 2];
                let near = long / 16 + 4096;
                let from = (at + long).saturating_sub(near).max(at);
                next(stored, from, (at + long + near).min(size))?
            }
        };
        let found = match guessed {
            Some(found) => Some(found),
            None => next(stored, at, size)?,
        };
        match found {
            Some(found) => {
                starts.push(found);
                at = found;
            }
            None => return Ok(starts),
        }
    }
}

/// The first frame that begins after `from` and before `to`: where its line `ITEM: TIMESTEP` does.
fn next(stored: &Stored, from: u64, to: u64) -> Result<Option<u64>, String> {
    let mut at = from;
    while at < to {
        let end = (at + CHUNK + MARK.len() as u64).min(stored.size());
        let bytes = stored.at(at, (end - at) as usize)?;
        let mut k = 0;
        while let Some(line) = bytes[k..].iter().position(|&b| b == b'\n') {
            let begins = k + line + 1;
            if begins as u64 > CHUNK || at + begins as u64 >= to {
                break;
            }
            if bytes[begins..].starts_with(MARK) {
                return Ok(Some(at + begins as u64));
            }
            k = begins;
        }
        at += CHUNK;
    }
    Ok(None)
}

/// A frame of a dump, from its text.
fn frame(text: &str) -> Result<Frame, String> {
    let mut lines = text.lines();
    let mut step = None;
    let mut cell: Option<UnitCell> = None;
    let mut corner = [0.0; 3];
    let mut edges = [[0.0; 3]; 3];
    let mut atoms = None;
    let mut positions = Vec::new();
    while let Some(line) = lines.next() {
        let Some(item) = line.trim().strip_prefix("ITEM:") else {
            continue;
        };
        let item = item.trim();
        if item == "TIMESTEP" {
            step = Some(value(&mut lines, item)?.trim().to_string());
        } else if item == "NUMBER OF ATOMS" {
            let said = value(&mut lines, item)?.trim();
            let count = said.parse::<usize>();
            atoms = Some(count.map_err(|_| format!("{said} is no number of atoms"))?);
        } else if let Some(flags) = item.strip_prefix("BOX BOUNDS") {
            let flags: Vec<&str> = flags.split_whitespace().collect();
            // A box at right angles, a tilted one, or one of any edges (`abc origin`).
            let (tilted, general) = (flags.first() == Some(&"xy"), flags.first() == Some(&"abc"));
            let wanted = [2, 3, 4][usize::from(tilted) + 2 * usize::from(general)];
            let mut rows = [[0.0; 4]; 3];
            for row in &mut rows {
                let line = value(&mut lines, item)?;
                let numbers: Vec<f64> = line
                    .split_whitespace()
                    .filter_map(|w| w.parse().ok())
                    .collect();
                if numbers.len() < wanted {
                    return Err(format!("the box's line {line} wants {wanted} numbers"));
                }
                row[..wanted].copy_from_slice(&numbers[..wanted]);
            }
            let three = rows.map(|row| [row[0], row[1], row[2]]);
            (corner, edges) = match general {
                true => ([rows[0][3], rows[1][3], rows[2][3]], three),
                false => bounded(three, tilted),
            };
            // (a box an atom may leave is no simulation's box)
            let periodic = flags.iter().rev().take(3).all(|flag| *flag == "pp");
            cell = UnitCell::new(edges)
                .filter(|_| periodic)
                .map(|cell| UnitCell { corner, ..cell });
        } else if let Some(names) = item.strip_prefix("ATOMS") {
            let count = atoms.ok_or("its atoms come before how many there are")?;
            positions = atoms_of(&mut lines, names, count, corner, edges)?;
        }
    }
    if atoms.is_none() {
        return Err("it says not how many atoms there are".into());
    }
    Ok(Frame {
        comment: step.map_or_else(String::new, |step| format!("step {step}")),
        positions,
        cell,
        ..Frame::default()
    })
}

/// The line after an item's, which says it.
fn value<'a>(lines: &mut impl Iterator<Item = &'a str>, item: &str) -> Result<&'a str, String> {
    lines
        .next()
        .ok_or_else(|| format!("it ends after ITEM: {item}"))
}

/// The corner and edges of a box from a dump's lines of its bounds: of a box at right angles, each
/// axis's least and most; of a tilted one, those of the box that holds it, and a tilt.
fn bounded(rows: [[f64; 3]; 3], tilted: bool) -> ([f64; 3], [[f64; 3]; 3]) {
    let [xy, xz, yz] = match tilted {
        true => [rows[0][2], rows[1][2], rows[2][2]],
        false => [0.0; 3],
    };
    let x_low = rows[0][0]
        - [0.0, xy, xz, xy + xz]
            .into_iter()
            .fold(f64::INFINITY, f64::min);
    let x_high = rows[0][1]
        - [0.0, xy, xz, xy + xz]
            .into_iter()
            .fold(f64::NEG_INFINITY, f64::max);
    let y_low = rows[1][0] - yz.min(0.0);
    let y_high = rows[1][1] - yz.max(0.0);
    let (z_low, z_high) = (rows[2][0], rows[2][1]);
    (
        [x_low, y_low, z_low],
        [
            [x_high - x_low, 0.0, 0.0],
            [xy, y_high - y_low, 0.0],
            [xz, yz, z_high - z_low],
        ],
    )
}

/// Where `count` atoms are, from the lines after `ITEM: ATOMS` and its columns' `names`, in the
/// order of their numbers.
fn atoms_of<'a>(
    lines: &mut impl Iterator<Item = &'a str>,
    names: &str,
    count: usize,
    corner: [f64; 3],
    edges: [[f64; 3]; 3],
) -> Result<Vec<[f64; 3]>, String> {
    let names: Vec<&str> = names.split_whitespace().collect();
    let column = |name: &str| names.iter().position(|n| *n == name);
    let three = |x: &str, y: &str, z: &str| Some([column(x)?, column(y)?, column(z)?]);
    let (places, scaled) = match (three("x", "y", "z"), three("xu", "yu", "zu")) {
        (Some(places), _) | (None, Some(places)) => (places, false),
        (None, None) => {
            let scaled = three("xs", "ys", "zs").or_else(|| three("xsu", "ysu", "zsu"));
            (
                scaled.ok_or("its atoms' columns say not where they are")?,
                true,
            )
        }
    };
    let id = column("id");
    let mut atoms = Vec::with_capacity(count);
    for k in 0..count {
        let line = lines
            .next()
            .ok_or_else(|| format!("it ends at its atom {k}, of {count}"))?;
        let words: Vec<&str> = line.split_whitespace().collect();
        let number = |c: usize| {
            words
                .get(c)
                .and_then(|w| w.parse::<f64>().ok())
                .ok_or_else(|| format!("atom {}'s line has no number in column {}", k + 1, c + 1))
        };
        let mut p = [number(places[0])?, number(places[1])?, number(places[2])?];
        if scaled {
            let [a, b, c] = edges;
            p = std::array::from_fn(|i| corner[i] + p[0] * a[i] + p[1] * b[i] + p[2] * c[i]);
        }
        let n = match id {
            Some(c) => words
                .get(c)
                .and_then(|w| w.parse::<u64>().ok())
                .ok_or_else(|| format!("atom {}'s line has no number", k + 1))?,
            None => k as u64,
        };
        atoms.push((n, p));
    }
    atoms.sort_unstable_by_key(|atom| atom.0);
    Ok(atoms.into_iter().map(|(_, p)| p).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A water and a sodium, of the style `full`, its atoms out of order, as LAMMPS's examples are.
    const DATA: &str = "LAMMPS Description

       4  atoms
       2  bonds
       3  atom types
       1  bond types

  -5.0 15.0 xlo xhi
   0.0 20.0 ylo yhi
   0.0 20.0 zlo zhi

Masses

  1 15.9994 # OW
  2  1.008
  3 22.98977

Atoms # full

  2  1  2  0.417  10.957  10.0 10.0  0 0 0
  1  1  1 -0.834  10.0  10.0  10.0  0 0 0
  3  1  2  0.417   9.76 10.927 10.0  0 0 0
  4  2  3  1.0     2.0   2.0   2.0   0 0 0

Velocities

  1 0 0 0
  2 0 0 0
  3 0 0 0
  4 0 0 0

Bonds

  1 1 1 2
  2 1 1 3
";

    #[test]
    fn a_data_file_says_who_its_atoms_are_and_where() {
        let read = parse(DATA).expect("read");
        let symbols: Vec<&str> = read.elements.iter().map(|e| e.symbol()).collect();
        assert_eq!(symbols, ["O", "H", "H", "Na"]);
        let names: Vec<String> = read.labels.iter().map(ToString::to_string).collect();
        assert_eq!(
            names,
            ["OW 1", "2 1", "2 1", "3 2"],
            "a type's name or number, its molecule"
        );
        let first = read.frames.first();
        assert_eq!(first.positions[1], [10.957, 10.0, 10.0]);
        assert_eq!(read.charges, [-0.834, 0.417, 0.417, 1.0]);
        assert_eq!(read.bonds, [(0, 1), (0, 2)]);
        assert!(read.states_bonds);
        let cell = first.cell.expect("a box");
        assert_eq!(cell.corner, [-5.0, 0.0, 0.0]);
        assert_eq!(
            cell.edges,
            [[20.0, 0.0, 0.0], [0.0, 20.0, 0.0], [0.0, 0.0, 20.0]]
        );
    }

    #[test]
    fn a_data_file_s_style_is_its_columns_where_it_says_none() {
        let bare = DATA.replace("Atoms # full", "Atoms");
        assert_eq!(
            parse(&bare).expect("read").elements,
            parse(DATA).expect("read").elements
        );
        let atomic = "LAMMPS data file via write_data, version 22 Jul 2025, units = nano

2 atoms
1 atom types
0 1 xlo xhi
0 1 ylo yhi
0 1 zlo zhi
0.5 0 0 xy xz yz

Masses

1 63.546

Atoms # atomic

1 1 0.1 0.1 0.1
2 1 0.3 0.1 0.1
";
        let read = parse(atomic).expect("read");
        assert_eq!(read.elements, [Element::from_number(29).expect("Cu"); 2]);
        assert!(!read.states_bonds, "copper is bonded as distances say");
        // In nanometres, as its units say, and tilted.
        assert!((read.frames.first().positions[1][0] - 3.0).abs() < 1e-12);
        let edges = read.frames.first().cell.expect("a box").edges;
        assert_eq!(edges[1], [5.0, 10.0, 0.0]);
    }

    #[test]
    fn a_type_s_label_names_its_atoms_and_stands_for_its_number() {
        let labelled = DATA
            .replace(
                "Masses",
                "Atom Type Labels\n\n  1 OW\n  2 HW\n  3 Na+\n\nMasses",
            )
            .replace("  2  1  2  0.417", "  2  1  HW  0.417");
        let read = parse(&labelled).expect("read");
        let names: Vec<&str> = read.labels.iter().map(|l| l.name.as_str()).collect();
        assert_eq!(names, ["OW", "HW", "HW", "Na+"]);
        assert_eq!(read.elements[3].symbol(), "Na");
    }

    #[test]
    fn a_data_file_that_says_what_it_has_not_is_refused() {
        let refused = |text: &str| parse(text).expect_err("refused").to_string();
        assert!(refused(&DATA.replace("4  atoms", "5  atoms")).contains("header says 5"));
        assert!(refused(&DATA.replace("Atoms # full", "Atoms # ellipsoid")).contains("ellipsoid"));
        assert!(refused(&DATA.replace("  2 1 1 3", "  2 1 1 9")).contains("bond"));
        assert!(
            refused(&DATA.replace("  3  1  2  0.417", "  2  1  2  0.417")).contains("two atoms")
        );
        assert!(refused(&DATA.replace("10.957", "far")).contains("far"));
    }

    /// Two frames of three atoms, out of order, the second in a tilted box and its places scaled.
    const DUMP: &str = "ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
3
ITEM: BOX BOUNDS pp pp pp
0.0 10.0
0.0 10.0
0.0 10.0
ITEM: ATOMS id type x y z
3 1 3.0 3.0 3.0
1 1 1.0 1.0 1.0
2 1 2.0 2.0 2.0
ITEM: TIMESTEP
100
ITEM: NUMBER OF ATOMS
3
ITEM: BOX BOUNDS xy xz yz pp pp pp
0.0 12.0 2.0
0.0 10.0 0.0
0.0 10.0 0.0
ITEM: ATOMS id type xs ys zs
1 1 0.1 0.1 0.1
2 1 0.5 0.5 0.5
3 1 0.0 1.0 0.0
";

    #[test]
    fn a_dump_s_frames_are_found_and_their_atoms_put_in_order() {
        let run = open(Stored::held(DUMP.as_bytes().to_vec())).expect("opened");
        assert_eq!(run.atoms, 3);
        assert_eq!(run.frames.count(), 2);
        let first = run.frames.read(0).expect("frame 1");
        assert_eq!(first.positions, [[1.0; 3], [2.0; 3], [3.0; 3]]);
        assert_eq!(first.comment, "step 0");
        let second = run.frames.read(1).expect("frame 2");
        // The box that holds a box tilted 2 Å is 2 Å wider than it.
        let cell = second.cell.expect("a box");
        assert_eq!(
            cell.edges,
            [[10.0, 0.0, 0.0], [2.0, 10.0, 0.0], [0.0, 0.0, 10.0]]
        );
        assert_eq!(second.positions[1], [6.0, 5.0, 5.0]);
        assert_eq!(second.positions[2], [2.0, 10.0, 0.0]);
    }

    #[test]
    fn a_dump_s_frames_are_found_however_many_and_however_long() {
        // Frames of 10 to 2000 atoms, each found where the one before it says, or by reading on.
        let mut text = String::new();
        for (k, count) in [10, 10, 10, 2000, 2000, 10, 1, 1].into_iter().enumerate() {
            text += &format!(
                "ITEM: TIMESTEP\n{k}\nITEM: NUMBER OF ATOMS\n{count}\nITEM: BOX BOUNDS ff ff ff\n0 1\n0 1\n0 1\nITEM: ATOMS id xu yu zu\n"
            );
            for i in 0..count {
                text += &format!("{} {k} 0 0\n", i + 1);
            }
        }
        let stored = Stored::held(text.into_bytes());
        let found = starts(&stored).expect("its frames");
        assert_eq!(found.len(), 8);
        let dump = Dump {
            stored,
            starts: found,
            atoms: 0,
        };
        for k in 0..8 {
            let frame = dump.read(k).expect("a frame");
            assert_eq!(frame.positions[0][0], k as f64);
            assert!(frame.cell.is_none(), "a box of walls is no simulation's");
        }
        // Of as many atoms as the first, or refused.
        let dump = Dump { atoms: 10, ..dump };
        assert!(dump.read(3).expect_err("refused").contains("2000 atoms"));
    }

    #[test]
    fn a_dump_that_says_not_where_its_atoms_are_is_refused() {
        let refused = |text: &str| match open(Stored::held(text.as_bytes().to_vec())) {
            Ok(_) => panic!("opened"),
            Err(why) => why,
        };
        assert!(refused("not a dump\n").contains("TIMESTEP"));
        assert!(
            refused(&DUMP.replacen("id type x y z", "id type vx vy vz", 1)).contains("not where")
        );
        assert!(refused(&DUMP[..DUMP.find("2 1 2.0").expect("its third")]).contains("ends"));
    }
}
