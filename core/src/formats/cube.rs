//! Gaussian cube files: a molecule and an orbital, a density or a potential on a grid about it, or
//! several of them, as quantum chemistry programs write them.
//!
//! Lengths are in bohr, or, where the number of points along an axis is written below zero, in Å. A
//! number of atoms below zero says that a line of the orbitals' numbers follows them, whose values
//! are written together at each point.

use super::{error, ParseError, Stored};
use crate::map::{Grid, Kind, Map, Unit};
use crate::{Element, Trajectory};

/// A bohr, Å (CODATA 2018).
pub(crate) const BOHR: f64 = 0.529_177_210_903;
/// The most points a grid may have.
const MOST: usize = 1 << 30;

/// The most values a point may have, one for each orbital.
const MOST_ORBITALS: usize = 1 << 20;

/// What is before the numbers.
struct Head {
    title: String,
    elements: Vec<Element>,
    positions: Vec<[f64; 3]>,
    grid: Grid,
    /// What each of the values at a point is of, in the file's numbering; one with none for a file of
    /// one.
    orbitals: Vec<Option<i64>>,
}

/// Reads a file's molecule.
pub fn parse(text: &str) -> Result<Trajectory, ParseError> {
    let mut lines = Lines::of(text);
    let head = head(&mut lines)?;
    Ok(Trajectory::single(
        head.title,
        head.elements,
        head.positions,
    ))
}

/// Reads a file's numbers: a map for each orbital.
pub fn read(stored: Stored) -> Result<Vec<Map>, String> {
    let bytes = stored.at(0, stored.size() as usize)?;
    let text = std::str::from_utf8(&bytes).map_err(|_| "it is not text")?;
    maps(text).map_err(|e| e.to_string())
}

fn maps(text: &str) -> Result<Vec<Map>, ParseError> {
    let mut lines = Lines::of(text);
    let head = head(&mut lines)?;
    let several = head.orbitals.len();
    let [nx, ny, nz] = head.grid.size;
    let count = nx * ny * nz;
    // (no more than the text can hold, a number and a space each, before any is made: a grid's size
    // spoiled to a billion points asked for all the memory there is)
    let numbers = count.checked_mul(several).filter(|&n| n <= text.len() / 2);
    if numbers.is_none() {
        let why = format!(
            "it ends early: {nx} × {ny} × {nz} points × {several} are more numbers than it has"
        );
        return Err(error(lines.read, why));
    }
    let mut values = vec![vec![0.0f32; count]; several];
    let mut read = 0;
    'lines: while let Some((line, text)) = lines.next() {
        for word in text.split_ascii_whitespace() {
            let value: f32 =
                number(word).ok_or_else(|| error(line, format!("{word}: not a number")))? as f32;
            // The last axis is the fastest in the file, and the first here.
            let (of, i) = (read % several, read / several);
            let (z, y, x) = (i % nz, i / nz % ny, i / nz / ny);
            values[of][(z * ny + y) * nx + x] = value;
            read += 1;
            if read == count * several {
                break 'lines;
            }
        }
    }
    if read < count * several {
        let needed = count * several;
        let of = if several > 1 {
            format!(" × {several} orbitals")
        } else {
            String::new()
        };
        let why = format!(
            "it ends early: {nx} × {ny} × {nz} points{of} are {needed} numbers, and it has {read}"
        );
        return Err(error(lines.read, why));
    }
    let each = values.into_iter().zip(&head.orbitals);
    let maps = each.map(|(values, orbital)| {
        let map = Map::new(Kind::Electrons, head.grid, values, false);
        let mut map = map.map_err(|why| error(3, why))?;
        // Where the file does not say: a density is written a little below zero where it is none, and
        // an orbital but for the lowest has as much there as over it.
        let [low, high] = map.range();
        map.kind = match orbital {
            None if is_potential(&head.title) => Kind::Potential(Unit::Atomic),
            None if low >= -0.02 * high => Kind::Electrons,
            _ => Kind::Orbital,
        };
        if let Some(number) = orbital {
            map.name = format!("orbital {number}");
        }
        Ok(map)
    });
    maps.collect()
}

/// Whether `said` of a file's numbers, in its title or its name, is that they are an electrostatic
/// potential.
pub(super) fn is_potential(said: &str) -> bool {
    let said = said.to_lowercase();
    let mut words = said.split(|c: char| !c.is_alphanumeric());
    said.contains("electrostatic potential") || words.any(|word| word == "esp")
}

/// A file's lines, counted.
struct Lines<'a> {
    lines: std::str::Lines<'a>,
    /// How many were read.
    read: usize,
}

impl<'a> Lines<'a> {
    fn of(text: &'a str) -> Lines<'a> {
        Lines {
            lines: text.lines(),
            read: 0,
        }
    }

    fn next(&mut self) -> Option<(usize, &'a str)> {
        let line = self.lines.next()?;
        self.read += 1;
        Some((self.read, line))
    }

    /// The next line's numbers: as many as there are, `least` or more.
    fn numbers(&mut self, least: usize, what: &str) -> Result<(usize, Vec<f64>), ParseError> {
        let ended = || format!("the file ends before {what}");
        let (line, text) = self.next().ok_or_else(|| error(1, ended()))?;
        let numbers: Option<Vec<f64>> = text.split_ascii_whitespace().map(number).collect();
        match numbers {
            Some(numbers) if numbers.len() >= least => Ok((line, numbers)),
            _ => Err(error(
                line,
                format!(
                    "{what}: {least} numbers are expected, not `{}`",
                    text.trim()
                ),
            )),
        }
    }
}

/// A number, as Fortran may write it too: `1.5D-03`.
fn number(word: &str) -> Option<f64> {
    word.parse().ok().or_else(|| {
        let word = word.replace(['D', 'd'], "E");
        word.parse().ok()
    })
}

fn head(lines: &mut Lines) -> Result<Head, ParseError> {
    let titles = [lines.next(), lines.next()].into_iter().flatten();
    let titles: Vec<&str> = titles
        .map(|(_, t)| t.trim())
        .filter(|t| !t.is_empty())
        .collect();
    let (line, first) = lines.numbers(4, "the number of atoms and the origin")?;
    let whole = |v: f64, line: usize, what: &str| match v.fract() == 0.0 && v.abs() < 1e9 {
        true => Ok(v as i64),
        false => Err(error(line, format!("{what}: {v} is not a whole number"))),
    };
    let atoms = whole(first[0], line, "the number of atoms")?;
    let beside = match first.get(4) {
        Some(&v) => whole(v, line, "the values at each point")?.max(1) as usize,
        None => 1,
    };
    // (as many as the orbitals' numbers may be: a number spoiled to a billion asked for 16 GB)
    if beside > MOST_ORBITALS {
        return Err(error(
            line,
            format!("{beside} values at each point: there are at most {MOST_ORBITALS}"),
        ));
    }
    let mut size = [0; 3];
    let mut steps = [[0.0; 3]; 3];
    let mut unit = BOHR;
    for k in 0..3 {
        let (line, axis) = lines.numbers(4, "the points along an axis, and its step")?;
        let count = whole(axis[0], line, "the points along an axis")?;
        if count == 0 {
            return Err(error(line, "an axis with no points"));
        }
        if k == 0 && count < 0 {
            unit = 1.0;
        }
        size[k] = count.unsigned_abs() as usize;
        steps[k] = [axis[1], axis[2], axis[3]];
    }
    let points = size.iter().try_fold(1usize, |n, &k| n.checked_mul(k));
    if points.is_none_or(|n| n > MOST) {
        return Err(error(line + 1, "the grid has too many points"));
    }
    let in_angstrom = |v: [f64; 3]| v.map(|v| v * unit);
    let mut elements = Vec::new();
    let mut positions = Vec::new();
    for _ in 0..atoms.unsigned_abs() {
        let (line, atom) = lines.numbers(5, "an atom: its number, its charge and its place")?;
        let number = whole(atom[0], line, "an atom's number")?;
        // (0 is a place without a nucleus: a ghost atom's)
        let element = match u32::try_from(number) {
            Ok(0) => Some(Element::UNKNOWN),
            Ok(number) => Element::from_number(number),
            Err(_) => None,
        };
        elements
            .push(element.ok_or_else(|| error(line, format!("no element has number {number}")))?);
        positions.push(in_angstrom([atom[2], atom[3], atom[4]]));
    }
    let mut orbitals = vec![None; beside];
    if atoms < 0 {
        // How many, and their numbers, on as many lines as they need.
        let (line, first) = lines.numbers(1, "the orbitals' numbers")?;
        let count = whole(first[0], line, "how many orbitals there are")?
            .clamp(1, MOST_ORBITALS as i64) as usize;
        let mut numbers = first[1..].to_vec();
        while numbers.len() < count {
            numbers.extend(lines.numbers(1, "the orbitals' numbers")?.1);
        }
        orbitals = numbers[..count].iter().map(|&v| Some(v as i64)).collect();
    }
    Ok(Head {
        title: titles.join(" · "),
        elements,
        positions,
        grid: Grid {
            size,
            origin: in_angstrom([first[1], first[2], first[3]]),
            steps: steps.map(in_angstrom),
        },
        orbitals,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Hydrogen's molecule and the numbers of a grid of 2 × 3 × 4 points, `several` at each.
    fn file(atoms: i32, nx: i32, orbitals: &str, several: usize, count: usize) -> String {
        let head = format!(
            " H2\n made by hand\n{atoms:5} -1.0 -2.0 -3.0\n{nx:5} 2.0 0.0 0.0\n    3 0.0 2.0 0.0\n    4 0.0 0.0 2.0\n    1 1.0 0.0 0.0 0.7\n    1 1.0 0.0 0.0 -0.7\n{orbitals}"
        );
        let each = (0..count).map(|i| {
            let of = (i % several) as f64;
            let v = (i / several) as f64 - 10.0 * of;
            format!(" {v:.5E}{}", if i % 6 == 5 { "\n" } else { "" })
        });
        head + &each.collect::<String>()
    }

    #[test]
    fn a_molecule_and_its_density() {
        let text = file(2, 2, "", 1, 24);
        let t = parse(&text).expect("a molecule");
        assert_eq!(t.elements, [Element::H; 2]);
        let first = t.frames.first();
        assert!((first.positions[0][2] - 0.7 * BOHR).abs() < 1e-12);
        assert_eq!(first.comment, "H2 · made by hand");
        let [map] = &maps(&text).expect("a map")[..] else {
            panic!("one map");
        };
        assert_eq!((map.kind, map.name.as_str()), (Kind::Electrons, ""));
        assert_eq!(map.grid().size, [2, 3, 4]);
        // The last axis is the fastest: at [1, 2, 3] is the last number, at [0, 1, 2] the seventh.
        let at = |at: [f64; 3]| {
            let p = [-1.0, -2.0, -3.0];
            map.at(std::array::from_fn(|k| {
                (p[k] + 2.0 * at[k]) * BOHR * (1.0 - 1e-12)
            }))
        };
        assert!((at([1.0, 2.0, 3.0]).expect("inside") - 23.0).abs() < 1e-4);
        assert!((at([0.0, 1.0, 2.0]).expect("inside") - 6.0).abs() < 1e-4);
    }

    #[test]
    fn a_potential_is_known_by_what_the_file_says() {
        for said in [
            "Electrostatic potential from Total SCF Density",
            "Property: ESP [Eh/e]",
            "ch3cl-esp",
        ] {
            assert!(is_potential(said), "{said}");
        }
        for said in [
            "Electron density from Total SCF Density",
            "especially",
            "homo",
        ] {
            assert!(!is_potential(said), "{said}");
        }
        let text = file(2, 2, "", 1, 24);
        let (_, rest) = text.split_once('\n').expect("two lines of titles");
        let text = format!("Molecular electrostatic potential in real space\n{rest}");
        let maps = maps(&text).expect("a potential");
        assert_eq!(maps[0].kind, Kind::Potential(Unit::Atomic));
    }

    #[test]
    fn several_orbitals_and_lengths_in_angstrom() {
        let text = file(-2, -2, "    2   14\n   15\n", 2, 48);
        let t = parse(&text).expect("a molecule");
        assert!((t.frames.first().positions[0][2] - 0.7).abs() < 1e-12);
        let maps = maps(&text).expect("maps");
        let names: Vec<&str> = maps.iter().map(|m| m.name.as_str()).collect();
        assert_eq!(names, ["orbital 14", "orbital 15"]);
        assert_eq!(
            [maps[0].range(), maps[1].range()],
            [[0.0, 23.0], [-10.0, 13.0]]
        );
        assert_eq!([maps[0].kind, maps[1].kind], [Kind::Orbital; 2]);
        assert_eq!(maps[0].grid().steps[1], [0.0, 2.0, 0.0]);
    }

    #[test]
    fn what_is_wrong_is_said_with_its_line() {
        let said = |text: &str| {
            let refused = maps(text).expect_err("it is refused");
            (refused.line, refused.message)
        };
        let (line, why) = said(&file(2, 2, "", 1, 20));
        assert!(
            line == 12 && why.contains("24 numbers, and it has 20"),
            "{line} {why}"
        );
        let bad = file(2, 2, "", 1, 24).replace(" 7.00000E0", " seven");
        assert_eq!(said(&bad), (10, "seven: not a number".into()));
        let (line, why) = said("a\nb\n  2 0.0 0.0\n");
        assert!(line == 3 && why.contains("4 numbers"), "{why}");
        assert!(said("a\nb\n").1.contains("ends before"));
        let unknown =
            file(2, 2, "", 1, 24).replace("    1 1.0 0.0 0.0 0.7", "  200 1.0 0.0 0.0 0.7");
        assert!(said(&unknown).1.contains("no element has number 200"));
        // Numbers spoiled to billions, which once asked for all the memory there is.
        let (line, why) =
            said(&file(2, 2, "", 1, 24).replace("-1.0 -2.0 -3.0\n", "-1.0 -2.0 -3.0 999999999\n"));
        assert!(
            line == 3 && why.contains("999999999 values at each point"),
            "{line} {why}"
        );
        let (line, why) = said(&file(2, 99999, "", 1, 24));
        assert!(
            line == 8 && why.contains("99999 × 3 × 4 points × 1 are more numbers than it has"),
            "{line} {why}"
        );
    }
}
