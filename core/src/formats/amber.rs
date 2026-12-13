//! Amber's coordinates: where the atoms are, in ångström, and nothing of who they are, which its
//! topology says ([`super::prmtop`]).
//!
//! A run's trajectory is NetCDF (`.nc`), as sander and pmemd write it and others after them (cpptraj,
//! OpenMM, MDTraj): each record a frame, its positions, and its time and box if the run has them. A
//! restart is one frame: NetCDF too, as Amber writes it now, or text, as tleap writes it and Amber
//! did — a title, how many atoms there are and the time, then six numbers to a line, twelve columns
//! each: the positions, the velocities if there are any, and the box if there is one. Which it is,
//! the file's first bytes say, whatever its name.

use super::netcdf::{self, NetCdf, Variable};
use super::stored::Stored;
use super::Run;
use crate::frames::Source;
use crate::{Frame, UnitCell};

/// The frames of `stored`.
pub(super) fn open(stored: Stored) -> Result<Run, String> {
    let opening = stored.at(0, stored.size().min(4) as usize)?;
    if netcdf::is_netcdf(&opening) || opening.starts_with(b"\x89HDF") {
        return of_netcdf(netcdf::open(stored)?);
    }
    let bytes = stored.at(
        0,
        usize::try_from(stored.size()).map_err(|_| "it is too large")?,
    )?;
    let (atoms, frame) = restart(&String::from_utf8_lossy(&bytes))?;
    Ok(Run {
        atoms,
        frames: Box::new(Held(frame)),
    })
}

/// A restart's one frame.
struct Held(Frame);

impl Source for Held {
    fn count(&self) -> usize {
        1
    }

    fn read(&self, _: usize) -> Result<Frame, String> {
        Ok(self.0.clone())
    }
}

/// The frames of a NetCDF file of Amber's convention, as a trajectory has them, or a restart.
struct Trajectory {
    file: NetCdf,
    count: usize,
    /// What the positions are multiplied by to be in ångström.
    scale: f64,
}

fn of_netcdf(file: NetCdf) -> Result<Run, String> {
    let coordinates =
        file.variable("coordinates")
            .ok_or_else(|| match file.text("Conventions") {
                Some(said) if said.contains("AMBER") => "it has no coordinates".to_string(),
                _ => {
                    "it is NetCDF, and not of Amber's convention: it has no coordinates".to_string()
                }
            })?;
    let atoms = match coordinates.shape() {
        [atoms, 3] if *atoms > 0 => usize::try_from(*atoms).map_err(|_| "it is too large")?,
        shape => {
            return Err(format!(
                "its coordinates are {shape:?} numbers, and not three to each of some atoms"
            ))
        }
    };
    let factor = coordinates
        .numbers("scale_factor")
        .and_then(|n| n.first().copied())
        .unwrap_or(1.0);
    let unit = match coordinates.text("units").map(str::trim) {
        None | Some("angstrom" | "angstroms" | "Angstrom" | "Angstroms" | "ångström") => 1.0,
        Some("nanometer" | "nanometers" | "nm") => 10.0,
        Some(other) => {
            return Err(format!(
                "its coordinates are in {other}, and not in ångström"
            ))
        }
    };
    let count = match coordinates.is_recorded {
        true => file.records,
        false => 1,
    };
    if count == 0 {
        return Err("it has no frame".into());
    }
    Ok(Run {
        atoms,
        frames: Box::new(Trajectory {
            file,
            count,
            scale: factor * unit,
        }),
    })
}

impl Source for Trajectory {
    fn count(&self) -> usize {
        self.count
    }

    fn read(&self, k: usize) -> Result<Frame, String> {
        self.frame(k).map_err(|e| match self.count {
            1 => e,
            _ => format!("frame {}: {e}", k + 1),
        })
    }
}

impl Trajectory {
    fn frame(&self, k: usize) -> Result<Frame, String> {
        let file = &self.file;
        let coordinates = file.variable("coordinates").expect("it was found");
        let numbers = file.read(coordinates, k)?;
        let positions = numbers
            .as_chunks::<3>()
            .0
            .iter()
            .map(|p| p.map(|v| v * self.scale))
            .collect();
        let read = |name: &str| -> Result<Option<Vec<f64>>, String> {
            let Some(variable) = file.variable(name) else {
                return Ok(None);
            };
            // (a run's box or time is in each record; a restart's once)
            match variable.is_recorded || !coordinates.is_recorded {
                true => file.read(variable, k).map(Some),
                false => Ok(None),
            }
        };
        let time = read("time")?
            .and_then(|t| t.first().copied())
            .filter(|t| t.is_finite());
        let cell = match (read("cell_lengths")?, read("cell_angles")?) {
            (Some(sides), Some(angles)) => cell(
                &sides,
                &angles,
                file.variable("cell_lengths").expect("read"),
            ),
            _ => None,
        };
        Ok(Frame {
            comment: file
                .text("title")
                .map_or_else(String::new, |t| t.trim().to_string()),
            positions,
            time,
            cell,
            ..Frame::default()
        })
    }
}

/// The box of these sides and angles, in degrees; none where they are not three of each, or are 0,
/// as some write them for a run without one.
fn cell(sides: &[f64], angles: &[f64], of_sides: &Variable) -> Option<UnitCell> {
    let factor = of_sides
        .numbers("scale_factor")
        .and_then(|n| n.first().copied())
        .unwrap_or(1.0);
    let ([a, b, c], [alpha, beta, gamma]) = (
        <[f64; 3]>::try_from(sides).ok()?,
        <[f64; 3]>::try_from(angles).ok()?,
    );
    UnitCell::of_sides([a, b, c].map(|side| side * factor), [alpha, beta, gamma])
}

/// The width of a number's columns in a restart of text.
const WIDTH: usize = 12;

/// How many atoms a restart of text is of, and its frame.
fn restart(text: &str) -> Result<(usize, Frame), String> {
    let lines: Vec<&str> = text.lines().collect();
    let at = |n: usize, why: String| format!("line {n}: {why}");
    let title = lines.first().ok_or("it is empty")?;
    let counted = lines
        .get(1)
        .ok_or_else(|| at(2, "the file ends before the number of atoms".into()))?;
    let mut words = counted.split_whitespace();
    let first = words.next().unwrap_or("");
    let atoms: usize = first
        .parse()
        .ok()
        .filter(|&n| n > 0)
        .ok_or_else(|| at(2, format!("`{first}` is not the number of atoms")))?;
    let time = match words.next() {
        Some(word) => Some(
            word.parse::<f64>()
                .map_err(|_| at(2, format!("`{word}` is not the time")))?,
        ),
        None => None,
    };
    // The lines of positions, then of velocities or the box, or both, or neither.
    let rows = (3 * atoms).div_ceil(6);
    let body: Vec<(usize, &str)> = lines
        .iter()
        .enumerate()
        .skip(2)
        .map(|(i, l)| (i + 1, *l))
        .collect();
    let body = &body[..body
        .iter()
        .rposition(|(_, l)| !l.trim().is_empty())
        .map_or(0, |k| k + 1)];
    if body.len() < rows {
        return Err(at(
            3 + body.len(),
            format!("the file ends before the positions of all {atoms} atoms"),
        ));
    }
    let numbers = |lines: &[(usize, &str)], count: usize| -> Result<Vec<f64>, String> {
        let mut read = Vec::with_capacity(count);
        for &(n, line) in lines {
            let fields = line.len().div_ceil(WIDTH).min(6);
            for k in 0..fields {
                let field = line
                    .get(k * WIDTH..((k + 1) * WIDTH).min(line.len()))
                    .unwrap_or("")
                    .trim();
                if field.is_empty() || read.len() == count {
                    continue;
                }
                let value = field.parse::<f64>().ok().filter(|v| v.is_finite());
                read.push(value.ok_or_else(|| at(n, format!("`{field}` is not a number")))?);
            }
        }
        match read.len() == count {
            true => Ok(read),
            false => Err(at(
                lines.last().map_or(3, |(n, _)| *n),
                format!("{} numbers where there are {count}", read.len()),
            )),
        }
    };
    let positions = numbers(&body[..rows], 3 * atoms)?;
    let positions = positions.as_chunks::<3>().0.to_vec();
    let rest = &body[rows..];
    let boxed = match rest.len() {
        0 => None,
        n if n == 1 || n == rows + 1 => Some(&rest[n - 1..]),
        // (velocities alone)
        n if n == rows => None,
        _ => {
            return Err(at(
                rest[0].0,
                format!(
                    "{} lines after the positions: neither velocities nor a box",
                    rest.len()
                ),
            ))
        }
    };
    let cell = match boxed {
        Some(line) => {
            let six = numbers(line, 6)?;
            let cell = UnitCell::of_sides([six[0], six[1], six[2]], [six[3], six[4], six[5]]);
            Some(cell.ok_or_else(|| at(line[0].0, "a box of no volume".into()))?)
        }
        None => None,
    };
    Ok((
        atoms,
        Frame {
            comment: title.trim().to_string(),
            positions,
            time,
            cell,
            ..Frame::default()
        },
    ))
}

#[cfg(test)]
mod tests {
    use super::super::netcdf::tests::Written;
    use super::*;

    fn opened(bytes: Vec<u8>) -> Result<Run, String> {
        open(Stored::held(bytes))
    }

    const TWO: &str = "\
two atoms, written by hand
    2  0.1000000E+01
   1.0000000   2.0000000   3.0000000-123.4567890   5.0000000   6.0000000
";

    #[test]
    fn a_restart_of_text() {
        let run = opened(TWO.into()).expect("it reads");
        assert_eq!((run.atoms, run.frames.count()), (2, 1));
        let frame = run.frames.read(0).expect("its frame");
        assert_eq!(frame.positions, [[1.0, 2.0, 3.0], [-123.456789, 5.0, 6.0]]);
        assert_eq!(frame.time, Some(1.0));
        assert_eq!(frame.comment, "two atoms, written by hand");
        assert!(frame.cell.is_none());
        // Of three atoms, two lines each: with velocities and a box, with velocities alone, with a box.
        let three =
            TWO.replace("    2  0.1", "    3  0.1") + "   7.0000000   8.0000000   9.0000000\n";
        let velocities = "   0.1000000   0.2000000   0.3000000   0.4000000   0.5000000   0.6000000\n   0.7000000   0.8000000   0.9000000\n";
        let boxed = "  30.0000000  30.0000000  30.0000000  90.0000000  90.0000000  90.0000000\n";
        for (rest, has_box) in [
            (format!("{velocities}{boxed}"), true),
            (format!("{velocities}\n\n"), false),
            (boxed.into(), true),
        ] {
            let frame = opened(format!("{three}{rest}").into_bytes())
                .expect("it reads")
                .frames
                .read(0)
                .expect("its frame");
            assert_eq!(frame.positions[2], [7.0, 8.0, 9.0]);
            assert_eq!(
                frame.cell.map(|cell| cell.edges[0]),
                has_box.then_some([30.0, 0.0, 0.0])
            );
        }
    }

    #[test]
    fn what_is_wrong_in_a_restart_is_said_with_its_line() {
        let refused = |text: String| opened(text.into_bytes()).err().expect("refused");
        assert_eq!(
            refused(TWO.replace("    2  0.1", "  two  0.1")),
            "line 2: `two` is not the number of atoms"
        );
        assert_eq!(
            refused(TWO.replace("5.0000000", "5.00x0000")),
            "line 3: `5.00x0000` is not a number"
        );
        assert_eq!(
            refused(TWO.replace("    2  0.1", "    3  0.1") + "   7.0000000   8.0000000\n"),
            "line 4: 8 numbers where there are 9"
        );
        assert_eq!(
            refused(TWO.replace("    2  0.1", "   20  0.1")),
            "line 4: the file ends before the positions of all 20 atoms"
        );
        assert_eq!(
            refused(format!("{TWO}1\n2\n3\n")),
            "line 4: 3 lines after the positions: neither velocities nor a box"
        );
        assert_eq!(
            refused("title\n".into()),
            "line 2: the file ends before the number of atoms"
        );
    }

    /// Two frames of two atoms, with times and a box, as sander writes them.
    fn run(long: bool, units: &'static str) -> Written {
        Written::new(long, 2)
            .dimension("frame", 0)
            .dimension("spatial", 3)
            .dimension("atom", 2)
            .dimension("cell_spatial", 3)
            .dimension("cell_angular", 3)
            .word("Conventions", "AMBER")
            .word("title", " a test ")
            .variable("time", &[0], &[("units", "picosecond")], 5, vec![0.5, 1.0])
            .variable(
                "coordinates",
                &[0, 2, 1],
                &[("units", units)],
                5,
                (0..12).map(f64::from).collect(),
            )
            .variable(
                "cell_lengths",
                &[0, 3],
                &[],
                6,
                vec![30.0, 30.0, 30.0, 31.0, 31.0, 31.0],
            )
            .variable("cell_angles", &[0, 4], &[], 6, vec![109.4712190; 6])
            .variable("velocities", &[0, 2, 1], &[], 5, vec![7.0; 12])
    }

    #[test]
    fn a_run_in_netcdf() {
        for (long, units, scale) in [(true, "angstrom", 1.0), (false, "nanometer", 10.0)] {
            let run = opened(run(long, units).bytes()).expect("it reads");
            assert_eq!((run.atoms, run.frames.count()), (2, 2));
            let second = run.frames.read(1).expect("frame 2");
            assert_eq!(
                second.positions,
                [[6.0, 7.0, 8.0], [9.0, 10.0, 11.0]].map(|p| p.map(|v| v * scale))
            );
            assert_eq!(second.time, Some(1.0));
            assert_eq!(second.comment, "a test");
            let cell = second.cell.expect("a box");
            let length = |v: [f64; 3]| v.iter().map(|x| x * x).sum::<f64>().sqrt();
            assert!(cell
                .edges
                .iter()
                .all(|&edge| (length(edge) - 31.0).abs() < 1e-9));
        }
        let wrong = opened(run(true, "furlongs").bytes())
            .err()
            .expect("refused");
        assert_eq!(
            wrong,
            "its coordinates are in furlongs, and not in ångström"
        );
    }

    #[test]
    fn a_restart_in_netcdf() {
        let restart = Written::new(true, 0)
            .dimension("spatial", 3)
            .dimension("atom", 1)
            .word("Conventions", "AMBERRESTART")
            .variable("time", &[], &[], 6, vec![2.5])
            .variable("coordinates", &[1, 0], &[], 6, vec![1.5, 2.5, 3.5]);
        let run = opened(restart.bytes()).expect("it reads");
        assert_eq!((run.atoms, run.frames.count()), (1, 1));
        let frame = run.frames.read(0).expect("its frame");
        assert_eq!(
            (frame.positions[0], frame.time),
            ([1.5, 2.5, 3.5], Some(2.5))
        );
        let other = Written::new(true, 0)
            .dimension("x", 3)
            .word("Conventions", "CF-1.8")
            .variable("x", &[0], &[], 6, vec![0.0; 3]);
        assert_eq!(
            opened(other.bytes()).err().expect("refused"),
            "it is NetCDF, and not of Amber's convention: it has no coordinates"
        );
    }
}
