//! The XYZ format: one frame is an atom count, a comment line, then one line per atom —
//! `symbol x y z`, Cartesian coordinates in ångström. A trajectory is frames written one after
//! another. Almost every program can write it (ORCA, xtb, CP2K, ASE, LAMMPS and GROMACS through
//! their converters), which is why it comes first.
//!
//! Read leniently where writers differ and strictly where a mistake would be drawn as if it were
//! data: columns after `z` are ignored (extended XYZ's forces, velocities, charges), blank lines
//! between frames are skipped, Fortran's `1.0D-03` is read as `1.0E-03`; but a short frame, a
//! coordinate that is not a number, or a frame whose atoms differ from the first frame's is an
//! error, with its line number.
//!
//! An extended XYZ's comment gives the box, `Lattice="ax ay az bx by bz cx cy cz"`, which is read.

use super::{error, ParseError};
use crate::frames::Frames;
use crate::vibrations::Vibration;
use crate::{Element, Frame, Trajectory, UnitCell};

/// The fewest bytes an atom's line can have: `H 0 0 0` and its end.
const SHORTEST: usize = 8;

fn coordinate(token: &str, line: usize) -> Result<f64, ParseError> {
    let value: f64 = token
        .replace(['D', 'd'], "E")
        .parse()
        .map_err(|_| error(line, format!("`{token}` is not a number")))?;
    if !value.is_finite() {
        return Err(error(line, format!("`{token}` is not a finite coordinate")));
    }
    Ok(value)
}

/// The wavenumber of the vibration a `comment` is of, cm⁻¹, as ASE writes it for Jmol: `Mode #6, f = 1595.2
/// cm^-1.`, with an `i` after the number of an imaginary one, which is under zero here.
fn of_mode(comment: &str) -> Option<f64> {
    let rest = comment.trim().strip_prefix("Mode #")?;
    let (_, said) = rest.split_once("f =")?;
    let number = said.split_whitespace().next()?;
    match number.strip_suffix('i') {
        Some(imaginary) => imaginary.parse::<f64>().ok().map(|value| -value),
        None => number.parse::<f64>().ok(),
    }
    .filter(|value| value.is_finite())
}

/// The box that an extended XYZ's `comment` gives, if it gives one.
fn lattice(comment: &str) -> Option<UnitCell> {
    const KEY: &str = "lattice=\"";
    let from = comment.to_ascii_lowercase().find(KEY)? + KEY.len();
    let numbers = comment.get(from..)?.split('"').next()?.split_whitespace();
    let nine: Vec<f64> = numbers.map(str::parse).collect::<Result<_, _>>().ok()?;
    let [ax, ay, az, bx, by, bz, cx, cy, cz] = nine[..] else {
        return None;
    };
    UnitCell::new([[ax, ay, az], [bx, by, bz], [cx, cy, cz]])
}

/// Reads an XYZ file — one frame or a trajectory of them.
pub fn parse(text: &str) -> Result<Trajectory, ParseError> {
    let mut lines = text.lines().enumerate().map(|(i, l)| (i + 1, l)).peekable();
    let mut elements: Vec<Element> = Vec::new();
    let mut frames = Vec::new();
    let mut vibrations: Vec<Vibration> = Vec::new();

    loop {
        while lines.peek().is_some_and(|(_, l)| l.trim().is_empty()) {
            lines.next();
        }
        let Some((count_line, count_text)) = lines.next() else {
            break;
        };
        let count: usize = count_text.trim().parse().map_err(|_| {
            error(
                count_line,
                format!(
                    "expected the atom count of frame {}, found `{}`",
                    frames.len() + 1,
                    count_text.trim()
                ),
            )
        })?;
        if count == 0 {
            return Err(error(count_line, "a frame of 0 atoms"));
        }
        let Some((_, comment)) = lines.next() else {
            return Err(error(
                count_line + 1,
                "the file ends before the comment line",
            ));
        };

        let first = frames.is_empty();
        if !first && count != elements.len() {
            return Err(error(
                count_line,
                format!(
                    "frame {} has {count} atoms, the first frame {}",
                    frames.len() + 1,
                    elements.len()
                ),
            ));
        }
        // (as many as the rest of the file can hold: a count spoiled to billions asked for all the
        // memory there is, and the program was ended)
        let mut positions = Vec::with_capacity(count.min(text.len() / SHORTEST));
        let mut going: Vec<[f64; 3]> = Vec::new();
        for k in 0..count {
            let Some((n, atom)) = lines.next() else {
                return Err(error(
                    count_line + 2 + k,
                    format!("the file ends after {k} of the frame's {count} atoms"),
                ));
            };
            let mut tokens = atom.split_whitespace();
            let symbol = tokens.next().unwrap_or("");
            let element = Element::parse(symbol)
                .ok_or_else(|| error(n, format!("`{symbol}` is not an element")))?;
            let mut xyz = [0.0; 3];
            for (axis, value) in ["x", "y", "z"].iter().zip(xyz.iter_mut()) {
                let token = tokens
                    .next()
                    .ok_or_else(|| error(n, format!("no {axis} coordinate")))?;
                *value = coordinate(token, n)?;
            }
            // Which way it goes in a vibration, where the line has three numbers more.
            let more: Vec<f64> = tokens.take(3).filter_map(|t| t.parse().ok()).collect();
            if let [dx, dy, dz] = more[..] {
                going.push([dx, dy, dz]);
            }
            if first {
                elements.push(element);
            } else if elements[k] != element {
                return Err(error(
                    n,
                    format!(
                        "atom {} is {} here and {} in the first frame",
                        k + 1,
                        element.symbol(),
                        elements[k].symbol()
                    ),
                ));
            }
            positions.push(xyz);
        }
        if let Some(wavenumber) = of_mode(comment).filter(|_| going.len() == count) {
            vibrations.push(Vibration {
                wavenumber,
                intensity: None,
                ways: going,
            });
        }
        frames.push(Frame {
            comment: comment.trim().to_string(),
            positions,
            cell: lattice(comment),
            ..Frame::default()
        });
    }

    if frames.is_empty() {
        return Err(error(1, "no frames: the file is empty"));
    }
    // Vibrations as ASE and Jmol write them, a frame for each with the atoms where they are and which way
    // each goes: one frame, and its modes.
    if vibrations.len() == frames.len() {
        frames.truncate(1);
        frames[0].comment = String::new();
        return Ok(Trajectory {
            frames: Frames::held(frames),
            vibrations,
            ..Trajectory::single("", elements, Vec::new())
        });
    }
    Ok(Trajectory {
        frames: Frames::held(frames),
        ..Trajectory::single("", elements, Vec::new())
    })
}

/// Writes a trajectory as XYZ, ten decimals: [`parse`] reads it back to within 1e-10 Å.
pub fn write(trajectory: &Trajectory) -> String {
    let mut out = String::new();
    for k in 0..trajectory.frames.count() {
        let frame = trajectory.frames.at(k);
        out.push_str(&format!(
            "{}\n{}\n",
            trajectory.elements.len(),
            frame.comment
        ));
        for (element, p) in trajectory.elements.iter().zip(&frame.positions) {
            out.push_str(&format!(
                "{:<2} {:.10} {:.10} {:.10}\n",
                element.symbol(),
                p[0],
                p[1],
                p[2]
            ));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    const WATER: &str = "3\nwater, r(OH) 0.9572\nO 0 0 0\nH 0.7570 0.5859 0\nH -0.7570 0.5859 0\n";

    #[test]
    fn one_frame() {
        let t = parse(WATER).unwrap();
        assert_eq!(t.elements, [Element::O, Element::H, Element::H]);
        assert_eq!(t.frames.count(), 1);
        assert_eq!(t.frames.at(0).comment, "water, r(OH) 0.9572");
        assert_eq!(t.frames.at(0).positions[1], [0.7570, 0.5859, 0.0]);
    }

    #[test]
    fn an_extended_one_gives_its_box() {
        let of = |comment: &str| {
            let t = parse(&format!("1\n{comment}\nO 0 0 0\n")).expect("it reads");
            t.frames.first().cell.map(|cell| cell.edges)
        };
        let slanted = [[5.44, 0.0, 0.0], [0.0, 6.0, 0.5], [1.0, 0.0, 7.0]];
        let comment = r#"Lattice="5.44 0.0 0.0 0.0 6.0 0.5 1.0 0.0 7.0" Properties=species:S:1"#;
        assert_eq!(of(comment), Some(slanted));
        assert_eq!(of(&comment.replace('L', "l")), Some(slanted));
        assert_eq!(of(r#"Lattice="5.44 0.0 0.0""#), None);
        assert_eq!(of("İ, a word before it: lattice=\""), None);
    }

    #[test]
    fn a_trajectory_with_blank_lines_extra_columns_and_fortran_exponents() {
        let text =
            "2\nstep 0\nC 0 0 0 0.1 0.2 0.3\nO 1.128 0 0\n\n2\nstep 1\nC 0 0 0\nO 1.2D+00 0 0\n\n";
        let t = parse(text).unwrap();
        assert_eq!(t.frames.count(), 2);
        assert_eq!(t.frames.at(1).comment, "step 1");
        assert_eq!(t.frames.at(1).positions[1][0], 1.2);
    }

    #[test]
    fn a_mistake_is_refused_with_its_line() {
        let cases: [(&str, usize, &str); 9] = [
            ("", 1, "empty"),
            ("x\n", 1, "atom count"),
            // (a spoiled count once asked for 103 GB, and the program was ended)
            (
                "4294967297\nc\nH 0 0 0\n",
                4,
                "after 1 of the frame's 4294967297",
            ),
            ("0\n\n", 1, "0 atoms"),
            ("2\nc\nH 0 0 0\n", 4, "after 1 of"),
            ("1\nc\nQ 0 0 0\n", 3, "`Q` is not an element"),
            ("1\nc\nH 0 0\n", 3, "no z"),
            ("1\nc\nH 0 nan 0\n", 3, "not a finite"),
            ("1\nc\nH 0 0 0\n1\nc\nO 0 0 0\n", 6, "is O here and H"),
        ];
        for (text, line, words) in cases {
            let e = parse(text).expect_err(text);
            assert_eq!(e.line, line, "{text:?}: {e}");
            assert!(e.message.contains(words), "{text:?}: {e}");
        }
        let e = parse("1\nc\nH 0 0 0\n2\nc\nH 0 0 0\nH 1 0 0\n").unwrap_err();
        assert_eq!(
            (e.line, e.message.contains("first frame 1")),
            (4, true),
            "{e}"
        );
    }

    #[test]
    fn what_is_written_reads_back() {
        let t = parse(WATER).unwrap();
        assert_eq!(parse(&write(&t)).unwrap(), t);
    }

    #[test]
    fn modes_as_ase_and_jmol_write_them_are_one_frame_and_its_vibrations() {
        let modes = "3\nMode #0, f = 1595.2 cm^-1.\nO 0 0 0 0 0.07 0\nH 0.76 0.59 0 -0.4 -0.56 0\nH -0.76 0.59 0 0.4 -0.56 0\n\
                     3\nMode #1, f = 432.0i cm^-1.\nO 0 0 0 0 0.05 0\nH 0.76 0.59 0 0.58 -0.4 0\nH -0.76 0.59 0 -0.58 -0.4 0\n";
        let t = parse(modes).expect("it reads");
        assert_eq!((t.frames.count(), t.vibrations.len()), (1, 2));
        assert_eq!(t.vibrations[0].wavenumber, 1595.2);
        assert_eq!(t.vibrations[1].wavenumber, -432.0);
        assert_eq!(t.vibrations[0].ways[1], [-0.4, -0.56, 0.0]);
        // Frames with more columns that are no modes, and modes of which one has none: frames as ever.
        let forces = modes.replace("Mode #", "step ");
        assert_eq!(
            parse(&forces).map(|t| (t.frames.count(), t.vibrations.len())),
            Ok((2, 0))
        );
        let half = modes.replacen(" 0 0.07 0\n", "\n", 1);
        assert_eq!(
            parse(&half).map(|t| (t.frames.count(), t.vibrations.len())),
            Ok((2, 0))
        );
    }
}
