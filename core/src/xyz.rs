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

use std::fmt;

use crate::{Element, Frame, Trajectory};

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

fn error(line: usize, message: impl Into<String>) -> ParseError {
    ParseError {
        line,
        message: message.into(),
    }
}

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

/// Reads an XYZ file — one frame or a trajectory of them.
pub fn parse(text: &str) -> Result<Trajectory, ParseError> {
    let mut lines = text.lines().enumerate().map(|(i, l)| (i + 1, l)).peekable();
    let mut elements: Vec<Element> = Vec::new();
    let mut frames = Vec::new();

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
        let mut positions = Vec::with_capacity(count);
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
        frames.push(Frame {
            comment: comment.trim().to_string(),
            positions,
        });
    }

    if frames.is_empty() {
        return Err(error(1, "no frames: the file is empty"));
    }
    Ok(Trajectory { elements, frames })
}

/// Writes a trajectory as XYZ, ten decimals: [`parse`] reads it back to within 1e-10 Å.
pub fn write(trajectory: &Trajectory) -> String {
    let mut out = String::new();
    for frame in &trajectory.frames {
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
        assert_eq!(t.frames.len(), 1);
        assert_eq!(t.frames[0].comment, "water, r(OH) 0.9572");
        assert_eq!(t.frames[0].positions[1], [0.7570, 0.5859, 0.0]);
    }

    #[test]
    fn a_trajectory_with_blank_lines_extra_columns_and_fortran_exponents() {
        let text =
            "2\nstep 0\nC 0 0 0 0.1 0.2 0.3\nO 1.128 0 0\n\n2\nstep 1\nC 0 0 0\nO 1.2D+00 0 0\n\n";
        let t = parse(text).unwrap();
        assert_eq!(t.frames.len(), 2);
        assert_eq!(t.frames[1].comment, "step 1");
        assert_eq!(t.frames[1].positions[1][0], 1.2);
    }

    #[test]
    fn a_mistake_is_refused_with_its_line() {
        let cases: [(&str, usize, &str); 8] = [
            ("", 1, "empty"),
            ("x\n", 1, "atom count"),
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
}
