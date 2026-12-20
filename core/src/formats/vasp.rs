//! VASP's POSCAR and CONTCAR: a crystal as a comment, a scale, the three edges of its cell, the kinds of
//! atoms and how many of each there are, and where each is, in fractions of the edges (`Direct`) or in Å
//! (`Cartesian`).
//!
//! ```text
//! rutile
//! 1.0
//! 4.5937 0 0
//! 0 4.5937 0
//! 0 0 2.9587
//! Ti O
//! 2 4
//! Direct
//! 0 0 0
//! ...
//! ```
//!
//! A scale under zero is the cell's volume, Å³. `Selective dynamics` and the flags after each atom are passed
//! over, and so is what follows the atoms: velocities, a predictor's numbers. A file of VASP 4, which has no
//! line of kinds, is refused, as nothing in it says what its atoms are; unless its comment does, as some
//! write it there.

use super::common::symbol;
use super::{error, ParseError};
use crate::frames::Frames;
use crate::{Element, Filling, Frame, Trajectory, UnitCell};

/// Whether a file is one by its name, in any case: `POSCAR`, `CONTCAR`, `POSCAR_relaxed`, `CONTCAR.1`.
pub fn is_named(name: &str) -> bool {
    let name = name.to_ascii_uppercase();
    name.starts_with("POSCAR") || name.starts_with("CONTCAR")
}

/// The kinds of atoms a line names, if it names nothing else: `Ti O`, `Fe_pv O`, `Ti/abc123`.
fn kinds(line: &str) -> Option<Vec<Element>> {
    let of = |word: &str| {
        let letters = word.split(['_', '/']).next()?;
        symbol(letters)
    };
    let kinds: Option<Vec<Element>> = line.split_whitespace().map(of).collect();
    kinds.filter(|kinds| !kinds.is_empty())
}

/// Reads a POSCAR.
pub fn parse(text: &str) -> Result<Trajectory, ParseError> {
    let mut lines = (1..).zip(text.lines());
    let mut next = |what: &str| {
        lines.next().ok_or_else(|| {
            error(
                text.lines().count().max(1),
                format!("it ends before {what}"),
            )
        })
    };
    let (_, comment) = next("its comment")?;
    let (at, scale) = next("its scale")?;
    let scale: f64 = scale
        .split_whitespace()
        .next()
        .and_then(|s| s.parse().ok())
        .filter(|s: &f64| *s != 0.0 && s.is_finite())
        .ok_or_else(|| error(at, "its second line is no scale: a number, as 1.0"))?;
    let three = |at: usize, line: &str, what: &str| -> Result<[f64; 3], ParseError> {
        let mut numbers = line.split_whitespace().map(|n| n.parse::<f64>());
        match [numbers.next(), numbers.next(), numbers.next()] {
            [Some(Ok(x)), Some(Ok(y)), Some(Ok(z))] if [x, y, z].iter().all(|n| n.is_finite()) => {
                Ok([x, y, z])
            }
            _ => Err(error(
                at,
                format!("`{}` is no {what}: three numbers", line.trim()),
            )),
        }
    };
    let mut edges = [[0.0; 3]; 3];
    for edge in &mut edges {
        let (at, line) = next("the edges of its cell")?;
        *edge = three(at, line, "edge of the cell")?;
    }
    let [a, b, c] = edges;
    let volume = a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0]);
    // (under zero, it is the volume the cell is to have)
    let scale = match scale < 0.0 {
        true => (-scale / volume.abs()).cbrt(),
        false => scale,
    };
    let edges = edges.map(|edge| edge.map(|x| x * scale));
    let cell = UnitCell::new(edges)
        .ok_or_else(|| error(3, "its cell is none: its edges lie in a plane"))?;

    let (at, line) = next("how many atoms it has")?;
    let (named, (at, counts)) = match kinds(line) {
        Some(named) => (named, next("how many atoms it has")?),
        // VASP 4 has no line of them: some write them in the comment.
        None => match kinds(comment) {
            Some(named) => (named, (at, line)),
            None => {
                let why =
                    "it does not say what its atoms are: a line of their kinds, as `Ti O`, before \
                           how many there are of each";
                return Err(error(at, why));
            }
        },
    };
    let counts: Option<Vec<usize>> = counts.split_whitespace().map(|n| n.parse().ok()).collect();
    let counts = counts
        .filter(|counts| counts.len() == named.len())
        .ok_or_else(|| {
            error(
                at,
                format!(
                    "{} kinds of atoms, and not as many numbers of them",
                    named.len()
                ),
            )
        })?;
    // (a number that the file has no lines for is no number of atoms)
    let most = text.lines().count();
    if counts
        .iter()
        .try_fold(0usize, |sum, &count| sum.checked_add(count))
        .is_none_or(|sum| sum > most)
    {
        return Err(error(at, "it says it has more atoms than it has lines"));
    }
    let elements: Vec<Element> = named
        .iter()
        .zip(&counts)
        .flat_map(|(kind, &count)| std::iter::repeat_n(*kind, count))
        .collect();

    let (mut at, mut mode) = next("where its atoms are")?;
    if mode.trim_start().starts_with(['S', 's']) {
        (at, mode) = next("where its atoms are")?;
    }
    // (by its first letter, as VASP reads it: C, c, K or k is Cartesian)
    let in_fractions = !mode.trim_start().starts_with(['C', 'c', 'K', 'k']);
    if mode.trim().is_empty() {
        return Err(error(at, "Direct or Cartesian is missing before the atoms"));
    }
    let mut positions = Vec::with_capacity(elements.len());
    for _ in 0..elements.len() {
        let (at, line) = next("the last of its atoms")?;
        let [x, y, z] = three(at, line, "place of an atom")?;
        positions.push(match in_fractions {
            true => [0, 1, 2].map(|k| x * edges[0][k] + y * edges[1][k] + z * edges[2][k]),
            false => [x * scale, y * scale, z * scale],
        });
    }
    if positions.is_empty() {
        return Err(error(at, "no atoms: each kind has none"));
    }
    let frame = Frame {
        comment: comment.trim().to_string(),
        positions,
        cell: Some(cell.filled(Filling::Crystal)),
        ..Frame::default()
    };
    Ok(Trajectory {
        frames: Frames::held(vec![frame]),
        ..Trajectory::single("", elements, Vec::new())
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const RUTILE: &str = "\
rutile
1.0
4.5937 0.0 0.0
0.0 4.5937 0.0
0.0 0.0 2.9587
Ti O
2 4
Selective dynamics
Direct
0.0 0.0 0.0 T T T
0.5 0.5 0.5 T T T
0.3049 0.3049 0.0 T T F
0.6951 0.6951 0.0 T T F
0.1951 0.8049 0.5 T T F
0.8049 0.1951 0.5 T T F

0.0 0.0 0.0
";

    #[test]
    fn a_poscar_is_a_cell_and_its_atoms_in_fractions_or_in_angstrom() {
        let t = parse(RUTILE).expect("it reads");
        let symbols: Vec<&str> = t.elements.iter().map(|e| e.symbol()).collect();
        assert_eq!(symbols, ["Ti", "Ti", "O", "O", "O", "O"]);
        let frame = t.frames.at(0);
        assert_eq!(frame.comment, "rutile");
        let near = |a: [f64; 3], b: [f64; 3]| (0..3).all(|k| (a[k] - b[k]).abs() < 1e-9);
        assert!(near(frame.positions[1], [2.29685, 2.29685, 1.47935]));
        assert_eq!(frame.cell.map(|cell| cell.filling), Some(Filling::Crystal));
        // The same in Å, with a scale, and with the volume in its place.
        let cartesian = "x\n2.0\n2 0 0\n0 2 0\n0 0 2\nFe_pv\n2\nCartesian\n0 0 0\n1 1 1\n";
        let t = parse(cartesian).expect("it reads");
        assert!(near(t.frames.at(0).positions[1], [2.0; 3]));
        assert_eq!(t.elements[0].symbol(), "Fe");
        let by_volume = cartesian.replace("\n2.0\n", "\n-64.0\n");
        assert_eq!(
            parse(&by_volume).expect("it reads").frames.at(0).positions[1],
            [2.0; 3]
        );
        // VASP 4's, whose kinds are in its comment, or nowhere.
        let old = "Fe\n1.0\n2 0 0\n0 2 0\n0 0 2\n2\nDirect\n0 0 0\n0.5 0.5 0.5\n";
        assert_eq!(parse(old).expect("it reads").elements.len(), 2);
        let unsaid = old.replacen("Fe", "bcc iron, relaxed", 1);
        assert!(parse(&unsaid).is_err_and(|e| e.to_string().contains("what its atoms are")));
        let short = RUTILE.lines().take(11).collect::<Vec<_>>().join("\n");
        assert!(parse(&short).is_err_and(|e| e.to_string().contains("ends before")));
        assert!(is_named("POSCAR") && is_named("contcar.relaxed") && !is_named("OUTCAR"));
    }
}
