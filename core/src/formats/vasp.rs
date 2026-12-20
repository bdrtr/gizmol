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
use crate::crystal::Crystal;
use crate::frames::Frames;
use crate::{AtomLabel, Element, Filling, Frame, Trajectory, UnitCell};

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
    let cell = cell.filled(Filling::Crystal);
    let frame = Frame {
        comment: comment.trim().to_string(),
        positions,
        cell: Some(cell),
        ..Frame::default()
    };
    let labels = elements.iter().map(|element| AtomLabel {
        name: element.symbol().into(),
        ..AtomLabel::default()
    });
    Ok(Trajectory {
        labels: labels.collect(),
        // (what is beside the cell is the cell again, a whole edge further)
        crystal: Crystal::stated("P 1", Some(cell), None),
        frames: Frames::held(vec![frame]),
        ..Trajectory::single("", elements, Vec::new())
    })
}

impl Trajectory {
    /// Its cell so many times along each of its edges, with the atoms of each: a larger cell that is the
    /// same crystal. Of the atoms `wanted`, in the frame `frame`. Or why there is none: it has no cell, or it
    /// would have more than `most` atoms.
    #[doc(alias("supercell"))]
    pub fn cells_beside(
        &self,
        counts: [u32; 3],
        wanted: &[bool],
        frame: usize,
        most: usize,
    ) -> Result<Trajectory, String> {
        let now = self.frames.at(frame);
        let cell = now.cell.ok_or("it has no cell to put beside itself")?;
        let cells = counts
            .iter()
            .map(|&count| count as usize)
            .product::<usize>();
        let atoms: Vec<usize> = (0..self.elements.len())
            .filter(|&atom| wanted[atom])
            .collect();
        if cells == 0 || atoms.is_empty() {
            return Err("say how many cells along each edge, one at the least, as 2 2 2".into());
        }
        if atoms.len().saturating_mul(cells) > most {
            let count = atoms.len().saturating_mul(cells);
            return Err(format!("that would be {count} atoms, too many"));
        }
        let mut elements = Vec::with_capacity(atoms.len() * cells);
        let mut positions = Vec::with_capacity(atoms.len() * cells);
        let mut labels = Vec::new();
        let places = now.exact();
        for a in 0..counts[0] {
            for b in 0..counts[1] {
                for c in 0..counts[2] {
                    let steps = [a, b, c].map(f64::from);
                    let by =
                        [0, 1, 2].map(|k| (0..3).map(|e| steps[e] * cell.edges[e][k]).sum::<f64>());
                    for &atom in &atoms {
                        elements.push(self.elements[atom]);
                        positions.push([0, 1, 2].map(|k| places[atom][k] + by[k]));
                        if let Some(label) = self.labels.get(atom) {
                            labels.push(*label);
                        }
                    }
                }
            }
        }
        let mut edges = cell.edges;
        for (edge, count) in edges.iter_mut().zip(counts) {
            *edge = edge.map(|x| x * f64::from(count));
        }
        let larger = UnitCell { edges, ..cell };
        let [a, b, c] = counts;
        let made = Frame {
            comment: format!("{} ({a} × {b} × {c} cells)", now.comment)
                .trim()
                .to_string(),
            positions,
            cell: Some(larger),
            ..Frame::default()
        };
        Ok(Trajectory {
            labels,
            crystal: Crystal::stated("P 1", Some(larger.filled(Filling::Crystal)), None),
            frames: Frames::held(vec![made]),
            ..Trajectory::single("", elements, Vec::new())
        })
    }
}

/// A crystal as a POSCAR, in fractions of its cell, ten decimals: its first frame's atoms, those of one
/// element together, as VASP has them. Or why it is none: it has no cell.
pub fn write(trajectory: &Trajectory) -> Result<String, String> {
    let frame = trajectory.frames.at(0);
    let cell = frame.cell.ok_or("it has no cell, which a POSCAR is of")?;
    let mut kinds: Vec<(Element, Vec<usize>)> = Vec::new();
    for (atom, &element) in trajectory.elements.iter().enumerate() {
        match kinds.iter_mut().find(|(kind, _)| *kind == element) {
            Some((_, atoms)) => atoms.push(atom),
            None => kinds.push((element, vec![atom])),
        }
    }
    let comment = frame.comment.lines().next().unwrap_or("").trim();
    let mut out = format!(
        "{}\n1.0\n",
        if comment.is_empty() {
            "a crystal"
        } else {
            comment
        }
    );
    for [x, y, z] in cell.edges {
        out += &format!("{x:.10} {y:.10} {z:.10}\n");
    }
    let symbols: Vec<&str> = kinds.iter().map(|(kind, _)| kind.symbol()).collect();
    let counts: Vec<String> = kinds
        .iter()
        .map(|(_, atoms)| atoms.len().to_string())
        .collect();
    out += &format!("{}\n{}\nDirect\n", symbols.join(" "), counts.join(" "));
    for atom in kinds.iter().flat_map(|(_, atoms)| atoms) {
        let [x, y, z] = cell.fractions(frame.positions[*atom]);
        out += &format!("{x:.10} {y:.10} {z:.10}\n");
    }
    Ok(out)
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

    #[test]
    fn cells_side_by_side_are_a_larger_cell_and_are_written_as_they_are_read() {
        let t = parse(RUTILE).expect("it reads");
        let all = vec![true; 6];
        let larger = t
            .cells_beside([2, 1, 3], &all, 0, 1000)
            .expect("it has a cell");
        assert_eq!(larger.elements.len(), 36);
        let frame = larger.frames.at(0);
        let cell = frame.cell.expect("a cell");
        assert_eq!(cell.edges[0][0], 2.0 * 4.5937);
        assert_eq!(cell.edges[2][2], 3.0 * 2.9587);
        // The last of them is the first's sixth atom, a cell along a and two along c.
        let last = frame.positions[35];
        let first = t.frames.at(0).positions[5];
        assert!(
            (last[0] - first[0] - 4.5937).abs() < 1e-9
                && (last[2] - first[2] - 5.9174).abs() < 1e-9
        );
        assert!(t
            .cells_beside([2, 2, 2], &all, 0, 40)
            .is_err_and(|e| e.contains("too many")));
        assert!(t.cells_beside([0, 2, 2], &all, 0, 400).is_err());
        // Written and read again: the same atoms, those of an element together.
        let again = parse(&write(&larger).expect("it has a cell")).expect("it reads");
        assert_eq!(again.elements.len(), 36);
        let symbols: Vec<&str> = again.elements.iter().map(|e| e.symbol()).collect();
        assert!(
            symbols[..12].iter().all(|s| *s == "Ti") && symbols[12..].iter().all(|s| *s == "O")
        );
        let near = |a: [f64; 3], b: [f64; 3]| (0..3).all(|k| (a[k] - b[k]).abs() < 1e-8);
        assert!(near(again.frames.at(0).positions[0], frame.positions[0]));
        assert!(again.frames.at(0).comment.ends_with("(2 × 1 × 3 cells)"));
    }
}
