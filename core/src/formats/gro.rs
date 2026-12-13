//! GRO, GROMACS' structure files: a title, how many atoms there are, a line for each in fixed
//! columns, and the box; then the next frame, if there is one. Lengths are in nanometres.
//!
//! An atom's line names its residue's number and name, the atom and its number, then says where it
//! is and how fast, with as many digits as the writer chose: the distance between two decimal
//! points is a column's width. There are no chains and no elements in it. An element is worked out
//! from the atom's name; a site with none, such as the fourth of a water model, is of element
//! [`Element::UNKNOWN`]. A coarse-grained system is told by how far apart its atoms are, and is of
//! beads ([`crate::bead`]).

use super::common::guessed;
use super::{error, ParseError};
use crate::frames::Frames;
use crate::{bead, dictionary};
use crate::{AtomLabel, Element, Frame, Trajectory, UnitCell};

/// Where an atom's position begins in its line.
const POSITION: usize = 20;

/// Reads a GRO file, of one frame or several.
pub fn parse(text: &str) -> Result<Trajectory, ParseError> {
    let mut lines = text.lines().enumerate().map(|(i, l)| (i + 1, l)).peekable();
    let mut elements: Vec<Element> = Vec::new();
    let mut labels: Vec<AtomLabel> = Vec::new();
    let mut frames: Vec<Frame> = Vec::new();
    while let Some((n, title)) = lines.next() {
        // (a title may be blank, and so may the lines after the last frame)
        let Some((_, counted)) = lines.peek().copied() else {
            match title.trim().is_empty() && !frames.is_empty() {
                true => break,
                false => return Err(error(n + 1, "the file ends before the number of atoms")),
            }
        };
        if title.trim().is_empty() && counted.trim().is_empty() && !frames.is_empty() {
            continue;
        }
        lines.next();
        let counted = counted.trim();
        let count: usize = counted
            .parse()
            .map_err(|_| error(n + 1, format!("`{counted}` is not the number of atoms")))?;
        if count == 0 {
            return Err(error(n + 1, "a frame of 0 atoms"));
        }
        let is_first = frames.is_empty();
        if !is_first && count != elements.len() {
            let first = elements.len();
            let message = format!("this frame has {count} atoms and the first {first}");
            return Err(error(n + 1, message));
        }
        let mut positions = Vec::with_capacity(count.min(text.len() / POSITION));
        let mut width = 0;
        for atom in 0..count {
            let ended = || {
                error(
                    n + 2 + atom,
                    format!("the file ends after {atom} of {count} atoms"),
                )
            };
            let (n, line) = lines.next().ok_or_else(ended)?;
            if atom == 0 {
                width = column(line).ok_or_else(|| error(n, "no position with decimal points"))?;
            }
            positions.push(position(line, width).map_err(|e| error(n, e))?);
            if is_first {
                let label = label(line);
                elements.push(guessed(&label.name, &label.residue));
                labels.push(label);
            }
        }
        // Programs other than GROMACS leave the box out.
        let cell = match lines.next_if(|(_, l)| numbers(l).is_some()) {
            Some((_, line)) => cell(&numbers(line).expect("just read")),
            None => None,
        };
        let (comment, time) = told(title);
        frames.push(Frame {
            comment,
            positions,
            time,
            cell,
            ..Frame::default()
        });
    }
    if frames.is_empty() {
        return Err(error(1, "no atoms: the file is empty"));
    }
    let mut trajectory = Trajectory {
        orders: dictionary::orders(&labels),
        labels,
        frames: Frames::held(frames),
        ..Trajectory::single("", elements, Vec::new())
    };
    bead::tell(&mut trajectory);
    Ok(trajectory)
}

/// The width of a position's columns in an atom's line: from one decimal point to the next.
fn column(line: &str) -> Option<usize> {
    let mut points = line.get(POSITION..)?.match_indices('.').map(|(at, _)| at);
    let (first, second) = (points.next()?, points.next()?);
    (second - first > 1).then_some(second - first)
}

fn position(line: &str, width: usize) -> Result<[f64; 3], String> {
    let mut place = [0.0; 3];
    for (k, value) in place.iter_mut().enumerate() {
        let from = POSITION + k * width;
        let end = (from + width).min(line.len());
        let field = line.get(from..end).unwrap_or("").trim();
        let read = field.parse().ok().filter(|v: &f64| v.is_finite());
        let read = read.ok_or_else(|| match field.is_empty() {
            true => "the line ends before its position".to_string(),
            false => format!("`{field}` is not a coordinate"),
        })?;
        *value = read * 10.0;
    }
    Ok(place)
}

fn label(line: &str) -> AtomLabel {
    let columns = |from: usize| line.get(from..from + 5).unwrap_or("").trim().into();
    AtomLabel {
        number: columns(0),
        residue: columns(5),
        name: columns(10),
        ..AtomLabel::default()
    }
}

/// The numbers of a box's line, three or nine; with no space between them where they are large.
fn numbers(line: &str) -> Option<Vec<f64>> {
    let spaced: Option<Vec<f64>> = line.split_whitespace().map(|w| w.parse().ok()).collect();
    let is_whole = |numbers: &Vec<f64>| matches!(numbers.len(), 3 | 9);
    if let Some(numbers) = spaced.filter(is_whole) {
        return Some(numbers);
    }
    let mut rest = line.trim();
    let digits = rest.len() - rest.rfind('.')? - 1;
    let mut numbers = Vec::new();
    while !rest.is_empty() {
        let end = rest.find('.')? + 1 + digits;
        numbers.push(rest.get(..end)?.trim().parse().ok()?);
        rest = &rest[end..];
    }
    Some(numbers).filter(is_whole)
}

/// The box those numbers are: xx, yy, zz, and then, if it is not rectangular, xy, xz, yx, yz, zx, zy.
fn cell(numbers: &[f64]) -> Option<UnitCell> {
    let at = |k: usize| numbers.get(k).copied().unwrap_or(0.0) * 10.0;
    UnitCell::new([
        [at(0), at(3), at(4)],
        [at(5), at(1), at(6)],
        [at(7), at(8), at(2)],
    ])
}

/// What a title says, its time apart, ps: GROMACS ends one with `t= 100.00000 step= 50000`.
fn told(title: &str) -> (String, Option<f64>) {
    let Some(at) = title
        .rfind("t=")
        .filter(|&at| at == 0 || title[..at].ends_with(' '))
    else {
        return (title.trim().to_string(), None);
    };
    let mut words = title[at + 2..].split_whitespace();
    let Some(time) = words.next().and_then(|w| w.parse().ok()) else {
        return (title.trim().to_string(), None);
    };
    let before = title[..at].trim().trim_end_matches(',');
    let rest: Vec<&str> = words.collect();
    let after = rest.join(" ").replace("step= ", "step ");
    let parts = [before, &after].into_iter().filter(|p| !p.is_empty());
    (parts.collect::<Vec<_>>().join(" · "), Some(time))
}

#[cfg(test)]
mod tests {
    use super::*;

    const WATERS: &str = "\
Two waters in a box, t=   2.00000 step= 1000
    6
    1SOL     OW    1   0.230   0.628   0.113  0.0001  0.0002  0.0003
    1SOL    HW1    2   0.137   0.626   0.150
    1SOL    HW2    3   0.231   0.589   0.021
    2SOL     OW    4   0.225   0.275  -0.996
    2SOL    HW1    5   0.260   0.258  -1.088
    2SOL    HW2    6   0.137   0.230  -0.984
   1.86206   1.86206   1.86206
";

    #[test]
    fn atoms_where_they_are_who_they_are_and_the_box() {
        let t = parse(WATERS).expect("it reads");
        let symbols: Vec<&str> = t.elements.iter().map(|e| e.symbol()).collect();
        assert_eq!(symbols, ["O", "H", "H", "O", "H", "H"]);
        assert_eq!(t.labels[3].to_string(), "OW SOL 2");
        let frame = t.frames.first();
        for (read, written) in frame.positions[5].iter().zip([1.37, 2.30, -9.84]) {
            assert!((read - written).abs() < 1e-12);
        }
        assert_eq!(frame.comment, "Two waters in a box · step 1000");
        assert_eq!(frame.time, Some(2.0));
        let [a, b, c] = frame.cell.expect("a box").edges;
        assert!((a[0] - 18.6206).abs() < 1e-9 && b[1] == a[0] && c[2] == a[0]);
        assert_eq!((a[1], b[0], c[1]), (0.0, 0.0, 0.0));
    }

    #[test]
    fn frames_follow_one_another() {
        let later = WATERS
            .replace("t=   2.0", "t=   4.0")
            .replace("0.230   0.628", "0.240   0.628");
        let t = parse(&format!("{WATERS}{later}\n\n")).expect("it reads");
        assert_eq!(t.frames.count(), 2);
        assert_eq!(t.frames.at(1).time, Some(4.0));
        assert!((t.frames.at(1).positions[0][0] - 2.4).abs() < 1e-12);
        let fewer = WATERS
            .replace("    6\n", "    5\n")
            .replace("    2SOL    HW2    6   0.137   0.230  -0.984\n", "");
        let refused = parse(&format!("{WATERS}{fewer}")).expect_err("another molecule");
        assert_eq!(
            (refused.line, refused.message.as_str()),
            (11, "this frame has 5 atoms and the first 6")
        );
    }

    #[test]
    fn any_number_of_digits_and_a_box_with_no_room_for_spaces() {
        let text = "fine\n1\n    1LIG     C1    1   1.234567  -2.345678  13.456789\n40000.0000040000.0000040000.00000\n";
        let frame = parse(text).expect("it reads").frames.first();
        for (read, written) in frame.positions[0]
            .iter()
            .zip([12.34567, -23.45678, 134.56789])
        {
            assert!((read - written).abs() < 1e-9, "{read}");
        }
        assert_eq!(frame.cell.expect("a box").edges[2], [0.0, 0.0, 400_000.0]);
        let slanted = "   8.0   8.0   5.6   0.0   0.0   0.0   0.0   4.0   4.0";
        let cell = cell(&numbers(slanted).expect("nine")).expect("a box");
        assert_eq!(
            cell.edges,
            [[80.0, 0.0, 0.0], [0.0, 80.0, 0.0], [40.0, 40.0, 56.0]]
        );
        assert_eq!(
            numbers("    1SOL     OW    1   0.230   0.628   0.113"),
            None
        );
    }

    #[test]
    fn what_is_wrong_is_said_with_its_line() {
        let refused = |from: &str, to: &str| parse(&WATERS.replacen(from, to, 1)).expect_err(to);
        let short = refused("    6\n", "    9\n");
        assert_eq!(
            (short.line, short.message.as_str()),
            (9, "the line ends before its position")
        );
        let letters = refused("0.258", "0.2x8");
        assert_eq!(
            (letters.line, letters.message.as_str()),
            (7, "`0.2x8` is not a coordinate")
        );
        assert_eq!(refused("    6\n", "six\n").line, 2);
        assert_eq!(refused("    6\n", "    0\n").line, 2);
        assert_eq!(parse("").expect_err("nothing").line, 1);
        assert_eq!(parse("a title\n").expect_err("no atoms").line, 2);
    }
}
