//! SDF and its one-molecule form, the molfile: how docking programs, PubChem and every library of
//! compounds write small molecules, with all of their bonds. Each record is a frame: a ligand's poses
//! are gone through as a run is, and so are the molecules of a library
//! ([`Trajectory::is_of_several`]).
//!
//! - The atoms: `x y z` in Å, the element, and the charge, which `M  CHG` lines say in place of the
//!   atom's own column. `R#`, `A`, `Q`, `*` and the like, which stand for any atom, are of no known
//!   element.
//! - The bonds, all there are: single, double, triple and aromatic ones as such. One to either of two
//!   atoms or of a kind left open is single; a hydrogen bond (type 10) is none.
//! - The title, the first of a record's lines, is what its atoms' residue is called. Where there are
//!   several molecules each is numbered, and `residue 12` is the twelfth.
//! - What the record says besides (`> <minimizedAffinity>`) is in the frame's caption after the title:
//!   scores first, then as much as there is room for.
//!
//! Both versions of the format are read, V2000 and V3000. In V2000 numbers are in columns and may
//! touch; files that keep to no columns are read by their spaces.

use std::collections::BTreeMap;

use super::common::symbol;
use super::molecules::{caption, is_flat, trajectory, Molecule};
use super::{error, ParseError};
use crate::bonds::Order;
use crate::{AtomLabel, Element, Trajectory};

/// Reads an SDF file or a molfile.
pub fn parse(text: &str) -> Result<Trajectory, ParseError> {
    let mut lines = Lines {
        lines: text.lines().collect(),
        at: 0,
    };
    let mut molecules = Vec::new();
    while !lines.is_done() {
        let number = molecules.len() + 1;
        let read = record(&mut lines).map_err(|e| match number {
            1 => e,
            _ => error(e.line, format!("record {number}: {}", e.message)),
        });
        molecules.push(read?);
    }
    if molecules.is_empty() {
        return Err(error(1, "no molecules: the file is empty"));
    }
    Ok(trajectory(molecules))
}

/// A file's lines, read one after another.
struct Lines<'a> {
    lines: Vec<&'a str>,
    /// How many are read: the number of the last, from 1.
    at: usize,
}

impl<'a> Lines<'a> {
    /// Whether the rest says nothing.
    fn is_done(&self) -> bool {
        self.lines[self.at..]
            .iter()
            .all(|line| line.trim().is_empty())
    }

    /// The next, which is not read yet.
    fn peek(&self) -> Option<&'a str> {
        self.lines.get(self.at).copied()
    }

    fn next(&mut self) -> Option<&'a str> {
        let line = self.peek()?;
        self.at += 1;
        Some(line)
    }

    /// The next, which has to be `what`.
    fn expect(&mut self, what: &str) -> Result<&'a str, ParseError> {
        let end = self.lines.len();
        let missing = || error(end, format!("the file ends before {what}"));
        self.next().ok_or_else(missing)
    }
}

/// One record: its header, its atoms and bonds, and what is said of it.
fn record(lines: &mut Lines) -> Result<Molecule, ParseError> {
    let title = called(lines.expect("a molecule's title")?);
    lines.expect("a molecule's second line")?;
    lines.expect("a molecule's third line")?;
    let counts = lines.expect("a molecule's counts of atoms and bonds")?;
    let mut molecule = match counts.to_ascii_uppercase().contains("V3000") {
        true => v3000(lines)?,
        false => v2000(lines, counts)?,
    };
    if molecule.elements.is_empty() {
        return Err(error(lines.at, "a molecule of 0 atoms"));
    }
    let mut said = data(lines);
    if is_flat(&molecule.positions) {
        said.insert(0, ("flat:".into(), "every z is 0".into()));
    }
    molecule.caption = caption(title, &said);
    let label = AtomLabel {
        residue: title.into(),
        ..AtomLabel::default()
    };
    molecule.labels = vec![label; molecule.elements.len()];
    Ok(molecule)
}

/// A molecule's name by its record's first line, where Open Babel writes the file it was read from:
/// of `../poses/ligand.pdbqt` the last part.
fn called(title: &str) -> &str {
    let title = title.trim();
    let is_path = ["/", "./", "../"]
        .iter()
        .any(|start| title.starts_with(start));
    let last = title.rsplit('/').next();
    last.filter(|_| is_path).unwrap_or(title)
}

/// What is said of a molecule after its atoms and bonds, each thing by its name: the first line of it
/// that says something. To the end of the record.
fn data(lines: &mut Lines) -> Vec<(String, String)> {
    let mut said: Vec<(String, String)> = Vec::new();
    while let Some(line) = lines.next() {
        if line.starts_with("$$$$") {
            break;
        }
        if let Some(header) = line.strip_prefix('>') {
            let name = header.split_once('<').and_then(|(_, n)| n.rsplit_once('>'));
            said.push((name.map_or("", |(name, _)| name).into(), String::new()));
        } else if let Some((name, value)) = said.last_mut().filter(|(_, v)| v.is_empty()) {
            let words: Vec<&str> = line.split_whitespace().collect();
            *value = words.join(" ");
            // Vina's `VINA RESULT:   -8.8   0.000   0.000`, which Open Babel puts among the remarks.
            if let Some((what, result)) = value.clone().split_once(": ") {
                (*name, *value) = (what.into(), result.into());
            }
        }
    }
    said
}

/// The number in columns `from` to `to` of a line, from 0; none where they are blank or no number.
fn number<T: std::str::FromStr>(line: &str, from: usize, to: usize) -> Option<T> {
    line.get(from..to.min(line.len()))?.trim().parse().ok()
}

/// The numbers in a line's first columns, each `3` wide; or where those hold no numbers, its first
/// words.
fn numbers<const N: usize>(line: &str) -> Option<[usize; N]> {
    let columns: Vec<usize> = (0..N)
        .map_while(|k| number(line, 3 * k, 3 * k + 3))
        .collect();
    let words = || line.split_whitespace().map_while(|word| word.parse().ok());
    let found = match columns.len() == N {
        true => columns,
        false => words().take(N).collect(),
    };
    found.try_into().ok()
}

/// The element of an atom's symbol, and one that is not known of what stands for any.
fn element(of: &str) -> Option<Element> {
    const ANY: [&str; 12] = [
        "R#", "R", "A", "Q", "*", "X", "L", "LP", "M", "AH", "QH", "POL",
    ];
    let stands_for_any = ANY.contains(&of) || of.starts_with("NOT") || of.starts_with('[');
    let numbered = of
        .strip_prefix('R')
        .is_some_and(|n| n.parse::<u32>().is_ok());
    match stands_for_any || numbered {
        true => Some(Element::UNKNOWN),
        false => symbol(of),
    }
}

/// A bond's order as both versions number it, or none of what is no bond.
fn bond_of(kind: usize) -> Option<Option<Order>> {
    match kind {
        2 => Some(Some(Order::Double)),
        3 => Some(Some(Order::Triple)),
        4 => Some(Some(Order::Aromatic)),
        10 => None,
        _ => Some(None),
    }
}

/// Adds a bond of `kind` between atoms `ends`, from 0, to those of a molecule of `count`.
fn join(
    bonds: &mut BTreeMap<(u32, u32), Option<Order>>,
    (ends, kind): ([usize; 2], usize),
    count: usize,
    line: usize,
) -> Result<(), ParseError> {
    let [a, b] = ends;
    if a >= count || b >= count || a == b {
        let message = format!("a bond of atoms {} and {}, of {count}", a + 1, b + 1);
        return Err(error(line, message));
    }
    if let Some(order) = bond_of(kind) {
        bonds.insert((a.min(b) as u32, a.max(b) as u32), order);
    }
    Ok(())
}

/// The atoms and bonds of a V2000 molfile, after its `counts` line.
fn v2000(lines: &mut Lines, counts: &str) -> Result<Molecule, ParseError> {
    let [atoms, bonds] = numbers(counts).ok_or_else(|| {
        let message = format!(
            "expected the counts of atoms and bonds, found `{}`",
            counts.trim()
        );
        error(lines.at, message)
    })?;
    let mut molecule = Molecule::default();
    for k in 0..atoms {
        let line = lines.expect(&format!("atom {} of {atoms}", k + 1))?;
        let (position, symbol, charge) = atom(line).ok_or_else(|| {
            let message = format!(
                "expected an atom's x, y, z and element, found `{}`",
                line.trim()
            );
            error(lines.at, message)
        })?;
        let unknown = || error(lines.at, format!("`{symbol}` is not an element"));
        molecule.elements.push(element(symbol).ok_or_else(unknown)?);
        molecule.positions.push(position);
        molecule.charges.push(match charge {
            // (4 is a radical)
            1..=3 | 5..=7 => 4.0 - charge as f32,
            _ => 0.0,
        });
    }
    for k in 0..bonds {
        let line = lines.expect(&format!("bond {} of {bonds}", k + 1))?;
        let [a, b, kind] = numbers(line)
            .filter(|[a, b, _]| *a > 0 && *b > 0)
            .ok_or_else(|| {
                let message = format!(
                    "expected a bond's two atoms and its type, found `{}`",
                    line.trim()
                );
                error(lines.at, message)
            })?;
        let ends = [a - 1, b - 1];
        join(&mut molecule.bonds, (ends, kind), atoms, lines.at)?;
    }
    let mut charged = false;
    while let Some(line) = lines.peek() {
        // (old files end here with no `M  END`)
        if line.starts_with('>') || line.starts_with("$$$$") {
            break;
        }
        lines.next();
        if line.starts_with("M  END") {
            break;
        }
        if ["A  ", "G  "].iter().any(|text| line.starts_with(text)) {
            // An atom's other name is on the line after.
            lines.next();
        }
        if let Some(charges) = line.strip_prefix("M  CHG") {
            if !std::mem::replace(&mut charged, true) {
                molecule.charges.fill(0.0);
            }
            // How many, then each atom's number and its charge.
            let mut numbers = charges.split_whitespace().skip(1).map(str::parse::<i32>);
            while let (Some(Ok(atom)), Some(Ok(charge))) = (numbers.next(), numbers.next()) {
                let place = usize::try_from(atom - 1).ok();
                let of = place.and_then(|place| molecule.charges.get_mut(place));
                let missing = || error(lines.at, format!("a charge of atom {atom}, of {atoms}"));
                *of.ok_or_else(missing)? = charge as f32;
            }
        }
    }
    Ok(molecule)
}

/// A V2000 atom's place, its symbol and its charge as that column has it.
fn atom(line: &str) -> Option<([f64; 3], &str, usize)> {
    let finite = |position: [f64; 3]| position.iter().all(|v| v.is_finite()).then_some(position);
    // By its spaces, unless numbers touch.
    let words: Vec<&str> = line.split_whitespace().collect();
    let by_words = || {
        let [x, y, z] = [0, 1, 2].map(|k| words.get(k).and_then(|word| word.parse().ok()));
        let charge = words.get(5).and_then(|word| word.parse().ok());
        Some((finite([x?, y?, z?])?, *words.get(3)?, charge.unwrap_or(0)))
    };
    let by_columns = || {
        let [x, y, z] = [0, 10, 20].map(|from| number(line, from, from + 10));
        let symbol = line.get(31..34.min(line.len()))?.trim();
        let charge = number(line, 36, 39).unwrap_or(0);
        Some((finite([x?, y?, z?])?, symbol, charge))
    };
    by_words().or_else(by_columns)
}

/// The atoms and bonds of a V3000 molfile, after its line of counts, which counts none.
fn v3000(lines: &mut Lines) -> Result<Molecule, ParseError> {
    let mut molecule = Molecule::default();
    // Which of the molecule's atoms the file's numbers are: any, each once.
    let mut numbered: BTreeMap<usize, usize> = BTreeMap::new();
    let mut within: Vec<String> = Vec::new();
    loop {
        let line = lines.expect("`M  END`")?;
        if line.starts_with("M  END") {
            return Ok(molecule);
        }
        let Some(said) = line.strip_prefix("M  V30 ") else {
            continue;
        };
        // One that ends in a dash goes on in the next.
        let mut said = said.trim_end().to_string();
        while said.ends_with('-') {
            said.pop();
            let next = lines.expect("the rest of a line")?;
            said += next.strip_prefix("M  V30 ").unwrap_or(next).trim_end();
        }
        let words: Vec<&str> = said.split_whitespace().collect();
        match words[..] {
            ["BEGIN", what, ..] => within.push(what.to_ascii_uppercase()),
            ["END", ..] => drop(within.pop()),
            _ => {}
        }
        let within: Vec<&str> = within.iter().map(String::as_str).collect();
        let word = |k: usize| words.get(k).copied();
        let count = |k: usize| word(k).and_then(|w| w.parse::<usize>().ok());
        let wrong = |what: &str| error(lines.at, format!("expected {what}, found `{said}`"));
        match within[..] {
            _ if matches!(word(0), Some("BEGIN" | "END") | None) => {}
            ["CTAB", "ATOM"] => {
                let place = |k: usize| word(k)?.parse::<f64>().ok().filter(|v| v.is_finite());
                let what = "an atom's number, element, x, y and z";
                let (Some(index), Some(symbol), Some(x), Some(y), Some(z)) =
                    (count(0), word(1), place(2), place(3), place(4))
                else {
                    return Err(wrong(what));
                };
                let unknown = || error(lines.at, format!("`{symbol}` is not an element"));
                numbered.insert(index, molecule.elements.len());
                molecule.elements.push(element(symbol).ok_or_else(unknown)?);
                molecule.positions.push([x, y, z]);
                let charge = words.iter().find_map(|word| word.strip_prefix("CHG="));
                let charge = charge.and_then(|charge| charge.parse().ok());
                molecule.charges.push(charge.unwrap_or(0.0));
            }
            ["CTAB", "BOND"] => {
                let (Some(kind), Some(a), Some(b)) = (count(1), count(2), count(3)) else {
                    return Err(wrong("a bond's number, its type and its two atoms"));
                };
                let of = |atom: usize| numbered.get(&atom).copied().ok_or(atom);
                let missing = |atom| error(lines.at, format!("a bond of atom {atom}, not listed"));
                let ends = [of(a).map_err(missing)?, of(b).map_err(missing)?];
                let count = molecule.elements.len();
                join(&mut molecule.bonds, (ends, kind), count, lines.at)?;
            }
            _ => {}
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bonds;

    /// Acetate's heavy atoms as a docking program has them, `x` along, with its double bond to the
    /// first oxygen or the second and the charge on the other.
    fn acetate(x: f64, to: usize, energy: &str) -> String {
        let [first, second] = if to == 3 { [2, 1] } else { [1, 2] };
        let single = 7 - to;
        let lines = [
            "acetate".into(),
            "  program 3D".into(),
            String::new(),
            "  4  3  0  0  0  0  0  0  0  0999 V2000".into(),
            format!("{:>10.4}    0.0000    0.0000 C   0  0", x),
            format!("{:>10.4}    0.0000    0.1000 C   0  0", x + 1.52),
            format!("{:>10.4}    1.0700    0.0000 O   0  0", x + 2.15),
            format!("{:>10.4}   -1.0700    0.0000 O   0  0", x + 2.15),
            "  1  2  1  0".into(),
            format!("  2  3  {first}  0"),
            format!("  2  4  {second}  0"),
            format!("M  CHG  1   {single}  -1"),
            "M  END".into(),
            "> <minimizedAffinity>".into(),
            energy.into(),
            String::new(),
            "$$$$".into(),
        ];
        lines.join("\n") + "\n"
    }

    const CYANIDE: &str = "hydrogen cyanide

  it is said to smell of almonds
  3  2  0  0  0  0
   -1.0600    0.0000    0.0000 H
    0.0000    0.0000    0.0000 C
    1.1600    0.0000    0.0000 N
  1  2  1
  2  3  3
M  END
";

    #[test]
    fn a_record_s_atoms_bonds_and_charges() {
        let t = parse(&acetate(0.0, 3, "-4.61")).expect("it reads");
        let symbols: Vec<&str> = t.elements.iter().map(|e| e.symbol()).collect();
        assert_eq!(symbols, ["C", "C", "O", "O"]);
        assert_eq!(t.frames.first().positions[2], [2.15, 1.07, 0.0]);
        assert_eq!(t.bonds, [(0, 1), (1, 2), (1, 3)]);
        assert_eq!(t.orders, [((1, 2), Order::Double)].into());
        assert_eq!(t.charges, [0.0, 0.0, 0.0, -1.0]);
        assert!(t.states_bonds && !t.is_of_several());
        assert_eq!(t.labels[0].residue, "acetate");
        assert_eq!(
            t.frames.first().comment,
            "acetate · minimizedAffinity -4.61"
        );
    }

    #[test]
    fn a_ligand_s_poses_are_frames_whichever_way_its_double_bonds_are_written() {
        let poses = acetate(0.0, 3, "-4.6") + &acetate(5.0, 4, "-4.1") + &acetate(9.0, 3, "-3");
        let t = parse(&poses).expect("they read");
        assert_eq!((t.elements.len(), t.frames.count()), (4, 3));
        assert!(!t.is_of_several(), "a run of one molecule");
        assert_eq!(t.frames.at(1).positions[0], [5.0, 0.0, 0.0]);
        assert!(t.frames.at(2).comment.ends_with("minimizedAffinity -3"));
        assert_eq!(t.labels[0].number, "");
    }

    #[test]
    fn a_library_s_molecules_are_each_alone_in_a_frame() {
        let library = acetate(0.0, 3, "-4.6") + CYANIDE + "$$$$\n" + &acetate(7.0, 3, "-4.0");
        let t = parse(&library).expect("it reads");
        assert_eq!((t.elements.len(), t.frames.count()), (7, 3));
        assert!(t.is_of_several());
        let here = |k: usize| {
            let frame = t.frames.at(k);
            (0..7).filter(|&i| frame.has(i)).collect::<Vec<_>>()
        };
        assert_eq!(here(0), [0, 1, 2, 3]);
        assert_eq!(here(1), [4, 5, 6]);
        assert_eq!(here(2), here(0), "the first again, elsewhere");
        assert_eq!(bonds::of(&t), [(0, 1), (1, 2), (1, 3), (4, 5), (5, 6)]);
        assert_eq!(t.orders[&(5, 6)], Order::Triple);
        let numbers: Vec<&str> = t.labels.iter().map(|l| l.number.as_str()).collect();
        assert_eq!(numbers, ["1", "1", "1", "1", "2", "2", "2"]);
        assert_eq!(t.frames.at(1).comment, "hydrogen cyanide");
        // It has no mean, and no frame is laid over another.
        assert_eq!(t.smoothed(1).frames.at(1).comment, "hydrogen cyanide");
        assert!(crate::motion::Fit::new(&t, &[0, 1, 2], 0).is_err());
    }

    #[test]
    fn bonds_are_those_listed_however_near_others_are() {
        // Two atoms of a salt at a bond's distance, and one bond listed that is no bond.
        let salt = "salt\n\n\n  3  1  0\n 0 0 0 Na 0 3\n 2.0 0 0 O 0 5\n 2.9 0 0 H\n  1  3 10\n";
        let t = parse(salt).expect("old files have no `M  END`");
        assert_eq!(t.charges, [1.0, -1.0, 0.0]);
        assert!(
            t.bonds.is_empty() && !t.states_bonds,
            "it lists none: distances show them"
        );
        let t = parse(&salt.replace("  1  3 10", "  2  3  1")).expect("it reads");
        assert_eq!(bonds::of(&t), [(1, 2)]);
    }

    #[test]
    fn numbers_that_touch_are_read_by_their_columns() {
        let chain = |k: usize| format!("{:>10.4}{:>10.4}{:>10.4} C   0  0\n", k, -1234.5678, -0.5);
        let atoms: String = (0..101).map(chain).collect();
        let text = format!(
            "long\n\n\n101100  0  0\n{atoms}{}M  END\n",
            "100101  1  0\n".repeat(100)
        );
        let t = parse(&text).expect("it reads");
        assert_eq!(t.elements.len(), 101);
        assert_eq!(t.frames.first().positions[3], [3.0, -1234.5678, -0.5]);
        assert_eq!(t.bonds, [(99, 100)]);
    }

    #[test]
    fn a_v3000_record() {
        let text = "\n\n\n  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 3 2 0 0 0
M  V30 BEGIN ATOM
M  V30 7 C 0 0 0.1 0
M  V30 9 N 1.16 0 0 -
M  V30 0 CHG=-1
M  V30 4 R# -1.5 0 0 0 RGROUPS=(1 1)
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 3 7 9
M  V30 2 1 7 4
M  V30 END BOND
M  V30 END CTAB
M  END
$$$$
";
        let t = parse(text).expect("it reads");
        assert_eq!(t.elements[2], Element::UNKNOWN);
        assert_eq!(t.charges, [0.0, -1.0, 0.0]);
        assert_eq!(t.bonds, [(0, 1), (0, 2)]);
        assert_eq!(t.orders, [((0, 1), Order::Triple)].into());
        assert!(t.labels.is_empty(), "it says no name");
    }

    #[test]
    fn a_drawing_on_paper_is_said_to_be_flat() {
        let paper = acetate(0.0, 3, "").replace("0.1000 C", "0.0000 C");
        let t = parse(&paper).expect("it reads");
        assert_eq!(t.frames.first().comment, "acetate · flat: every z is 0");
    }

    #[test]
    fn what_is_not_a_molecule_is_refused_with_its_line() {
        let refused = |text: &str| parse(text).expect_err("it is refused").to_string();
        assert_eq!(refused(""), "line 1: no molecules: the file is empty");
        let whole = acetate(0.0, 3, "-4.6");
        let begun: String = whole.split_inclusive('\n').take(6).collect();
        assert_eq!(
            refused(&(whole.clone() + &begun)),
            "line 23: record 2: the file ends before atom 3 of 4"
        );
        assert_eq!(
            refused(&whole.replace(" O   0", " Og2 0")),
            "line 7: `Og2` is not an element"
        );
        assert_eq!(
            refused(&whole.replace("  2  4  1", "  2  9  1")),
            "line 11: a bond of atoms 2 and 9, of 4"
        );
        assert_eq!(
            refused(&whole.replace("  1   4  -1", "  1  14  -1")),
            "line 12: a charge of atom 14, of 4"
        );
        assert!(refused("a\nb\nc\nnot counts\n").contains("expected the counts of atoms and bonds"));
    }
}
