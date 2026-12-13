//! CHARMM's and NAMD's protein structure file (`.psf`): who the atoms are — their names, residues
//! and segments, charges and masses — and their bonds; not where they are, which a DCD file, a PDB
//! file or NAMD's binary coordinates say. It is opened with one of those after it
//! ([`super::read_over`]).
//!
//! Its first line is `PSF` and how it is written: `EXT` with wider columns, `XPLOR` with each
//! atom's type a name and not a number, `CHEQ` and `DRUDE` with more columns after the mass. Then
//! sections, each a line of its count and its name after a `!`: `!NTITLE`, lines of remarks;
//! `!NATOM`, a line to an atom, of its number, segment, residue number, residue name, name, type,
//! charge and mass; `!NBOND`, its bonds, each two atoms' numbers, four bonds to a line. Those after,
//! the force field's angles and dihedrals among them, are not read. The columns are read as words
//! apart, as programs write them wider than the format's where a name is longer; an atom of no
//! segment has a word fewer.
//!
//! A segment is drawn as a chain. A PSF names no elements: an atom's is the one its name says, as
//! a GRO file's, and its mass decides where they differ ([`weighed`]). A coarse-grained system, of
//! Martini's types, is of beads, as a run input's ([`crate::bead`]). A bond of a water's two
//! hydrogens, which CHARMM's water lists for SHAKE to hold its angle, is no chemistry, and left
//! out; as is a bond of martinize2's elastic network.

use super::common::weighed;
use super::{error, ParseError};
use crate::bead::{self, Bead};
use crate::dictionary;
use crate::model::NOWHERE;
use crate::polymer::is_water;
use crate::{AtomLabel, Element, Trajectory};

/// A section's header: its line, its count and its name (`NATOM`).
struct Header<'a> {
    line: usize,
    count: usize,
    name: &'a str,
}

/// Reads a PSF: its atoms, each in no place, and their bonds.
pub fn parse(text: &str) -> Result<Trajectory, ParseError> {
    let mut lines = text.lines().enumerate().map(|(i, l)| (i + 1, l));
    let flags = match lines.next() {
        Some((_, first)) if first.split_whitespace().next() == Some("PSF") => first,
        _ => return Err(error(1, "it does not begin with PSF")),
    };
    let width = match flags.split_whitespace().any(|flag| flag == "EXT") {
        true => 10,
        false => 8,
    };
    let titled = expect(header(&mut lines)?, "NTITLE")?;
    let mut title = String::new();
    for _ in 0..titled.count {
        let (_, line) = lines
            .next()
            .ok_or_else(|| error(titled.line, "the file ends in its title"))?;
        let remark = line.trim();
        let remark = remark
            .strip_prefix("REMARKS")
            .or_else(|| remark.strip_prefix('*'))
            .unwrap_or(remark)
            .trim();
        if title.is_empty() && !remark.is_empty() {
            title = remark.to_string();
        }
    }

    let listed = expect(header(&mut lines)?, "NATOM")?;
    if listed.count == 0 {
        return Err(error(listed.line, "it is of no atoms"));
    }
    let atoms = listed.count;
    let mut labels = Vec::with_capacity(atoms);
    let mut masses = Vec::with_capacity(atoms);
    let mut charges = Vec::with_capacity(atoms);
    let mut types = Vec::with_capacity(atoms);
    // Each atom's residue's place among the residues, for an elastic network.
    let mut residues = Vec::with_capacity(atoms);
    for k in 0..atoms {
        let (n, line) = lines.next().ok_or_else(|| {
            error(
                listed.line,
                format!("the file ends at its atom {k}, of {atoms}"),
            )
        })?;
        let words: Vec<&str> = line.split_whitespace().collect();
        let (segment, rest) = match words.len() {
            9.. => (words[1], &words[2..]),
            8 => ("", &words[1..]),
            _ => {
                let why = format!("atom {}'s line is of fewer than eight words", k + 1);
                return Err(error(n, why));
            }
        };
        if words[0].parse::<usize>().ok() != Some(k + 1) {
            return Err(error(n, format!("atom {} is numbered {}", k + 1, words[0])));
        }
        let number = |word: &str, what: &str| {
            word.parse::<f64>()
                .ok()
                .filter(|v| v.is_finite())
                .ok_or_else(|| error(n, format!("{word} is no {what}")))
        };
        let label = AtomLabel {
            name: rest[2].into(),
            residue: rest[1].into(),
            number: rest[0].into(),
            chain: segment.into(),
            ..AtomLabel::default()
        };
        let is_new = labels.last().is_none_or(|before: &AtomLabel| {
            (&before.chain, &before.number, &before.residue)
                != (&label.chain, &label.number, &label.residue)
        });
        let residue = residues.last().map_or(0, |&r| r + usize::from(is_new));
        residues.push(residue);
        types.push(rest[3]);
        charges.push(number(rest[4], "charge")?);
        masses.push(number(rest[5], "mass")?);
        labels.push(label);
    }

    // A system of Martini's types is of beads; one of a few such types, among CHARMM's, is not.
    let martini = types.iter().filter(|t| bead::is_martini(t)).count();
    let beads: Vec<Option<Bead>> = match 2 * martini > atoms {
        true => (0..atoms)
            .map(|i| Some(Bead::of_type(types[i], masses[i], charges[i])))
            .collect(),
        false => Vec::new(),
    };
    let elements: Vec<Element> = match beads.is_empty() {
        true => (0..atoms)
            .map(|i| weighed(&labels[i].name, &labels[i].residue, masses[i]))
            .collect(),
        false => vec![Element::UNKNOWN; atoms],
    };

    let mut bonds = Vec::new();
    // (a file of atoms alone ends here)
    if let Some(bonded) = header(&mut lines)? {
        let bonded = expect(Some(bonded), "NBOND")?;
        let mut numbers = Vec::with_capacity(2 * bonded.count);
        while numbers.len() < 2 * bonded.count {
            let (n, line) = lines.next().ok_or_else(|| {
                error(
                    bonded.line,
                    format!(
                        "the file ends at its bond {}, of {}",
                        numbers.len() / 2,
                        bonded.count
                    ),
                )
            })?;
            for word in words(line, width) {
                let atom = word
                    .parse::<usize>()
                    .ok()
                    .filter(|&a| (1..=atoms).contains(&a));
                numbers.push(
                    atom.ok_or_else(|| error(n, format!("a bond is of atom {word}, of {atoms}")))?
                        - 1,
                );
            }
        }
        for pair in numbers.as_chunks::<2>().0 {
            let [i, j] = *pair;
            let is_shake = elements[i] == Element::H
                && elements[j] == Element::H
                && is_water(&labels[i].residue);
            let is_elastic = !beads.is_empty()
                && bead::is_elastic(
                    [&labels[i].name, &labels[j].name],
                    [residues[i], residues[j]],
                );
            if i != j && !is_shake && !is_elastic {
                bonds.push((i.min(j) as u32, i.max(j) as u32));
            }
        }
    }
    bonds.sort_unstable();
    bonds.dedup();

    Ok(Trajectory {
        orders: match beads.is_empty() {
            true => dictionary::orders(&labels),
            false => Default::default(),
        },
        labels,
        charges: match charges.iter().all(|&q| q == 0.0) {
            true => Vec::new(),
            false => charges.iter().map(|&q| q as f32).collect(),
        },
        beads,
        bonds,
        states_bonds: true,
        ..Trajectory::single(title, elements, vec![NOWHERE; atoms])
    })
}

/// The next section's header, past blank lines: its count, then its name after a `!`. None where
/// the file ends.
fn header<'a>(
    lines: &mut impl Iterator<Item = (usize, &'a str)>,
) -> Result<Option<Header<'a>>, ParseError> {
    let Some((n, line)) = lines.find(|(_, line)| !line.trim().is_empty()) else {
        return Ok(None);
    };
    let mut words = line.split_whitespace();
    let count = words.next().and_then(|w| w.parse::<usize>().ok());
    let name = words.next().and_then(|w| w.strip_prefix('!'));
    match (count, name) {
        (Some(count), Some(name)) => Ok(Some(Header {
            line: n,
            count,
            name: name.trim_end_matches(|c: char| !c.is_ascii_alphanumeric()),
        })),
        _ => Err(error(
            n,
            "a section begins with its count and its name, as 12 !NATOM",
        )),
    }
}

/// `header`, which must be the section `name`'s.
fn expect<'a>(header: Option<Header<'a>>, name: &str) -> Result<Header<'a>, ParseError> {
    match header {
        Some(header) if header.name == name => Ok(header),
        Some(header) => Err(error(
            header.line,
            format!("!{name} should be here, and !{} is", header.name),
        )),
        None => Err(error(0, format!("the file ends before its !{name}"))),
    }
}

/// A line's numbers: its words, or, where a number is as wide as its column and runs into the next
/// one, its columns of `width`.
fn words(line: &str, width: usize) -> Vec<&str> {
    let words: Vec<&str> = line.split_whitespace().collect();
    match words.iter().all(|w| w.len() < width) {
        true => words,
        false => (0..line.len().div_ceil(width))
            .filter_map(|k| line.get(k * width..((k + 1) * width).min(line.len())))
            .map(str::trim)
            .filter(|w| !w.is_empty())
            .collect(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bead::Kind;

    /// A water and a sodium, as psfgen writes them.
    const SALTED: &str = "PSF CMAP

       1 !NTITLE
 REMARKS a water and a sodium

       4 !NATOM
       1 W    1    TIP3 OH2  OT    -0.834000       15.9994           0
       2 W    1    TIP3 H1   HT     0.417000        1.0080           0
       3 W    1    TIP3 H2   HT     0.417000        1.0080           0
       4 I    1    SOD  SOD  SOD    1.000000       22.9898           0

       3 !NBOND: bonds
       1       2       1       3       2       3

       1 !NTHETA: angles
       2       1       3
";

    #[test]
    fn a_psf_says_who_its_atoms_are_and_what_is_bonded_to_what() {
        let read = parse(SALTED).expect("read");
        let symbols: Vec<&str> = read.elements.iter().map(|e| e.symbol()).collect();
        assert_eq!(symbols, ["O", "H", "H", "Na"]);
        let label = |i: usize| read.labels[i].to_string();
        assert_eq!(label(0), "OH2 TIP3 1 W");
        assert_eq!(label(3), "SOD SOD 1 I");
        assert_eq!(read.charges, [-0.834, 0.417, 0.417, 1.0]);
        // (the hydrogens' bond holds a water's angle, and is no bond)
        assert_eq!(read.bonds, [(0, 1), (0, 2)]);
        assert!(read.states_bonds);
        assert_eq!(read.frames.first().comment, "a water and a sodium");
        assert!(
            !read.frames.first().has(0),
            "it says nothing of where they are"
        );
    }

    #[test]
    fn its_atoms_are_read_however_wide_their_columns_are() {
        let wide = SALTED
            .replacen("PSF CMAP", "PSF EXT CMAP XPLOR", 1)
            .replace(
                "       1 W    1    TIP3 OH2  OT ",
                "         1 WATER    1        TIP3     OH2      OT     ",
            );
        let read = parse(&wide).expect("read");
        assert_eq!(read.labels[0].chain.as_str(), "WATER");
        assert_eq!(read.elements[0], Element::O);
        // An atom of no segment has a word fewer.
        let alone = SALTED.replace("       4 I    1    SOD ", "       4      1    SOD ");
        let read = parse(&alone).expect("read");
        assert_eq!(read.labels[3].to_string(), "SOD SOD 1");
        // Numbers as wide as their columns run into each other.
        assert_eq!(words("       112345678       3", 8), ["1", "12345678", "3"]);
        assert_eq!(words("  1  2", 8), ["1", "2"]);
    }

    #[test]
    fn a_psf_that_says_what_it_has_not_is_refused() {
        let refused = |text: &str| parse(text).expect_err("refused").to_string();
        assert!(refused("REMARKS no psf\n").contains("PSF"));
        assert!(refused(&SALTED.replace("!NATOM", "!NATOMS")).contains("NATOM"));
        assert!(refused(&SALTED.replace("       4 !NATOM", "       5 !NATOM")).contains("atom 5"));
        assert!(refused(&SALTED.replace("2       3\n", "2       9\n")).contains("atom 9"));
        assert!(refused(&SALTED.replace("22.9898", "heavy")).contains("mass"));
        assert!(refused(&SALTED.replace("       4 I ", "       7 I ")).contains("numbered"));
        // A file of atoms alone has no bonds.
        let atoms = &SALTED[..SALTED.find("       3 !NBOND").expect("its bonds")];
        assert!(parse(atoms).expect("read").bonds.is_empty());
    }

    #[test]
    fn a_psf_of_martini_s_types_is_of_beads_and_of_no_elastic_network() {
        let text = "PSF

       0 !NTITLE

       4 !NATOM
       1 PROA 1    GLY  BB   SP1    0.000000       72.0000           0
       2 PROA 2    ALA  BB   SP2    0.000000       72.0000           0
       3 PROA 2    ALA  SC1  TC3    0.000000       36.0000           0
       4 PROA 3    GLY  BB   SP1    0.000000       72.0000           0

       4 !NBOND: bonds
       1       2       2       3       2       4       1       4
";
        let read = parse(text).expect("read");
        assert!(read.elements.iter().all(|&e| e == Element::UNKNOWN));
        let sc1 = read.bead(2).expect("a bead");
        assert_eq!(sc1.kind, Some(Kind::Apolar));
        assert_eq!(read.bead(0).expect("a bead").kind, Some(Kind::Polar));
        assert_eq!(
            read.bonds,
            [(0, 1), (1, 2), (1, 3)],
            "BB 1 to BB 3 is elastic"
        );
    }
}
