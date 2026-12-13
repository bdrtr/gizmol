//! Amber's topology (`.prmtop`, `.parm7`): who the atoms are — their names and residues, elements,
//! charges and bonds — and not where, which its coordinates say ([`super::amber`]): it is opened with
//! one of those after it ([`super::read_over`]).
//!
//! The file is in sections, each a line `%FLAG` and its name, one `%FORMAT` and a Fortran format, such
//! as `(10I8)`, ten numbers of eight columns to a line, then its values. Of those of a large system's
//! force field, most of the file, none is read: only the sections that say who the atoms are.
//!
//! A bond is listed by its atoms' places in a list of all coordinates, three to an atom. Those of a
//! water's two hydrogens, which TIP3P lists for SHAKE to hold the water's angle, are no chemistry, and
//! left out. An element is the one the file states; an older file, which states none, has them worked
//! out from the atoms' names, as a GRO file has.

use std::collections::HashMap;

use super::common::guessed;
use super::{error, ParseError};
use crate::dictionary;
use crate::model::NOWHERE;
use crate::polymer::is_water;
use crate::{AtomLabel, Element, Trajectory};

/// What a charge is multiplied by in the file: the square root of Coulomb's constant in Amber's
/// units, kcal·Å/mol, so that its products are energies.
const CHARGE: f64 = 18.2223;

/// A section's values, unread, and how to read them.
struct Section<'a> {
    /// The line of its `%FLAG`.
    line: usize,
    /// Its lines of values, each with its number.
    values: Vec<(usize, &'a str)>,
    /// The columns of a value.
    width: usize,
}

/// Reads an Amber topology: its atoms, each in no place.
pub fn parse(text: &str) -> Result<Trajectory, ParseError> {
    let sections = sections(text)?;
    let section = |name: &str| {
        sections
            .get(name)
            .ok_or_else(|| error(0, format!("it has no section %FLAG {name}")))
    };
    let pointers = numbers::<i64>(section("POINTERS")?, None)?;
    let pointer = |k: usize, what: &str| {
        let value = pointers.get(k).copied().ok_or_else(|| {
            error(
                section("POINTERS").map_or(0, |s| s.line),
                format!("POINTERS has no {what}"),
            )
        })?;
        usize::try_from(value).map_err(|_| {
            error(
                section("POINTERS").map_or(0, |s| s.line),
                format!("{value} is not the number of {what}"),
            )
        })
    };
    let atoms = pointer(0, "atoms")?;
    let residues = pointer(11, "residues")?;
    if atoms == 0 {
        return Err(error(section("POINTERS")?.line, "it is of no atoms"));
    }
    let names = words(section("ATOM_NAME")?, Some(atoms))?;
    let charges = numbers::<f64>(section("CHARGE")?, Some(atoms))?;
    let numbers_of = sections
        .get("ATOMIC_NUMBER")
        .map(|s| numbers::<i64>(s, Some(atoms)))
        .transpose()?;
    let residue_names = words(section("RESIDUE_LABEL")?, Some(residues))?;
    let firsts = numbers::<i64>(section("RESIDUE_POINTER")?, Some(residues))?;
    let numbered = sections
        .get("RESIDUE_NUMBER")
        .map(|s| numbers::<i64>(s, Some(residues)))
        .transpose()?;
    let chains = sections
        .get("RESIDUE_CHAINID")
        .map(|s| words(s, Some(residues)))
        .transpose()?;

    // Where each residue begins: the first at the first atom, each after the one before.
    let line = section("RESIDUE_POINTER")?.line;
    let mut starts = Vec::with_capacity(residues + 1);
    for (r, &first) in firsts.iter().enumerate() {
        let at = usize::try_from(first - 1).ok().filter(|&at| at < atoms);
        let at = at.ok_or_else(|| {
            error(
                line,
                format!(
                    "residue {} begins at atom {first}, and there are {atoms}",
                    r + 1
                ),
            )
        })?;
        match starts.last() {
            None if at != 0 => {
                return Err(error(
                    line,
                    "the first residue does not begin at the first atom",
                ))
            }
            Some(&before) if at <= before => {
                return Err(error(
                    line,
                    format!("residue {} begins where residue {r} does, or before", r + 1),
                ))
            }
            _ => starts.push(at),
        }
    }
    starts.push(atoms);
    let mut labels = vec![AtomLabel::default(); atoms];
    for r in 0..residues {
        let number = numbered.as_ref().map_or(r as i64 + 1, |numbers| numbers[r]);
        for label in &mut labels[starts[r]..starts[r + 1]] {
            label.residue = residue_names[r].as_str().into();
            label.number = number.to_string().as_str().into();
            label.chain = chains
                .as_ref()
                .map_or("", |chains| chains[r].as_str())
                .into();
        }
    }
    let mut elements = Vec::with_capacity(atoms);
    for (i, label) in labels.iter_mut().enumerate() {
        label.name = names[i].as_str().into();
        let stated = numbers_of
            .as_ref()
            .and_then(|z| u32::try_from(z[i]).ok())
            .filter(|&z| z > 0);
        let element = match stated {
            Some(z) => Element::from_number(z).ok_or_else(|| {
                error(
                    section("ATOMIC_NUMBER").map_or(0, |s| s.line),
                    format!("no element is number {z}"),
                )
            })?,
            None if numbers_of.is_some() => Element::UNKNOWN,
            None => guessed(&label.name, &label.residue),
        };
        elements.push(element);
    }

    let mut bonds = Vec::new();
    for name in ["BONDS_INC_HYDROGEN", "BONDS_WITHOUT_HYDROGEN"] {
        let Some(section) = sections.get(name) else {
            continue;
        };
        let listed = numbers::<i64>(section, None)?;
        if listed.len() % 3 != 0 {
            return Err(error(
                section.line,
                format!(
                    "{name} has {} numbers, and not three to each bond",
                    listed.len()
                ),
            ));
        }
        for bond in listed.as_chunks::<3>().0 {
            let atom = |place: i64| {
                let i = usize::try_from(place)
                    .ok()
                    .filter(|&place| place % 3 == 0)
                    .map(|place| place / 3);
                i.filter(|&i| i < atoms).ok_or_else(|| {
                    error(
                        section.line,
                        format!("a bond is of coordinate {place}, which is no atom's"),
                    )
                })
            };
            let (i, j) = (atom(bond[0])?, atom(bond[1])?);
            let is_shake = elements[i] == Element::H
                && elements[j] == Element::H
                && is_water(&labels[i].residue);
            if i != j && !is_shake {
                bonds.push((i.min(j) as u32, i.max(j) as u32));
            }
        }
    }
    bonds.sort_unstable();
    bonds.dedup();

    let charges: Vec<f32> = charges.iter().map(|q| (q / CHARGE) as f32).collect();
    let title = sections
        .get("TITLE")
        .and_then(|s| s.values.first())
        .map_or("", |(_, l)| l.trim());
    Ok(Trajectory {
        orders: dictionary::orders(&labels),
        labels,
        charges: if charges.iter().all(|&q| q == 0.0) {
            Vec::new()
        } else {
            charges
        },
        bonds,
        states_bonds: true,
        ..Trajectory::single(title, elements, vec![NOWHERE; atoms])
    })
}

/// The file's sections, by name.
fn sections(text: &str) -> Result<HashMap<&str, Section<'_>>, ParseError> {
    let mut sections = HashMap::new();
    let mut current: Option<(&str, Section)> = None;
    for (n, line) in text.lines().enumerate().map(|(i, l)| (i + 1, l)) {
        if let Some(rest) = line.strip_prefix("%FLAG") {
            if let Some((name, section)) = current.take() {
                sections.insert(name, section);
            }
            let section = Section {
                line: n,
                values: Vec::new(),
                width: 0,
            };
            current = Some((rest.trim(), section));
        } else if let Some(format) = line.strip_prefix("%FORMAT") {
            let (name, section) = current
                .as_mut()
                .ok_or_else(|| error(n, "a %FORMAT before any %FLAG"))?;
            section.width = width(format).ok_or_else(|| {
                error(
                    n,
                    format!("`{}` is not a format of {name} that is read", format.trim()),
                )
            })?;
        } else if line.starts_with('%') {
            // (%VERSION, %COMMENT)
        } else if let Some((_, section)) = current.as_mut() {
            section.values.push((n, line));
        } else if !line.trim().is_empty() {
            return Err(error(n, "it does not begin with %VERSION or %FLAG: it is no Amber topology, or one older than Amber 7, which ParmEd writes anew"));
        }
    }
    if let Some((name, section)) = current {
        sections.insert(name, section);
    }
    if sections.is_empty() {
        return Err(error(1, "it has no %FLAG: it is no Amber topology"));
    }
    if let Some((name, section)) = sections.iter().find(|(_, s)| s.width == 0) {
        return Err(error(section.line, format!("%FLAG {name} has no %FORMAT")));
    }
    Ok(sections)
}

/// The columns of a value in a format such as `(10I8)`, `(5E16.8)`, `(20a4)`.
fn width(format: &str) -> Option<usize> {
    let inside = format.trim().strip_prefix('(')?.strip_suffix(')')?;
    let at = inside.find(|c: char| c.is_ascii_alphabetic())?;
    let after = &inside[at + 1..];
    let digits = after.split('.').next()?;
    digits.parse().ok().filter(|&width| width > 0)
}

/// The values of `section` in its columns, each trimmed; `count` of them if it says.
fn fields<'a>(
    section: &Section<'a>,
    count: Option<usize>,
) -> Result<Vec<(usize, &'a str)>, ParseError> {
    let mut fields = Vec::with_capacity(count.unwrap_or(0));
    for &(n, line) in &section.values {
        let mut from = 0;
        while from < line.len() && count.is_none_or(|count| fields.len() < count) {
            let field = line
                .get(from..(from + section.width).min(line.len()))
                .ok_or_else(|| error(n, "a value is cut in a character"))?;
            from += section.width;
            if !field.trim().is_empty() || count.is_some() {
                fields.push((n, field));
            }
        }
    }
    match count {
        Some(count) if fields.len() < count => Err(error(
            section.line,
            format!("{} values where there are {count}", fields.len()),
        )),
        _ => Ok(fields),
    }
}

fn words(section: &Section, count: Option<usize>) -> Result<Vec<String>, ParseError> {
    Ok(fields(section, count)?
        .into_iter()
        .map(|(_, field)| field.trim().to_string())
        .collect())
}

fn numbers<T: std::str::FromStr>(
    section: &Section,
    count: Option<usize>,
) -> Result<Vec<T>, ParseError> {
    let fields = fields(section, count)?;
    let one = |(n, field): (usize, &str)| {
        field
            .trim()
            .parse()
            .map_err(|_| error(n, format!("`{}` is not a number", field.trim())))
    };
    fields.into_iter().map(one).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A water and a sodium ion, as tleap writes them, with a comment of ParmEd's among the sections.
    const WATER: &str = "\
%VERSION  VERSION_STAMP = V0001.000  DATE = 12/13/26  09:23:27
%FLAG TITLE
%FORMAT(20a4)
a water and an ion
%FLAG POINTERS
%FORMAT(10I8)
       4       3       2       0       0       0       0       0       0       0
       5       2       0       0       0       0       0       0       0       0
       0       0       0       0       0       0       0       0       1       0
       0
%FLAG ATOM_NAME
%FORMAT(20a4)
O   H1  H2  Na+
%FLAG CHARGE
%COMMENT in units of the electron's, times 18.2223
%FORMAT(5E16.8)
 -1.51592617E+01  7.57963087E+00  7.57963087E+00  1.82223000E+01
%FLAG ATOMIC_NUMBER
%FORMAT(10I8)
       8       1       1      11
%FLAG RESIDUE_LABEL
%FORMAT(20a4)
WAT Na+
%FLAG RESIDUE_POINTER
%FORMAT(10I8)
       1       4
%FLAG BONDS_INC_HYDROGEN
%FORMAT(10I8)
       0       3       1       0       6       1       3       6       2
%FLAG BONDS_WITHOUT_HYDROGEN
%FORMAT(10I8)

";

    #[test]
    fn who_the_atoms_are() {
        let t = parse(WATER).expect("it reads");
        let symbols: Vec<&str> = t.elements.iter().map(|e| e.symbol()).collect();
        assert_eq!(symbols, ["O", "H", "H", "Na"]);
        let labels: Vec<String> = t.labels.iter().map(ToString::to_string).collect();
        assert_eq!(labels, ["O WAT 1", "H1 WAT 1", "H2 WAT 1", "Na+ Na+ 2"]);
        assert!((t.charges[0] + 0.8319).abs() < 1e-4 && (t.charges[3] - 1.0).abs() < 1e-6);
        // (the hydrogens' bond, which holds the water still, is left out)
        assert_eq!(t.bonds, [(0, 1), (0, 2)]);
        assert!(t.states_bonds);
        assert!(t.frames.first().positions.iter().all(|p| p[0].is_nan()));
        assert_eq!(t.frames.first().comment, "a water and an ion");
    }

    #[test]
    fn without_elements_they_are_worked_out() {
        let older = WATER.replace(
            "%FLAG ATOMIC_NUMBER\n%FORMAT(10I8)\n       8       1       1      11\n",
            "",
        );
        let symbols: Vec<&str> = parse(&older)
            .expect("it reads")
            .elements
            .iter()
            .map(|e| e.symbol())
            .collect();
        assert_eq!(symbols, ["O", "H", "H", "Na"]);
        // A chain and a residue's number, where the file has them, as ParmEd writes them.
        let more = format!("{WATER}%FLAG RESIDUE_NUMBER\n%FORMAT(20I4)\n  12  13\n%FLAG RESIDUE_CHAINID\n%FORMAT(20a4)\nA   B\n");
        assert_eq!(
            parse(&more).expect("it reads").labels[3].to_string(),
            "Na+ Na+ 13 B"
        );
    }

    #[test]
    fn what_is_wrong_is_said_with_its_line() {
        let refused = |from: &str, to: &str| parse(&WATER.replacen(from, to, 1)).expect_err(to);
        let fewer = refused("O   H1  H2  Na+", "O   H1  H2");
        assert_eq!(
            (fewer.line, fewer.message.as_str()),
            (11, "3 values where there are 4")
        );
        let letters = refused("       1       4\n", "       1       x\n");
        assert_eq!(
            (letters.line, letters.message.as_str()),
            (26, "`x` is not a number")
        );
        let backwards = refused("       1       4\n", "       1       9\n");
        assert_eq!(
            backwards.message,
            "residue 2 begins at atom 9, and there are 4"
        );
        let again = refused("       1       4\n", "       1       1\n");
        assert_eq!(
            again.message,
            "residue 2 begins where residue 1 does, or before"
        );
        let between = refused("       3       6       2", "       3       7       2");
        assert_eq!(
            (between.line, between.message.as_str()),
            (27, "a bond is of coordinate 7, which is no atom's")
        );
        let unformatted = refused("%FORMAT(20a4)\nO   H1", "O   H1");
        assert_eq!(
            (unformatted.line, unformatted.message.as_str()),
            (11, "%FLAG ATOM_NAME has no %FORMAT")
        );
        assert!(refused("%FLAG POINTERS", "%FLAG POINTS")
            .message
            .contains("no section %FLAG POINTERS"));
        let other = parse("HETATM    1  O   HOH     1\n").expect_err("a PDB file");
        assert_eq!(other.line, 1);
        assert!(other.message.contains("no Amber topology"));
    }
}
