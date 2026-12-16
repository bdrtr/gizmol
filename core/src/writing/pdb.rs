//! The PDB format written (wwPDB 3.3), in the columns [`crate::formats::pdb`] reads. What does not fit
//! them is not squeezed in, as other programs would read something else there: more than 99,999 atoms, a
//! number over 9999, an atom's name longer than four letters.

use std::fmt::Write;

use super::{Atom, Bond, Kind, List, Residue, MOST_IN_PDB, ROOM};
use crate::secondary::Secondary;

pub(super) fn text(list: &List) -> Result<String, String> {
    let mut text = String::new();
    title(&mut text, &list.title);
    spans(&mut text, list)?;
    if let Some(cell) = &list.cell {
        let ([a, b, c], [alpha, beta, gamma]) = cell.sides();
        let sides = [a, b, c].map(|side| format!("{side:9.3}"));
        if sides.iter().any(|side| side.len() > 9) {
            return Err(too_large("its box's sides"));
        }
        let line = format!(
            "CRYST1{}{alpha:7.2}{beta:7.2}{gamma:7.2} P 1           1",
            sides.concat()
        );
        put(&mut text, &line);
    }
    let mut serials = Vec::new();
    for (model, places) in (1..).zip(&list.models) {
        let is_one = list.models.len() == 1;
        if !is_one {
            put(&mut text, &format!("MODEL     {model:>4}"));
        }
        serials = atoms(&mut text, list, places)?;
        if !is_one {
            put(&mut text, "ENDMDL");
        }
    }
    bonds(&mut text, list, &serials);
    put(&mut text, "END");
    Ok(text)
}

/// Writes the atoms where `places` has them: their numbers, as the ends of the chains take some too.
fn atoms(text: &mut String, list: &List, places: &[[f64; 3]]) -> Result<Vec<usize>, String> {
    let mut serials = Vec::with_capacity(list.atoms.len());
    let mut serial = 0;
    for (k, atom) in list.atoms.iter().enumerate() {
        serial += 1;
        serials.push(serial);
        put(text, &atom_line(list, atom, places[k], serial)?);
        let of = |k: usize| &list.residues[list.atoms[k].residue];
        let (is, next) = (of(k), (k + 1 < list.atoms.len()).then(|| of(k + 1)));
        let goes_on = |next: &Residue| next.kind == Kind::Polymer && next.chain == is.chain;
        if is.kind == Kind::Polymer && !next.is_some_and(goes_on) {
            serial += 1;
            put(text, &format!("TER   {serial:>5}      {}", who(list, is)?));
        }
    }
    // (the ends of the chains have numbers too)
    if serial > MOST_IN_PDB {
        return Err(too_large(&format!("{} atoms", list.atoms.len())));
    }
    Ok(serials)
}

fn too_large(what: &str) -> String {
    format!("PDB has no room for {what}: {ROOM}")
}

/// Adds `line`, as long as the format has them.
fn put(text: &mut String, line: &str) {
    let _ = writeln!(text, "{line:<80}");
}

fn title(text: &mut String, title: &str) {
    const WIDE: usize = 69;
    let mut lines: Vec<String> = Vec::new();
    for word in title.split_whitespace() {
        match lines.last_mut() {
            Some(line) if line.len() + 1 + word.len() <= WIDE => {
                line.push(' ');
                line.push_str(word);
            }
            _ => lines.push(word.chars().take(WIDE).collect()),
        }
    }
    for (k, line) in lines.iter().enumerate().take(99) {
        match k {
            0 => put(text, &format!("TITLE     {line}")),
            k => put(text, &format!("TITLE   {:>2} {line}", k + 1)),
        }
    }
}

/// A residue as the records have it, from column 18 of an atom's to 27: name, chain, number and the
/// letter after that.
fn who(list: &List, residue: &Residue) -> Result<String, String> {
    // (a fourth letter where CHARMM writes one)
    let name = format!("{:<4}", format!("{:>3}", residue.name));
    let chain = match list.chains[residue.chain].name.as_str() {
        "" => " ",
        chain => chain,
    };
    if residue.number.len() > 4 {
        return Err(too_large(&format!(
            "a residue's number like {}",
            residue.number
        )));
    }
    let insertion = residue.insertion.unwrap_or(' ');
    Ok(format!("{name}{chain}{:>4}{insertion}", residue.number))
}

fn atom_line(list: &List, atom: &Atom, place: [f64; 3], serial: usize) -> Result<String, String> {
    let residue = &list.residues[atom.residue];
    let record = match residue.kind == Kind::Polymer && residue.is_standard {
        true => "ATOM",
        false => "HETATM",
    };
    let symbol = atom.element.symbol().to_uppercase();
    // An element of one letter is in the second column, which tells an alpha carbon from calcium.
    let name = match (atom.name.len(), symbol.len()) {
        (0..=3, 1) => format!(" {:<3}", atom.name),
        (0..=4, _) => format!("{:<4}", atom.name),
        _ => return Err(too_large(&format!("an atom's name like {}", atom.name))),
    };
    let places = place.map(|v| format!("{v:8.3}"));
    if places.iter().any(|place| place.len() > 8) {
        return Err(too_large("an atom so far from the origin"));
    }
    let charge = match atom.charge {
        0 => String::new(),
        q if q.abs() > 9 => String::new(),
        q => format!("{}{}", q.abs(), if q < 0 { '-' } else { '+' }),
    };
    Ok(format!(
        "{record:<6}{serial:>5} {name}{}{}   {}{}{}          {symbol:>2}{charge}",
        atom.alternate.unwrap_or(' '),
        who(list, residue)?,
        places.concat(),
        within(atom.occupancy),
        within(atom.b_factor),
    ))
}

/// `value` in six columns: with two decimals, or as many as there is room for.
fn within(value: f32) -> String {
    let mut written = (0..=2).rev().map(|decimals| format!("{value:6.decimals$}"));
    // (a number of more digits than that is no B factor)
    written
        .find(|text| text.len() <= 6)
        .unwrap_or_else(|| format!("{:6.2}", 0.0))
}

fn spans(text: &mut String, list: &List) -> Result<(), String> {
    let of_kind = |kind| list.spans.iter().filter(move |span| span.kind == kind);
    let ends = |ends: [usize; 2]| ends.map(|k| who(list, &list.residues[k]));
    for (k, span) in (1..).zip(of_kind(Secondary::Helix)) {
        let [first, last] = ends(span.ends);
        let length = span.ends[1].abs_diff(span.ends[0]) + 1;
        let (first, last) = (apart(&first?), apart(&last?));
        // (the numbers have three columns, and begin again)
        let k = (k - 1) % 999 + 1;
        let line = format!("HELIX  {k:>3} {k:>3} {first} {last} 1{:30}{length:>6}", "");
        put(text, &line);
    }
    for (k, span) in (1..).zip(of_kind(Secondary::Sheet)) {
        let [first, last] = ends(span.ends);
        let (first, last) = (joined(&first?), joined(&last?));
        let k = (k - 1) % 999 + 1;
        // Which strands lie side by side the files' spans do not say: each is a sheet of its own.
        put(text, &format!("SHEET    1 {k:>3} 1 {first} {last} 0"));
    }
    Ok(())
}

/// A residue as [`who`] writes it, as a HELIX record has it: a blank between its chain and number.
fn apart(who: &str) -> String {
    let (named, number) = who.split_at(5);
    format!("{} {} {number}", &named[..3], &named[4..])
}

/// The same as a SHEET record has it: none.
fn joined(who: &str) -> String {
    let (named, number) = who.split_at(5);
    format!("{} {}{number}", &named[..3], &named[4..])
}

fn bonds(text: &mut String, list: &List, serials: &[usize]) {
    let mut partners: Vec<(usize, usize)> = Vec::new();
    for Bond { ends: [a, b], .. } in list.bonds.iter().filter(|bond| !bond.is_known) {
        partners.extend([(serials[*a], serials[*b]), (serials[*b], serials[*a])]);
    }
    partners.sort_unstable();
    for of_one in partners.chunk_by(|a, b| a.0 == b.0) {
        for four in of_one.chunks(4) {
            let others = four.iter().map(|(_, other)| format!("{other:>5}"));
            put(
                text,
                &format!("CONECT{:>5}{}", four[0].0, others.collect::<String>()),
            );
        }
    }
}
