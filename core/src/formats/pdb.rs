//! The PDB format (wwPDB 3.3): fixed columns, one record per line. What is read:
//!
//! - `ATOM` and `HETATM`: the atoms. The element is columns 77–78; a file that leaves them blank
//!   (older than 2007, or from a program that skips them) has it taken from the atom's name,
//!   columns 13–16, as the format intends: a one-letter element in column 14 (` CA ` is an alpha
//!   carbon), a two-letter one from column 13 when the name is that symbol alone (`CA  ` is
//!   calcium, `FE  ` iron). A program that writes every name from column 13, its alpha carbons too,
//!   tells nothing by where they are: then it is the element atoms of that name are of. Deuterium and tritium (`D`, `T`) are drawn as hydrogen. Who the atom
//!   is: its name (13–16), residue (18–20, and 21 where CHARMM and NAMD write a name of four
//!   letters there: `TIP3`), chain (22), residue number and insertion code (23–27).
//!   Its B factor is columns 61–66, 0 where they hold no number; in a file whose title says it is
//!   AlphaFold's prediction, they are its confidence.
//! - Alternate locations (column 17): a disordered atom is listed once per place it was modelled.
//!   Of each residue the first letter listed is kept and the others are left out, so each atom is
//!   drawn once; or all are read, each atom with its letter. How much of the crystal has it there is
//!   in columns 55–60, all of it where they hold no number.
//! - `MODEL` … `ENDMDL`: one frame each — an NMR ensemble or a trajectory. Every model must hold
//!   the same atoms as the first; one that differs is an error, with its line.
//! - `CONECT`: bonds the file states, drawn with the ones found from distances. A serial number
//!   that names no atom (one left out above, or a number past 99999 written in hybrid-36) is
//!   skipped: these records only add bonds.
//! - `HELIX` and `SHEET`: the helices and strands, from their first residue to their last (chain,
//!   number and insertion code: columns 20, 22–26 and 32, 34–38 of a helix; 22, 23–27 and 33,
//!   34–38 of a strand). A record whose ends are in two chains is passed over.
//! - `REMARK 350`: the biological assemblies ([`crate::assembly`]) — each `BIOMOLECULE`, what the
//!   authors or a program say it is, and the `BIOMT` operations applied to the chains named before
//!   them.
//! - `CRYST1`: the box, of every model after it until another, as a simulation's writer gives each
//!   its own. It is a crystal's in a file that says how its structure was found (`EXPDTA`) or whose
//!   space group is not `P 1`, else a simulation's.
//!   Its space group, and whether the atoms are on its usual axes (`SCALEn`), are for what the
//!   crystal has beside them ([`crate::crystal`]).
//! - `TITLE`: the frames' comment.
//!
//! The format states no bond orders: the standard residues' double bonds are the dictionary's
//! ([`crate::dictionary`]), and a ligand's bonds are single.
//!
//! A coarse-grained system, as martinize2 and insane write one, is told by how far apart its atoms
//! are, and is of beads ([`crate::bead`]).
//!
//! Everything else (`HEADER`, the other `REMARK`s, `TER`, …) is passed over, and `END` ends the
//! file. A coordinate that is not a number, or a line too short to hold the coordinates, is an
//! error with its line number.

use std::collections::HashMap;

use super::common::{assemble, gather, guessed, ion, stated_cell, symbol, Alternates, Model};
use super::{error, ParseError};
use crate::assembly::{Assembly, Operation};
use crate::conformations::Conformations;
use crate::crystal::Crystal;
use crate::model::Archived;
use crate::secondary::{Secondary, Span};
use crate::{bead, dictionary};
use crate::{AtomLabel, Element, Filling, Trajectory};

/// Who an `ATOM` or `HETATM` record's atom is: its name (columns 13–16), its conformation's letter
/// (17), its residue's name (18–21: the format's 18–20, and a fourth letter where CHARMM writes
/// one), chain (22), number (23–26) and insertion code (27).
fn label(line: &str) -> AtomLabel {
    let part = |from, to| columns(line, from, to).trim();
    AtomLabel {
        name: part(13, 16).into(),
        residue: part(18, 21).into(),
        number: match part(27, 27) {
            "" => part(23, 26).into(),
            code => format!("{}{code}", part(23, 26)).into(),
        },
        chain: part(22, 22).into(),
        alternate: part(17, 17).chars().next(),
    }
}

/// A HELIX or SHEET record's helix or strand. `first` and `last` are where its ends are written:
/// each `[chain, number from, number to, insertion code]`, in the specification's columns.
fn span(line: &str, kind: Secondary, first: [usize; 4], last: [usize; 4]) -> Option<Span> {
    let residue = |[chain, from, to, code]: [usize; 4]| {
        let number = columns(line, from, to).trim().to_string() + columns(line, code, code).trim();
        (columns(line, chain, chain).trim().to_string(), number)
    };
    let ((chain, first), (end_chain, last)) = (residue(first), residue(last));
    (!first.is_empty() && !last.is_empty() && chain == end_chain).then_some(Span {
        structure: 0,
        kind,
        chain,
        first,
        last,
    })
}

/// Columns `from..=to`, numbered from 1 as the specification numbers them; as much of them as the
/// line has.
fn columns(line: &str, from: usize, to: usize) -> &str {
    let end = to.min(line.len());
    line.get(from - 1..end).unwrap_or("")
}

/// Whether a file writes every atom's name from column 13, whatever the element: it writes an alpha
/// carbon where calcium is written.
fn is_left_justified(text: &str) -> bool {
    let atoms = text.lines().filter(|line| line.starts_with("ATOM"));
    let names = atoms.map(|line| (columns(line, 13, 16), columns(line, 18, 21).trim()));
    let mut alphas = names.filter(|(name, residue)| name.trim() == "CA" && *residue != "CA");
    alphas.next().is_some_and(|(name, _)| name.starts_with('C'))
}

/// An atom's element; its name is of no help in columns where a file `is_left_justified`.
fn element(line: &str, n: usize, is_left_justified: bool) -> Result<Element, ParseError> {
    let stated = columns(line, 77, 78).trim();
    if !stated.is_empty() {
        return symbol(stated).ok_or_else(|| {
            error(
                n,
                format!("columns 77–78 hold `{stated}`, not an element symbol"),
            )
        });
    }
    let name = columns(line, 13, 16);
    let trimmed = name.trim();
    let residue = columns(line, 18, 21).trim();
    if let Some(e) = ion(trimmed, residue) {
        return Ok(e);
    }
    if is_left_justified && trimmed.contains(|c: char| c.is_ascii_alphabetic()) {
        return Ok(guessed(trimmed, residue));
    }
    let two_letter = name.starts_with(|c: char| c.is_ascii_alphabetic()) && trimmed.len() == 2;
    if two_letter {
        if let Some(e) = symbol(trimmed) {
            return Ok(e);
        }
    }
    trimmed
        .chars()
        .find(|c| c.is_ascii_alphabetic())
        // (a site of none, such as the fourth of a water model, `MW`)
        .map(|c| symbol(&c.to_string()).unwrap_or(Element::UNKNOWN))
        .ok_or_else(|| {
            error(
                n,
                format!("no element in columns 77–78 and none in the atom name `{name}`"),
            )
        })
}

fn coordinates(line: &str, n: usize) -> Result<[f64; 3], ParseError> {
    if line.len() < 54 {
        return Err(error(
            n,
            "the line ends before its coordinates (columns 31–54)",
        ));
    }
    let mut xyz = [0.0; 3];
    for (k, from) in [31, 39, 47].into_iter().enumerate() {
        let field = columns(line, from, from + 7);
        let value: f64 = field.trim().parse().map_err(|_| {
            error(
                n,
                format!(
                    "columns {from}–{} hold `{}`, not a coordinate",
                    from + 7,
                    field.trim()
                ),
            )
        })?;
        if !value.is_finite() {
            return Err(error(
                n,
                format!("`{}` is not a finite coordinate", field.trim()),
            ));
        }
        xyz[k] = value;
    }
    Ok(xyz)
}

/// The assemblies the `REMARK 350` records `lines` (what follows the number) state, of atoms in
/// `chains`. One with an operation that cannot be read is left out: a part of a molecule would be
/// taken for the whole.
fn assemblies(lines: &[&str], chains: &[&str]) -> Vec<Assembly> {
    let mut made: Vec<Option<Assembly>> = Vec::new();
    // The chains the operations that follow are for, and the rows of the one being read.
    let mut listed: Vec<&str> = Vec::new();
    let mut rows: Vec<[f64; 4]> = Vec::new();
    for line in lines {
        let line = line.trim();
        let (key, value) = line.split_once(':').unwrap_or((line, ""));
        let names = value.split(',').map(str::trim).filter(|c| !c.is_empty());
        // A blank chain is written NULL.
        let names = names.map(|c| if c == "NULL" { "" } else { c });
        match key.trim() {
            "BIOMOLECULE" => {
                made.push(Some(Assembly::new(value.trim(), "")));
                listed.clear();
                rows.clear();
            }
            "APPLY THE FOLLOWING TO CHAINS" => listed = names.collect(),
            "AND CHAINS" => listed.extend(names),
            unit if unit.ends_with("BIOLOGICAL UNIT") || unit.ends_with("QUATERNARY STRUCTURE") => {
                if let Some(Some(assembly)) = made.last_mut() {
                    assembly.details = value.trim().to_lowercase();
                }
            }
            row if row.starts_with("BIOMT") => {
                let Some(last) = made.last_mut() else {
                    continue;
                };
                // `BIOMT2   1  0.000000  1.000000  0.000000        0.00000`
                let numbers = row.split_whitespace().skip(2).map(str::parse::<f64>);
                let numbers = numbers.collect::<Result<Vec<f64>, _>>().ok();
                let numbers = numbers.and_then(|n| <[f64; 4]>::try_from(n).ok());
                let expected = format!("BIOMT{}", rows.len() + 1);
                match numbers.filter(|_| row.starts_with(&expected)) {
                    Some(numbers) => rows.push(numbers),
                    None => *last = None,
                }
                if let ([a, b, c], Some(assembly)) = (&rows[..], last.as_mut()) {
                    let operation = Operation {
                        rotation: [a, b, c].map(|r| [r[0], r[1], r[2]]),
                        translation: [a, b, c].map(|r| r[3]),
                    };
                    match operation.is_rigid() {
                        true => {
                            assembly.add(operation, chains.len(), |i| listed.contains(&chains[i]))
                        }
                        false => *last = None,
                    }
                    rows.clear();
                }
            }
            _ => {}
        }
    }
    let made = made.into_iter().flatten();
    made.filter(|a| a.atom_count() > 0).collect()
}

/// The entry of the Electron Microscopy Data Bank that a `REMARK 900` line names.
fn volume(line: &str) -> Option<String> {
    let (_, related) = line.split_once("RELATED ID:")?;
    let (id, archive) = related.split_once("RELATED DB:")?;
    (archive.trim() == "EMDB").then(|| id.trim().to_string())
}

/// Reads a PDB file: its atoms, one frame per model, its CONECT bonds, its helices and strands,
/// and its assemblies. Of a residue in several conformations, the first.
pub fn parse(text: &str) -> Result<Trajectory, ParseError> {
    read(text, Conformations::First)
}

/// The same with every conformation of its residues.
pub fn parse_all(text: &str) -> Result<Trajectory, ParseError> {
    read(text, Conformations::All)
}

fn read(text: &str, conformations: Conformations) -> Result<Trajectory, ParseError> {
    let mut title = String::new();
    let mut models: Vec<Model> = Vec::new();
    let mut open: Option<Model> = None;
    let mut alternates = Alternates::new(conformations);
    // How many atoms the first model lists, those that are left out too.
    let mut listed = 0;
    // Serial → index in the first model; `None` once a serial is seen twice (some programs
    // wrap the numbers past 99999), so that a CONECT naming it is not given to the wrong atom.
    let mut serials: HashMap<u32, Option<u32>> = HashMap::new();
    let mut conect: Vec<&str> = Vec::new();
    let mut secondary = Vec::new();
    let mut remark_350: Vec<&str> = Vec::new();
    let (mut id, mut volumes) = ("", Vec::new());
    let is_left_justified = is_left_justified(text);
    let (mut cell, mut is_crystal) = (None, false);
    let mut group = String::new();
    let mut axes = [[f64::NAN; 4]; 3];

    for (i, line) in text.lines().enumerate() {
        let n = i + 1;
        let line = line.trim_end_matches('\r');
        match columns(line, 1, 6).trim_end() {
            "TITLE" => {
                let part = columns(line, 11, 80).trim();
                if !part.is_empty() {
                    if !title.is_empty() {
                        title.push(' ');
                    }
                    title += part;
                }
            }
            "HEADER" => id = columns(line, 63, 66),
            "EXPDTA" => is_crystal = true,
            "CRYST1" => {
                let number = |(from, to)| columns(line, from, to).trim().parse::<f64>();
                let [a, b, c] = [(7, 15), (16, 24), (25, 33)].map(number);
                let [alpha, beta, gamma] = [(34, 40), (41, 47), (48, 54)].map(number);
                cell = match (a, b, c, alpha, beta, gamma) {
                    (Ok(a), Ok(b), Ok(c), Ok(alpha), Ok(beta), Ok(gamma)) => {
                        stated_cell([a, b, c], [alpha, beta, gamma])
                    }
                    _ => None,
                };
                group = columns(line, 56, 66).trim().to_string();
                is_crystal |= !["", "P1"].contains(&group.replace(' ', "").as_str());
            }
            record @ ("SCALE1" | "SCALE2" | "SCALE3") => {
                let number = |(from, to)| columns(line, from, to).trim().parse::<f64>();
                let row = [(11, 20), (21, 30), (31, 40), (46, 55)].map(number);
                let place = usize::from(record.as_bytes()[5] - b'1');
                axes[place] = row.map(|number| number.unwrap_or(f64::NAN));
            }
            "MODEL" => {
                if open.is_some() {
                    return Err(error(n, "MODEL before the last model's ENDMDL"));
                }
                let serial = columns(line, 11, 14).trim();
                open = Some(Model::new(
                    (!serial.is_empty()).then(|| serial.to_string()),
                    n,
                ));
            }
            "ENDMDL" => match open.take() {
                Some(model) => models.push(model),
                None => return Err(error(n, "ENDMDL without a MODEL")),
            },
            "ATOM" | "HETATM" => {
                let place = listed;
                listed += u32::from(models.is_empty());
                let letter = columns(line, 17, 17);
                let residue = [(22, 22), (23, 26), (27, 27)];
                let residue = residue.map(|(from, to)| columns(line, from, to));
                if !letter.trim().is_empty() && !alternates.reads(residue, letter) {
                    continue;
                }
                let element = element(line, n, is_left_justified)?;
                let xyz = coordinates(line, n)?;
                let model = open.get_or_insert_with(|| Model::new(None, n));
                if models.is_empty() {
                    model.labels.push(label(line));
                    let b = columns(line, 61, 66).trim().parse::<f32>();
                    model
                        .b_factors
                        .push(b.ok().filter(|b| b.is_finite()).unwrap_or(0.0));
                    let occupancy = columns(line, 55, 60).trim().parse::<f32>().ok();
                    model.occupancies.push(occupancy.unwrap_or(1.0));
                    model.places.push(place);
                    let index = model.elements.len() as u32;
                    if let Ok(serial) = columns(line, 7, 11).trim().parse::<u32>() {
                        serials
                            .entry(serial)
                            .and_modify(|seen| *seen = None)
                            .or_insert(Some(index));
                    }
                }
                model.elements.push(element);
                model.positions.push(xyz);
                model.cell = cell;
            }
            "REMARK" if columns(line, 8, 10) == "350" => {
                remark_350.push(line.get(10..).unwrap_or(""));
            }
            "REMARK" if columns(line, 8, 10) == "900" => volumes.extend(volume(line)),
            "CONECT" => conect.push(line),
            "HELIX" => secondary.extend(span(
                line,
                Secondary::Helix,
                [20, 22, 25, 26],
                [32, 34, 37, 38],
            )),
            "SHEET" => secondary.extend(span(
                line,
                Secondary::Sheet,
                [22, 23, 26, 27],
                [33, 34, 37, 38],
            )),
            "END" => break,
            _ => {}
        }
    }
    // A file with atoms and no MODEL records, or whose last model has no ENDMDL.
    if let Some(model) = open.take() {
        models.push(model);
    }
    if is_crystal {
        for model in &mut models {
            model.cell = model.cell.map(|cell| cell.filled(Filling::Crystal));
        }
    }

    if let Some(order) = gather(&mut models) {
        let mut now = vec![0; order.len()];
        (0..).zip(&order).for_each(|(k, &i)| now[i as usize] = k);
        let found = serials.values_mut().flatten();
        found.for_each(|index| *index = now[*index as usize]);
    }
    let index = |field: &str| {
        let serial = field.trim().parse::<u32>().ok()?;
        serials.get(&serial).copied().flatten()
    };
    let stated = conect.into_iter().flat_map(|line| {
        let a = index(columns(line, 7, 11));
        [12, 17, 22, 27]
            .into_iter()
            .filter_map(move |from| Some((a?, index(columns(line, from, from + 4))?)))
    });
    let mut trajectory = assemble(models, &title, stated, secondary, "ATOM or HETATM records")?;
    trajectory.alternates = alternates.count();
    trajectory.orders = dictionary::orders(&trajectory.labels);
    let chains: Vec<&str> = trajectory.labels.iter().map(|l| l.chain.as_str()).collect();
    trajectory.assemblies = assemblies(&remark_350, &chains);
    trajectory.archived = Archived::stated(id, volumes);
    let cell = trajectory.frames.first().cell;
    let has_axes = axes.iter().flatten().all(|v| v.is_finite());
    trajectory.crystal = Crystal::stated(&group, cell, has_axes.then_some(axes));
    let title = title.to_ascii_uppercase();
    trajectory.confidence = title.contains("ALPHAFOLD") && title.contains("PREDICTION");
    bead::tell(&mut trajectory);
    Ok(trajectory)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn it_says_which_entry_it_is_and_which_maps_there_are() {
        let crambin = parse(include_str!("../../tests/data/1crn.pdb")).expect("it reads");
        let archived = crambin.archived.expect("it says so");
        assert_eq!((archived.id.as_str(), archived.maps.len()), ("1CRN", 0));
        let atom = "ATOM      1  CA  GLY A   1       0.000   0.000   0.000  1.00  1.00           C";
        assert_eq!(parse(atom).expect("it reads").archived, None);
        let related = "\
REMARK 900 RELATED ENTRIES
REMARK 900 RELATED ID: 7A6A   RELATED DB: PDB
REMARK 900 RELATED ID: EMD-11638   RELATED DB: EMDB
";
        let t = parse(&format!("{related}{atom}")).expect("it reads");
        assert_eq!(t.archived.expect("it says so").maps, ["EMD-11638"]);
    }

    #[test]
    fn b_factors_are_read_and_a_prediction_s_are_its_confidence() {
        let t = parse(include_str!("../../tests/data/1crn.pdb")).expect("crambin reads");
        assert_eq!((t.b_factors.len(), t.b_factors[0]), (327, 13.79));
        assert!(!t.confidence);
        let atom = |b: &str| {
            format!(
                "ATOM      1  CA  GLY A   1       0.000   0.000   0.000  1.00{b:>6}           C"
            )
        };
        let of = |text: &str| {
            let t = parse(text).expect("it reads");
            (t.b_factors, t.confidence)
        };
        // No number there, or 0 for every atom: the file gives none.
        assert_eq!(of(&atom("")), (vec![], false));
        assert_eq!(of(&atom("0.00")), (vec![], false));
        let title = "TITLE     ALPHAFOLD MONOMER V2.0 PREDICTION FOR CRAMBIN (P01542)";
        assert_eq!(
            of(&format!("{title}\n{}", atom("91.50"))),
            (vec![91.5], true)
        );
    }

    /// An ATOM or HETATM record in the specification's columns.
    fn atom(
        record: &str,
        serial: u32,
        name: &str,
        alt: char,
        residue: &str,
        xyz: [f64; 3],
        element: &str,
    ) -> String {
        let [x, y, z] = xyz;
        format!(
            "{record:<6}{serial:>5} {name:4}{alt}{residue:>3} A{seq:>4}    {x:>8.3}{y:>8.3}{z:>8.3}{occ:>6.2}{b:>6.2}          {element:>2}",
            seq = 1,
            occ = 1.0,
            b = 10.0,
        )
    }

    #[test]
    fn assemblies_are_read_from_remark_350() {
        let line = |chain: char, x: f64| {
            let atom = atom("ATOM", 1, " CA ", ' ', "GLY", [x, 0.0, 0.0], "C");
            atom.replacen("GLY A", &format!("GLY {chain}"), 1)
        };
        // Two biomolecules: chain A twice, as the archive writes it, and B where it is, with C's
        // moved copy. The third's last row is no row, and the fourth stretches A.
        let remarks = "\
REMARK 350
REMARK 350 COORDINATES FOR A COMPLETE MULTIMER REPRESENTING THE KNOWN
REMARK 350 BIOMOLECULE: 1
REMARK 350 AUTHOR DETERMINED BIOLOGICAL UNIT: DIMERIC
REMARK 350 APPLY THE FOLLOWING TO CHAINS: A
REMARK 350   BIOMT1   1  1.000000  0.000000  0.000000        0.00000
REMARK 350   BIOMT2   1  0.000000  1.000000  0.000000        0.00000
REMARK 350   BIOMT3   1  0.000000  0.000000  1.000000        0.00000
REMARK 350   BIOMT1   2 -1.000000  0.000000  0.000000       10.00000
REMARK 350   BIOMT2   2  0.000000 -1.000000  0.000000        0.00000
REMARK 350   BIOMT3   2  0.000000  0.000000  1.000000        0.00000
REMARK 350 BIOMOLECULE: 2
REMARK 350 APPLY THE FOLLOWING TO CHAINS: B,
REMARK 350                    AND CHAINS: C
REMARK 350   BIOMT1   1  1.000000  0.000000  0.000000      100.00000
REMARK 350   BIOMT2   1  0.000000  1.000000  0.000000        0.00000
REMARK 350   BIOMT3   1  0.000000  0.000000  1.000000        0.00000
REMARK 350 BIOMOLECULE: 3
REMARK 350 APPLY THE FOLLOWING TO CHAINS: A
REMARK 350   BIOMT1   1  1.000000  0.000000  0.000000        0.00000
REMARK 350   BIOMT2   1  0.000000  1.000000  0.000000        0.00000
REMARK 350   BIOMT3   1  0.000000  0.000000  ********        0.00000
REMARK 350 BIOMOLECULE: 4
REMARK 350 APPLY THE FOLLOWING TO CHAINS: A
REMARK 350   BIOMT1   1  1.000000  0.000000  0.000000        0.00000
REMARK 350   BIOMT2   1  0.000000  1.000000  0.000000        0.00000
REMARK 350   BIOMT3   1  0.000000  0.000000  2.000000        0.00000";
        let file = [
            remarks.into(),
            line('A', 1.0),
            line('B', 2.0),
            line('C', 3.0),
        ];
        let t = parse(&file.join("\n")).expect("it reads");
        let said: Vec<(&str, &str)> = t
            .assemblies
            .iter()
            .map(|a| (a.name.as_str(), a.details.as_str()))
            .collect();
        assert_eq!(said, [("1", "dimeric"), ("2", "")]);
        let xs = |which| -> Vec<f64> {
            let made = t.assembled(which);
            made.frames.at(0).positions.iter().map(|p| p[0]).collect()
        };
        assert_eq!((xs(0), xs(1)), (vec![1.0, 9.0], vec![102.0, 103.0]));
    }

    #[test]
    fn helices_and_strands_are_read_from_their_columns() {
        // As the specification places them, with an insertion code on a strand's first residue.
        let helix = format!(
            "HELIX  {:>3} {:>3} {:>3} {} {:>4}{} {:>3} {} {:>4}{}{:>2}",
            1, "H1", "ILE", "A", 7, " ", "PRO", "A", 19, " ", 1
        );
        let sheet = format!(
            "SHEET  {:>3} {:>3}{:>2} {:>3} {}{:>4}{} {:>3} {}{:>4}{}{:>2}",
            1, "S1", 2, "THR", "B", 52, "A", "CYS", "B", 60, " ", 0
        );
        // A helix from one chain into another is no helix.
        let across = helix.replacen("PRO A", "PRO B", 1);
        let atom = atom("ATOM", 1, " CA ", ' ', "GLY", [0.0; 3], "C");
        let t = parse(&[helix, sheet, across, atom].join("\n")).expect("it reads");
        let span = |kind, chain: &str, first: &str, last: &str| Span {
            structure: 0,
            kind,
            chain: chain.into(),
            first: first.into(),
            last: last.into(),
        };
        assert_eq!(
            t.secondary,
            [
                span(Secondary::Helix, "A", "7", "19"),
                span(Secondary::Sheet, "B", "52A", "60")
            ]
        );
    }

    #[test]
    fn the_columns_are_where_the_specification_puts_them() {
        let line = atom("ATOM", 7, " CA ", ' ', "GLY", [1.5, -2.25, 30.125], "C");
        assert_eq!(line.len(), 78);
        assert_eq!(columns(&line, 1, 6), "ATOM  ");
        assert_eq!(columns(&line, 7, 11), "    7");
        assert_eq!(columns(&line, 13, 16), " CA ");
        assert_eq!(columns(&line, 18, 20), "GLY");
        assert_eq!(columns(&line, 31, 38), "   1.500");
        assert_eq!(columns(&line, 47, 54), "  30.125");
        assert_eq!(columns(&line, 77, 78), " C");
        assert_eq!(columns(&line, 79, 80), "");
    }

    #[test]
    fn atoms_their_elements_the_title_and_conect() {
        let text = [
            "HEADER    METAL BINDING                           01-JAN-00   1XYZ".to_string(),
            "TITLE     A GLYCINE AND AN IRON".to_string(),
            "TITLE    2 WITH A WATER".to_string(),
            atom("ATOM", 1, " N  ", ' ', "GLY", [0.0, 0.0, 0.0], "N"),
            atom("ATOM", 2, " CA ", ' ', "GLY", [1.46, 0.0, 0.0], "C"),
            atom("ATOM", 3, " C  ", ' ', "GLY", [2.0, 1.42, 0.0], "C"),
            atom("ATOM", 4, " O  ", ' ', "GLY", [1.25, 2.4, 0.0], "O"),
            "TER       5      GLY A   1".to_string(),
            atom("HETATM", 6, "FE  ", ' ', "FE", [4.0, 4.0, 0.0], "FE"),
            atom("HETATM", 7, " O  ", ' ', "HOH", [4.0, 4.0, 2.9], "O"),
            "CONECT    6    7".to_string(),
            "CONECT    7    6".to_string(),
            "CONECT    6   99".to_string(),
            "END".to_string(),
            atom("ATOM", 8, " N  ", ' ', "GLY", [9.0, 9.0, 9.0], "N"),
        ]
        .join("\n");
        let t = parse(&text).unwrap();
        let symbols: Vec<&str> = t.elements.iter().map(|e| e.symbol()).collect();
        assert_eq!(symbols, ["N", "C", "C", "O", "Fe", "O"]);
        assert_eq!(t.frames.count(), 1);
        assert_eq!(t.frames.at(0).comment, "A GLYCINE AND AN IRON WITH A WATER");
        assert_eq!(t.frames.at(0).positions[2], [2.0, 1.42, 0.0]);
        // Stated once though written twice; the serial 99 names no atom and is passed over.
        assert_eq!(t.bonds, [(4, 5)]);
    }

    #[test]
    fn who_each_atom_is_from_its_columns() {
        // Chain B (column 22), residue 52 with insertion code A (23–27), as files number a loop
        // added after the numbering was fixed.
        let mut line = atom("ATOM", 1, " OG1", ' ', "THR", [0.0; 3], "O");
        line.replace_range(21..27, "B  52A");
        let water = atom("HETATM", 2, " O  ", ' ', "HOH", [3.0, 0.0, 0.0], "O");
        let t = parse(&[line, water].join("\n")).unwrap();
        let labels: Vec<String> = t.labels.iter().map(|l| l.to_string()).collect();
        assert_eq!(labels, ["OG1 THR 52A B", "O HOH 1 A"]);
    }

    #[test]
    fn a_residue_s_name_of_four_letters_is_read_whole() {
        // CHARMM's water, as psfgen and NAMD write it: its name's fourth letter in column 21.
        let mut line = atom("ATOM", 1, " OH2", ' ', "TIP", [0.0; 3], "O");
        line.replace_range(17..21, "TIP3");
        let t = parse(&line).unwrap();
        assert_eq!(t.labels[0].to_string(), "OH2 TIP3 1 A");
        assert_eq!(t.elements, [Element::O]);
    }

    #[test]
    fn without_columns_77_78_the_name_gives_the_element() {
        // (record, name, atomic number): an alpha carbon and calcium, iron, three hydrogens
        // that must not be read as mercury or holmium, deuterium, a methionine sulphur.
        let cases = [
            ("ATOM", " CA ", 6),
            ("HETATM", "CA  ", 20),
            ("HETATM", "FE  ", 26),
            ("ATOM", "HG21", 1),
            ("ATOM", "1HB ", 1),
            ("HETATM", "HO1 ", 1),
            ("ATOM", " D  ", 1),
            ("ATOM", " SD ", 16),
            ("ATOM", " MW ", 0),
        ];
        for (record, name, z) in cases {
            let line = atom(record, 1, name, ' ', "UNK", [0.0; 3], "");
            let line = line.trim_end();
            assert_eq!(
                element(line, 1, false).unwrap().number(),
                z,
                "{record} `{name}`"
            );
        }
        let blank = atom("ATOM", 1, " 12 ", ' ', "UNK", [0.0; 3], "");
        assert!(element(&blank, 4, false)
            .unwrap_err()
            .message
            .contains("` 12 `"));
        let wrong = atom("ATOM", 1, " C  ", ' ', "UNK", [0.0; 3], "X1");
        assert_eq!(
            element(&wrong, 4, false).unwrap_err().message,
            "columns 77–78 hold `X1`, not an element symbol"
        );
    }

    #[test]
    fn names_that_all_begin_in_column_13_are_read_as_names() {
        let file = |alpha: &str| {
            let names = [
                (alpha, "ALA"),
                ("HG21", "VAL"),
                ("CD1 ", "LEU"),
                ("NE2 ", "HIS"),
            ];
            let ions = [
                ("SOD ", "SOD"),
                ("CLA ", "CLA"),
                ("ZN  ", "ZN2"),
                ("OH2 ", "TIP3"),
            ];
            let lines = names
                .iter()
                .chain(&ions)
                .enumerate()
                .map(|(k, (name, residue))| {
                    let mut line = atom("ATOM", 1, name, ' ', "", [3.0 * k as f64, 0.0, 0.0], "");
                    line.replace_range(17..21, &format!("{residue:<4}"));
                    line
                });
            lines.collect::<Vec<_>>().join("\n")
        };
        let t = parse(&file("CA  ")).expect("it reads");
        let symbols: Vec<&str> = t.elements.iter().map(|e| e.symbol()).collect();
        assert_eq!(symbols, ["C", "H", "C", "N", "Na", "Cl", "Zn", "O"]);
        assert!(is_left_justified(&file("CA  ")));
        assert!(!is_left_justified(&file(" CA ")));
        assert!(!is_left_justified(&atom(
            "ATOM", 1, "CA  ", ' ', "CA", [0.0; 3], ""
        )));
    }

    #[test]
    fn the_first_alternate_location_is_kept() {
        let text = [
            atom("ATOM", 1, " CA ", ' ', "SER", [0.0; 3], "C"),
            atom("ATOM", 2, " CB ", 'A', "SER", [1.0, 0.0, 0.0], "C"),
            atom("ATOM", 3, " CB ", 'B', "SER", [0.0, 1.0, 0.0], "C"),
            atom("ATOM", 4, " OG ", 'A', "SER", [2.0, 0.0, 0.0], "O"),
            atom("ATOM", 5, " OG ", 'B', "SER", [0.0, 2.0, 0.0], "O"),
            "CONECT    2    4".to_string(),
            "CONECT    3    5".to_string(),
        ]
        .join("\n");
        let t = parse(&text).unwrap();
        assert_eq!(
            t.frames.at(0).positions,
            [[0.0; 3], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]]
        );
        assert_eq!(t.bonds, [(1, 2)], "B's CONECT names atoms left out");
    }

    #[test]
    fn every_alternate_location_is_read_where_all_are_asked_for() {
        // A serine under A and a glycine under B by turns, the glycine's last atom after the next
        // residue, and bonds that name them.
        let next = atom("ATOM", 5, " N  ", ' ', "ALA", [9.0, 0.0, 0.0], "N");
        let text = [
            atom("ATOM", 1, " N  ", ' ', "SER", [0.0; 3], "N"),
            atom("ATOM", 2, " CA ", 'A', "SER", [1.0, 0.0, 0.0], "C"),
            atom("ATOM", 3, " CA ", 'B', "GLY", [2.0, 0.0, 0.0], "C"),
            atom("ATOM", 4, " CB ", 'A', "SER", [3.0, 0.0, 0.0], "C"),
            next.replacen("ALA A   1", "ALA A   2", 1),
            atom("ATOM", 6, " C  ", 'B', "GLY", [4.0, 0.0, 0.0], "C"),
            "CONECT    3    6".to_string(),
            "CONECT    5    2".to_string(),
        ]
        .join("\n");
        let t = parse_all(&text).expect("it reads");
        let xs: Vec<f64> = t.frames.at(0).positions.iter().map(|p| p[0]).collect();
        assert_eq!(
            xs,
            [0.0, 1.0, 3.0, 2.0, 4.0, 9.0],
            "each residue's together"
        );
        let numbers: Vec<usize> = (0..6).map(|i| t.number_of(i)).collect();
        assert_eq!(numbers, [1, 2, 4, 3, 6, 5]);
        assert_eq!(t.bonds, [(1, 5), (3, 4)]);
        assert_eq!((t.alternates, t.residues().count()), (1, 3));
        // The first alone, under the same numbers.
        let t = parse(&text).expect("it reads");
        let numbers: Vec<usize> = (0..4).map(|i| t.number_of(i)).collect();
        assert_eq!((numbers, t.alternates), (vec![1, 2, 4, 5], 1));
        assert_eq!(t.bonds, [(1, 3)]);
        // One ion in two places is an ion still.
        let ions = [
            atom("HETATM", 1, "ZN  ", 'A', " ZN", [0.0; 3], "ZN"),
            atom("HETATM", 2, "ZN  ", 'B', " ZN", [1.0, 0.0, 0.0], "ZN"),
        ];
        let t = parse_all(&ions.join("\n")).expect("it reads");
        let ion = crate::select::Selection::parse("ion").expect("a word");
        let ion = ion.atoms(&t, &crate::polymer::Polymer::of(&t), 0);
        assert_eq!(ion, Ok(vec![true, true]));
    }

    #[test]
    fn a_residue_modelled_under_a_second_letter_alone_is_read() {
        let of = |serial, residue: &str, alt, x: f64| {
            let line = atom("HETATM", serial, " C1 ", alt, "LIG", [x, 0.0, 0.0], "C");
            line.replacen("LIG A   1 ", &format!("LIG A{residue}"), 1)
        };
        let text = [
            of(1, "   1 ", 'A', 1.0),
            of(2, "   1 ", 'B', 2.0),
            // There half of the time, beside the first's second conformation.
            of(3, "   2 ", 'B', 3.0),
            // The same number with an insertion code is another residue.
            of(4, "   2A", 'C', 4.0),
            of(5, "   2A", 'B', 5.0),
        ]
        .join("\n");
        let t = parse(&text).expect("it reads");
        let xs: Vec<f64> = t.frames.at(0).positions.iter().map(|p| p[0]).collect();
        assert_eq!(xs, [1.0, 3.0, 4.0]);
    }

    #[test]
    fn models_are_frames() {
        let model = |serial: u32, dx: f64| {
            [
                format!("MODEL     {serial:>4}"),
                atom("ATOM", 1, " O  ", ' ', "HOH", [dx, 0.0, 0.0], "O"),
                atom("ATOM", 2, " H1 ", ' ', "HOH", [dx + 0.96, 0.0, 0.0], "H"),
                "ENDMDL".to_string(),
            ]
            .join("\n")
        };
        let text = format!("{}\n{}\nEND\n", model(1, 0.0), model(2, 0.5));
        let t = parse(&text).unwrap();
        assert_eq!(t.frames.count(), 2);
        assert_eq!(t.frames.at(1).comment, "model 2");
        assert_eq!(t.frames.at(1).positions[1], [1.46, 0.0, 0.0]);

        // A second model missing an atom.
        let short = format!(
            "{}\nMODEL        2\n{}\nENDMDL\n",
            model(1, 0.0),
            atom("ATOM", 1, " O  ", ' ', "HOH", [0.0; 3], "O")
        );
        let e = parse(&short).unwrap_err();
        assert_eq!(
            (e.line, e.message.as_str()),
            (5, "model 2 has 1 atoms and the first model 2")
        );
        // A second model whose atom is another element.
        let other = format!(
            "{}\nMODEL        2\n{}\n{}\nENDMDL\n",
            model(1, 0.0),
            atom("ATOM", 1, " O  ", ' ', "HOH", [0.0; 3], "O"),
            atom("ATOM", 2, " F  ", ' ', "HOH", [0.0; 3], "F")
        );
        let e = parse(&other).unwrap_err();
        assert_eq!(e.message, "atom 2 of model 2 is F and H in the first model");
        assert!(parse("MODEL 1\nMODEL 2\n")
            .unwrap_err()
            .message
            .contains("ENDMDL"));
        assert_eq!(parse("ENDMDL\n").unwrap_err().line, 1);
    }

    #[test]
    fn a_box_is_of_the_models_after_it_and_a_crystal_s_where_the_file_says_so() {
        let water = atom("ATOM", 1, " O  ", ' ', "HOH", [0.0; 3], "O");
        let model = |k: usize| format!("MODEL     {k:>4}\n{water}\nENDMDL\n");
        let cryst1 = |sides: [f64; 3], group: &str| {
            let [a, b, c] = sides;
            format!("CRYST1{a:9.3}{b:9.3}{c:9.3}  90.00  90.77  90.00 {group}\n")
        };
        let of = |text: &str| parse(text).expect("it reads").frames;
        let frames = of(&format!(
            "{}{}{}{}{}",
            cryst1([40.96, 18.65, 22.52], "P 1           1"),
            model(1),
            model(2),
            cryst1([41.0, 19.0, 23.0], "P 1           1"),
            model(3)
        ));
        let cell = |k: usize| frames.at(k).cell.expect("a box");
        assert_eq!(cell(0).sides().0.map(|v| v.round()), [41.0, 19.0, 23.0]);
        assert_eq!((cell(0) == cell(1), cell(0) == cell(2)), (true, false));
        assert!((cell(2).sides().1[1] - 90.77).abs() < 1e-9);
        assert_eq!(cell(0).filling, Filling::Box);

        let filling = |text: String| of(&text).first().cell.map(|cell| cell.filling);
        let sides = [40.96, 18.65, 22.52];
        let crystal = Some(Filling::Crystal);
        let grouped = format!("{}{water}\n", cryst1(sides, "P 1 21 1      2"));
        assert_eq!(filling(grouped), crystal);
        let found = format!("EXPDTA    X-RAY\n{}{water}\n", cryst1(sides, "P 1"));
        assert_eq!(filling(found), crystal);
        // What is written where there is no crystal, as of a structure seen in solution.
        let none = format!("EXPDTA    NMR\n{}{water}\n", cryst1([1.0; 3], "P 1"));
        assert_eq!(filling(none), None);
        assert_eq!(filling(format!("CRYST1 no box\n{water}\n")), None);
    }

    #[test]
    fn errors_name_the_line() {
        let good = atom("ATOM", 1, " N  ", ' ', "GLY", [0.0; 3], "N");
        let mut bad = atom("ATOM", 2, " CA ", ' ', "GLY", [1.0, 0.0, 0.0], "C");
        bad.replace_range(38..46, "   ab.cd");
        let e = parse(&format!("{good}\n{bad}\n")).unwrap_err();
        assert_eq!(e.line, 2);
        assert_eq!(e.message, "columns 39–46 hold `ab.cd`, not a coordinate");

        let e = parse(&format!("{good}\nATOM      2  CA  GLY A   1       1.000\n")).unwrap_err();
        assert_eq!(e.line, 2);
        assert!(e.message.contains("columns 31–54"));

        let e = parse("HEADER    NOTHING\nREMARK   1\nEND\n").unwrap_err();
        assert!(e.message.contains("no ATOM or HETATM"));
    }
}
