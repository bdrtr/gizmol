//! The PDB format (wwPDB 3.3): fixed columns, one record per line. What is read:
//!
//! - `ATOM` and `HETATM`: the atoms. The element is columns 77–78; a file that leaves them blank
//!   (older than 2007, or from a program that skips them) has it taken from the atom's name,
//!   columns 13–16, as the format intends: a one-letter element in column 14 (` CA ` is an alpha
//!   carbon), a two-letter one from column 13 when the name is that symbol alone (`CA  ` is
//!   calcium, `FE  ` iron). Deuterium and tritium (`D`, `T`) are drawn as hydrogen. Who the atom
//!   is: its name (13–16), residue (18–20), chain (22), residue number and insertion code (23–27).
//!   Its B factor is columns 61–66, 0 where they hold no number; in a file whose title says it is
//!   AlphaFold's prediction, they are its confidence.
//! - Alternate locations (column 17): a disordered atom is listed once per place it was modelled.
//!   The first letter the file uses is kept, the others are left out, so each atom is drawn once.
//! - `MODEL` … `ENDMDL`: one frame each — an NMR ensemble or a trajectory. Every model must hold
//!   the same atoms as the first; one that differs is an error, with its line.
//! - `CONECT`: bonds the file states, drawn with the ones found from distances. A serial number
//!   that names no atom (one left out above, or a number past 99999 written in hybrid-36) is
//!   skipped: these records only add bonds.
//! - `HELIX` and `SHEET`: the helices and strands, from their first residue to their last (chain,
//!   number and insertion code: columns 20, 22–26 and 32, 34–38 of a helix; 22, 23–27 and 33,
//!   34–38 of a strand). A record whose ends are in two chains is passed over.
//! - `TITLE`: the frames' comment.
//!
//! The format states no bond orders: the standard residues' double bonds are the dictionary's
//! ([`crate::dictionary`]), and a ligand's bonds are single.
//!
//! Everything else (`HEADER`, `REMARK`, `CRYST1`, `TER`, …) is passed over, and `END` ends the
//! file. A coordinate that is not a number, or a line too short to hold the coordinates, is an
//! error with its line number.

use std::collections::HashMap;

use super::common::{assemble, symbol, Model};
use super::{error, ParseError};
use crate::dictionary;
use crate::secondary::{Secondary, Span};
use crate::{AtomLabel, Element, Trajectory};

/// Who an `ATOM` or `HETATM` record's atom is: its name (columns 13–16), its residue's name
/// (18–20), chain (22), number (23–26) and insertion code (27).
fn label(line: &str) -> AtomLabel {
    let part = |from, to| columns(line, from, to).trim().to_string();
    AtomLabel {
        name: part(13, 16),
        residue: part(18, 20),
        number: part(23, 26) + columns(line, 27, 27).trim(),
        chain: part(22, 22),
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

fn element(line: &str, n: usize) -> Result<Element, ParseError> {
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
    let two_letter = name.starts_with(|c: char| c.is_ascii_alphabetic()) && trimmed.len() == 2;
    if two_letter {
        if let Some(e) = symbol(trimmed) {
            return Ok(e);
        }
    }
    trimmed
        .chars()
        .find(|c| c.is_ascii_alphabetic())
        .and_then(|c| symbol(&c.to_string()))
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

/// Reads a PDB file: its atoms, one frame per model, and its CONECT bonds.
pub fn parse(text: &str) -> Result<Trajectory, ParseError> {
    let mut title = String::new();
    let mut models: Vec<Model> = Vec::new();
    let mut open: Option<Model> = None;
    let mut chosen_alt: Option<char> = None;
    // Serial → index in the first model; `None` once a serial is seen twice (some programs
    // wrap the numbers past 99999), so that a CONECT naming it is not given to the wrong atom.
    let mut serials: HashMap<u32, Option<u32>> = HashMap::new();
    let mut conect: Vec<&str> = Vec::new();
    let mut secondary = Vec::new();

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
                let alt = columns(line, 17, 17).chars().next().filter(|&c| c != ' ');
                if let Some(alt) = alt {
                    if *chosen_alt.get_or_insert(alt) != alt {
                        continue;
                    }
                }
                let element = element(line, n)?;
                let xyz = coordinates(line, n)?;
                let model = open.get_or_insert_with(|| Model::new(None, n));
                if models.is_empty() {
                    model.labels.push(label(line));
                    let b = columns(line, 61, 66).trim().parse::<f32>();
                    model
                        .b_factors
                        .push(b.ok().filter(|b| b.is_finite()).unwrap_or(0.0));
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
            }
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
    trajectory.orders = dictionary::orders(&trajectory.labels);
    let title = title.to_ascii_uppercase();
    trajectory.confidence = title.contains("ALPHAFOLD") && title.contains("PREDICTION");
    Ok(trajectory)
}

#[cfg(test)]
mod tests {
    use super::*;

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
        assert_eq!(t.frames.len(), 1);
        assert_eq!(t.frames[0].comment, "A GLYCINE AND AN IRON WITH A WATER");
        assert_eq!(t.frames[0].positions[2], [2.0, 1.42, 0.0]);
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
        ];
        for (record, name, z) in cases {
            let line = atom(record, 1, name, ' ', "UNK", [0.0; 3], "");
            let line = line.trim_end();
            assert_eq!(element(line, 1).unwrap().number(), z, "{record} `{name}`");
        }
        let blank = atom("ATOM", 1, " 12 ", ' ', "UNK", [0.0; 3], "");
        assert!(element(&blank, 4).unwrap_err().message.contains("` 12 `"));
        let wrong = atom("ATOM", 1, " C  ", ' ', "UNK", [0.0; 3], "X1");
        assert_eq!(
            element(&wrong, 4).unwrap_err().message,
            "columns 77–78 hold `X1`, not an element symbol"
        );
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
            t.frames[0].positions,
            [[0.0; 3], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]]
        );
        assert_eq!(t.bonds, [(1, 2)], "B's CONECT names atoms left out");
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
        assert_eq!(t.frames.len(), 2);
        assert_eq!(t.frames[1].comment, "model 2");
        assert_eq!(t.frames[1].positions[1], [1.46, 0.0, 0.0]);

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
