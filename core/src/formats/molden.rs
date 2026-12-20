//! Molden's format, as quantum chemistry programs write a molecule and how it vibrates (ORCA, Gaussian,
//! PySCF, Psi4, Molpro, xtb): sections, each begun by its name in brackets. Read are
//!
//! - `[Atoms] Angs` or `[Atoms] AU`: a line an atom, its name, its number, its atomic number and where it is;
//! - `[FR-COORD]`: the atoms again as the vibrations have them, an element and where it is, in bohr, which
//!   stands for `[Atoms]` in a file that has none;
//! - `[FREQ]`: a wavenumber a line, cm⁻¹, under zero for an imaginary one;
//! - `[FR-NORM-COORD]`: after each `vibration N`, which way each atom goes;
//! - `[INT]`: how strongly each absorbs.
//!
//! Orbitals and basis sets (`[GTO]`, `[MO]`) are passed over.

use super::common::symbol;
use super::{error, ParseError};
use crate::vibrations::Vibration;
use crate::{AtomLabel, Element, Trajectory};

/// A bohr, Å (CODATA 2018).
const BOHR: f64 = 0.529_177_210_903;

/// Reads a Molden file.
pub fn parse(text: &str) -> Result<Trajectory, ParseError> {
    let is_one = text.lines().take(5).any(|line| {
        line.trim()
            .to_ascii_lowercase()
            .starts_with("[molden format]")
    });
    if !is_one {
        return Err(error(
            1,
            "not a Molden file: it does not begin with [Molden Format]",
        ));
    }
    let number = |n: usize, token: Option<&str>, what: &str| {
        let value = token.and_then(|token| token.replace(['D', 'd'], "e").parse::<f64>().ok());
        value
            .filter(|value| value.is_finite())
            .ok_or_else(|| error(n, format!("no {what} here")))
    };
    let mut atoms: Vec<(Element, [f64; 3], String)> = Vec::new();
    let mut again: Vec<(Element, [f64; 3])> = Vec::new();
    let (mut wavenumbers, mut intensities): (Vec<f64>, Vec<f64>) = Default::default();
    let mut ways: Vec<Vec<[f64; 3]>> = Vec::new();
    let mut section = String::new();
    let mut in_bohr = false;
    for (n, line) in (1..).zip(text.lines()) {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        if let Some(name) = line.strip_prefix('[') {
            let (name, rest) = name.split_once(']').unwrap_or((name, ""));
            section = name.trim().to_ascii_lowercase();
            if section == "atoms" {
                in_bohr = rest.to_ascii_lowercase().contains("au");
            }
            continue;
        }
        let mut tokens = line.split_whitespace();
        match section.as_str() {
            "atoms" => {
                let name = tokens.next().unwrap_or("");
                let (_, atomic) = (tokens.next(), tokens.next());
                let of = atomic
                    .and_then(|z| z.parse::<u32>().ok())
                    .and_then(Element::from_number);
                let letters: String = name
                    .chars()
                    .take_while(|c| c.is_ascii_alphabetic())
                    .collect();
                let element = of.or_else(|| symbol(&letters));
                let element = element.ok_or_else(|| {
                    error(n, format!("atom `{name}`: no element is known by that"))
                })?;
                let mut at = [0.0; 3];
                for value in &mut at {
                    *value = number(n, tokens.next(), "place of an atom: three numbers")?;
                }
                atoms.push((element, at, name.to_string()));
            }
            "fr-coord" => {
                let name = tokens.next().unwrap_or("");
                let letters: String = name
                    .chars()
                    .take_while(|c| c.is_ascii_alphabetic())
                    .collect();
                let element = symbol(&letters)
                    .or_else(|| name.parse::<u32>().ok().and_then(Element::from_number));
                let element = element.ok_or_else(|| {
                    error(n, format!("atom `{name}`: no element is known by that"))
                })?;
                let mut at = [0.0; 3];
                for value in &mut at {
                    *value = number(n, tokens.next(), "place of an atom: three numbers")?;
                }
                again.push((element, at));
            }
            "freq" => wavenumbers.push(number(n, tokens.next(), "wavenumber")?),
            "int" => intensities.push(number(n, tokens.next(), "intensity")?),
            "fr-norm-coord" => {
                if line.to_ascii_lowercase().starts_with("vibration") {
                    ways.push(Vec::new());
                    continue;
                }
                let mut way = [0.0; 3];
                for value in &mut way {
                    *value = number(n, tokens.next(), "way an atom goes: three numbers")?;
                }
                let of = ways
                    .last_mut()
                    .ok_or_else(|| error(n, "a way with no `vibration N` before it"))?;
                of.push(way);
            }
            _ => {}
        }
    }
    let (elements, positions, names): (Vec<Element>, Vec<[f64; 3]>, Vec<String>) =
        match atoms.is_empty() {
            false => {
                let by = if in_bohr { BOHR } else { 1.0 };
                let places = atoms.iter().map(|(_, at, _)| at.map(|x| x * by)).collect();
                let names = atoms.iter().map(|(_, _, name)| name.clone()).collect();
                (
                    atoms.iter().map(|(element, ..)| *element).collect(),
                    places,
                    names,
                )
            }
            true => {
                let places = again.iter().map(|(_, at)| at.map(|x| x * BOHR)).collect();
                let names = again
                    .iter()
                    .map(|(element, _)| element.symbol().to_string())
                    .collect();
                (
                    again.iter().map(|(element, _)| *element).collect(),
                    places,
                    names,
                )
            }
        };
    if elements.is_empty() {
        return Err(error(
            1,
            "no atoms: the file has neither [Atoms] nor [FR-COORD]",
        ));
    }
    let mut vibrations = Vec::new();
    for (k, ways) in ways.into_iter().enumerate() {
        if ways.len() != elements.len() {
            let why = format!(
                "vibration {} says where {} atoms go, and the file has {}",
                k + 1,
                ways.len(),
                elements.len()
            );
            return Err(error(1, why));
        }
        vibrations.push(Vibration {
            wavenumber: wavenumbers.get(k).copied().unwrap_or(0.0),
            intensity: intensities.get(k).copied(),
            ways,
        });
    }
    let labels = names.iter().map(|name| AtomLabel {
        name: name.as_str().into(),
        ..AtomLabel::default()
    });
    Ok(Trajectory {
        labels: labels.collect(),
        vibrations,
        ..Trajectory::single("", elements, positions)
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Water as a program writes it, its three vibrations after three in which nothing moves.
    const WATER: &str = include_str!("../../tests/data/molden/water.molden");

    #[test]
    fn a_molden_file_has_a_molecule_and_how_it_vibrates() {
        let t = parse(WATER).expect("it reads");
        let symbols: Vec<&str> = t.elements.iter().map(|e| e.symbol()).collect();
        assert_eq!(symbols, ["O", "H", "H"]);
        let at = t.frames.at(0).positions[1];
        assert!((at[0] - 1.43082503 * BOHR).abs() < 1e-12 && (at[1] - 0.586260).abs() < 1e-5);
        assert_eq!(t.vibrations.len(), 3);
        assert!(t.vibrations[0].is_still());
        let bend = &t.vibrations[1];
        assert_eq!((bend.wavenumber, bend.intensity), (1595.2, Some(71.5)));
        assert_eq!(bend.ways[1], [-0.4, -0.56, 0.0]);
        assert_eq!(
            crate::vibrations::said(&t.vibrations),
            "2 vibrations, 1595.2 cm⁻¹ to 3657.0i cm⁻¹, 1 imaginary"
        );
        let table = crate::vibrations::table(&t);
        assert_eq!(table.lines().nth(2), Some("2,1595.2,71.5,H2"));
        // The same without [Atoms]: where the vibrations have the atoms, in bohr.
        let from = WATER.find("[Atoms]").expect("there");
        let to = WATER.find("[GTO]").expect("there");
        let bare = format!("{}{}", &WATER[..from], &WATER[to..]);
        let again = parse(&bare).expect("it reads");
        assert!((again.frames.at(0).positions[1][0] - at[0]).abs() < 1e-12);
        // What is none, and one that says less than it has atoms.
        assert!(parse("[Atoms] AU\nO 1 8 0 0 0\n").is_err());
        let short = WATER.replace(" 0.4 -0.56 0.0\n", "");
        assert!(parse(&short)
            .is_err_and(|e| e.to_string().contains("vibration 2 says where 2 atoms go")));
    }

    #[test]
    fn a_vibration_is_a_run_that_swings_and_comes_back() {
        let t = parse(WATER).expect("it reads");
        let run = t.swung(1, 8, 0.5, 0).expect("it moves");
        assert_eq!(run.frames.count(), 8);
        let first = run.frames.at(0).positions[1];
        let out = run.frames.at(2).positions[1];
        let back = run.frames.at(6).positions[1];
        // The hydrogen goes furthest: half an ångström out, and as far the other way.
        let far = |a: [f64; 3], b: [f64; 3]| crate::model::distance(a, b);
        assert!((far(first, out) - 0.5).abs() < 1e-12 && (far(first, back) - 0.5).abs() < 1e-12);
        assert!(far(out, back) > 0.99);
        assert!(run
            .frames
            .at(2)
            .comment
            .starts_with("vibration 2 at 1595.2"));
        assert!(t
            .swung(0, 8, 0.5, 0)
            .is_err_and(|e| e.contains("no atom moves")));
        assert!(t.swung(7, 8, 0.5, 0).is_err_and(|e| e.contains("1 to 3")));
        assert!((bend_arrow(&t) - 0.5).abs() < 1e-12);
    }

    fn bend_arrow(t: &Trajectory) -> f64 {
        let arrows = t.vibrations[1].arrows(0.5);
        arrows
            .iter()
            .map(|way| crate::vector::length(*way))
            .fold(0.0, f64::max)
    }
}
