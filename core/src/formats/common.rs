//! What the readers share: element symbols as structure files write them, models assembled into
//! frames, and the bonds a file states made into sorted pairs.

use std::collections::HashMap;

use super::{error, ParseError};
use crate::frames::Frames;
use crate::secondary::Span;
use crate::{AtomLabel, Element, Frame, Trajectory, UnitCell};

/// An element as a structure file writes its symbol, in any case: deuterium and tritium (`D`,
/// `T`) are hydrogen. Letters only: `C1` or `2` is not a symbol here.
pub(crate) fn symbol(letters: &str) -> Option<Element> {
    match letters {
        "D" | "d" | "T" | "t" => Some(Element::H),
        s if !s.is_empty() && s.chars().all(|c| c.is_ascii_alphabetic()) => Element::parse(s),
        _ => None,
    }
}

/// The element of an atom in a file that names none, worked out from the atom's `name` and its
/// `residue`'s, as simulation programs give them; [`Element::UNKNOWN`] where they tell nothing, as
/// of a water model's site without mass.
pub(crate) fn guessed(name: &str, residue: &str) -> Element {
    ion(name, residue).unwrap_or_else(|| {
        let letters: String = letters(name).take(2).collect();
        // What no protein, nucleic acid, lipid or sugar has an atom named like: `CA`, `CD`, `HG`,
        // `NA` and `PB` are a carbon, a hydrogen, a nitrogen and a phosphorus there.
        const ELEMENTS: [&str; 18] = [
            "CL", "BR", "ZN", "MG", "MN", "FE", "CU", "NI", "SE", "SI", "AL", "LI", "AU", "AG",
            "PT", "AS", "TI", "RU",
        ];
        let first = letters.get(..1).unwrap_or("");
        match () {
            () if ELEMENTS.contains(&letters.as_str()) => symbol(&letters),
            () if "HDCNOPSFIK".contains(first) => symbol(first),
            () if letters.len() == 1 => symbol(first),
            () => None,
        }
        .unwrap_or(Element::UNKNOWN)
    })
}

/// The element of an atom that is an ion: one alone in a residue of its own name, or one that a
/// force field names otherwise.
pub(crate) fn ion(name: &str, residue: &str) -> Option<Element> {
    let name: String = letters(name).collect();
    if name != letters(residue).collect::<String>() {
        return None;
    }
    symbol(match name.as_str() {
        "SOD" => "Na",
        "CLA" => "Cl",
        "POT" => "K",
        "CAL" => "Ca",
        "CES" => "Cs",
        "LIT" => "Li",
        "RUB" => "Rb",
        "BAR" => "Ba",
        "CAD" => "Cd",
        "LI" | "NA" | "K" | "RB" | "CS" | "MG" | "CA" | "SR" | "BA" | "ZN" | "FE" | "CU" | "MN"
        | "CO" | "NI" | "CD" | "HG" | "AG" | "AU" | "PT" | "PB" | "F" | "CL" | "BR" | "I" => &name,
        _ => return None,
    })
}

/// The letters a name begins with, after any digits, as capitals.
fn letters(name: &str) -> impl Iterator<Item = char> + '_ {
    let from = name
        .trim_start_matches(|c: char| !c.is_ascii_alphabetic())
        .chars();
    let letters = from.take_while(char::is_ascii_alphabetic);
    letters.map(|c| c.to_ascii_uppercase())
}

/// Which alternate locations are read. A disordered atom is listed once for each place it was
/// modelled in, under a letter; of each residue the first letter listed is kept, so that every atom
/// is drawn once and a residue's are of one conformation.
///
/// Not the first letter of the file: a ligand or a water there part of the time is often modelled
/// under `B` alone, beside the protein's second conformation, and would be lost (in one entry of
/// the PDB in twenty something was).
#[derive(Default)]
pub(crate) struct Alternates<'a> {
    /// The letter kept of each residue that has one: its chain, its number, its insertion code.
    kept: HashMap<[&'a str; 3], &'a str>,
}

impl<'a> Alternates<'a> {
    /// Whether an atom of `residue` listed under `letter` is read.
    pub fn keeps(&mut self, residue: [&'a str; 3], letter: &'a str) -> bool {
        *self.kept.entry(residue).or_insert(letter) == letter
    }
}

/// One model's atoms as a reader finds them, before they are checked against the first model's.
pub(crate) struct Model {
    /// The model's number as the file gives it, if it does.
    pub name: Option<String>,
    /// Where the model begins: the line an error about it names.
    pub line: usize,
    pub elements: Vec<Element>,
    pub positions: Vec<[f64; 3]>,
    /// Who the atoms are, for a format that names them: one per atom, or none.
    pub labels: Vec<AtomLabel>,
    /// The atoms' B factors, for a format that has them: one per atom, 0 where the file gives none.
    pub b_factors: Vec<f32>,
    /// The box they are in, if the file has one.
    pub cell: Option<UnitCell>,
}

impl Model {
    pub fn new(name: Option<String>, line: usize) -> Model {
        Model {
            name,
            line,
            elements: Vec::new(),
            positions: Vec::new(),
            labels: Vec::new(),
            b_factors: Vec::new(),
            cell: None,
        }
    }
}

/// The box a structure's file states by its `sides` and `angles`; none of one ångström each way,
/// which the PDB has written where there is no crystal.
pub(crate) fn stated_cell(sides: [f64; 3], angles: [f64; 3]) -> Option<UnitCell> {
    UnitCell::of_sides(sides, angles).filter(|_| sides != [1.0; 3])
}

/// A trajectory from a file's models — one frame each, every one holding the first model's atoms
/// — its title, the bonds it states, as index pairs in any order and repeated as files repeat
/// them, and the helices and strands it states. `what` names the records atoms come from, for the
/// error when there are none.
pub(crate) fn assemble(
    models: Vec<Model>,
    title: &str,
    stated: impl IntoIterator<Item = (u32, u32)>,
    secondary: Vec<Span>,
    what: &str,
) -> Result<Trajectory, ParseError> {
    let Some(first) = models.first() else {
        return Err(error(1, format!("no atoms: the file has no {what}")));
    };
    let elements = first.elements.clone();
    let labels = if first.labels.len() == elements.len() {
        first.labels.clone()
    } else {
        Vec::new()
    };
    let mut b_factors = first.b_factors.clone();
    if b_factors.len() != elements.len() || b_factors.iter().all(|&b| b == 0.0) {
        b_factors = Vec::new();
    }
    let several = models.len() > 1;
    let mut frames = Vec::with_capacity(models.len());
    for (k, model) in models.into_iter().enumerate() {
        let name = model.name.unwrap_or_else(|| (k + 1).to_string());
        if model.elements.len() != elements.len() {
            return Err(error(
                model.line,
                format!(
                    "model {name} has {} atoms and the first model {}",
                    model.elements.len(),
                    elements.len()
                ),
            ));
        }
        if let Some(j) = (0..elements.len()).find(|&j| model.elements[j] != elements[j]) {
            return Err(error(
                model.line,
                format!(
                    "atom {} of model {name} is {} and {} in the first model",
                    j + 1,
                    model.elements[j].symbol(),
                    elements[j].symbol()
                ),
            ));
        }
        let comment = match (several, title.is_empty()) {
            (true, true) => format!("model {name}"),
            (true, false) => format!("model {name} · {title}"),
            (false, _) => title.to_string(),
        };
        frames.push(Frame {
            comment,
            positions: model.positions,
            cell: model.cell,
            ..Frame::default()
        });
    }
    let mut bonds: Vec<(u32, u32)> = stated
        .into_iter()
        .filter(|(a, b)| a != b)
        .map(|(a, b)| (a.min(b), a.max(b)))
        .collect();
    bonds.sort_unstable();
    bonds.dedup();
    Ok(Trajectory {
        elements,
        labels,
        b_factors,
        confidence: false,
        frames: Frames::held(frames),
        bonds,
        orders: Default::default(),
        secondary,
        assemblies: Vec::new(),
        copied: Vec::new(),
        structures: Vec::new(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_atom_nobody_could_name_does_not_refuse_its_file() {
        // The PDB's UNX, in its entry 4QPN.
        assert_eq!(symbol("X"), Some(Element::UNKNOWN));
        let files = [
            "HETATM 1705 UNK  UNX A 304      11.647  41.374  28.826  1.00 16.72           X",
            "data_x\nloop_\n_atom_site.type_symbol\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n\
             _atom_site.Cartn_z\nX 11.647 41.374 28.826\n",
        ];
        let read = [
            super::super::pdb::parse(files[0]),
            super::super::mmcif::parse(files[1]),
        ];
        for t in read {
            let t = t.expect("it reads");
            assert_eq!(t.elements, [Element::UNKNOWN]);
            assert_eq!(t.frames.at(0).positions, [[11.647, 41.374, 28.826]]);
        }
    }
}
