//! What the readers share: element symbols as structure files write them, models assembled into
//! frames, and the bonds a file states made into sorted pairs.

use std::collections::HashMap;

use super::{error, ParseError};
use crate::frames::Frames;
use crate::secondary::Span;
use crate::{AtomLabel, Element, Frame, Trajectory};

/// An element as a structure file writes its symbol, in any case: deuterium and tritium (`D`,
/// `T`) are hydrogen. Letters only: `C1` or `2` is not a symbol here.
pub(crate) fn symbol(letters: &str) -> Option<Element> {
    match letters {
        "D" | "d" | "T" | "t" => Some(Element::H),
        s if !s.is_empty() && s.chars().all(|c| c.is_ascii_alphabetic()) => Element::parse(s),
        _ => None,
    }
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
        }
    }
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
