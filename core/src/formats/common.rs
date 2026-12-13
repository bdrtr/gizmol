//! What the readers share: element symbols as structure files write them, models assembled into
//! frames, and the bonds a file states made into sorted pairs.

use std::collections::HashMap;
use std::hash::Hash;

use super::{error, ParseError};
use crate::conformations::Conformations;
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

/// The element of an atom of a topology that names none but gives its `mass`, u: the one its
/// `name` says, as [`guessed`] works it out, where its mass is that element's or a united atom's of
/// it, which holds its hydrogens (CHARMM19's `CH2E`, of 14.027, is no nitrogen); else the one its
/// mass is, as of an ion its name does not say; else, of a mass of no element, as where a run's
/// hydrogens were made heavier at their atoms' expense, its name's. Of a site of no mass, such as
/// TIP4P's, none.
pub(crate) fn weighed(name: &str, residue: &str, mass: f64) -> Element {
    // A united atom is as heavy as its element and three hydrogens at most.
    const UNITED: f64 = 3.1;
    if mass <= 0.0 {
        return Element::UNKNOWN;
    }
    let named = guessed(name, residue);
    let is_united = named != Element::UNKNOWN && (0.0..=UNITED).contains(&(mass - named.weight()));
    match Element::of_weight(mass) {
        Some(weighed) if weighed == named => named,
        _ if is_united => named,
        Some(weighed) => weighed,
        None => named,
    }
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

/// Which alternate locations are read: the atoms of a residue that was modelled in several places
/// are listed once for each, under a letter.
pub(crate) struct Alternates<K> {
    read: Conformations,
    /// The first letter of each residue that has one — its chain, its number, its insertion code —
    /// and whether it has others.
    of: HashMap<[K; 3], (K, bool)>,
}

impl<K: Copy + Eq + Hash> Alternates<K> {
    pub fn new(read: Conformations) -> Alternates<K> {
        Alternates {
            read,
            of: HashMap::new(),
        }
    }

    /// Whether an atom of `residue` listed under `letter` is read.
    pub fn reads(&mut self, residue: [K; 3], letter: K) -> bool {
        let (first, has_others) = self.of.entry(residue).or_insert((letter, false));
        *has_others |= *first != letter;
        self.read == Conformations::All || *first == letter
    }

    /// How many residues are in several conformations.
    pub fn count(&self) -> usize {
        self.of
            .values()
            .filter(|(_, has_others)| *has_others)
            .count()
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
    /// How much of the crystal has each atom there, for a format that says it: one per atom.
    pub occupancies: Vec<f32>,
    /// Each atom's place among all that the file lists, from 0, where some may be left out.
    pub places: Vec<u32>,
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
            occupancies: Vec::new(),
            places: Vec::new(),
            cell: None,
        }
    }

    /// Has the atoms in `order`: each one's index now.
    fn arrange(&mut self, order: &[u32]) {
        fn arrange<T: Clone>(values: &mut Vec<T>, order: &[u32]) {
            if values.len() == order.len() {
                *values = order.iter().map(|&i| values[i as usize].clone()).collect();
            }
        }
        arrange(&mut self.elements, order);
        arrange(&mut self.positions, order);
        arrange(&mut self.labels, order);
        arrange(&mut self.b_factors, order);
        arrange(&mut self.occupancies, order);
        arrange(&mut self.places, order);
    }
}

/// Has the conformations of each residue together, one residue's atoms after another's, where a file
/// lists them apart or, of two residues in one place, by turns. Says the order the atoms are in then,
/// by their indices before; none where nothing is moved.
pub(crate) fn gather(models: &mut [Model]) -> Option<Vec<u32>> {
    let labels = &models.first()?.labels;
    fn who(label: &AtomLabel) -> (&str, &str) {
        (&label.chain, &label.number)
    }
    // Of each residue that has letters: its first atom, and its names in their order.
    let mut several: HashMap<(&str, &str), (u32, Vec<&str>)> = HashMap::new();
    for label in labels.iter().filter(|label| label.alternate.is_some()) {
        several.entry(who(label)).or_default();
    }
    if several.is_empty() {
        return None;
    }
    let mut keys = Vec::with_capacity(labels.len());
    for (i, label) in labels.iter().enumerate() {
        let i = i as u32;
        let Some((first, names)) = several.get_mut(&who(label)) else {
            keys.push((i, 0, i));
            continue;
        };
        let rank = names.iter().position(|name| label.residue == *name);
        let rank = rank.unwrap_or_else(|| {
            if names.is_empty() {
                *first = i;
            }
            names.push(&label.residue);
            names.len() - 1
        });
        keys.push((*first, rank, i));
    }
    if keys.is_sorted() || models.iter().any(|m| m.elements.len() != keys.len()) {
        return None;
    }
    keys.sort_unstable();
    let order: Vec<u32> = keys.into_iter().map(|(_, _, i)| i).collect();
    models.iter_mut().for_each(|model| model.arrange(&order));
    Some(order)
}

/// The box a structure's file states by its `sides` and `angles`; none of one ångström each way,
/// which the PDB has written where there is no crystal.
pub(crate) fn stated_cell(sides: [f64; 3], angles: [f64; 3]) -> Option<UnitCell> {
    UnitCell::of_sides(sides, angles).filter(|_| sides != [1.0; 3])
}

/// `values`, taken, without the room a list has that grew one by one: up to as much again.
fn kept<T>(values: &mut Vec<T>) -> Vec<T> {
    let mut values = std::mem::take(values);
    values.shrink_to_fit();
    values
}

/// A trajectory from a file's models — one frame each, every one holding the first model's atoms
/// — its title, the bonds it states, as index pairs in any order and repeated as files repeat
/// them, and the helices and strands it states. `what` names the records atoms come from, for the
/// error when there are none.
pub(crate) fn assemble(
    mut models: Vec<Model>,
    title: &str,
    stated: impl IntoIterator<Item = (u32, u32)>,
    secondary: Vec<Span>,
    what: &str,
) -> Result<Trajectory, ParseError> {
    let Some(first) = models.first_mut() else {
        return Err(error(1, format!("no atoms: the file has no {what}")));
    };
    let elements = first.elements.clone();
    let mut labels = kept(&mut first.labels);
    if labels.len() != elements.len() {
        labels = Vec::new();
    }
    let mut b_factors = kept(&mut first.b_factors);
    if b_factors.len() != elements.len() || b_factors.iter().all(|&b| b == 0.0) {
        b_factors = Vec::new();
    }
    let mut occupancies = kept(&mut first.occupancies);
    if occupancies.len() != elements.len() || occupancies.iter().all(|&o| o == 1.0) {
        occupancies = Vec::new();
    }
    let mut copied = kept(&mut first.places);
    if copied.len() != elements.len() || (0..).zip(&copied).all(|(i, &place)| i == place) {
        copied = Vec::new();
    }
    let several = models.len() > 1;
    let mut frames = Vec::with_capacity(models.len());
    for (k, mut model) in models.into_iter().enumerate() {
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
            positions: kept(&mut model.positions),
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
        labels,
        b_factors,
        occupancies,
        copied,
        frames: Frames::held(frames),
        bonds,
        secondary,
        ..Trajectory::single("", elements, Vec::new())
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_topology_s_atom_is_of_the_element_its_name_and_mass_say() {
        let of = |name, residue, mass| weighed(name, residue, mass).symbol();
        assert_eq!(of("CA", "ALA", 12.011), "C");
        assert_eq!(of("HA", "ALA", 1.008), "H");
        // A united atom's hydrogens are in its mass: CHARMM19's CH2E is no nitrogen.
        assert_eq!(of("CB", "ALA", 14.027), "C");
        assert_eq!(of("CG1", "VAL", 15.035), "C");
        // Masses moved from atoms to their hydrogens, so that a run takes steps of 4 fs.
        assert_eq!(of("HB1", "ALA", 3.024), "H");
        assert_eq!(of("CB", "ALA", 5.963), "C");
        // An ion whose name says another element, in a residue of its own.
        assert_eq!(of("SOD", "IONS", 22.98977), "Na");
        assert_eq!(of("SOD", "SOD", 22.98977), "Na");
        // A site of no mass is of no element: TIP4P's fourth.
        assert_eq!(of("OM", "TIP4", 0.0), "X");
    }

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
