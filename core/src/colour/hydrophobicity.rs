//! How little an amino acid's side chain likes water, and the colours that say so.

use super::{between, written};
use crate::sequence::letter;
use crate::Trajectory;

/// The ends of the scale: arginine's number, the least hydrophobic, and isoleucine's.
const ENDS: [f32; 2] = [-4.5, 4.5];

/// The least hydrophobic's colour, the middle's and the most's: apart from those of charges and of B
/// factors, and from one another to eyes that do not tell red from green.
const SCALE: [[f32; 3]; 3] = [written(0x0E7C86), written(0xDDDDDD), written(0xB8700A)];

/// The hydropathy of the amino acid a file calls `residue` (J. Kyte and R. F. Doolittle, "A simple method
/// for displaying the hydropathic character of a protein", J. Mol. Biol. 157, 105, 1982, table 2); none of
/// any other residue, modified ones among them.
#[doc(alias("hydropathy", "Kyte-Doolittle"))]
pub fn hydrophobicity(residue: &str) -> Option<f32> {
    Some(match letter(residue, false) {
        'I' => 4.5,
        'V' => 4.2,
        'L' => 3.8,
        'F' => 2.8,
        'C' => 2.5,
        'M' => 1.9,
        'A' => 1.8,
        'G' => -0.4,
        'T' => -0.7,
        'S' => -0.8,
        'W' => -0.9,
        'Y' => -1.3,
        'P' => -1.6,
        'H' => -3.2,
        'E' | 'Q' | 'D' | 'N' => -3.5,
        'K' => -3.9,
        'R' => -4.5,
        _ => return None,
    })
}

/// The number of each atom's residue.
pub(crate) fn of_atoms(trajectory: &Trajectory) -> Vec<Option<f32>> {
    let mut last = None;
    let of_label = |label: &crate::AtomLabel| match &last {
        Some((residue, number)) if *residue == label.residue => *number,
        _ => {
            let number = hydrophobicity(&label.residue);
            last = Some((label.residue, number));
            number
        }
    };
    let mut numbers: Vec<Option<f32>> = trajectory.labels.iter().map(of_label).collect();
    numbers.resize(trajectory.elements.len(), None);
    numbers
}

/// The colour `along` the scale, 0 the least hydrophobic to 1 the most.
pub(crate) fn along(along: f32) -> [f32; 3] {
    between(&SCALE, 2.0 * along)
}

/// The colour of an amino acid of this `number`.
pub(crate) fn colour(number: f32) -> [f32; 3] {
    along((number - ENDS[0]) / (ENDS[1] - ENDS[0]))
}
