//! What a file holds once read: atoms, who they are, and frames of their positions.

use std::collections::BTreeMap;
use std::fmt;

use crate::assembly::Assembly;
use crate::secondary::Span;
use crate::Element;

/// Who an atom is in a biomolecule, as PDB and mmCIF name it: which atom of which residue of
/// which chain. A part the file leaves out is empty.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct AtomLabel {
    /// The atom's name in its residue: `CA`, `OG1`, `FE`.
    pub name: String,
    /// The residue's name, or the ligand's: `THR`, `HEM`, `HOH`.
    pub residue: String,
    /// The residue's number as the file's authors numbered it, with its insertion code if it has
    /// one: `12`, `52A`.
    pub number: String,
    /// The chain: `A`.
    pub chain: String,
}

impl fmt::Display for AtomLabel {
    /// The parts the file gave, atom first: `OG1 THR 12 A`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let parts = [&self.name, &self.residue, &self.number, &self.chain];
        let mut first = true;
        for part in parts.into_iter().filter(|p| !p.is_empty()) {
            if !first {
                f.write_str(" ")?;
            }
            f.write_str(part)?;
            first = false;
        }
        Ok(())
    }
}

/// One snapshot of a system: where each atom is.
#[derive(Clone, Debug, PartialEq)]
pub struct Frame {
    /// The frame's caption: an XYZ comment line (a step, an energy), a PDB model and title.
    pub comment: String,
    /// One position per atom, Å, in the order of [`Trajectory::elements`].
    pub positions: Vec<[f64; 3]>,
}

/// A system's atoms and one or more frames of their positions. A single structure is a
/// trajectory of one frame. The atoms are the same in every frame: a file that changes them
/// between frames is refused when read.
#[derive(Clone, Debug, PartialEq)]
pub struct Trajectory {
    /// The atoms, in file order.
    pub elements: Vec<Element>,
    /// Who each atom is, in the order of [`elements`](Self::elements); empty for a file that names
    /// no atoms, such as XYZ. A file names them once, in its first model.
    pub labels: Vec<AtomLabel>,
    /// Each atom's B factor, Å², as the file's first model gives it, or what its writer put in that
    /// column: a fluctuation from a simulation, a prediction's [`confidence`](Self::confidence).
    /// Empty for a format that has none, and where every one is 0, as programs write it that have
    /// none to give.
    pub b_factors: Vec<f32>,
    /// Whether the file says its [`b_factors`](Self::b_factors) are a predicted structure's
    /// confidence in their place: pLDDT, 0 to 100, more being better.
    pub confidence: bool,
    /// At least one frame.
    pub frames: Vec<Frame>,
    /// The bonds the file states, `(i, j)` with `i < j`, sorted, such as PDB's CONECT records.
    /// Empty for a format that states none. [`crate::bonds::of`] adds the ones distances show.
    pub bonds: Vec<(u32, u32)>,
    /// The orders of bonds that are not single: `(i, j)` with `i < j` → 2 for a double bond, 3
    /// for a triple. As the file states them for each kind of residue (mmCIF's
    /// `_chem_comp_bond`); for a file that states none, the standard amino acids' and
    /// nucleotides' from [`crate::dictionary`]. A bond not listed is single, or its order is not
    /// known. Aromatic rings are in their Kekulé form, as the Chemical Component Dictionary writes
    /// them.
    pub orders: BTreeMap<(u32, u32), u8>,
    /// The helices and strands the file states, such as PDB's HELIX and SHEET records; empty for
    /// one that states none, whose structure [`crate::secondary::assign`] works out.
    pub secondary: Vec<Span>,
    /// The biological assemblies the file states, in its order; [`assembled`](Self::assembled)
    /// makes one of them.
    pub assemblies: Vec<Assembly>,
    /// Which of the file's atoms each is a copy of, in an assembly made from them; empty where the
    /// atoms are the file's own.
    pub copied: Vec<u32>,
}

impl Trajectory {
    /// A single structure, with no stated bonds.
    pub fn single(
        comment: impl Into<String>,
        elements: Vec<Element>,
        positions: Vec<[f64; 3]>,
    ) -> Trajectory {
        Trajectory {
            elements,
            labels: Vec::new(),
            b_factors: Vec::new(),
            confidence: false,
            frames: vec![Frame {
                comment: comment.into(),
                positions,
            }],
            bonds: Vec::new(),
            orders: BTreeMap::new(),
            secondary: Vec::new(),
            assemblies: Vec::new(),
            copied: Vec::new(),
        }
    }

    /// The centre of the box around every atom in every frame, and the radius of the sphere
    /// about it that holds them all, Å: what a camera frames.
    pub fn bounds(&self) -> ([f64; 3], f64) {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for p in self.frames.iter().flat_map(|f| &f.positions) {
            for i in 0..3 {
                lo[i] = lo[i].min(p[i]);
                hi[i] = hi[i].max(p[i]);
            }
        }
        if lo[0] > hi[0] {
            return ([0.0; 3], 0.0);
        }
        let centre = [0, 1, 2].map(|i| (lo[i] + hi[i]) / 2.0);
        let radius = self
            .frames
            .iter()
            .flat_map(|f| &f.positions)
            .map(|p| distance(*p, centre))
            .fold(0.0, f64::max);
        (centre, radius)
    }

    /// What there is to show of it: each of its assemblies, then what the file lists, `None`,
    /// unless one of them is just that.
    pub fn showings(&self) -> Vec<Option<usize>> {
        let count = self.elements.len();
        let listed = self.assemblies.iter().any(|a| a.is_as_listed(count));
        let assemblies = (0..self.assemblies.len()).map(Some);
        assemblies.chain((!listed).then_some(None)).collect()
    }

    /// The number the file has atom `i` under, from 1: its place among the file's atoms, whose
    /// copy it may be.
    pub fn number_of(&self, i: usize) -> usize {
        self.copied.get(i).map_or(i, |&atom| atom as usize) + 1
    }

    /// Whether each atom is in one of `chains`, as the file names them: none for a file that names
    /// no atoms.
    pub fn in_chains(&self, chains: &[String]) -> Vec<bool> {
        let named = self.labels.len() == self.elements.len();
        (0..self.elements.len())
            .map(|i| named && chains.contains(&self.labels[i].chain))
            .collect()
    }

    /// The same with only the frames `kept`, in that order: a copy of what is shown without the rest
    /// of a long trajectory.
    ///
    /// # Panics
    ///
    /// If `kept` is empty or names a frame the trajectory does not have.
    pub fn with_frames(&self, kept: &[usize]) -> Trajectory {
        assert!(!kept.is_empty(), "a trajectory has at least one frame");
        Trajectory {
            elements: self.elements.clone(),
            labels: self.labels.clone(),
            b_factors: self.b_factors.clone(),
            confidence: self.confidence,
            frames: kept.iter().map(|&k| self.frames[k].clone()).collect(),
            bonds: self.bonds.clone(),
            orders: self.orders.clone(),
            secondary: self.secondary.clone(),
            assemblies: self.assemblies.clone(),
            copied: self.copied.clone(),
        }
    }
}

/// The distance between two points, Å.
pub fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn with_frames_keeps_the_atoms_and_the_frames_asked_for() {
        let t = crate::samples::water_stretch(10);
        let copy = t.with_frames(&[0, 7]);
        assert_eq!(copy.frames, [t.frames[0].clone(), t.frames[7].clone()]);
        assert_eq!(
            (copy.elements, copy.labels, copy.bonds, copy.secondary),
            (t.elements, t.labels, t.bonds, t.secondary)
        );
    }

    #[test]
    fn a_label_shows_the_parts_the_file_gave() {
        let full = AtomLabel {
            name: "OG1".into(),
            residue: "THR".into(),
            number: "12".into(),
            chain: "A".into(),
        };
        assert_eq!(full.to_string(), "OG1 THR 12 A");
        let water = AtomLabel {
            name: "O".into(),
            residue: "HOH".into(),
            ..AtomLabel::default()
        };
        assert_eq!(water.to_string(), "O HOH");
        assert_eq!(AtomLabel::default().to_string(), "");
    }
}
