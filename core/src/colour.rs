//! Colourings: how atoms and a cartoon's amino acids and nucleotides are coloured, apart from how
//! they are drawn.
//!
//! - **standard**: atoms by element (CPK, Jmol's palette), the cartoon by structure (Jmol's
//!   scheme: [`Secondary::colour`] for a protein, violet for DNA, magenta for RNA);
//! - **chain**: each chain a colour, in the order the file first names them (Tableau 10, its
//!   ten colours again from the eleventh chain): the cartoon and the chain's carbon atoms, other
//!   elements by element so a ligand's oxygens and nitrogens still read as such (PyMOL's
//!   `util.cbc`);
//! - **rainbow**: each chain from blue at its first amino acid or nucleotide to red at its last,
//!   the cartoon and their carbons; other atoms as standard. What it shows is how a chain folds:
//!   which ends of it are near.
//!
//! An atom the file does not name (XYZ) keeps its element's colour in every colouring.

use std::collections::HashMap;

use crate::polymer::{NucleicAcid, Polymer};
use crate::secondary::Secondary;
use crate::{Element, Trajectory};

/// How atoms and amino acids are coloured.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Colouring {
    /// Atoms by element, the cartoon by structure.
    #[default]
    Standard,
    /// By chain.
    Chain,
    /// Each chain from blue to red, first amino acid to last.
    Rainbow,
}

/// DNA's colour in Jmol's structure scheme, sRGB 0–1.
const DNA: [f32; 3] = [
    0xAE as f32 / 255.0,
    0x00 as f32 / 255.0,
    0xFE as f32 / 255.0,
];
/// RNA's.
const RNA: [f32; 3] = [
    0xFD as f32 / 255.0,
    0x00 as f32 / 255.0,
    0x81 as f32 / 255.0,
];

/// Tableau 10, sRGB 0–1: ten colours told apart at a glance, for chains.
const CHAINS: [[f32; 3]; 10] = [
    [
        0x4E as f32 / 255.0,
        0x79 as f32 / 255.0,
        0xA7 as f32 / 255.0,
    ],
    [
        0xF2 as f32 / 255.0,
        0x8E as f32 / 255.0,
        0x2B as f32 / 255.0,
    ],
    [
        0xE1 as f32 / 255.0,
        0x57 as f32 / 255.0,
        0x59 as f32 / 255.0,
    ],
    [
        0x76 as f32 / 255.0,
        0xB7 as f32 / 255.0,
        0xB2 as f32 / 255.0,
    ],
    [
        0x59 as f32 / 255.0,
        0xA1 as f32 / 255.0,
        0x4F as f32 / 255.0,
    ],
    [
        0xED as f32 / 255.0,
        0xC9 as f32 / 255.0,
        0x48 as f32 / 255.0,
    ],
    [
        0xB0 as f32 / 255.0,
        0x7A as f32 / 255.0,
        0xA1 as f32 / 255.0,
    ],
    [
        0xFF as f32 / 255.0,
        0x9D as f32 / 255.0,
        0xA7 as f32 / 255.0,
    ],
    [
        0x9C as f32 / 255.0,
        0x75 as f32 / 255.0,
        0x5F as f32 / 255.0,
    ],
    [
        0xBA as f32 / 255.0,
        0xB0 as f32 / 255.0,
        0xAC as f32 / 255.0,
    ],
];

impl Colouring {
    /// Every colouring, in the order a viewer steps through them.
    pub const ALL: [Colouring; 3] = [Colouring::Standard, Colouring::Chain, Colouring::Rainbow];

    /// Its name, for a viewer to show.
    pub fn name(self) -> &'static str {
        match self {
            Colouring::Standard => "standard",
            Colouring::Chain => "chain",
            Colouring::Rainbow => "rainbow",
        }
    }

    /// The colouring after this one in [`ALL`](Self::ALL), the first after the last.
    pub fn next(self) -> Colouring {
        let at = Self::ALL.iter().position(|&c| c == self).unwrap_or(0);
        Self::ALL[(at + 1) % Self::ALL.len()]
    }

    /// Each atom's colour as balls and sticks draw it, sRGB 0–1, in atom order.
    pub fn atoms(self, trajectory: &Trajectory, polymer: &Polymer) -> Vec<[f32; 3]> {
        let mut colours: Vec<[f32; 3]> = trajectory.elements.iter().map(|e| e.color()).collect();
        let labelled = trajectory.labels.len() == trajectory.elements.len();
        let carbon = |i: usize| trajectory.elements[i] == Element::C;
        match self {
            Colouring::Standard => {}
            Colouring::Chain if labelled => {
                let chains = chain_colours(trajectory);
                for (i, colour) in colours.iter_mut().enumerate() {
                    if carbon(i) {
                        *colour = chains[trajectory.labels[i].chain.as_str()];
                    }
                }
            }
            Colouring::Rainbow => {
                let residues = rainbow(trajectory, polymer);
                for ((atoms, _), colour) in polymer.monomers().zip(residues) {
                    for atom in atoms {
                        if carbon(atom as usize) {
                            colours[atom as usize] = colour;
                        }
                    }
                }
            }
            Colouring::Chain => {}
        }
        colours
    }

    /// Each amino acid's and nucleotide's colour as the cartoon draws it, sRGB 0–1, in the order
    /// [`Polymer::monomers`] gives them and [`crate::cartoon::Ribbons::residue`] numbers them.
    /// `structure` is the amino acids', as [`crate::secondary::assign`] gives it.
    pub fn residues(
        self,
        trajectory: &Trajectory,
        polymer: &Polymer,
        structure: &[Vec<Secondary>],
    ) -> Vec<[f32; 3]> {
        match self {
            Colouring::Standard => {
                let nucleotides = polymer.nucleic.iter().flat_map(|b| &b.nucleotides);
                let amino = structure.iter().flatten().map(|k| k.colour());
                amino
                    .chain(nucleotides.map(|n| match n.acid {
                        NucleicAcid::Dna => DNA,
                        NucleicAcid::Rna => RNA,
                    }))
                    .collect()
            }
            Colouring::Chain => {
                let chains = chain_colours(trajectory);
                polymer
                    .monomers()
                    .map(|(_, trace)| chains[trajectory.labels[trace as usize].chain.as_str()])
                    .collect()
            }
            Colouring::Rainbow => rainbow(trajectory, polymer),
        }
    }
}

/// Each chain's colour, the chains in the order the file first names them.
fn chain_colours(trajectory: &Trajectory) -> HashMap<&str, [f32; 3]> {
    let mut colours = HashMap::new();
    for label in &trajectory.labels {
        let next = colours.len();
        colours
            .entry(label.chain.as_str())
            .or_insert(CHAINS[next % CHAINS.len()]);
    }
    colours
}

/// Each amino acid's and nucleotide's rainbow colour, as [`Polymer::monomers`] gives them: its
/// place along its chain, gaps and all, from blue to red.
fn rainbow(trajectory: &Trajectory, polymer: &Polymer) -> Vec<[f32; 3]> {
    let residues: Vec<&str> = polymer
        .monomers()
        .map(|(_, trace)| trajectory.labels[trace as usize].chain.as_str())
        .collect();
    let mut length: HashMap<&str, usize> = HashMap::new();
    for &chain in &residues {
        *length.entry(chain).or_default() += 1;
    }
    let mut seen: HashMap<&str, usize> = HashMap::new();
    residues
        .iter()
        .map(|&chain| {
            let place = seen.entry(chain).or_default();
            let along = *place as f32 / (length[chain] - 1).max(1) as f32;
            *place += 1;
            // Hue from 240° (blue) to 0° (red).
            hsv((1.0 - along) * 240.0, 0.85, 0.95)
        })
        .collect()
}

/// A colour from hue (degrees), saturation and value, sRGB 0–1.
fn hsv(hue: f32, saturation: f32, value: f32) -> [f32; 3] {
    let c = value * saturation;
    let h = (hue / 60.0).rem_euclid(6.0);
    let x = c * (1.0 - (h % 2.0 - 1.0).abs());
    let [r, g, b] = match h as u32 {
        0 => [c, x, 0.0],
        1 => [x, c, 0.0],
        2 => [0.0, c, x],
        3 => [0.0, x, c],
        4 => [x, 0.0, c],
        _ => [c, 0.0, x],
    };
    let m = value - c;
    [r + m, g + m, b + m]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats::pdb;
    use crate::{samples, secondary};

    fn crambin() -> Trajectory {
        pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("crambin reads")
    }

    #[test]
    fn standard_is_element_and_structure() {
        let t = crambin();
        let polymer = Polymer::of(&t);
        let structure = secondary::assign(&t, &polymer, 0);
        let atoms = Colouring::Standard.atoms(&t, &polymer);
        assert!(atoms.iter().zip(&t.elements).all(|(c, e)| *c == e.color()));
        let residues = Colouring::Standard.residues(&t, &polymer, &structure);
        assert_eq!(residues.len(), 46);
        assert_eq!(residues[0], Secondary::Sheet.colour());
        assert_eq!(residues[10], Secondary::Helix.colour());
    }

    #[test]
    fn chain_colours_the_chain_and_its_carbons() {
        let mut t = crambin();
        // The second half named chain B.
        let half = Polymer::of(&t).backbones[0].residues[23].atoms.start as usize;
        for label in &mut t.labels[half..] {
            label.chain = "B".into();
        }
        let polymer = Polymer::of(&t);
        let structure = secondary::assign(&t, &polymer, 0);
        let residues = Colouring::Chain.residues(&t, &polymer, &structure);
        assert!(residues[..23].iter().all(|&c| c == CHAINS[0]));
        assert!(residues[23..].iter().all(|&c| c == CHAINS[1]));
        let atoms = Colouring::Chain.atoms(&t, &polymer);
        for (i, colour) in atoms.iter().enumerate() {
            let want = match (t.elements[i] == Element::C, i < half) {
                (true, true) => CHAINS[0],
                (true, false) => CHAINS[1],
                (false, _) => t.elements[i].color(),
            };
            assert_eq!(*colour, want, "atom {i}");
        }
    }

    #[test]
    fn rainbow_runs_blue_to_red_along_each_chain() {
        let t = crambin();
        let polymer = Polymer::of(&t);
        let structure = secondary::assign(&t, &polymer, 0);
        let residues = Colouring::Rainbow.residues(&t, &polymer, &structure);
        let blue = hsv(240.0, 0.85, 0.95);
        let red = hsv(0.0, 0.85, 0.95);
        assert_eq!((residues[0], residues[45]), (blue, red));
        // Red rises and blue falls, end to end.
        assert!(residues
            .windows(2)
            .all(|w| w[1][0] >= w[0][0] || w[1][2] <= w[0][2]));
        // An alpha carbon takes its amino acid's colour; its nitrogen keeps blue-violet CPK.
        let atoms = Colouring::Rainbow.atoms(&t, &polymer);
        let first = &polymer.backbones[0].residues[0];
        assert_eq!(atoms[first.ca as usize], blue);
        assert_eq!(atoms[first.n as usize], Element::N.color());
    }

    #[test]
    fn dna_is_violet_by_structure_and_runs_blue_to_red_along_each_strand() {
        let t = pdb::parse(include_str!("../tests/data/1bna.pdb")).expect("1BNA reads");
        let polymer = Polymer::of(&t);
        let standard = Colouring::Standard.residues(&t, &polymer, &[]);
        assert_eq!(standard, vec![DNA; 24]);
        let chain = Colouring::Chain.residues(&t, &polymer, &[]);
        assert_eq!((chain[0], chain[12]), (CHAINS[0], CHAINS[1]));
        let rainbow = Colouring::Rainbow.residues(&t, &polymer, &[]);
        let (blue, red) = (hsv(240.0, 0.85, 0.95), hsv(0.0, 0.85, 0.95));
        assert_eq!(
            [rainbow[0], rainbow[11], rainbow[12], rainbow[23]],
            [blue, red, blue, red]
        );
    }

    #[test]
    fn unnamed_atoms_keep_their_element_s_colour() {
        let t = samples::benzene();
        let polymer = Polymer::of(&t);
        for colouring in Colouring::ALL {
            let atoms = colouring.atoms(&t, &polymer);
            assert!(
                atoms.iter().zip(&t.elements).all(|(c, e)| *c == e.color()),
                "{}",
                colouring.name()
            );
            assert!(colouring.residues(&t, &polymer, &[]).is_empty());
        }
    }

    #[test]
    fn the_colourings_go_round() {
        let mut c = Colouring::default();
        for want in [Colouring::Chain, Colouring::Rainbow, Colouring::Standard] {
            c = c.next();
            assert_eq!(c, want);
        }
        assert_eq!(hsv(120.0, 1.0, 1.0), [0.0, 1.0, 0.0]);
    }
}
