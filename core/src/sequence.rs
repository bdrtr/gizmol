//! A system's sequence: each chain's amino acids and nucleotides, in order, as one-letter codes —
//! what a sequence panel lists, and what a click on a letter picks.
//!
//! A chain is what the file names one (`A`, `B`, …): its stretches of protein, DNA or RNA
//! ([`Polymer`]'s backbones) one after another, a gap in the model marked where one stretch ends
//! and the next begins. Ligands, ions and water are no part of it.

use std::ops::Range;

use crate::polymer::Polymer;
use crate::Trajectory;

/// One chain's sequence.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Chain {
    /// Which of the system's structures it is of, from 0.
    pub structure: usize,
    /// Its name, as the file gives it; empty for a file that names none.
    pub name: String,
    /// Its amino acids and nucleotides, in order.
    pub monomers: Vec<Monomer>,
}

/// An amino acid or a nucleotide of a chain.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Monomer {
    /// Its one-letter code ([`letter`]).
    pub letter: char,
    /// Its place in [`Polymer::monomers`]' order: what its colour is looked up by
    /// ([`crate::colour::Colouring::residues`]).
    pub index: usize,
    /// Its atoms.
    pub atoms: Range<u32>,
    /// The atom the cartoon passes through, an alpha carbon or a C4′: what picking it picks.
    pub trace: u32,
    /// Whether the chain is broken just before it: residues missing from the model, or a bond
    /// too long to be one.
    pub after_gap: bool,
}

impl Chain {
    /// The letters, gaps left out.
    pub fn letters(&self) -> String {
        self.monomers.iter().map(|m| m.letter).collect()
    }
}

/// The one-letter code of residue `name`: IUPAC's for the 20 amino acids, selenomethionine,
/// selenocysteine and pyrrolysine, and for the nucleotides of DNA and RNA; the names molecular
/// dynamics force fields give the protonation states of His, Cys, Asp, Glu and Lys read as theirs.
/// `X` for any other amino acid, `N` for any other nucleotide.
pub fn letter(name: &str, nucleotide: bool) -> char {
    if nucleotide {
        return match name {
            "DA" | "A" => 'A',
            "DC" | "C" => 'C',
            "DG" | "G" => 'G',
            "DT" | "T" => 'T',
            "DU" | "U" => 'U',
            _ => 'N',
        };
    }
    match name {
        "ALA" => 'A',
        "ARG" => 'R',
        "ASN" => 'N',
        "ASP" | "ASH" => 'D',
        "CYS" | "CYX" | "CYM" => 'C',
        "GLN" => 'Q',
        "GLU" | "GLH" => 'E',
        "GLY" => 'G',
        "HIS" | "HID" | "HIE" | "HIP" | "HSD" | "HSE" | "HSP" => 'H',
        "ILE" => 'I',
        "LEU" => 'L',
        "LYS" | "LYN" => 'K',
        "MET" | "MSE" => 'M',
        "PHE" => 'F',
        "PRO" => 'P',
        "SER" => 'S',
        "THR" => 'T',
        "TRP" => 'W',
        "TYR" => 'Y',
        "VAL" => 'V',
        "SEC" => 'U',
        "PYL" => 'O',
        _ => 'X',
    }
}

/// Each chain's sequence, the chains in the order their first stretch comes in [`Polymer`]:
/// proteins, then DNA and RNA. Empty for a file that names no atoms. Chains of two structures are
/// two, whatever their names.
pub fn chains(trajectory: &Trajectory, polymer: &Polymer) -> Vec<Chain> {
    if trajectory.labels.len() != trajectory.elements.len() {
        return Vec::new();
    }
    let amino = polymer.backbones.iter().map(|b| {
        b.residues
            .iter()
            .map(|r| (r.atoms.clone(), r.ca))
            .collect::<Vec<_>>()
    });
    let nucleic = polymer.nucleic.iter().map(|b| {
        b.nucleotides
            .iter()
            .map(|n| (n.atoms.clone(), n.c4))
            .collect::<Vec<_>>()
    });
    let stretches = amino.map(|s| (s, false)).chain(nucleic.map(|s| (s, true)));
    let mut chains: Vec<Chain> = Vec::new();
    let mut index = 0;
    for (stretch, nucleotide) in stretches {
        let (structure, name) = trajectory.chain_of(stretch[0].1 as usize);
        let same = |c: &Chain| (c.structure, c.name.as_str()) == (structure, name);
        let at = match chains.iter().position(same) {
            Some(at) => at,
            None => {
                chains.push(Chain {
                    structure,
                    name: name.into(),
                    monomers: Vec::new(),
                });
                chains.len() - 1
            }
        };
        let chain = &mut chains[at];
        let broken = !chain.monomers.is_empty();
        for (k, (atoms, trace)) in stretch.into_iter().enumerate() {
            let residue = &trajectory.labels[trace as usize].residue;
            chain.monomers.push(Monomer {
                letter: letter(residue, nucleotide),
                index,
                atoms,
                trace,
                after_gap: broken && k == 0,
            });
            index += 1;
        }
    }
    chains
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats::pdb;

    fn crambin() -> Trajectory {
        pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("crambin")
    }

    #[test]
    fn crambin_s_one_chain() {
        let t = crambin();
        let polymer = Polymer::of(&t);
        let chains = chains(&t, &polymer);
        assert_eq!(chains.len(), 1);
        assert_eq!(chains[0].name, "A");
        assert_eq!(
            chains[0].letters(),
            "TTCCPSIVARSNFNVCRLPGTPEAICATYTGCIIIPGATCPGDYAN"
        );
        // In the cartoon's order, each through its alpha carbon.
        let order: Vec<(usize, u32)> = polymer
            .monomers()
            .enumerate()
            .map(|(k, (_, trace))| (k, trace))
            .collect();
        let listed: Vec<(usize, u32)> = chains[0]
            .monomers
            .iter()
            .map(|m| (m.index, m.trace))
            .collect();
        assert_eq!(listed, order);
        assert!(chains[0]
            .monomers
            .iter()
            .all(|m| !m.after_gap && t.labels[m.trace as usize].name == "CA"));
    }

    #[test]
    fn a_gap_is_marked_and_the_chain_kept_whole() {
        let mut t = crambin();
        let polymer = Polymer::of(&t);
        // Residues 20 to 46 moved 20 Å away: two stretches, one chain.
        let from = polymer.backbones[0].residues[19].atoms.start as usize;
        for p in &mut t.frames.edit(0).positions[from..] {
            p[0] += 20.0;
        }
        let chains = chains(&t, &Polymer::of(&t));
        assert_eq!(chains.len(), 1);
        let gaps: Vec<usize> = (0..46)
            .filter(|&k| chains[0].monomers[k].after_gap)
            .collect();
        assert_eq!(gaps, [19]);
    }

    #[test]
    fn the_dodecamer_s_two_strands() {
        let t = pdb::parse(include_str!("../tests/data/1bna.pdb")).expect("1BNA");
        let chains = chains(&t, &Polymer::of(&t));
        let named: Vec<(&str, String)> = chains
            .iter()
            .map(|c| (c.name.as_str(), c.letters()))
            .collect();
        assert_eq!(
            named,
            [
                ("A", "CGCGAATTCGCG".to_string()),
                ("B", "CGCGAATTCGCG".to_string())
            ]
        );
        assert_eq!(chains[1].monomers[0].index, 12);
    }

    #[test]
    fn letters_of_the_unusual() {
        assert_eq!(letter("MSE", false), 'M');
        assert_eq!(letter("HIE", false), 'H');
        assert_eq!(letter("ABC", false), 'X');
        assert_eq!(letter("DT", true), 'T');
        assert_eq!(letter("PSU", true), 'N');
        // A nucleotide named like an amino acid's code is still a nucleotide.
        assert_eq!(letter("C", true), 'C');
        assert_eq!(letter("A", false), 'X');
    }

    #[test]
    fn no_names_no_sequence() {
        let water = crate::samples::water();
        assert!(chains(&water, &Polymer::of(&water)).is_empty());
    }
}
