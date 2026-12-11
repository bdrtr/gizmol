//! What the wwPDB's Chemical Component Dictionary says of the standard residues that a file
//! without bond orders leaves out: the double bonds of the 20 amino acids and of the 8
//! nucleotides of DNA and RNA, in the dictionary's Kekulé form for aromatic rings. None of them
//! has a triple bond.
//!
//! An mmCIF file from the wwPDB carries these itself, in `_chem_comp_bond`, with those of its
//! ligands; a PDB file carries none. With this table a protein, DNA or RNA reads the same from
//! either. A ligand's bonds stay single in a PDB file: there are tens of thousands of kinds of
//! them, and nothing here fetches their definitions.
//!
//! The table is the dictionary's (`https://files.rcsb.org/ligands/view/ALA.cif` and the rest),
//! whose data are in the public domain (CC0); a test checks that crambin's PDB file, read with it,
//! gets the orders its mmCIF file states.

use std::collections::BTreeMap;

use crate::bonds::Order;
use crate::polymer::residues;
use crate::AtomLabel;

/// An amino acid's backbone carbonyl.
const CARBONYL: (&str, &str) = ("C", "O");
/// A nucleotide's phosphate: the dictionary's P=OP1.
const PHOSPHATE: (&str, &str) = ("P", "OP1");
/// Adenine's, and guanine's five-membered ring.
const ADENINE: [(&str, &str); 4] = [("C8", "N7"), ("C5", "C4"), ("C6", "N1"), ("C2", "N3")];
const GUANINE: [(&str, &str); 4] = [("C8", "N7"), ("C5", "C4"), ("C6", "O6"), ("C2", "N3")];
const CYTOSINE: [(&str, &str); 3] = [("C2", "O2"), ("N3", "C4"), ("C5", "C6")];
/// Thymine's, and uracil's.
const THYMINE: [(&str, &str); 3] = [("C2", "O2"), ("C4", "O4"), ("C5", "C6")];

/// Each standard residue's double bonds, by its atoms' names.
const DOUBLE: &[(&str, &[(&str, &str)])] = &[
    ("ALA", &[CARBONYL]),
    ("ARG", &[CARBONYL, ("CZ", "NH2")]),
    ("ASN", &[CARBONYL, ("CG", "OD1")]),
    ("ASP", &[CARBONYL, ("CG", "OD1")]),
    ("CYS", &[CARBONYL]),
    ("GLN", &[CARBONYL, ("CD", "OE1")]),
    ("GLU", &[CARBONYL, ("CD", "OE1")]),
    ("GLY", &[CARBONYL]),
    ("HIS", &[CARBONYL, ("CG", "CD2"), ("ND1", "CE1")]),
    ("ILE", &[CARBONYL]),
    ("LEU", &[CARBONYL]),
    ("LYS", &[CARBONYL]),
    ("MET", &[CARBONYL]),
    (
        "PHE",
        &[CARBONYL, ("CG", "CD1"), ("CD2", "CE2"), ("CE1", "CZ")],
    ),
    ("PRO", &[CARBONYL]),
    ("SER", &[CARBONYL]),
    ("THR", &[CARBONYL]),
    (
        "TRP",
        &[
            CARBONYL,
            ("CG", "CD1"),
            ("CD2", "CE2"),
            ("CE3", "CZ3"),
            ("CZ2", "CH2"),
        ],
    ),
    (
        "TYR",
        &[CARBONYL, ("CG", "CD1"), ("CD2", "CE2"), ("CE1", "CZ")],
    ),
    ("VAL", &[CARBONYL]),
    (
        "DA",
        &[PHOSPHATE, ADENINE[0], ADENINE[1], ADENINE[2], ADENINE[3]],
    ),
    ("DC", &[PHOSPHATE, CYTOSINE[0], CYTOSINE[1], CYTOSINE[2]]),
    (
        "DG",
        &[PHOSPHATE, GUANINE[0], GUANINE[1], GUANINE[2], GUANINE[3]],
    ),
    ("DT", &[PHOSPHATE, THYMINE[0], THYMINE[1], THYMINE[2]]),
    (
        "A",
        &[PHOSPHATE, ADENINE[0], ADENINE[1], ADENINE[2], ADENINE[3]],
    ),
    ("C", &[PHOSPHATE, CYTOSINE[0], CYTOSINE[1], CYTOSINE[2]]),
    (
        "G",
        &[PHOSPHATE, GUANINE[0], GUANINE[1], GUANINE[2], GUANINE[3]],
    ),
    ("U", &[PHOSPHATE, THYMINE[0], THYMINE[1], THYMINE[2]]),
];

/// An atom's name as the dictionary writes it: PDB files before format 3.0 (2007), and programs
/// that still write them, call a phosphate's oxygens `O1P` and `O2P`.
fn dictionary_name(name: &str) -> &str {
    match name {
        "O1P" => "OP1",
        "O2P" => "OP2",
        name => name,
    }
}

/// Whether `residue` is one of the 20 amino acids and 8 nucleotides of this table.
pub fn is_standard(residue: &str) -> bool {
    DOUBLE.iter().any(|(name, _)| *name == residue)
}

/// The double bonds of the standard residues among atoms `labels` names, `(i, j)` with `i < j`, as [`crate::Trajectory::orders`] holds them. A residue missing an atom of a bond (a
/// strand's first nucleotide, without its phosphate) has that bond left out.
pub fn orders(labels: &[AtomLabel]) -> BTreeMap<(u32, u32), Order> {
    let mut orders = BTreeMap::new();
    for residue in residues(labels) {
        let kind = &labels[residue.start as usize].residue;
        let Some(&(_, doubles)) = DOUBLE.iter().find(|(name, _)| name == kind) else {
            continue;
        };
        let find = |name: &str| {
            residue
                .clone()
                .find(|&i| dictionary_name(&labels[i as usize].name) == name)
        };
        for &(a, b) in doubles {
            if let (Some(i), Some(j)) = (find(a), find(b)) {
                orders.insert((i.min(j), i.max(j)), Order::Double);
            }
        }
    }
    orders
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats::pdb;

    #[test]
    fn each_residue_once_each_bond_once() {
        for (k, (name, doubles)) in DOUBLE.iter().enumerate() {
            assert!(
                !DOUBLE[..k].iter().any(|(other, _)| other == name),
                "{name} twice"
            );
            for (m, &(a, b)) in doubles.iter().enumerate() {
                assert_ne!(a, b);
                let same = |&(c, d): &(&str, &str)| (c, d) == (a, b) || (c, d) == (b, a);
                assert!(!doubles[..m].iter().any(same), "{name} {a}={b} twice");
            }
        }
        assert_eq!(DOUBLE.len(), 28);
    }

    #[test]
    fn the_dodecamer_s_bases_and_phosphates() {
        let t = pdb::parse(include_str!("../tests/data/1bna.pdb")).expect("1BNA");
        let found = crate::bonds::of(&t);
        let orders = orders(&t.labels);
        assert!(orders.keys().all(|pair| found.binary_search(pair).is_ok()));
        // CGCGAATTCGCG twice: per strand four C (3 each), four G (4), two A (4), two T (3); and
        // a phosphate for each nucleotide but a strand's first.
        assert_eq!(orders.len(), 2 * (4 * 3 + 4 * 4 + 2 * 4 + 2 * 3) + 2 * 11);
    }

    #[test]
    fn the_old_names_of_a_phosphate_s_oxygens() {
        let line = |serial: u32, name: &str, x: f64| {
            format!("ATOM  {serial:>5} {name:<4} DT  A   1    {x:>8.3}   0.000   0.000  1.00  0.00           {}\n", &name[..1])
        };
        let text = line(1, "P", 0.0) + &line(2, "O1P", 1.48) + &line(3, "O2P", -1.48);
        let t = pdb::parse(&text).expect("three atoms");
        assert_eq!(
            orders(&t.labels).into_iter().collect::<Vec<_>>(),
            [((0, 1), Order::Double)]
        );
    }
}
