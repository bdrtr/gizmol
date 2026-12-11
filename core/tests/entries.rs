//! Real entries, from the files in `tests/data/` (see its README).

use std::path::Path;

use gizmol_core::bonds::Order;
use gizmol_core::{bonds, read, Trajectory};

fn entry(file: &str) -> Trajectory {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(file);
    read(&path).unwrap_or_else(|e| panic!("{e}"))
}

#[test]
fn crambin_reads_the_same_from_pdb_and_mmcif() {
    let (pdb, cif) = (entry("1crn.pdb"), entry("1crn.cif"));
    assert_eq!(pdb.elements.len(), 327);
    assert_eq!(pdb.elements, cif.elements);
    assert_eq!(pdb.frames, cif.frames, "positions and title");
    // Who the atoms are: the authors' names and numbers, in both.
    assert_eq!(pdb.labels.len(), 327);
    assert_eq!(pdb.labels, cif.labels);
    let first = &pdb.labels[0];
    assert_eq!(first.to_string(), "N THR 1 A");
    // The three disulfides, from CONECT and from _struct_conn.
    assert_eq!(pdb.bonds.len(), 3);
    assert_eq!(pdb.bonds, cif.bonds);
    assert_eq!(bonds::of(&pdb), bonds::of(&cif));
}

#[test]
fn crambin_reads_the_same_from_mmcif_and_binarycif() {
    // All of it: its B factors, its helices and its assembly too.
    assert_eq!(entry("1crn.bcif.gz"), entry("1crn.cif"));
}

#[test]
fn crambin_s_disulfides_join_its_six_sulphurs() {
    let t = entry("1crn.cif");
    let sulphur = |i: u32| t.elements[i as usize].symbol() == "S";
    assert!(t.bonds.iter().all(|&(a, b)| sulphur(a) && sulphur(b)));
    let joined: std::collections::BTreeSet<u32> =
        t.bonds.iter().flat_map(|&(a, b)| [a, b]).collect();
    assert_eq!(joined.len(), 6);
}

#[test]
fn crambin_s_double_bonds_from_the_mmcif_dictionary() {
    let (pdb, cif) = (entry("1crn.pdb"), entry("1crn.cif"));
    // A PDB file states none: its standard residues' come from the dictionary, the same.
    assert_eq!(pdb.orders, cif.orders);
    let found = bonds::of(&cif);
    let name = |i: u32| {
        let l = &cif.labels[i as usize];
        format!("{} {}{}", l.name, l.residue, l.number)
    };
    let doubles: Vec<String> = cif
        .orders
        .iter()
        .map(|(&(i, j), &order)| {
            assert_eq!(order, Order::Double, "crambin has no triple bond");
            assert!(
                found.binary_search(&(i, j)).is_ok(),
                "{} {} are bonded",
                name(i),
                name(j)
            );
            format!("{}={}", name(i), name(j))
        })
        .collect();
    // Every residue's carbonyl, its last residue's too.
    let carbonyls = doubles
        .iter()
        .filter(|d| d.starts_with("C ") && d.contains("=O "))
        .count();
    assert_eq!(carbonyls, 46);
    // Tyr 29's ring in its Kekulé form: three double bonds, no two at one atom.
    let tyrosine =
        |i: u32| cif.labels[i as usize].residue == "TYR" && cif.labels[i as usize].number == "29";
    let ring: Vec<(u32, u32)> = cif
        .orders
        .keys()
        .copied()
        .filter(|&(i, j)| {
            tyrosine(i)
                && tyrosine(j)
                && cif.labels[i as usize].name.starts_with('C')
                && cif.labels[i as usize].name != "C"
        })
        .collect();
    let atoms: std::collections::BTreeSet<u32> = ring.iter().flat_map(|&(i, j)| [i, j]).collect();
    assert_eq!((ring.len(), atoms.len()), (3, 6), "{ring:?}");
    // Side chains: Arg's guanidinium, Asn's and Asp's and Glu's carbonyls, the rings of Phe 13
    // and Tyr 29 and 44.
    assert_eq!(doubles.len(), 46 + 2 + 3 + 1 + 1 + 3 + 2 * 3, "{doubles:?}");
}
