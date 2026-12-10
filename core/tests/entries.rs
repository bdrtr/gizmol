//! Real entries, from the files in `tests/data/` (see its README).

use std::path::Path;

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
fn crambin_s_disulfides_join_its_six_sulphurs() {
    let t = entry("1crn.cif");
    let sulphur = |i: u32| t.elements[i as usize].symbol() == "S";
    assert!(t.bonds.iter().all(|&(a, b)| sulphur(a) && sulphur(b)));
    let joined: std::collections::BTreeSet<u32> =
        t.bonds.iter().flat_map(|&(a, b)| [a, b]).collect();
    assert_eq!(joined.len(), 6);
}
