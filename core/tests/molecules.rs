//! The bond search against molecules whose bonds can be counted by hand.

use gizmol_core::formats::xyz;
use gizmol_core::model::distance;
use gizmol_core::{bonds, samples, Element, Trajectory};

fn bonds_of(t: &Trajectory) -> Vec<(u32, u32)> {
    bonds::detect(&t.elements, &t.frames.at(0).positions)
}

#[test]
fn water_has_two_bonds_and_no_h_h() {
    assert_eq!(bonds_of(&samples::water()), [(0, 1), (0, 2)]);
}

#[test]
fn methane_has_four_c_h_bonds() {
    assert_eq!(
        bonds_of(&samples::methane()),
        [(0, 1), (0, 2), (0, 3), (0, 4)]
    );
}

#[test]
fn benzene_has_six_c_c_and_six_c_h_and_nothing_across_the_ring() {
    let t = samples::benzene();
    let bonds = bonds_of(&t);
    let kinds = |a: Element, b: Element| {
        bonds
            .iter()
            .filter(|&&(i, j)| {
                let pair = (t.elements[i as usize], t.elements[j as usize]);
                pair == (a, b) || pair == (b, a)
            })
            .count()
    };
    assert_eq!(bonds.len(), 12);
    assert_eq!(kinds(Element::C, Element::C), 6);
    assert_eq!(kinds(Element::C, Element::H), 6);
    // Each carbon bonds its two ring neighbours (k ± 1 mod 6), never the meta or para carbon.
    for &(i, j) in bonds.iter().filter(|&&(i, j)| i < 6 && j < 6) {
        assert!(matches!(j - i, 1 | 5), "C{i}–C{j}");
    }
}

#[test]
fn a_stretching_bond_stays_a_bond_and_the_bounds_hold_every_frame() {
    let t = samples::water_stretch(24);
    for frame in t.frames.at_hand() {
        assert_eq!(
            bonds::detect(&t.elements, &frame.positions).len(),
            2,
            "{}",
            frame.comment
        );
    }
    let (centre, radius) = t.bounds();
    let alone = t.bounds_of(&[true, false, false]);
    assert!(alone.1 < radius, "one atom's own: {alone:?}");
    assert_eq!(t.bounds_of(&[false; 3]), ([0.0; 3], 0.0));
    let frames = t.frames.at_hand();
    for p in frames.iter().flat_map(|f| &f.positions) {
        assert!(distance(*p, centre) <= radius + 1e-12);
    }
}

#[test]
fn a_file_is_read_by_its_extension() {
    let dir = std::env::temp_dir().join(format!("gizmol-read-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("Benzene.XYZ");
    std::fs::write(&path, xyz::write(&samples::benzene())).unwrap();
    let (read, built) = (gizmol_core::read(&path).unwrap(), samples::benzene());
    assert_eq!(read.elements, built.elements);
    let (back, there) = (read.frames.first(), built.frames.first());
    for (a, b) in back.positions.iter().zip(&there.positions) {
        assert!(distance(*a, *b) < 1e-9, "{a:?} {b:?}");
    }

    // A refused file: the message names the file, the format and the line.
    let broken = dir.join("broken.pdb");
    std::fs::write(
        &broken,
        "REMARK   1\nATOM      1  N   GLY A   1       0.000\n",
    )
    .unwrap();
    let refused = gizmol_core::read(&broken).unwrap_err().to_string();
    assert!(
        refused.ends_with(
            "broken.pdb (PDB): line 2: the line ends before its coordinates (columns 31–54)"
        ),
        "{refused}"
    );

    let other = dir.join("benzene.mol2");
    std::fs::write(&other, "").unwrap();
    let unknown = gizmol_core::read(&other).unwrap_err().to_string();
    assert!(
        unknown.contains(
            "not a format gizmol reads yet (XYZ: .xyz; PDB: .pdb, .ent; mmCIF: .cif, .mmcif; \
             any of them gzipped, .gz)"
        ),
        "{unknown}"
    );
    let missing = gizmol_core::read(&dir.join("missing.xyz"))
        .unwrap_err()
        .to_string();
    assert!(missing.contains("missing.xyz"), "{missing}");
    std::fs::remove_dir_all(&dir).ok();
}
