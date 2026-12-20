//! The bond search against molecules whose bonds can be counted by hand, and files read by name.

use std::path::{Path, PathBuf};

use gizmol_core::formats::{self, read_over, xyz};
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

    let other = dir.join("benzene.cml");
    std::fs::write(&other, "").unwrap();
    let unknown = gizmol_core::read(&other).unwrap_err().to_string();
    assert!(
        unknown.contains(
            "not a format gizmol reads yet (XYZ: .xyz; PDB: .pdb, .ent; mmCIF: .cif, .mmcif; \
             BinaryCIF: .bcif; GRO: .gro; GROMACS run input: .tpr; SDF: .sdf, .sd, .mol; MOL2: .mol2; \
             Gaussian cube: .cube, .cub; \
             Amber topology: .prmtop, .parm7; LAMMPS data: .data, .lmp; Molden: .molden, .mold, .molden_normal_modes; VASP POSCAR: .vasp, .poscar; PSF: .psf; any of them gzipped, .gz; \
             over one of them XTC: .xtc; TRR: .trr; DCD: .dcd; Amber NetCDF: .nc, .ncdf, .netcdf; \
             Amber restart: .rst7, .ncrst, .inpcrd, .restrt, .rst; LAMMPS dump: .lammpstrj, .lammpsdump; \
             NAMD binary coordinates: .coor; and maps, CCP4/MRC: \
             .ccp4, .map, .mrc; Gaussian cube: .cube, .cub; OpenDX: .dx)"
        ),
        "{unknown}"
    );
    let missing = gizmol_core::read(&dir.join("missing.xyz"))
        .unwrap_err()
        .to_string();
    assert!(missing.contains("missing.xyz"), "{missing}");
    std::fs::remove_dir_all(&dir).ok();
}

/// Hydrogen's molecule and two orbitals about it, on eight points.
const CUBE: &str = "H2
two orbitals
   -2   0.0  0.0 -2.0
    2   2.0  0.0  0.0
    2   0.0  2.0  0.0
    2   0.0  0.0  4.0
    1   1.0  0.0  0.0 -0.7
    1   1.0  0.0  0.0  0.7
    2    1    2
 0.5 -0.5 0.5  0.5 0.1 -0.1
 0.1  0.1 0.1 -0.1 0.1  0.1 0.0 0.0 0.0 0.0
";

#[test]
fn a_map_is_read_beside_its_atoms_or_with_none() {
    let dir = std::env::temp_dir().join(format!("gizmol-maps-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let cube = dir.join("h2.cube");
    std::fs::write(&cube, CUBE).unwrap();
    assert_eq!(gizmol_core::read(&cube).unwrap().elements.len(), 2);
    let maps = formats::read_maps(&cube).unwrap();
    let names: Vec<&str> = maps.iter().map(|m| m.name.as_str()).collect();
    assert_eq!(names, ["h2, orbital 1", "h2, orbital 2"]);
    assert_eq!(maps[1].range(), [-0.5, 0.5]);

    // Gzipped, and of a format that has no atoms.
    let dx = "object 1 class gridpositions counts 2 2 2\norigin 0 0 0\ndelta 1 0 0\ndelta 0 1 0\n\
              delta 0 0 1\nobject 3 class array data follows\n0 1 2\n3 4 5\n6 -7\n";
    let path = dir.join("pot.DX.gz");
    let file = std::fs::File::create(&path).unwrap();
    let mut gz = flate2::write::GzEncoder::new(file, flate2::Compression::fast());
    std::io::Write::write_all(&mut gz, dx.as_bytes()).unwrap();
    gz.finish().unwrap();
    let maps = formats::read_maps(&path).unwrap();
    assert_eq!(
        (maps[0].name.as_str(), maps[0].range()),
        ("pot", [-7.0, 6.0])
    );
    assert!(gizmol_core::read(&path).unwrap().elements.is_empty());

    // What is wrong is said with the file and its format.
    let broken = dir.join("broken.mrc");
    std::fs::write(&broken, "not a map").unwrap();
    let refused = formats::read_maps(&broken).unwrap_err().to_string();
    let says = "broken.mrc (CCP4/MRC): it is shorter than a map's header";
    assert!(refused.ends_with(says), "{refused}");
    let refused = formats::read_maps(&dir.join("a.pdb")).unwrap_err();
    assert!(refused.to_string().contains("not a map"), "{refused}");
    std::fs::remove_dir_all(&dir).ok();
}

/// A frame of three atoms as XTC has it, which packs no fewer than ten: every x at `x`, nm.
fn xtc_of_water(step: i32, x: f32) -> Vec<u8> {
    let mut bytes = Vec::new();
    for number in [1995, 3, step] {
        bytes.extend(number.to_be_bytes());
    }
    let mut numbers = vec![step as f32 * 0.5];
    numbers.extend([2.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 2.0]);
    bytes.extend(numbers.iter().flat_map(|v| v.to_be_bytes()));
    bytes.extend(3_i32.to_be_bytes());
    let positions = [x, 0.0, 0.0, x, 0.1, 0.0, x, 0.0, 0.1];
    bytes.extend(positions.iter().flat_map(|v| v.to_be_bytes()));
    bytes
}

#[test]
fn a_run_is_opened_over_its_structure_its_parts_one_after_another() {
    let dir = std::env::temp_dir().join(format!("gizmol-run-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let put = |name: &str, bytes: Vec<u8>| {
        let path = dir.join(name);
        std::fs::write(&path, bytes).unwrap();
        path
    };
    let water = put("water.xyz", xyz::write(&samples::water()).into_bytes());
    let benzene = put("benzene.xyz", xyz::write(&samples::benzene()).into_bytes());
    let first = put(
        "run.xtc",
        [xtc_of_water(0, 0.5), xtc_of_water(2, 0.75)].concat(),
    );
    let then = put("run.part0002.XTC", xtc_of_water(4, 1.0));

    let t = read_over(&water, &[first.clone(), then.clone()]).expect("it reads");
    assert_eq!(
        (t.structures[0].name.as_str(), t.frames.count()),
        ("water", 3)
    );
    let of = |k: usize| {
        let frame = t.frames.get(k).expect("it reads");
        (frame.positions[2][0], frame.time)
    };
    let frames = [(5.0, Some(0.0)), (7.5, Some(1.0)), (10.0, Some(2.0))];
    assert_eq!([of(0), of(1), of(2)], frames);

    let refused = |over: &Path, runs: &[PathBuf]| read_over(over, runs).unwrap_err().to_string();
    let other = refused(&benzene, std::slice::from_ref(&first));
    assert!(other.ends_with("benzene.xyz of 12"), "{other}");
    assert!(
        other.contains("run.xtc (XTC): it is of 3 atoms, and "),
        "{other}"
    );
    let alone = gizmol_core::read(&first).unwrap_err().to_string();
    assert!(
        alone.contains("name the structure they are of before it"),
        "{alone}"
    );
    let no_run = refused(&water, std::slice::from_ref(&benzene));
    assert!(
        no_run.contains("benzene.xyz: not frames alone (XTC"),
        "{no_run}"
    );
    std::fs::remove_dir_all(&dir).ok();
}
