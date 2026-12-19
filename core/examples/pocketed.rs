//! The pockets of a structure, as a table, to be held against fpocket's.
//!
//!     cargo run --release -p gizmol-core --example pocketed -- FILE SELECTION [ATOMS.csv SPHERES.csv]
//!
//! ATOMS.csv gets the atoms they were looked for among, where they are and their B factors; SPHERES.csv every
//! alpha sphere, with the pocket it is in, from 1, or 0.

use std::path::Path;
use std::time::Instant;

use gizmol_core::formats;
use gizmol_core::pockets;
use gizmol_core::polymer::Polymer;
use gizmol_core::select::Selection;

fn main() -> Result<(), String> {
    let given: Vec<String> = std::env::args().skip(1).collect();
    let [file, selection, out @ ..] = &given[..] else {
        return Err("give a file and a selection".into());
    };
    let trajectory = formats::read(Path::new(file)).map_err(|e| e.to_string())?;
    let of = Selection::parse(selection).map_err(|e| e.to_string())?;
    let marked = of.atoms(&trajectory, &Polymer::of(&trajectory), 0);
    let atoms = pockets::atoms_of(&trajectory, &marked.map_err(|e| e.to_string())?);
    let frame = trajectory.frames.at(0);
    let b_factors = Some(&trajectory.b_factors[..]);
    let b_factors =
        b_factors.filter(|b| b.len() == trajectory.elements.len() && !trajectory.confidence);
    let began = Instant::now();
    let spheres = pockets::spheres(&frame.positions, &atoms, b_factors)?;
    let found = pockets::gathered(spheres.clone());
    eprintln!(
        "{} atoms, {} alpha spheres, {} pockets: {:?}",
        atoms.len(),
        spheres.len(),
        found.len(),
        began.elapsed()
    );
    print!("{}", pockets::table(&trajectory, &found));
    let [atoms_out, spheres_out] = out else {
        return Ok(());
    };
    let mut text = String::from("x,y,z,b\n");
    for &atom in &atoms {
        let [x, y, z] = frame.positions[atom as usize];
        let b = b_factors.map_or(0.0, |b| b[atom as usize]);
        text += &format!("{x},{y},{z},{b}\n");
    }
    std::fs::write(atoms_out, text).map_err(|e| e.to_string())?;
    // (each atom by its place among those)
    let place = |atom: u32| atoms.binary_search(&atom).unwrap_or(usize::MAX);
    let mut text = String::from("pocket,x,y,z,radius,a,b,c,d,open\n");
    let pocket_of = |sphere: &pockets::Sphere| {
        let has = |pocket: &pockets::Pocket| pocket.spheres.contains(sphere);
        found.iter().position(has).map_or(0, |k| k + 1)
    };
    for sphere in &spheres {
        let [x, y, z] = sphere.middle;
        let [a, b, c, d] = sphere.atoms.map(place);
        text += &format!(
            "{},{x},{y},{z},{},{a},{b},{c},{d},{}\n",
            pocket_of(sphere),
            sphere.radius,
            u8::from(sphere.is_open)
        );
    }
    std::fs::write(spheres_out, text).map_err(|e| e.to_string())
}
