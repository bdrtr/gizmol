//! How well each residue of a model fits its map: for holding against the Q-scores in the wwPDB's validation
//! reports.
//!
//! ```bash
//! cargo run --release -p gizmol-core --example fitted -- STRUCTURE MAP
//! ```

use std::path::Path;
use std::time::Instant;

use gizmol_core::map_fit;

fn main() -> Result<(), String> {
    let mut paths = std::env::args().skip(1);
    let (Some(structure), Some(map)) = (paths.next(), paths.next()) else {
        return Err("give a structure and its map".into());
    };
    let t = gizmol_core::read(Path::new(&structure)).map_err(|e| e.to_string())?;
    let maps = gizmol_core::formats::read_maps(Path::new(&map)).map_err(|e| e.to_string())?;
    let map = maps.first().ok_or("no map")?;
    let start = Instant::now();
    let all = vec![true; t.elements.len()];
    let q = map_fit::of_atoms(&t, map, 0, &all);
    eprintln!("{} atoms in {:?}", q.len(), start.elapsed());
    let mut first = 0;
    for atom in 1..=q.len() {
        let name = |i: usize| {
            (
                &t.labels[i].chain,
                &t.labels[i].number,
                &t.labels[i].residue,
            )
        };
        if atom < q.len() && name(atom) == name(first) {
            continue;
        }
        let (chain, number, residue) = name(first);
        let mean = map_fit::mean(&q[first..atom]);
        println!("{chain} {number} {residue} {mean:.4}");
        first = atom;
    }
    Ok(())
}
