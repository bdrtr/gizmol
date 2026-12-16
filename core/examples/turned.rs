//! How each side chain is bent, and what is to be thought of it: for holding against MolProbity.
//!
//! ```bash
//! cargo run --release -p gizmol-core --example turned -- STRUCTURE...
//! ```

use std::path::Path;

use gizmol_core::rotamers::side_chains;

fn main() {
    for path in std::env::args().skip(1) {
        let structure = match gizmol_core::read(Path::new(&path)) {
            Ok(structure) => structure,
            Err(e) => {
                eprintln!("{path}: {e}");
                continue;
            }
        };
        println!("# {path}");
        let frame = structure.frames.at(0);
        for side in side_chains(&structure, &frame.positions) {
            let label = &structure.labels[side.atom as usize];
            let angles: Vec<String> = (side.angles().iter().map(|a| format!("{a:.2}"))).collect();
            println!(
                "{} {} {} {} {:.6} {} {}",
                label.chain,
                label.residue,
                label.number,
                side.verdict().name(),
                side.share,
                side.rotamer().unwrap_or("-"),
                angles.join(" "),
            );
        }
    }
}
