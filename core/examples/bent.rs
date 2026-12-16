//! How each amino acid is bent, and what is to be thought of it: for holding against MolProbity.
//!
//! ```bash
//! cargo run --release -p gizmol-core --example bent -- STRUCTURE...
//! ```

use std::path::Path;

use gizmol_core::polymer::Polymer;
use gizmol_core::ramachandran::bends;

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
        for bend in bends(&structure, &Polymer::of(&structure), &frame.positions) {
            let label = &structure.labels[bend.atom as usize];
            println!(
                "{} {} {} {:.2} {:.2} {} {:.6} {}",
                label.chain,
                label.residue,
                label.number,
                bend.phi,
                bend.psi,
                bend.verdict().name(),
                bend.share,
                bend.kind.name(),
            );
        }
    }
}
