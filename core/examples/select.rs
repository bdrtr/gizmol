//! What a selection is of a file: how many atoms and residues, and the first of them.
//!
//! ```text
//! cargo run --release -p gizmol-core --example select -- 4hhb.cif.gz "residues within 5 of HEM"
//! ```

use gizmol_core::polymer::Polymer;
use gizmol_core::select::{self, Selection};

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [file, texts @ ..] = args.as_slice() else {
        eprintln!("usage: select FILE SELECTION...");
        std::process::exit(2);
    };
    let t = gizmol_core::read(file.as_ref()).unwrap_or_else(|e| {
        eprintln!("{e}");
        std::process::exit(1);
    });
    let polymer = Polymer::of(&t);
    for text in texts {
        let start = std::time::Instant::now();
        let chosen = Selection::parse(text).and_then(|s| s.atoms(&t, &polymer, 0));
        let took = start.elapsed();
        match chosen {
            Err(e) => {
                println!("{text}\n  {e}");
                if let Some(at) = e.at {
                    println!("  {text}\n  {}^", " ".repeat(at));
                }
            }
            Ok(chosen) => {
                let atoms = chosen.iter().enumerate().filter(|(_, &c)| c);
                let atoms: Vec<u32> = atoms.map(|(i, _)| i as u32).collect();
                let residues = select::of_residues(&t, &atoms).unwrap_or("nothing".into());
                let short: String = residues.chars().take(150).collect();
                println!("{text}: {} atoms in {took:.1?}\n  {short}", atoms.len());
            }
        }
    }
}
