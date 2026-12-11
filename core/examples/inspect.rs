//! What gizmol reads from a file, without a window: for checking a reader, or a file.
//!
//! ```text
//! cargo run --release -p gizmol-core --example inspect -- FILE...
//! ```

use std::collections::BTreeMap;
use std::path::Path;

use gizmol_core::{bonds, formats};

fn main() {
    let paths: Vec<String> = std::env::args().skip(1).collect();
    if paths.is_empty() {
        eprintln!("usage: inspect FILE...");
        std::process::exit(2);
    }
    let mut failed = false;
    for path in &paths {
        let path = Path::new(path);
        let t = match gizmol_core::read(path) {
            Ok(t) => t,
            Err(e) => {
                eprintln!("{e}");
                failed = true;
                continue;
            }
        };
        let format = formats::for_path(path).map_or("?", |f| f.name);
        let mut counts: BTreeMap<u32, (&str, usize)> = BTreeMap::new();
        for e in &t.elements {
            counts.entry(e.number()).or_insert((e.symbol(), 0)).1 += 1;
        }
        let composition: Vec<String> = counts.values().map(|(s, n)| format!("{s}{n}")).collect();
        println!("{} ({format})", path.display());
        println!(
            "  atoms     {}  {}",
            t.elements.len(),
            composition.join(" ")
        );
        println!("  frames    {}", t.frames.count());
        println!(
            "  bonds     {} ({} stated by the file)",
            bonds::of(&t).len(),
            t.bonds.len()
        );
        let (centre, radius) = t.bounds();
        println!("  bounds    centre {centre:.3?} Å, radius {radius:.3} Å");
        println!("  comment   {}", t.frames.at(0).comment);
    }
    if failed {
        std::process::exit(1);
    }
}
