//! What gizmol reads from a file, without a window: for checking a reader, or a file.
//!
//! ```text
//! cargo run --release -p gizmol-core --example inspect -- FILE...
//! ```
//!
//! A file of frames alone (XTC, TRR, DCD, Amber's) is read over the structure named before it, as
//! is a structure's file named right after a topology.

use std::collections::BTreeMap;
use std::path::PathBuf;

use gizmol_core::{bonds, formats, Filling};

fn main() {
    let paths: Vec<String> = std::env::args().skip(1).collect();
    if paths.is_empty() {
        eprintln!("usage: inspect FILE...");
        std::process::exit(2);
    }
    let mut failed = false;
    let mut each: Vec<Vec<PathBuf>> = Vec::new();
    for path in paths.into_iter().map(PathBuf::from) {
        // (a structure right after a topology is where its atoms are)
        let places = |files: &Vec<PathBuf>| files.len() == 1 && formats::is_placeless(&files[0]);
        match (formats::motion_for_path(&path), each.last_mut()) {
            (Some(_), Some(files)) => files.push(path),
            (None, Some(files)) if places(files) && !formats::is_placeless(&path) => {
                files.push(path)
            }
            _ => each.push(vec![path]),
        }
    }
    for files in &each {
        let path = files[0].as_path();
        let t = match formats::read_over(path, &files[1..]) {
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
        let mut beads: BTreeMap<&str, usize> = BTreeMap::new();
        for bead in t.beads.iter().flatten() {
            *beads.entry(bead.named()).or_default() += 1;
        }
        if !beads.is_empty() {
            let beads: Vec<String> = beads
                .iter()
                .map(|(kind, n)| format!("{n} {kind}"))
                .collect();
            println!("  beads     {}", beads.join(", "));
        }
        println!("  frames    {}", t.frames.count());
        println!(
            "  bonds     {} ({} stated by the file)",
            bonds::of(&t).len(),
            t.bonds.len()
        );
        let (centre, radius) = t.bounds();
        println!("  bounds    centre {centre:.3?} Å, radius {radius:.3} Å");
        println!("  comment   {}", t.frames.first().comment);
        if let Some(cell) = t.frames.first().cell {
            let (sides, angles) = cell.sides();
            println!("  box       {sides:.3?} Å, {angles:.2?}°");
            println!(
                "  molecules {}",
                match (cell.filling, t.whole()) {
                    (Filling::Crystal, _) => "in a crystal".into(),
                    (_, Ok(_)) => "can be made whole".into(),
                    (_, Err(why)) => why.to_string(),
                }
            );
        }
        match t.frames.get(t.frames.count() - 1).map(|last| last.time) {
            Ok(Some(time)) => println!("  last      {time} ps"),
            Ok(None) => {}
            Err(e) => {
                eprintln!("{}: {e}", path.display());
                failed = true;
            }
        }
    }
    if failed {
        std::process::exit(1);
    }
}
