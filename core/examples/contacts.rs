//! What holds the ligands of files, without a window: a line for each contact, to be held against what
//! another program finds.
//!
//! ```text
//! cargo run --release -p gizmol-core --example contacts -- FILE...
//! ```
//!
//! Each line is the file, the kind, the ligand's residue and the other, and how far apart they are, Å.

use std::path::Path;

use gizmol_core::contacts::{self, Chemistry, Kind, Which};
use gizmol_core::polymer::Polymer;
use gizmol_core::select::Selection;
use gizmol_core::{bonds, formats};

fn main() {
    let files: Vec<String> = std::env::args().skip(1).collect();
    if files.is_empty() {
        eprintln!("usage: contacts FILE...");
        std::process::exit(2);
    }
    let ligand = Selection::parse("ligand").expect("the language has it");
    for path in &files {
        let t = match formats::read(Path::new(path)) {
            Ok(t) => t,
            Err(e) => {
                eprintln!("{e}");
                continue;
            }
        };
        let polymer = Polymer::of(&t);
        let Ok(of) = ligand.atoms(&t, &polymer, 0) else {
            continue;
        };
        let chemistry = Chemistry::of(&t, &polymer, &bonds::of(&t));
        let hidden = vec![false; of.len()];
        let frame = t.frames.at(0);
        let who = |atom: u32| {
            t.labels.get(atom as usize).map_or("-".into(), |l| {
                format!("{}:{}:{}", l.residue, l.chain, l.number)
            })
        };
        // Each ligand by itself, as the programs to compare with take them: two that touch are both.
        let mut residues: Vec<(String, Vec<bool>)> = Vec::new();
        for (atom, _) in of.iter().enumerate().filter(|(_, &is)| is) {
            let name = who(atom as u32);
            if residues.last().is_none_or(|(last, _)| *last != name) {
                residues.push((name, vec![false; of.len()]));
            }
            if let Some((_, marked)) = residues.last_mut() {
                marked[atom] = true;
            }
        }
        for (name, marked) in &residues {
            let found = contacts::between(&chemistry, frame.exact(), marked, &hidden, Which::All);
            for contact in found {
                let [a, b] = contact.atoms;
                let other = if marked[a as usize] { b } else { a };
                // (of a bridge neither end is the ligand's)
                let other = match contact.kind {
                    Kind::Water if chemistry_is_water(&t, a) => b,
                    Kind::Water => a,
                    _ => other,
                };
                println!(
                    "{path}\t{:?}\t{name}\t{}\t{:.2}",
                    contact.kind,
                    who(other),
                    contact.length
                );
            }
        }
    }
}

fn chemistry_is_water(t: &gizmol_core::Trajectory, atom: u32) -> bool {
    let label = t.labels.get(atom as usize);
    label.is_some_and(|l| gizmol_core::polymer::is_water(&l.residue))
}
