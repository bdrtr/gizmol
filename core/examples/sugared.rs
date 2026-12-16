//! Which residues are drawn as which sugar's symbol, where, and which symbols are joined: for holding against other
//! programs.
//!
//! ```bash
//! cargo run --release -p gizmol-core --example sugared -- 6vxx.cif.gz
//! ```
//!
//! A line for each sugar, `sugar,FILE,CHAIN,NUMBER,COMPONENT,SYMBOL,X,Y,Z`, and one for each two that are joined,
//! `joined,FILE,CHAIN,NUMBER,CHAIN,NUMBER`; a sugar that is joined to what is none has `on` and that residue's name.

use std::collections::{BTreeSet, HashMap};
use std::path::Path;

use gizmol_core::colour::Colouring;
use gizmol_core::polymer::Polymer;
use gizmol_core::scene::Scene;
use gizmol_core::style::Style;
use gizmol_core::{bonds, formats};

fn main() -> Result<(), String> {
    for path in std::env::args().skip(1) {
        let t = formats::read(Path::new(&path)).map_err(|e| format!("{path}: {e}"))?;
        let polymer = Polymer::of(&t);
        let bonds = bonds::of(&t);
        let scene = Scene::of_all(Style::Symbols, Colouring::Standard);
        let plan = scene.plan(&t, &polymer);
        let frame = t.frames.first();
        let residue = |atom: u32| {
            let label = &t.labels[atom as usize];
            format!("{},{}", label.chain, label.number.clone())
        };
        let mut of_atom = HashMap::new();
        for sugar in plan.symbols_drawn(&polymer) {
            let [x, y, z] = sugar.centre(&frame.positions);
            let (name, symbol) = (&t.labels[sugar.trace() as usize].residue, sugar.symbol.name);
            let at = residue(sugar.trace());
            println!("sugar,{path},{at},{name},{symbol},{x:.3},{y:.3},{z:.3}");
            of_atom.extend(sugar.under.iter().map(|&atom| (atom, sugar.trace())));
        }
        let mut lines = BTreeSet::new();
        for (a, b) in bonds {
            lines.insert(match (of_atom.get(&a), of_atom.get(&b)) {
                (Some(a), Some(b)) if a != b => {
                    let (a, b) = (a.min(b), a.max(b));
                    format!("joined,{path},{},{}", residue(*a), residue(*b))
                }
                (Some(&of), None) | (None, Some(&of)) => {
                    let other = if of_atom.contains_key(&a) { b } else { a };
                    let name = &t.labels[other as usize].residue;
                    format!("on,{path},{},{},{name}", residue(of), residue(other))
                }
                _ => continue,
            });
        }
        lines.iter().for_each(|line| println!("{line}"));
    }
    Ok(())
}
