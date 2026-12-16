//! Which residues touch which, in one structure, or what of that differs in two: for holding against other
//! programs.
//!
//! ```bash
//! cargo run --release -p gizmol-core --example touching -- 1ake.cif.gz [4ake.cif.gz]
//! ```

use std::path::Path;
use std::sync::Arc;

use gizmol_core::assembly::Operation;
use gizmol_core::contact_map::{rows_of, rows_of_two, ContactMap};
use gizmol_core::polymer::Polymer;
use gizmol_core::superpose::{self, Posed};
use gizmol_core::{displaced, formats, tables, Trajectory};

fn main() -> Result<(), String> {
    let read = |path: String| -> Result<(Trajectory, Polymer), String> {
        let t = formats::read(Path::new(&path)).map_err(|e| format!("{path}: {e}"))?;
        let polymer = Polymer::of(&t);
        Ok((t, polymer))
    };
    let all = std::env::args().skip(1).map(read);
    let all = all.collect::<Result<Vec<_>, String>>()?;
    let (first, others) = all.split_first().ok_or("give one file or two")?;
    let posed = |(trajectory, polymer)| Posed {
        trajectory,
        polymer,
        frame: 0,
    };
    let onto = posed((&first.0, &first.1));
    let mut several = vec![(&first.0, Operation::IDENTITY)];
    for (t, polymer) in others.iter().take(1) {
        several.push((t, superpose::lay(posed((t, polymer)), onto)?.operation));
    }
    let system = Trajectory::together(&several);
    let polymer = Polymer::of(&system);
    let rows = match several.len() {
        1 => rows_of(&system, &polymer, 0),
        _ => rows_of_two(&system, &displaced::likes(&system, &polymer), 1),
    };
    let frame = system.frames.first();
    let began = std::time::Instant::now();
    let map = ContactMap::new(&system, Arc::new(rows), frame.exact());
    let [both, one, other] = map.counts(0..map.rows.len(), 0..map.rows.len());
    eprintln!(
        "{} residues, {both} {one} {other} touch, {:.0} ms",
        map.rows.len(),
        began.elapsed().as_secs_f64() * 1e3
    );
    let all = vec![true; system.elements.len()];
    print!("{}", tables::touching(&system, &all, &map));
    Ok(())
}
