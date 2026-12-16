//! How far each residue of structures lies from its like in the first, once they are laid over it: for holding
//! against other programs.
//!
//! ```bash
//! cargo run --release -p gizmol-core --example displaced -- 1ake.cif.gz 4ake.cif.gz...
//! ```

use std::path::Path;

use gizmol_core::assembly::Operation;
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
    let (first, others) = all.split_first().ok_or("give two files or more")?;
    let posed = |(trajectory, polymer)| Posed {
        trajectory,
        polymer,
        frame: 0,
    };
    let onto = posed((&first.0, &first.1));
    let mut several = vec![(&first.0, Operation::IDENTITY)];
    for (t, polymer) in others {
        several.push((t, superpose::lay(posed((t, polymer)), onto)?.operation));
    }
    let system = Trajectory::together(&several);
    let likes = displaced::likes(&system, &Polymer::of(&system));
    let all = vec![true; system.elements.len()];
    let first = system.frames.first();
    print!(
        "{}",
        tables::displacements(&system, &all, &likes, first.exact())
    );
    Ok(())
}
