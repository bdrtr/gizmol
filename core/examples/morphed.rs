//! The way from each structure to the next, once they are laid over the first, as a file with a frame for each step: for
//! looking at what becomes of its bonds.
//!
//! ```bash
//! cargo run --release -p gizmol-core --example morphed -- way.pdb 60 1ake.cif.gz 4ake.cif.gz...
//! ```

use std::path::Path;
use std::time::Instant;

use gizmol_core::assembly::Operation;
use gizmol_core::morph::Way;
use gizmol_core::polymer::Polymer;
use gizmol_core::superpose::{self, Posed};
use gizmol_core::writing::{self, Format};
use gizmol_core::{bonds, displaced, formats, Frame, Trajectory};

fn main() -> Result<(), String> {
    let usage = "give a file to write, how many steps, and two structures or more";
    let mut args = std::env::args().skip(1);
    let out = args.next().ok_or(usage)?;
    let steps = args.next().and_then(|n| n.parse().ok()).ok_or(usage)?;
    let read = |path: String| -> Result<(Trajectory, Polymer), String> {
        let t = formats::read(Path::new(&path)).map_err(|e| format!("{path}: {e}"))?;
        let polymer = Polymer::of(&t);
        Ok((t, polymer))
    };
    let all = args.map(read).collect::<Result<Vec<_>, String>>()?;
    let (first, others) = all.split_first().ok_or(usage)?;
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
    let polymer = Polymer::of(&system);
    let bonds = bonds::of(&system);
    let begun = Instant::now();
    let likes = displaced::likes(&system, &polymer);
    let way = Way::through(&system, &polymer, &likes, &bonds, 0, steps)?;
    let frames = way.frames();
    let took = begun.elapsed();
    let frames: Vec<&Frame> = frames.iter().collect();
    let format = Format::of(Path::new(&out)).ok_or("give a .pdb or a .cif to write")?;
    let written = writing::write_frames(&system, &polymer, &bonds, &way.marked(), &frames, format)?;
    std::fs::write(&out, written.text).map_err(|e| format!("{out}: {e}"))?;
    println!(
        "{out}: {} atoms, {} frames, {took:.1?}",
        written.atoms,
        frames.len()
    );
    Ok(())
}
