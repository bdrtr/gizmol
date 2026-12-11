//! How a run moves, as a table: each frame's RMSD from the first, then each residue's RMSF, over the
//! alpha carbons and C4′s, or the atoms of what is in neither protein, DNA nor RNA.
//!
//! ```text
//! cargo run --release -p gizmol-core --example motion -- md.gro md.xtc
//! ```

use std::path::PathBuf;

use gizmol_core::motion::{coarse_to_fine, representatives, Fit, Measuring};
use gizmol_core::polymer::Polymer;
use gizmol_core::{formats, Trajectory};

fn main() {
    let paths: Vec<PathBuf> = std::env::args().skip(1).map(PathBuf::from).collect();
    let Some((structure, run)) = paths.split_first() else {
        eprintln!("usage: motion STRUCTURE [RUN...]");
        std::process::exit(2);
    };
    let read = formats::read_over(structure, run).map_err(|e| e.to_string());
    if let Err(e) = read.and_then(|trajectory| print(&trajectory)) {
        eprintln!("{e}");
        std::process::exit(1);
    }
}

fn print(trajectory: &Trajectory) -> Result<(), String> {
    let whole = trajectory.whole();
    let trajectory = whole.as_ref().unwrap_or(trajectory);
    let polymer = Polymer::of(trajectory);
    let by = representatives(trajectory, &polymer, |_| true);
    let fit = Fit::new(trajectory, &by.atoms, 0)?;
    let mut measuring = Measuring::new(trajectory, fit, &by.atoms, 0)?;
    for frames in coarse_to_fine(trajectory.frames.count()).chunks(64) {
        measuring.measure(frames, 1.0);
    }
    println!("# over {by}, laid over frame 1\n# frame, RMSD (Å)");
    for (k, rmsd) in measuring.rmsd().iter().enumerate() {
        println!("{}, {rmsd:.6}", k + 1);
    }
    println!("# atom, RMSF (Å)");
    for (&atom, rmsf) in by.atoms.iter().zip(measuring.rmsf()) {
        let name = trajectory.labels.get(atom as usize);
        let name = name.map_or(String::new(), |label| format!(" {label}"));
        println!("#{}{name}, {rmsf:.6}", atom + 1);
    }
    Ok(())
}
