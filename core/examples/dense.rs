//! Where some of a run's atoms are through it, as an OpenDX map, to be held against MDAnalysis's `DensityAnalysis`.
//!
//!     cargo run --release -p gizmol-core --example dense -- STRUCTURE RUN SELECTION CELL OUT.dx [FITTED]
//!
//! FITTED lays the frames over the first by those atoms, made whole first, as a window does.

use std::path::Path;
use std::time::Instant;

use gizmol_core::density::{counted, Counts};
use gizmol_core::formats::{self, dx};
use gizmol_core::motion::Fit;
use gizmol_core::polymer::Polymer;
use gizmol_core::select::Selection;

fn main() -> Result<(), String> {
    let given: Vec<String> = std::env::args().skip(1).collect();
    let [structure, run, selection, cell, out, fitted @ ..] = &given[..] else {
        return Err("give a structure, a run, a selection, a cell's width and a file".into());
    };
    let run = formats::read_over(Path::new(structure), &[run.into()]);
    let mut run = run.map_err(|e| e.to_string())?;
    let find = |text: &str, run: &_| {
        let of = Selection::parse(text).map_err(|e| e.to_string())?;
        of.atoms(run, &Polymer::of(run), 0)
            .map_err(|e| e.to_string())
    };
    if let Some(by) = fitted.first() {
        run = run.whole().map_err(|e| e.to_string())?;
        let marked = find(by, &run)?;
        let atoms: Vec<u32> = (0..).zip(marked).filter(|a| a.1).map(|a| a.0).collect();
        run = run.fitted(&Fit::new(&run, &atoms, 0)?);
    }
    let (atoms, is_water) = counted(&run, &find(selection, &run)?);
    let cell: f64 = cell.parse().map_err(|_| format!("{cell}: no number"))?;
    let began = Instant::now();
    let mut counts = Counts::new(cell)?;
    let frames: Vec<usize> = (0..run.frames.count()).collect();
    counts.count(&run, &atoms, &frames, 1.0);
    let took = began.elapsed();
    let map = counts.map(is_water)?;
    eprintln!(
        "{} atoms in {} frames, {:?} cells, up to {:.4} per Å³: {took:?}",
        atoms.len(),
        counts.frames(),
        map.grid().size,
        map.range()[1]
    );
    std::fs::write(out, dx::write(&map, &[])).map_err(|e| e.to_string())
}
