//! The clusters of a run by its alpha carbons, to be held against GROMACS's `cluster`.
//!
//!     cargo run --release -p gizmol-core --example clustered -- STRUCTURE RUN WITHIN...
//!
//! For each distance, Å: a line for each cluster with its size, its middle and its members, frames from 0.

use std::path::Path;
use std::time::Instant;

use gizmol_core::clusters::Comparing;
use gizmol_core::motion::representatives;
use gizmol_core::polymer::Polymer;

fn main() -> Result<(), String> {
    let given: Vec<String> = std::env::args().skip(1).collect();
    let [structure, run, within @ ..] = &given[..] else {
        return Err("give a structure, a run and distances, Å".into());
    };
    let run = gizmol_core::formats::read_over(Path::new(structure), &[run.into()]);
    let run = run.map_err(|e| e.to_string())?;
    let atoms = representatives(&run, &Polymer::of(&run), |_| true);
    let began = Instant::now();
    let mut comparing = Comparing::new(&run, &atoms.atoms)?;
    let chosen = comparing.chosen().to_vec();
    comparing.take(&chosen, 1.0);
    let distances = comparing.done();
    eprintln!("{atoms}, {} frames: {:?}", chosen.len(), began.elapsed());
    let began = Instant::now();
    let found = distances.found();
    eprintln!(
        "found: {found} Å of {}, {:?}",
        distances.most,
        began.elapsed()
    );
    for within in within {
        let within: f64 = within
            .parse()
            .map_err(|_| format!("{within}: a number, Å"))?;
        let began = Instant::now();
        let clusters = distances.clusters(within);
        eprintln!("within {within}: {:?}", began.elapsed());
        println!("# {within}");
        for cluster in &clusters.each {
            let members: Vec<String> = cluster.members.iter().map(usize::to_string).collect();
            let count = cluster.members.len();
            println!("{count} {} {}", cluster.middle, members.join(" "));
        }
    }
    Ok(())
}
