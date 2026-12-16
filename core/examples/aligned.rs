//! What a prediction's predicted aligned error is, for holding against the file read by another program: the
//! mean of each chain's residues laid by each chain's, and each residue's, laid by all.
//!
//! ```bash
//! cargo run --release -p gizmol-core --example aligned -- STRUCTURE ERROR.json
//! ```

use std::path::Path;

use gizmol_core::aligned_error::AlignedError;
use gizmol_core::polymer::Polymer;

fn main() -> Result<(), String> {
    let files: Vec<String> = std::env::args().skip(1).collect();
    let [structure, error] = &files[..] else {
        return Err("give a structure and its predicted aligned error".into());
    };
    let structure = gizmol_core::read(Path::new(structure)).map_err(|e| e.to_string())?;
    let error = AlignedError::read(Path::new(error))?;
    let all = 0..structure.elements.len() as u32;
    let atoms = error.fit(&structure, &Polymer::of(&structure), all)?;
    let mut ends = vec![0];
    let chain = |k: usize| structure.chain_of(atoms[k] as usize);
    ends.extend((1..atoms.len()).filter(|&k| chain(k - 1) != chain(k)));
    ends.push(atoms.len());
    let chains: Vec<_> = ends.windows(2).map(|pair| pair[0]..pair[1]).collect();
    let name = |k: usize| &structure.labels[atoms[k] as usize];
    for by in &chains {
        for of in &chains {
            let mean = error.mean(by.clone(), of.clone()).unwrap_or(f64::NAN);
            let (of, by) = (&name(of.start).chain, &name(by.start).chain);
            println!("chain {of} by {by} {mean:.6}");
        }
    }
    for k in 0..atoms.len() {
        let mean = error.mean(0..atoms.len(), k..k + 1).unwrap_or(f64::NAN);
        let label = name(k);
        println!(
            "{} {} {} {mean:.6}",
            label.chain, label.residue, label.number
        );
    }
    Ok(())
}
