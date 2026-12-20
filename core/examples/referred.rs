//! Where each residue of a file lies in a protein of UniProt's, as a table, to be held against SIFTS.
//!
//!     cargo run --release -p gizmol-core --example referred -- [--sifts FOLDER] FILE...
//!
//! One table for all the files, each row with its file's name before it. With `--sifts`, each file's
//! stretches are those of FOLDER's `1abc.json`, PDBe's answer for the entry, and not the file's own.

use std::path::Path;

use gizmol_core::{formats, proteins};

fn main() -> Result<(), String> {
    println!("file,chain,residue,number,structure,protein,position");
    let mut given: Vec<String> = std::env::args().skip(1).collect();
    let answers = match given.first().map(String::as_str) {
        Some("--sifts") => Some(given.drain(..2).nth(1).ok_or("--sifts needs a folder")?),
        _ => None,
    };
    for file in given {
        let path = Path::new(&file);
        let mut trajectory = formats::read(path).map_err(|e| format!("{file}: {e}"))?;
        if let Some(folder) = &answers {
            let entry = path.file_name().and_then(|n| n.to_str()).unwrap_or("");
            let entry = entry.split('.').next().unwrap_or("").to_ascii_lowercase();
            let answer = Path::new(folder).join(format!("{entry}.json"));
            let answer = std::fs::read_to_string(&answer).map_err(|e| format!("{entry}: {e}"))?;
            trajectory.proteins = proteins::stated(&answer)?;
        }
        let all = vec![true; trajectory.elements.len()];
        let named = path
            .file_name()
            .map_or(String::new(), |n| n.to_string_lossy().into());
        eprintln!(
            "{named}: {}",
            proteins::said(&trajectory, &proteins::of(&trajectory, &all))
        );
        for row in proteins::table(&trajectory, &all).lines().skip(1) {
            println!("{named},{row}");
        }
    }
    Ok(())
}
