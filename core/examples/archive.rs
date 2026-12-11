//! A folder of structure files read one after another: which are refused, and where an entry is
//! there in both formats, what one says and the other does not. For checking the readers against
//! many real entries (a random thousand of the PDB were the first).
//!
//! ```text
//! cargo run --release -p gizmol-core --example archive -- FOLDER...
//! ```
//!
//! Files are paired by the part of their name before the first dot: `1ABC.cif.gz` with
//! `1ABC.pdb.gz`, in one folder or two.

use std::collections::{BTreeMap, BTreeSet};
use std::path::PathBuf;
use std::time::Instant;

use gizmol_core::polymer::Polymer;
use gizmol_core::{bonds, formats, Trajectory};

fn main() {
    let folders: Vec<String> = std::env::args().skip(1).collect();
    if folders.is_empty() {
        eprintln!("usage: archive FOLDER...");
        std::process::exit(2);
    }
    let mut entries: BTreeMap<String, Vec<PathBuf>> = BTreeMap::new();
    for folder in &folders {
        let listed = std::fs::read_dir(folder).unwrap_or_else(|e| {
            eprintln!("{folder}: {e}");
            std::process::exit(2);
        });
        for path in listed.flatten().map(|f| f.path()) {
            let name = path.file_name().unwrap_or_default().to_string_lossy();
            let entry = name.split('.').next().unwrap_or_default().to_string();
            if formats::for_path(&path).is_some() {
                entries.entry(entry).or_default().push(path);
            }
        }
    }
    let (mut files, mut refused, mut differing) = (0, 0, 0);
    let mut slowest = (0.0, PathBuf::new());
    for (entry, mut paths) in entries {
        paths.sort();
        let mut read = Vec::new();
        for path in paths {
            files += 1;
            let start = Instant::now();
            match gizmol_core::read(&path) {
                Ok(t) => read.push(t),
                Err(e) => {
                    refused += 1;
                    println!("REFUSED {e}");
                }
            }
            let took = start.elapsed().as_secs_f64();
            if took > slowest.0 {
                slowest = (took, path);
            }
        }
        if let [a, b] = &read[..] {
            let said = differences(a, b);
            if !said.is_empty() {
                differing += 1;
                println!("{entry}: {}", said.join("; "));
            }
        }
        for t in &read {
            for which in 0..t.assemblies.len() {
                if t.assemblies[which].atom_count() < 1_000_000 {
                    let made = t.assembled(which);
                    assert_eq!(made.labels.len(), made.elements.len(), "{entry}");
                }
            }
        }
    }
    println!(
        "{files} files, {refused} refused, {differing} entries differ between formats; \
         the slowest {} in {:.1} s",
        slowest.1.display(),
        slowest.0
    );
    if refused > 0 {
        std::process::exit(1);
    }
}

/// What two readings of one entry do not agree on: `a` from one format, `b` from the other.
fn differences(a: &Trajectory, b: &Trajectory) -> Vec<String> {
    let mut said = Vec::new();
    let mut compare = |what: &str, a: String, b: String| {
        if a != b {
            said.push(format!("{what} {a} and {b}"));
        }
    };
    let count = |n: usize| n.to_string();
    compare("atoms", count(a.elements.len()), count(b.elements.len()));
    compare("frames", count(a.frames.len()), count(b.frames.len()));
    let chains = |t: &Trajectory| {
        let chains: BTreeSet<&str> = t.labels.iter().map(|l| l.chain.as_str()).collect();
        chains.into_iter().collect::<Vec<_>>().join(",")
    };
    compare("chains", chains(a), chains(b));
    let drawn = |t: &Trajectory| {
        let polymer = Polymer::of(t);
        let (amino, nucleic) = (polymer.residue_count(), polymer.nucleotide_count());
        format!("{amino} amino acids, {nucleic} nucleotides")
    };
    compare("polymers", drawn(a), drawn(b));
    compare(
        "bonds",
        count(bonds::of(a).len()),
        count(bonds::of(b).len()),
    );
    let spans = |t: &Trajectory| t.secondary.len().to_string();
    compare("helices and strands", spans(a), spans(b));
    let assemblies = |t: &Trajectory| {
        let sizes = t.assemblies.iter().map(|a| a.atom_count().to_string());
        sizes.collect::<Vec<_>>().join(",")
    };
    compare("assemblies of", assemblies(a), assemblies(b));
    if a.elements.len() == b.elements.len() {
        let apart = |i: &usize| {
            let (a, b) = (a.frames[0].positions[*i], b.frames[0].positions[*i]);
            // An mmCIF file may give more decimals than a PDB file's three.
            (0..3).any(|k| (a[k] - b[k]).abs() > 0.000_501)
        };
        let moved = (0..a.elements.len()).filter(apart).count();
        compare("atoms elsewhere", count(moved), count(0));
        let other = |i: &usize| a.labels[*i] != b.labels[*i] || a.elements[*i] != b.elements[*i];
        let renamed = (0..a.elements.len()).filter(other).count();
        compare("atoms named otherwise", count(renamed), count(0));
    }
    said
}
