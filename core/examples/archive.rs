//! A folder of structure files read one after another: which are refused, where an entry is there in
//! both formats, what one says and the other does not, and whether each can be drawn — its cartoon
//! and its balls and sticks made, with no number in them that is none. For checking against many
//! real entries (a random thousand of the PDB were the first).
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

use gizmol_core::cartoon::{self, Resolution};
use gizmol_core::colour::Colouring;
use gizmol_core::polymer::Polymer;
use gizmol_core::scene::Scene;
use gizmol_core::style::Style;
use gizmol_core::{bonds, formats, secondary, Trajectory};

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
    let (mut files, mut refused, mut differing, mut broken) = (0, 0, 0, 0);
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
        if let Some(t) = read.first() {
            let small = |which: &usize| t.assemblies[*which].atom_count() < 1_000_000;
            let made = (0..t.assemblies.len())
                .filter(small)
                .map(|k| t.assembled(k));
            for (k, t) in std::iter::once(t.clone()).chain(made).enumerate() {
                if let Err(what) = draw(&t) {
                    broken += 1;
                    println!("BROKEN {entry}, assembly {k} (0 is the file): {what}");
                }
            }
        }
    }
    println!(
        "{files} files, {refused} refused, {differing} entries differ between formats, \
         {broken} drawings broken; the slowest {} in {:.1} s",
        slowest.1.display(),
        slowest.0
    );
    if refused + broken > 0 {
        std::process::exit(1);
    }
}

/// Makes what the viewer draws of `t`: what of it is not a number, if anything.
fn draw(t: &Trajectory) -> Result<(), String> {
    let last = t.frames.count() - 1;
    let polymer = Polymer::of(t);
    let (origin, radius) = t.bounds();
    if !radius.is_finite() {
        return Err(format!("its radius is {radius}"));
    }
    let structure = secondary::assign(t, &polymer, last);
    let coarse = Resolution {
        sections: 3,
        sides: 6,
    };
    let ribbons = cartoon::ribbons(t, &polymer, &structure, &[], last, origin, coarse);
    let vertices = ribbons.positions.iter().zip(&ribbons.normals);
    let odd = |v: &[f32; 3]| v.iter().any(|x| !x.is_finite());
    let bad = vertices.filter(|(p, n)| odd(p) || odd(n)).count();
    if bad > 0 {
        return Err(format!("{bad} of its cartoon's vertices"));
    }
    let bonds = bonds::of(t);
    for style in [Style::BallAndStick, Style::Cartoon] {
        let plan = Scene::of_all(style, Colouring::Standard).plan(t, &polymer);
        let shapes = plan.shapes(t, &bonds, &polymer, last, origin);
        let bad = shapes.sticks.iter().filter(|s| odd(&s.from) || odd(&s.to));
        let bad = bad.count() + shapes.balls.iter().filter(|b| odd(&b.centre)).count();
        if bad > 0 {
            return Err(format!("{bad} balls and sticks in {}", style.name()));
        }
    }
    Ok(())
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
    compare("frames", count(a.frames.count()), count(b.frames.count()));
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
            let (a, b) = (a.frames.at(0).positions[*i], b.frames.at(0).positions[*i]);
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
