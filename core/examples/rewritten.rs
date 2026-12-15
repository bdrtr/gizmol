//! Writes files as PDB and as mmCIF and reads them again: whether every atom is who and where it was,
//! and every bond there, for checking the writer on real files. With `--into FOLDER` it keeps what it
//! wrote there, for other programs to read.
//!
//! ```text
//! cargo run --release -p gizmol-core --example rewritten -- [--into FOLDER] FILE...
//! ```

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

use gizmol_core::polymer::Polymer;
use gizmol_core::writing::{self, Format};
use gizmol_core::{bonds, formats, Trajectory};

fn main() {
    let mut files: Vec<String> = std::env::args().skip(1).collect();
    let mut into = None;
    if let Some(at) = files.iter().position(|arg| arg == "--into") {
        files.remove(at);
        if at < files.len() {
            into = Some(PathBuf::from(files.remove(at)));
        }
    }
    if files.is_empty() {
        eprintln!("usage: rewritten [--into FOLDER] FILE...");
        std::process::exit(2);
    }
    let mut wrong = 0;
    for path in &files {
        let read = match formats::read(Path::new(path)) {
            Ok(read) => read,
            Err(e) => {
                println!("{path}: not read: {e}");
                continue;
            }
        };
        for format in [Format::Pdb, Format::Mmcif] {
            let said = match rewritten(&read, format, into.as_deref(), Path::new(path)) {
                Ok(said) => said,
                Err(why) => {
                    wrong += 1;
                    format!("WRONG: {why}")
                }
            };
            println!("{path}: {format:?}: {said}");
        }
    }
    println!("{} files, {wrong} wrong", files.len());
    std::process::exit(i32::from(wrong > 0));
}

/// What came of writing `t` as `format` and reading that; or what is not as it was.
fn rewritten(
    t: &Trajectory,
    format: Format,
    into: Option<&Path>,
    path: &Path,
) -> Result<String, String> {
    let (polymer, drawn) = (Polymer::of(t), bonds::of(t));
    let all = vec![true; t.elements.len()];
    let written = match writing::write(t, &polymer, &drawn, &all, 0, format) {
        Ok(written) => written,
        // (what PDB has no room for is refused, and is no fault)
        Err(why) => return Ok(format!("refused: {why}")),
    };
    if let Some(folder) = into {
        let name = path.file_name().unwrap_or_default().to_string_lossy();
        let name = name.split('.').next().unwrap_or("structure").to_string();
        let out = folder.join(name).with_extension(format.extensions()[0]);
        std::fs::write(&out, &written.text).map_err(|e| format!("{}: {e}", out.display()))?;
    }
    let again = match format {
        Format::Pdb => formats::pdb::parse_all(&written.text),
        Format::Mmcif => formats::mmcif::parse_all(&written.text),
    };
    let again = again.map_err(|e| format!("not read again: {e}"))?;
    let here: Vec<usize> = (0..t.elements.len())
        .filter(|&i| t.frames.at(0).has(i))
        .collect();
    if again.elements.len() != here.len() {
        let (is, was) = (again.elements.len(), here.len());
        return Err(format!("{is} atoms, not {was}"));
    }
    let (was, is) = (t.frames.at(0), again.frames.at(0));
    let named = !t.labels.is_empty();
    for (k, &i) in here.iter().enumerate() {
        let far = (0..3).any(|x| (was.positions[i][x] - is.positions[k][x]).abs() > 0.000_51);
        let other = named && written.renamed.is_empty() && {
            let (is, was) = (&again.labels[k], &t.labels[i]);
            let same = (is.name == was.name || was.name.is_empty())
                && (is.residue == was.residue || was.residue.is_empty())
                && (is.number == was.number || was.number.is_empty())
                && (is.chain, is.alternate) == (was.chain, was.alternate);
            !same
        };
        if far || other || t.elements[i] != again.elements[k] {
            let was = t.labels.get(i).map(ToString::to_string).unwrap_or_default();
            return Err(format!(
                "atom {} is {}, and was {was}",
                k + 1,
                again.labels[k]
            ));
        }
    }
    let pairs = |bonds: Vec<(u32, u32)>| bonds.into_iter().collect::<BTreeSet<_>>();
    let place = |i: u32| here.binary_search(&(i as usize)).ok().map(|k| k as u32);
    let were = drawn.iter().filter_map(|&(a, b)| place(a).zip(place(b)));
    let (were, are) = (pairs(were.collect()), pairs(bonds::of(&again)));
    let (lost, new) = (were.difference(&are).count(), are.difference(&were).count());
    if lost + new > 0 {
        let first = were.symmetric_difference(&are).next();
        let (a, b) = first.copied().unwrap_or_default();
        let who = |k: u32| again.labels[k as usize].to_string();
        return Err(format!(
            "{lost} bonds lost and {new} new, the first {} to {}",
            who(a),
            who(b)
        ));
    }
    let orders = t
        .orders
        .iter()
        .filter_map(|(&(a, b), order)| Some((place(a)?, place(b)?, *order)));
    let lost = orders.filter(|&(a, b, order)| again.orders.get(&(a, b)) != Some(&order));
    let lost = lost.count();
    if format == Format::Mmcif && lost > 0 {
        return Err(format!("{lost} bonds of another order"));
    }
    if again.secondary.len() != t.secondary.len() {
        let (is, was) = (again.secondary.len(), t.secondary.len());
        return Err(format!("{is} helices and strands, not {was}"));
    }
    Ok(format!(
        "{} atoms, {} bonds{}",
        here.len(),
        were.len(),
        if written.renamed.is_empty() {
            String::new()
        } else {
            format!(", {}", written.renamed.join(", "))
        }
    ))
}
