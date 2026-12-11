//! Helices, strands and the area water can touch as gizmol works them out, against DSSP's own results:
//! how many amino acids are the same, and where the others are.
//!
//! ```text
//! cargo run --release -p gizmol-core --example dssp -- ENTRIES RESULTS [each]
//! ```
//!
//! `ENTRIES` is a folder of structures, such as `1crn.cif.gz`, and `RESULTS` one of DSSP's files for
//! them, `1crn.dssp`, in its old format of columns: <https://pdb-redo.eu/dssp/db/1crn/legacy> has one
//! for each entry of the PDB. What an entry states itself is passed over, and the areas are with DSSP's
//! radii and not gizmol's. With `each` every amino acid that is not the same is listed.

use std::collections::{BTreeMap, HashMap};
use std::path::PathBuf;

use gizmol_core::polymer::Polymer;
use gizmol_core::secondary::{self, Secondary};
use gizmol_core::surface::Sphere;
use gizmol_core::{area, Element, Trajectory};

/// An amino acid's chain and number.
type Who = (String, String);

/// What DSSP says of each amino acid in one of its files: its letter, and its area in whole Å².
fn read(text: &str) -> HashMap<Who, (char, f64)> {
    let table = text
        .lines()
        .skip_while(|line| !line.starts_with("  #  RES"));
    let mut said = HashMap::new();
    for line in table.skip(1) {
        let letters: Vec<char> = line.chars().collect();
        // (a break in the chain is a line of its own)
        if letters.len() < 17 || letters[13] == '!' {
            continue;
        }
        let part = |from: usize, to: usize| letters[from..to].iter().collect::<String>();
        let who = (part(11, 12), part(5, 11).trim().to_string());
        let area = part(34, 38).trim().parse().expect("an area");
        said.insert(who, (letters[16], area));
    }
    said
}

/// The area of each amino acid DSSP has something to say of, with no others there, as it has it: the
/// atoms as wide as it takes them to be, their hydrogens with them, and those of a residue in several
/// conformations all there at once.
fn areas(trajectory: &Trajectory, said: &HashMap<Who, (char, f64)>) -> HashMap<Who, f64> {
    let who = |atom: usize| {
        let label = &trajectory.labels[atom];
        (label.chain.clone(), label.number.clone())
    };
    let frame = trajectory.frames.at(0);
    let of = (0..trajectory.elements.len())
        .filter(|&atom| trajectory.elements[atom] != Element::H && said.contains_key(&who(atom)));
    let spheres: Vec<Sphere> = of
        .map(|atom| Sphere {
            atom: atom as u32,
            centre: frame.exact()[atom],
            radius: match trajectory.labels[atom].name.as_str() {
                "N" => 1.65,
                "CA" => 1.87,
                "C" => 1.76,
                "O" => 1.40,
                _ => 1.80,
            },
        })
        .collect();
    let mut areas = HashMap::new();
    for (sphere, area) in spheres.iter().zip(area::accessible(&spheres)) {
        *areas.entry(who(sphere.atom as usize)).or_default() += area;
    }
    areas
}

/// Whether the two say the same. A residue DSSP has in a π helix is often in an α helix as well, and
/// since its version 4 it says the π: here either will do, and only a strand is another thing.
fn agree(theirs: char, ours: char) -> bool {
    match theirs {
        'H' | 'E' => ours == theirs,
        'I' => ours != 'E',
        _ => ours == '-',
    }
}

fn main() {
    let given: Vec<String> = std::env::args().skip(1).collect();
    let [entries, results, each @ ..] = &given[..] else {
        eprintln!("usage: dssp ENTRIES RESULTS [each]");
        std::process::exit(2);
    };
    let mut files: Vec<PathBuf> = std::fs::read_dir(entries)
        .expect("a folder of entries")
        .flatten()
        .map(|file| file.path())
        .collect();
    files.sort();
    // How many amino acids gizmol calls this and DSSP that.
    let mut all: BTreeMap<(char, char), usize> = BTreeMap::new();
    let (mut count, mut unsaid) = (0, 0);
    // How far the areas are from DSSP's: of the amino acids, and of the entries in parts of each.
    let (mut apart, mut wholes): (Vec<f64>, Vec<f64>) = Default::default();
    for file in files {
        let name = file.file_name().unwrap_or_default().to_string_lossy();
        let entry = name.split('.').next().unwrap_or_default().to_string();
        let Ok(text) = std::fs::read_to_string(format!("{results}/{entry}.dssp")) else {
            continue;
        };
        let said = read(&text);
        let trajectory = gizmol_core::read(&file).expect("an entry that is read");
        let polymer = Polymer::of(&trajectory);
        let found = secondary::from_hydrogen_bonds(&trajectory, &polymer, 0);
        let every = gizmol_core::formats::read_all(&file).expect("an entry that is read");
        let areas = areas(&every, &said);
        for (who, area) in &areas {
            let theirs = said[who].1;
            apart.push((area - theirs).abs());
            if (area - theirs).abs() > 5.0 && !each.is_empty() {
                println!(
                    "  {entry} {} {}: DSSP {theirs} Å², here {area:.1}",
                    who.0, who.1
                );
            }
        }
        let whole: f64 = areas.values().sum();
        if whole > 0.0 {
            wholes.push(whole / said.values().map(|said| said.1).sum::<f64>() - 1.0);
        }
        let (mut same, mut here) = (0, 0);
        for (backbone, found) in polymer.backbones.iter().zip(&found) {
            for (residue, found) in backbone.residues.iter().zip(found) {
                let label = &trajectory.labels[residue.ca as usize];
                let who = (label.chain.clone(), label.number.clone());
                let Some(&(theirs, _)) = said.get(&who) else {
                    unsaid += 1;
                    if !each.is_empty() {
                        let (chain, number) = &who;
                        println!(
                            "  {entry} {chain} {number} {}: not in DSSP's",
                            label.residue
                        );
                    }
                    continue;
                };
                let ours = match found {
                    Secondary::Helix => 'H',
                    Secondary::Sheet => 'E',
                    Secondary::Coil => '-',
                };
                let is_same = agree(theirs, ours);
                *all.entry((theirs, ours)).or_default() += 1;
                here += 1;
                same += usize::from(is_same);
                if !is_same && !each.is_empty() {
                    let (chain, number) = &who;
                    println!(
                        "  {entry} {chain} {number} {}: DSSP {theirs}, here {ours}",
                        label.residue
                    );
                }
            }
        }
        if here > 0 {
            count += 1;
            let part = 100.0 * same as f64 / here as f64;
            println!("{entry}: {same} of {here} the same, {part:.1} %");
        }
    }
    println!("{count} entries; {unsaid} amino acids DSSP says nothing of");
    println!("DSSP  here  amino acids");
    for ((theirs, ours), count) in &all {
        println!("   {theirs}     {ours}  {count:>7}");
    }
    let same = all
        .iter()
        .filter(|((theirs, ours), _)| agree(*theirs, *ours));
    let same: usize = same.map(|(_, count)| count).sum();
    let total: usize = all.values().sum();
    let part = 100.0 * same as f64 / total.max(1) as f64;
    println!("{same} of {total} the same in helix, strand or neither: {part:.2} %");

    let most = |of: &[f64]| of.iter().fold(0.0, |most: f64, v| most.max(v.abs()));
    let mean = apart.iter().sum::<f64>() / apart.len().max(1) as f64;
    let far = apart.iter().filter(|&&by| by > 5.0).count();
    println!(
        "areas: an amino acid's is {mean:.2} Å² from DSSP's, {far} of {} more than 5 Å² and {:.1} at most; \
         an entry's {:.2} % at most",
        apart.len(),
        most(&apart),
        100.0 * most(&wholes)
    );
}
