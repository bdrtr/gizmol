//! Structures laid over the first by what a selection is of them, to be held against other programs:
//! the pairs, each a line, and what gizmol says of how they lie.
//!
//! ```text
//! cargo run --release -p gizmol-core --example laid -- "within 5 of ligand" 1hsg.cif.gz 1hvr.cif.gz...
//! ```
//!
//! A line of a pair has the file that moved, the chain, number and atom there, where that atom comes to
//! lie, and the same of the atom of the first it goes on. A line with `=` has the file, how many pairs
//! there are and how many were kept, and the RMSD over each.

use std::path::Path;

use gizmol_core::polymer::Polymer;
use gizmol_core::select::Selection;
use gizmol_core::superpose::{self, Posed};
use gizmol_core::{formats, Trajectory};

fn main() {
    let mut args = std::env::args().skip(1);
    let usage = "give a selection, and two files or more";
    let by = args.next().expect(usage);
    let by = Selection::parse(&by).unwrap_or_else(|e| panic!("{e}"));
    let read = |path: String| -> (String, Trajectory, Polymer) {
        let t = formats::read(Path::new(&path)).unwrap_or_else(|e| panic!("{path}: {e}"));
        let polymer = Polymer::of(&t);
        (path, t, polymer)
    };
    let all: Vec<_> = args.map(read).collect();
    let (first, others) = all.split_first().expect(usage);
    let posed = |(_, trajectory, polymer)| Posed {
        trajectory,
        polymer,
        frame: 0,
    };
    let onto = posed((&first.0, &first.1, &first.2));
    for (path, t, polymer) in others {
        let moved = posed((path, t, polymer));
        let laid = match superpose::lay_by(moved, onto, &by) {
            Ok(laid) => laid,
            Err(why) => {
                println!("! {path} {why}");
                continue;
            }
        };
        let said = |p: Posed, atom: u32, place: [f64; 3]| {
            let label = &p.trajectory.labels[atom as usize];
            let [x, y, z] = place;
            let (chain, number, name) = (label.chain, label.number, label.name);
            format!("{chain} {number} {name} {x} {y} {z}")
        };
        for &(a, b) in &laid.atoms {
            let at = |p: Posed, atom: u32| p.trajectory.frames.at(0).positions[atom as usize];
            let from = laid.operation.apply(at(moved, a));
            println!(
                "{path} {} {}",
                said(moved, a, from),
                said(onto, b, at(onto, b))
            );
        }
        println!(
            "= {path} {} {} {} {} {laid}",
            laid.all, laid.kept, laid.rmsd_all, laid.rmsd
        );
    }
}
