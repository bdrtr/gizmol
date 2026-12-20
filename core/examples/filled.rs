//! The contents of a crystal's unit cell as gizmol reads them from a file, to be held against gemmi's.
//!
//!     cargo run --release -p gizmol-core --example filled -- FILE...
//!
//! A line for each atom: the file, the atom's label, its element, and where it is in fractions of the
//! cell's edges. A file that is not read has a line that says why, after `#`.

use std::path::Path;

use gizmol_core::formats;

fn main() {
    for file in std::env::args().skip(1) {
        let path = Path::new(&file);
        let name = path
            .file_name()
            .map_or(String::new(), |n| n.to_string_lossy().into());
        let trajectory = match formats::read(path) {
            Ok(trajectory) => trajectory,
            Err(why) => {
                println!("# {name}: {why}");
                continue;
            }
        };
        let frame = trajectory.frames.at(0);
        let Some(cell) = frame.cell else {
            println!("# {name}: it has no cell");
            continue;
        };
        for (atom, at) in frame.positions.iter().enumerate() {
            let [x, y, z] = cell.fractions(*at);
            let label = trajectory
                .labels
                .get(atom)
                .map_or("", |label| label.name.as_str());
            let element = trajectory.elements[atom].symbol();
            println!("{name} {label} {element} {x:.8} {y:.8} {z:.8}");
        }
    }
}
