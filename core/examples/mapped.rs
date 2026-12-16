//! What a map is at each atom of a structure, to be held against other programs: a line for each, with
//! its place and the map's number there, linear between the map's points.
//!
//! ```text
//! cargo run --release -p gizmol-core --example mapped -- 1iep.cif.gz 1iep-density.ccp4
//! ```

use std::path::Path;

use gizmol_core::formats;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [structure, map] = &args[..] else {
        panic!("give a structure and a map");
    };
    let t = formats::read(Path::new(structure)).unwrap_or_else(|e| panic!("{structure}: {e}"));
    let maps = formats::read_maps(Path::new(map)).unwrap_or_else(|e| panic!("{map}: {e}"));
    let map = maps.first().expect("a map");
    for place in &t.frames.first().positions {
        let [x, y, z] = place;
        match map.at(*place) {
            Some(number) => println!("{x} {y} {z} {number}"),
            None => println!("{x} {y} {z} beyond"),
        }
    }
}
