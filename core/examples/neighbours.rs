//! What a crystal's symmetry puts near what its file lists, to be held against another program's:
//!
//! ```bash
//! cargo run --release -p gizmol-core --example neighbours -- 5 all FILE...
//! ```
//!
//! For each file a line `file PATH`, one `atom CHAIN X Y Z` for each atom listed, and for each neighbour a line
//! `copy SYMMETRY` with its atoms: `N X Y Z`, N the atom's place among those listed, from 0.

use std::io::Write;
use std::process::ExitCode;

use gizmol_core::crystal::Around;
use gizmol_core::formats;

fn main() -> ExitCode {
    let mut asked = std::env::args().skip(1);
    let (Some(within), Some(of)) = (asked.next(), asked.next()) else {
        eprintln!("say how near, of what, and the files");
        return ExitCode::FAILURE;
    };
    let around = match Around::read(&format!("within {within} of {of}")) {
        Ok(around) => around,
        Err(why) => {
            eprintln!("{why}");
            return ExitCode::FAILURE;
        }
    };
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    for path in asked {
        let made = formats::read(path.as_ref()).map_err(|e| e.to_string());
        let made = made.and_then(|t| {
            let made = t.with_neighbours(&t.parts_shown(None), &around, usize::MAX)?;
            Ok((t, made))
        });
        let mut say = |text: String| writeln!(out, "{text}").expect("it can be written");
        let (file, made) = match made {
            Ok(both) => both,
            Err(why) => {
                say(format!("not {path}: {why}"));
                continue;
            }
        };
        say(format!("file {path}"));
        for (i, [x, y, z]) in file.frames.first().positions.iter().enumerate() {
            let chain = file.labels.get(i).map_or("", |label| label.chain.as_str());
            say(format!("atom {chain:?} {x} {y} {z}"));
        }
        // (where each is in the list above, which has not every atom of the file)
        let listed = |atom: u32| match file.copied.is_empty() {
            true => atom as usize,
            false => file.copied.partition_point(|&of| of < atom),
        };
        let frame = made.frames.first();
        for neighbour in &made.neighbours {
            say(format!("copy {}", neighbour.symmetry));
            for i in neighbour.atoms.clone() {
                let [x, y, z] = frame.positions[i as usize];
                say(format!("{} {x} {y} {z}", listed(made.copied[i as usize])));
            }
        }
    }
    ExitCode::SUCCESS
}
