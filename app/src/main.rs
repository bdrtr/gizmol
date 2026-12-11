//! # gizmol
//!
//! A molecular viewer for researchers, on the Gizmo engine.
//!
//! ```text
//! gizmol FILE                  view a structure or a trajectory (XYZ, PDB, mmCIF); the file is
//!                              watched and read again when it changes, so a running simulation
//!                              can be followed
//! gizmol 4hhb                  fetch an entry of the PDB and view it; a UniProt accession
//!                              (P69905, AF-P69905-F1) is its structure from AlphaFold's database
//! gizmol                       benzene, built in
//! gizmol FILE --image OUT.png  draw FILE without a window into OUT.png, as the viewer first shows
//!   [--size WIDTHxHEIGHT]      it but with no text, then exit (1600x1000 unless given)
//! gizmol --test                the viewer driven without a window: its own checks
//!
//! --assembly 2 | none          which of the assemblies FILE states is shown, the first unless given;
//!                              none, the atoms as FILE lists them
//! --style ball-and-stick | space-filling | licorice | cartoon | surface | see-through-surface
//! --colour standard | chain | rainbow | b-factor | confidence
//! --background grey | white | black | transparent
//!                              how FILE is first shown, in a window or an image; transparent is
//!                              for an image
//! ```

mod background;
mod controls;
mod draw;
mod fetch;
mod hud;
mod marks;
mod menu;
mod open;
mod orbit;
mod selftest;
mod sequence;
mod skin;
mod still;
mod view;

use std::path::PathBuf;

use gizmo::prelude::*;
use gizmo::simple::{SimpleAppExt, SimpleSceneState};
use gizmol_core::colour::Colouring;
use gizmol_core::style::Style;

use crate::background::Background;

const USAGE: &str = "usage: gizmol [FILE or IDENTIFIER] [--style STYLE] [--colour COLOURING] \
[--background BACKGROUND] \
[--assembly NUMBER] [--image OUT.png [--size WIDTHxHEIGHT]] | --test | --help
  IDENTIFIER: an entry of the PDB (4hhb), or a UniProt accession (P69905) for AlphaFold's model
  STYLE: ball-and-stick, space-filling, licorice, cartoon, surface, see-through-surface
  COLOURING: standard, chain, rainbow, b-factor, confidence
  BACKGROUND: grey, white, black, transparent (with --image)
  NUMBER: which of the biological assemblies FILE states, from 1; none for its atoms as listed";

/// An image's size when `--size` does not give one, pixels.
const IMAGE_SIZE: (u32, u32) = (1600, 1000);

/// What the command line asks for.
#[derive(Debug, PartialEq)]
enum Command {
    Help,
    Test,
    /// A window on a file, or the built-in molecule.
    View(Option<PathBuf>, view::Look),
    /// A file, or the built-in molecule, drawn into an image of this many pixels.
    Image {
        file: Option<PathBuf>,
        look: view::Look,
        out: PathBuf,
        size: (u32, u32),
        /// Nothing behind the molecule, whatever the look's background.
        transparent: bool,
    },
}

/// Reads the command line, the program's name left out.
fn parse(args: &[String]) -> Result<Command, String> {
    let mut file = None;
    let mut out = None;
    let mut size = None;
    let mut transparent = false;
    let mut look = view::Look::default();
    let mut args = args.iter();
    while let Some(arg) = args.next() {
        let mut value = |option: &str| args.next().ok_or_else(|| format!("{option} needs a value"));
        match arg.as_str() {
            "--test" => return Ok(Command::Test),
            "--help" | "-h" => return Ok(Command::Help),
            "--image" => out = Some(PathBuf::from(value("--image")?)),
            "--size" => size = Some(pixels(value("--size")?)?),
            "--style" => {
                let name = value("--style")?;
                let style = Style::ALL
                    .into_iter()
                    .find(|s| s.name().replace(' ', "-") == *name);
                look.style = Some(style.ok_or_else(|| format!("no style {name}"))?);
            }
            "--colour" | "--color" => {
                let name = value("--colour")?;
                let named = |c: &Colouring| c.name().replace(' ', "-").eq_ignore_ascii_case(name);
                let colouring = Colouring::ALL.into_iter().find(named);
                look.colouring = colouring.ok_or_else(|| format!("no colouring {name}"))?;
            }
            "--assembly" => {
                let which = value("--assembly")?;
                look.assembly = match which.parse::<usize>() {
                    Ok(number) if number > 0 => Some(number - 1),
                    _ if which == "none" => None,
                    _ => return Err(format!("--assembly {which}: give its number, or none")),
                };
            }
            "--background" => {
                let name = value("--background")?;
                transparent = name == "transparent";
                if !transparent {
                    let background = Background::ALL.into_iter().find(|b| b.name() == name);
                    look.background = background.ok_or_else(|| format!("no background {name}"))?;
                }
            }
            option if option.starts_with('-') => return Err(format!("no option {option}")),
            path if file.is_none() => file = Some(PathBuf::from(path)),
            extra => return Err(format!("one file at a time: {extra} is a second")),
        }
    }
    match (out, size) {
        (Some(out), size) => Ok(Command::Image {
            file,
            look,
            out,
            size: size.unwrap_or(IMAGE_SIZE),
            transparent,
        }),
        (None, Some(_)) => Err("--size is for --image".into()),
        (None, None) if transparent => Err("--background transparent is for --image".into()),
        (None, None) => Ok(Command::View(file, look)),
    }
}

/// `WIDTHxHEIGHT`, each 16 to 8192 pixels.
fn pixels(text: &str) -> Result<(u32, u32), String> {
    let bad = || format!("--size {text}: give WIDTHxHEIGHT, each 16 to 8192, as 1600x1000");
    let (w, h) = text.split_once(['x', 'X']).ok_or_else(bad)?;
    let side = |s: &str| s.parse::<u32>().ok().filter(|v| (16..=8192).contains(v));
    Ok((side(w).ok_or_else(bad)?, side(h).ok_or_else(bad)?))
}

/// What a file, or an entry of an archive, names: refused here with its line if it cannot be read,
/// rather than in a window with nothing in it; the built-in molecule without one. A file there is
/// goes before an entry of the same name. So is an assembly asked for that the file does not state.
fn source(file: Option<PathBuf>, look: &view::Look) -> view::Source {
    let give_up = |error: String| -> ! {
        eprintln!("gizmol: {error}");
        std::process::exit(1);
    };
    match file {
        Some(mut path) => {
            let entry = path.to_str().and_then(fetch::Entry::parse);
            if let Some(entry) = entry.filter(|_| !path.exists()) {
                eprintln!("gizmol: {}", entry.describe());
                path = fetch::fetch(&entry).unwrap_or_else(|e| give_up(e));
            }
            let read = view::load(&path).unwrap_or_else(|e| give_up(e));
            let stated = read.get().assemblies.len();
            if let Some(k) = look.assembly.filter(|&k| k > 0 && k >= stated) {
                let path = path.display();
                give_up(format!("{path}: no assembly {}: it states {stated}", k + 1));
            }
            view::Source::Read(path, Box::new(read))
        }
        None => view::Source::Memory(
            "benzene (built in)".into(),
            Box::new(gizmol_core::samples::benzene()),
        ),
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let command = parse(&args).unwrap_or_else(|e| {
        eprintln!("gizmol: {e}\n{USAGE}");
        std::process::exit(2);
    });
    let (file, look) = match command {
        Command::Help => {
            println!("{USAGE}");
            return;
        }
        Command::Test => gizmo::simple::run_self_test(selftest::run),
        Command::Image {
            file,
            look,
            out,
            size,
            transparent,
        } => {
            if let Err(e) = still::write(source(file, &look), look, &out, size, transparent) {
                eprintln!("gizmol: {e}");
                std::process::exit(1);
            }
            return;
        }
        Command::View(file, look) => (file, look),
    };
    let source = source(file, &look);
    App::<SimpleSceneState>::new("gizmol", 1280, 800)
        .add_plugin(gizmo::ui::UiPlugin)
        .with_simple_scene(move |scene, _state| {
            let font = prepare(scene.renderer);
            if let Err(e) = view::setup(scene.world, font, source) {
                tracing::error!("{e}");
            }
            sequence::setup(scene.world, font);
            menu::setup(scene.world, font);
            view::show_as(scene.world, look);
        })
        .replace_update(view::update)
        .run()
        .expect("the window could not be opened");
}

/// Readies the engine's renderer, for a window or a picture, and gives the font to write with: the
/// system's, or the engine's own where there is none.
fn prepare(renderer: &mut gizmo::renderer::Renderer) -> gizmo::renderer::text::FontId {
    background::plain(renderer);
    renderer.load_system_font().unwrap_or_else(|_| {
        renderer
            .load_font(gizmo::renderer::text::synthetic::synthetic_face())
            .expect("the synthetic face always parses")
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parsed(line: &str) -> Result<Command, String> {
        let args: Vec<String> = line.split_whitespace().map(String::from).collect();
        parse(&args)
    }

    #[test]
    fn the_command_line_is_read_as_the_usage_says() {
        let plain = view::Look::default();
        assert_eq!(parsed(""), Ok(Command::View(None, plain)));
        assert_eq!(
            parsed("a.pdb"),
            Ok(Command::View(Some("a.pdb".into()), plain))
        );
        assert_eq!(
            parsed("a.pdb --style ball-and-stick --colour rainbow --background white"),
            Ok(Command::View(
                Some("a.pdb".into()),
                view::Look {
                    style: Some(Style::BallAndStick),
                    colouring: Colouring::Rainbow,
                    background: Background::White,
                    ..plain
                }
            ))
        );
        for (given, assembly) in [("1", Some(0)), ("12", Some(11)), ("none", None)] {
            let look = view::Look { assembly, ..plain };
            assert_eq!(
                parsed(&format!("--assembly {given}")),
                Ok(Command::View(None, look))
            );
        }
        // Every style and colouring has its name there, spaces as dashes.
        for colouring in Colouring::ALL {
            let name = colouring.name().to_lowercase().replace(' ', "-");
            assert!(USAGE.contains(&name), "{name}");
            let look = view::Look { colouring, ..plain };
            assert_eq!(
                parsed(&format!("--colour {name}")),
                Ok(Command::View(None, look))
            );
        }
        for style in Style::ALL {
            assert!(USAGE.contains(&style.name().replace(' ', "-")));
        }
        assert_eq!(parsed("a.pdb --test"), Ok(Command::Test));
        assert_eq!(parsed("-h"), Ok(Command::Help));
        assert_eq!(
            parsed("a.pdb --image out.png"),
            Ok(Command::Image {
                file: Some("a.pdb".into()),
                look: plain,
                out: "out.png".into(),
                size: IMAGE_SIZE,
                transparent: false,
            })
        );
        assert_eq!(
            parsed("--size 800x600 --image o.png --background transparent"),
            Ok(Command::Image {
                file: None,
                look: plain,
                out: "o.png".into(),
                size: (800, 600),
                transparent: true,
            })
        );
    }

    #[test]
    fn a_wrong_command_line_says_what_is_wrong() {
        for (line, says) in [
            ("a.pdb b.pdb", "second"),
            ("--image", "needs a value"),
            ("--size 800x600", "for --image"),
            ("--image o.png --size 800", "WIDTHxHEIGHT"),
            ("--image o.png --size 0x600", "16 to 8192"),
            ("--colour red", "no colouring red"),
            ("--background pink", "no background pink"),
            ("--background transparent", "for --image"),
            ("--style sticks", "no style sticks"),
            ("--assembly 0", "give its number"),
            ("--assembly dimer", "give its number"),
            ("--shade dark", "no option --shade"),
        ] {
            let error = parsed(line).expect_err(line);
            assert!(error.contains(says), "{line}: {error}");
        }
    }
}
