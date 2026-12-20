//! # gizmol
//!
//! A molecular viewer for researchers, on the Gizmo engine.
//!
//! ```text
//! gizmol FILE                  view a structure or a trajectory (XYZ, PDB, mmCIF, GRO, TPR, SDF, MOL2);
//!                              the file is watched and read again when it changes, so a running
//!                              simulation can be followed
//! gizmol FILE RUN...           a simulation's trajectory (XTC, TRR, DCD, Amber's) over the structure
//!                              or topology of its atoms, its parts one after another
//! gizmol FILE FILE             several at once, where their files have them;
//!   [--superpose]              the others laid over the first
//!   [--superpose-by "chain A and 40-60"]  by this, and what is like it in them
//! gizmol 4hhb                  fetch an entry of the PDB and view it; a UniProt accession
//!                              (P69905, AF-P69905-F1) is its structure from AlphaFold's database;
//!                              1iep-density, 1iep-differences and EMD-11638 are maps
//! gizmol                       benzene, built in
//! gizmol FILE --image OUT.png  draw FILE without a window into OUT.png, as the viewer first shows
//!   [--size WIDTHxHEIGHT]      it but with no text, then exit (1600x1000 unless given);
//!   [--interface]              with the window's text, menus and panels
//! --text-size 150              what is written in the window half as large again, this time
//! gizmol FILE --film OUT.mp4   the same, drawn into a film: from view to view where FILE is a session
//!   [--film-of turn|run|views] that keeps some, else of every frame, else of a full turn
//!   [--seconds 20]
//! --size "85x60mm 600dpi"      a picture's size in print, at 300 dots an inch unless given; in a
//!                              window, for the pictures drawn from it
//! --key                        the key to the colours
//! gizmol FILE --run FIG.gzs    then do what a script says, a command to a line (`help` among them
//!   [--no-window]              lists all); - for standard input. Without a window, exit then
//! gizmol FILE --pipe           do each command standard input says, with no window, and answer each
//!                              with a line of JSON: for other programs
//! gizmol --test                the viewer driven without a window: its own checks
//!
//! --assembly 2 | none          which of the assemblies FILE states is shown, the first unless given;
//!                              none, the atoms as FILE lists them
//! --neighbours "within 5 of ligand"  the molecules that FILE's crystal has there, beside its own
//! --all-conformations          every conformation of the residues FILE has in several, and not the
//!                              first of each alone
//! --box                        the box of a simulation, or a crystal's unit cell, drawn
//! --as-filed                   a simulation's molecules as FILE has them, broken across its box,
//!                              and not made whole
//! --values scores.csv          residues coloured by the numbers a table has for them: a line has a
//!                              chain, a number and a value; "scores.csv column grade from 1 to 9"
//! --fit "chain A" | all        every frame laid over the first, by the alpha carbons of this
//! --frames all | "1-1000 by 50" these frames of a run, or models of an entry, drawn at once
//! --plot "chain A" | all       the plots of how far each frame is from the first (RMSD) and how much
//!                              each residue moves (RMSF), shown as the window opens
//! --pae scores.json | P69905    how far a prediction trusts where its parts lie to one another, from its
//!                              file or AlphaFold's database, shown as the window opens
//! --ramachandran               how each amino acid's backbone is bent, over how others are, and which are
//!                              doubtful, shown as the window opens
//! --rotamers                   the same of its side chain
//! --contact-map                which residues touch which and, of two structures, where that differs
//! --interfaces                 which chains lie against which, how large each interface is and how held
//! --secondary "protein"        which amino acids are in a helix or a strand in every frame of a run
//! --pca "protein"              the motions a run mostly makes: the principal components of its alpha carbons
//! --clusters "all within 2"     which frames of a run are alike, within 2 Å of one, and the few that stand for
//!                              all, shown as the window opens; without `within` the distance is found
//! --style ball-and-stick | space-filling | licorice | cartoon | surface | see-through-surface |
//!                              sugar-symbols
//! --colour standard | chain | rainbow | b-factor | confidence | charge | hydrophobicity |
//!                              pfam | cath (its domains, once `domains` fetched them) |
//!                              q-score (how well each residue fits the density given) |
//!                              displacement (how far it lies from its like in the first) | structure
//! --colour orange | ff8c00      everything in a colour of one's own
//! --background grey | white | black | transparent
//!                              how FILE is first shown, in a window or an image; transparent is
//!                              for an image
//! --draw "ligand as licorice"  over that, some of it another way; may be given more than once
//! --draw "chain B as surface, rainbow"
//! --hide "water"               some of it not at all
//! --label "ligand"             the names of its residues written beside them; --label-atoms, its
//!                              atoms'
//! --contacts "ligand"          its contacts of every kind with the rest;
//!                              --polar-contacts, hydrogen bonds and salt bridges alone;
//!                              --contacts-percent and --polar-contacts-percent, with the percentage
//!                              of a run's frames that each is there in
//! --pockets "protein"          the pockets between its atoms, each filled in a colour of its own
//! --base-pairs "nucleic"       the hydrogen bonds between those of its bases that pair
//! --polyhedra "metal"          the neighbours of each of its atoms as the corners of a solid
//! --measure "#12 to #40"        a distance drawn and written; of three atoms an angle, of four a
//!                              dihedral
//! --around "ligand"            only the residues within 5 Å of some of it
//! gizmol FILE MAP...           densities, orbitals and potentials (CCP4, MRC, Gaussian cube, OpenDX)
//!                              over it, or by themselves
//! --level "±3 as lines"        where a map is drawn and as what, one for each in turn; `around ligand`
//!                              after it, near that alone
//! --style surface --colour potential
//!                              a surface in the colours of a potential's map, to ±5 kT/e or --scale 10
//! --select "ligand"            selected as the window opens
//! ```

// In a browser (ROADMAP 1.3) the command line's jobs are not reached: pictures and films without a
// window, scripts run without one, the pipe and the self-test; nor is what only they use.
#![cfg_attr(target_arch = "wasm32", allow(dead_code))]

mod background;
mod bends;
mod clusters;
mod command;
mod console;
mod contours;
mod controls;
mod copies;
mod draw;
mod fetch;
mod film;
mod finish;
mod folds;
mod history;
mod host;
mod hud;
mod interfaces;
mod key;
mod last;
mod maps;
mod marks;
mod measuring;
mod menu;
mod modelling;
mod models;
mod motions;
mod mp4;
mod notes;
mod open;
mod orbit;
mod outline;
mod pace;
mod page;
mod pairs;
mod parts;
mod plots;
mod prompt;
mod record;
mod script;
mod selected;
#[cfg(not(target_arch = "wasm32"))]
mod selftest;
mod sequence;
mod session;
mod settings;
mod skin;
mod slider;
mod square;
mod still;
mod tabling;
mod timeline;
mod touching;
mod tour;
mod trust;
mod video;
mod view;
mod widgets;
mod writing;

use std::io::IsTerminal;
use std::path::{Path, PathBuf};

use gizmo::prelude::*;
use gizmo::simple::{SimpleAppExt, SimpleSceneState};
use gizmol_core::colour::Colouring;
use gizmol_core::conformations::Conformations;
use gizmol_core::contacts::Which;
use gizmol_core::contour::Asked;
use gizmol_core::crystal::Around;
use gizmol_core::ensemble::Ensemble;
use gizmol_core::notes::{Measured, Naming};
use gizmol_core::scene::{Part, Role};
use gizmol_core::select::Selection;
use gizmol_core::site;
use gizmol_core::style::Style;
use gizmol_core::superpose::By;
use gizmol_core::values::Given;

use crate::background::Background;
use crate::bends::Angles;
use crate::command::Size;
use crate::models::{Files, Models, Source};
use crate::script::Said;
use crate::session::Session;
#[cfg(not(target_arch = "wasm32"))]
use crate::still::Sheet;
use crate::view::First;

const USAGE: &str = "usage: gizmol [FILE or IDENTIFIER [RUN]...]... [--superpose | --superpose-by SELECTION] [--style STYLE] [--colour COLOURING] \
[--background BACKGROUND] [--light LIGHT] [--outlines] [--depth-cue] [--key] [--size SIZE] \
[--assembly NUMBER] [--neighbours 'within DISTANCE of SELECTION'] [--values 'TABLE column NAME from LOW to HIGH'] [--all-conformations] [--box] [--as-filed] [--fit SELECTION] [--smooth FRAMES] [--frames 'all, 1-20 or 1-1000 by 50'] [--plot SELECTION] [--pae 'FILE or ACCESSION'] [--ramachandran] [--rotamers] [--contact-map] [--interfaces] [--clusters 'SELECTION [within N]'] [--secondary SELECTION] [--pca SELECTION] [--draw 'SELECTION as STYLE, COLOURING'] [--hide SELECTION] \
[--level 'LEVEL as SHAPE around SELECTION'] [--scale NUMBER] \
[--label SELECTION] [--label-atoms SELECTION] [--contacts SELECTION] [--polar-contacts SELECTION] [--contacts-percent SELECTION] [--polar-contacts-percent SELECTION] [--pockets SELECTION] [--base-pairs SELECTION] [--polyhedra SELECTION] [--measure 'ATOM to ATOM...'] \
[--around SELECTION] [--select SELECTION] [--text-size SIZE] [--image OUT.png [--interface] | --film OUT.mp4 [--film-of turn|run|views] [--seconds SECONDS]] \
[--run SCRIPT [--no-window]] [--pipe] | --test | --version | --help
  FILE: a structure, a trajectory, or a session saved by gizmol (.gizmol), opened by itself
  MAP: given as a FILE is, CCP4, MRC, Gaussian cube or OpenDX: a density, an orbital or a potential
  LEVEL: of a map, each --level for the next: 1.5 (σ of a crystal's, else its own unit); ±3, under -3 too
  SHAPE: lines, surface, see-through-surface
  SCRIPT: commands, one to a line; - for standard input. `help` among them says what there are
  RUN: a trajectory of the structure before it, XTC, TRR, DCD or Amber's; several are one after another
  IDENTIFIER: an entry of the PDB (4hhb), or a UniProt accession (P69905) for AlphaFold's model,
  or a map: 1iep-density, 1iep-differences (PDBe), EMD-11638 (the EMDB)
  STYLE: ball-and-stick, space-filling, licorice, cartoon, surface, see-through-surface, sugar-symbols
  COLOURING: standard, chain, rainbow, b-factor, confidence, charge, hydrophobicity, pfam and cath (domains, once fetched), values (of --values), q-score (how well it fits
             its density), displacement (how far it is from its like in the first), potential, structure (each of several
             a colour), or one for everything: orange, ff8c00
  BACKGROUND: grey, white, black, transparent (with --image)
  LIGHT: standard (a lamp's), soft (from all around: dark where it is deep), flat (none: plain colours)
  SIZE: a picture's in print, as 85x60mm, '3.5x2.5in 600dpi' (300 unless given); or its pixels, as
    1600x1000 (with --image and --film)
  SELECTION: which atoms, as in chain A and 40-60, ligand, HEM, within 5 of ligand
  ATOM: a selection of one, as in chain A and 87 and atom NE2, or #657
  FRAMES: how many each frame of a run is drawn the mean of, 3, 5, 7…: it, and as many before as after
  TABLE: text with a line for each residue, its chain, number and value; column NAME and from LOW to HIGH may be left out
  NUMBER: which of the biological assemblies FILE states, from 1; none for its atoms as listed";

/// What a run is smoothed over, for who gave another number.
const ODD: &str = "give how many frames each is drawn the mean of: 3, 5, 7…";

/// What the command line asks for.
#[derive(Debug, PartialEq)]
enum Job {
    Help,
    Version,
    Test,
    /// A window on files, or without one the built-in molecule.
    View(Vec<PathBuf>, view::Look),
    /// The same, drawn into an image: of `size` pixels, if that was asked for.
    Image {
        files: Vec<PathBuf>,
        look: view::Look,
        out: PathBuf,
        size: Option<(u32, u32)>,
        transparent: bool,
        interface: bool,
    },
    /// The same without one: what its scripts draw.
    Run(Vec<PathBuf>, view::Look),
    /// The same, and then what standard input says, for another program.
    Pipe(Vec<PathBuf>, view::Look),
    /// The same, drawn into a film: of what was asked for, and as long.
    Film {
        files: Vec<PathBuf>,
        look: view::Look,
        out: PathBuf,
        size: Option<(u32, u32)>,
        of: Option<film::Of>,
        seconds: Option<f32>,
    },
}

/// Reads the command line, the program's name left out.
fn parse(args: &[String]) -> Result<Job, String> {
    let mut files = Vec::new();
    let (mut out, mut film) = (None, None);
    let (mut film_of, mut seconds) = (None, None);
    let mut size = None;
    let (mut transparent, mut interface) = (false, false);
    let (mut has_window, mut piped) = (true, false);
    let mut look = view::Look::default();
    let (mut drawn, mut others) = (Vec::new(), Vec::new());
    let mut args = args.iter();
    while let Some(arg) = args.next() {
        let mut value = |option: &str| args.next().ok_or_else(|| format!("{option} needs a value"));
        match arg.as_str() {
            "--test" => return Ok(Job::Test),
            "--help" | "-h" => return Ok(Job::Help),
            "--version" | "-V" => return Ok(Job::Version),
            "--image" => out = Some(PathBuf::from(value("--image")?)),
            "--film" => {
                let path = PathBuf::from(value("--film")?);
                let is_mp4 = |e: &std::ffi::OsStr| e.eq_ignore_ascii_case("mp4");
                if !path.extension().is_some_and(is_mp4) {
                    let path = path.display();
                    return Err(format!("--film {path}: it is an MP4: name it so, film.mp4"));
                }
                film = Some(path);
            }
            "--film-of" => {
                let name = value("--film-of")?;
                let of = film::Of::ALL.into_iter().find(|of| of.name() == name);
                film_of = Some(of.ok_or_else(|| {
                    format!("--film-of {name}: a film is of a turn, the run, or the views")
                })?);
            }
            "--seconds" => {
                let given = value("--seconds")?;
                let length = given.parse().ok().filter(|s| (0.1..=3600.0).contains(s));
                seconds = Some(length.ok_or_else(|| {
                    format!("--seconds {given}: give how long the film is, 0.1 to 3600")
                })?);
            }
            "--size" => {
                match command::read_size(value("--size")?).map_err(|e| format!("--size {e}"))? {
                    Size::Pixels(w, h) => size = Some((w, h)),
                    Size::Print(paper) => look.paper = Some(paper),
                }
            }
            "--key" => look.keyed = true,
            "--interface" => interface = true,
            "--text-size" => {
                let size = settings::read_size(value("--text-size")?);
                look.text = Some(size.map_err(|e| format!("--text-size {e}"))?);
            }
            "--run" => look.run.push(PathBuf::from(value("--run")?)),
            "--no-window" => has_window = false,
            "--pipe" => piped = true,
            "--superpose" => look.superpose = Some(By::Chains),
            "--superpose-by" => {
                look.superpose = Some(By::Selected(selection(value("--superpose-by")?)?));
            }
            "--box" => look.boxed = true,
            "--as-filed" => look.whole = false,
            "--all-conformations" => look.conformations = Conformations::All,
            "--fit" => look.fit = Some(selection(value("--fit")?)?),
            "--smooth" => {
                let count = value("--smooth")?;
                let beside = count.parse().ok().and_then(models::beside_of);
                look.beside = beside.ok_or_else(|| format!("--smooth {count}: {ODD}"))?;
            }
            "--plot" => look.plot = Some(selection(value("--plot")?)?),
            "--ramachandran" => look.bends = Some(Angles::Backbones),
            "--rotamers" => look.bends = Some(Angles::SideChains),
            "--contact-map" => look.touching = true,
            "--interfaces" => look.interfaces = true,
            "--secondary" => look.secondary = Some(selection(value("--secondary")?)?),
            "--pca" => look.motions = Some(command::swayed(value("--pca")?)?),
            "--clusters" => {
                let given = value("--clusters")?;
                let by = command::grouping(given).map_err(|e| format!("--clusters {given}: {e}"));
                look.clusters = Some(by?);
            }
            "--pae" => look.trust = Some(value("--pae")?.into()),
            "--style" => {
                let name = value("--style")?;
                look.style = Some(Style::named(name).ok_or_else(|| format!("no style {name}"))?);
            }
            "--colour" | "--color" => {
                look.colouring = Colouring::read(value("--colour")?)?;
            }
            "--draw" => drawn.push(value("--draw")?),
            "--hide" => others.push(Part::new(selection(value("--hide")?)?, Role::Hidden, 0)),
            "--label" | "--label-atoms" => {
                let naming = match arg.as_str() {
                    "--label" => Naming::Residues,
                    _ => Naming::Atoms,
                };
                others.push(Part::new(selection(value(arg)?)?, Role::Named(naming), 0));
            }
            "--contacts"
            | "--polar-contacts"
            | "--contacts-percent"
            | "--polar-contacts-percent" => {
                let which = match arg.starts_with("--polar") {
                    true => Which::Polar,
                    false => Which::All,
                };
                let role = Role::Joined(which, arg.ends_with("percent"));
                others.push(Part::new(selection(value(arg)?)?, role, 0));
            }
            "--polyhedra" => {
                let of = selection(value("--polyhedra")?)?;
                others.push(Part::new(of, Role::Polyhedra, 0));
            }
            "--base-pairs" => {
                let of = selection(value("--base-pairs")?)?;
                others.push(Part::new(of, Role::Paired, 0));
            }
            "--pockets" => {
                let of = selection(value("--pockets")?)?;
                others.push(Part::new(of, Role::Pockets, 0));
            }
            "--measure" => look.measures.push(Measured::read(value("--measure")?)?),
            "--scale" => look.scale = Some(over_zero(value("--scale")?)?),
            "--level" => look.maps.push(Asked::read(value("--level")?)?),
            "--around" => {
                let around = site::around(&selection(value("--around")?)?);
                others.push(Part::new(around, Role::Site, 0));
            }
            "--select" => look.selected = Some(selection(value("--select")?)?),
            "--assembly" => {
                let which = value("--assembly")?;
                look.assembly = match which.parse::<usize>() {
                    Ok(number) if number > 0 => Some(number - 1),
                    _ if which == "none" => None,
                    _ => return Err(format!("--assembly {which}: give its number, or none")),
                };
            }
            "--frames" => look.ensemble = Some(Ensemble::read(value("--frames")?)?),
            "--values" => {
                let given = value("--values")?;
                let is_file = host::is_there(Path::new(given));
                let from = match is_file {
                    true => Given {
                        file: given.into(),
                        column: None,
                        ends: None,
                    },
                    false => {
                        command::read_values(given).map_err(|e| format!("--values {given}: {e}"))?
                    }
                };
                look.values = Some(from);
                if look.colouring == Colouring::default() {
                    look.colouring = Colouring::Values;
                }
            }
            "--neighbours" => look.around = Some(Around::read(value("--neighbours")?)?),
            "--background" => {
                let name = value("--background")?;
                transparent = name == "transparent";
                if !transparent {
                    let background = Background::ALL.into_iter().find(|b| b.name() == name);
                    let background = background.ok_or_else(|| format!("no background {name}"))?;
                    look.background = Some(background);
                }
            }
            "--light" => look.light = Some(finish::Light::named(value("--light")?)?),
            "--outlines" => look.outlined = true,
            "--depth-cue" => look.faded = true,
            option if option.starts_with('-') => return Err(format!("no option {option}")),
            path => files.push(PathBuf::from(path)),
        }
    }
    if let [script] = script::among(&files)? {
        look.run.insert(0, script.clone());
        files.clear();
    }
    for text in drawn {
        look.parts.push(Part::read(text, look.colouring)?);
    }
    look.parts.extend(others);
    // An archive's maps are named by their identifiers, unless there is a file of that name.
    for file in files.iter_mut().filter(|file| !file.exists()) {
        let entry = file.to_str().and_then(fetch::Entry::parse);
        if let Some(entry) = entry.filter(fetch::Entry::is_map) {
            *file = fetch::path_of(&entry);
        }
    }
    let opened = maps::among(&files, false);
    let structures = Files::among(&opened.others).map_or(0, |each| each.len());
    if look.superpose.is_some() && structures < 2 {
        return Err("--superpose lays structures over the first: give two or more".into());
    }
    let session = files.iter().any(|path| session::is_one(path));
    let for_map = [
        ("--level", !look.maps.is_empty()),
        ("--scale", look.scale.is_some()),
    ];
    if let Some((option, _)) = for_map.iter().find(|(_, is_given)| *is_given) {
        if opened.maps.is_empty() && !session {
            return Err(format!("{option} is for a map: give its file too"));
        }
    }
    let is_seen = has_window && !piped && film.is_none() && (out.is_none() || interface);
    if look.text.is_some() && !is_seen {
        return Err("--text-size is for a window, or --interface".into());
    }
    if !has_window || piped {
        let wrong = match look.run.is_empty() {
            _ if piped && (out.is_some() || film.is_some() || size.is_some()) => {
                "--pipe: there is no --image, --film nor --size in pixels with it: the commands say that"
            }
            _ if piped && look.run.iter().any(|path| path == Path::new("-")) => {
                "--pipe: standard input is what it reads already, and not --run's"
            }
            _ if piped => return Ok(Job::Pipe(files, look)),
            true => "--no-window is for --run: there is nothing to do without one",
            false if out.is_some() || film.is_some() => {
                "--no-window: there is none with --image or --film"
            }
            false if size.is_some() => "--size in pixels is for --image and --film",
            false => return Ok(Job::Run(files, look)),
        };
        return Err(wrong.into());
    }
    if interface && !look.run.is_empty() {
        return Err("--interface does not go with --run".into());
    }
    if let Some(film) = film {
        let not_for_one = [
            ("--image", out.is_some()),
            ("--interface", interface),
            ("--select", look.selected.is_some()),
            ("--plot", look.plot.is_some()),
            ("--pae", look.trust.is_some()),
            ("--ramachandran", look.bends == Some(Angles::Backbones)),
            ("--rotamers", look.bends == Some(Angles::SideChains)),
            ("--contact-map", look.touching),
            ("--interfaces", look.interfaces),
            ("--clusters", look.clusters.is_some()),
            ("--secondary", look.secondary.is_some()),
            ("--pca", look.motions.is_some()),
            ("--background transparent", transparent),
        ];
        if let Some((option, _)) = not_for_one.iter().find(|(_, is_given)| *is_given) {
            return Err(format!("{option} does not go with --film"));
        }
        if size.is_some() && look.paper.is_some() {
            return Err("--size: give it in pixels or in print, not both".into());
        }
        return Ok(Job::Film {
            files,
            look,
            out: film,
            size,
            of: film_of,
            seconds,
        });
    }
    if film_of.is_some() || seconds.is_some() {
        return Err("--film-of and --seconds are for --film".into());
    }
    match (out, size) {
        (Some(_), _) if transparent && interface => {
            Err("--interface is not for a transparent image".into())
        }
        (Some(_), _) if look.selected.is_some() && !interface => {
            Err("--select is for a window, or --interface".into())
        }
        (Some(_), _) if look.plot.is_some() && !interface => {
            Err("--plot is for a window, or --interface".into())
        }
        (Some(_), _) if look.trust.is_some() && !interface => {
            Err("--pae is for a window, or --interface".into())
        }
        (Some(_), _) if look.clusters.is_some() && !interface => {
            Err("--clusters is for a window, or --interface".into())
        }
        (Some(_), _) if look.secondary.is_some() && !interface => {
            Err("--secondary is for a window, or --interface".into())
        }
        (Some(_), _) if look.motions.is_some() && !interface => {
            Err("--pca is for a window, or --interface".into())
        }
        (Some(_), _) if look.interfaces && !interface => {
            Err("--interfaces is for a window, or --interface".into())
        }
        (Some(_), _) if look.touching && !interface => {
            Err("--contact-map is for a window, or --interface".into())
        }
        (Some(_), _) if look.bends.is_some() && !interface => {
            let option = match look.bends {
                Some(Angles::SideChains) => "--rotamers",
                _ => "--ramachandran",
            };
            Err(format!("{option} is for a window, or --interface"))
        }
        (Some(_), Some(_)) if look.paper.is_some() && !interface => {
            Err("--size: give it in pixels or in print, not both".into())
        }
        (Some(out), size) => Ok(Job::Image {
            files,
            look,
            out,
            size,
            transparent,
            interface,
        }),
        (None, Some(_)) => Err(
            "--size in pixels is for --image; for a window's pictures give it in print, as 85x60mm"
                .into(),
        ),
        (None, None) if interface => Err("--interface is for --image".into()),
        (None, None) if transparent => Err("--background transparent is for --image".into()),
        (None, None) => Ok(Job::View(files, look)),
    }
}

/// What `--scale` is given.
fn over_zero(text: &str) -> Result<f64, String> {
    let number = text.parse::<f64>().ok();
    let number = number.filter(|v| v.is_finite() && *v > 0.0);
    number.ok_or_else(|| format!("--scale {text}: give a number over 0, as in `--scale 10`"))
}

fn selection(text: &str) -> Result<Selection, String> {
    Selection::parse(text).map_err(|e| format!("{text}: {e}"))
}

/// What files, or entries of an archive, name; without one, the built-in molecule.
fn sources(files: Vec<PathBuf>, look: &view::Look) -> Result<Vec<Source>, String> {
    if files.is_empty() {
        let benzene = Box::new(gizmol_core::samples::benzene());
        return Ok(vec![Source::Memory("benzene (built in)".into(), benzene)]);
    }
    // A run by itself is refused as any file is that cannot be read, which says what it wants.
    let alone = |run: Vec<PathBuf>| run.into_iter().map(Files::from).collect();
    let structures = Files::among(&files).unwrap_or_else(alone);
    let sources = structures.into_iter().map(|files| source(files, look));
    sources.collect()
}

/// What a structure's file, or an entry of an archive, names, with its run. A file there is goes before an entry of the same
/// name. One that cannot be read is an error, with its line; so is an assembly asked for that the
/// file does not state.
fn source(mut files: Files, look: &view::Look) -> Result<Source, String> {
    // (a browser is given no file names to begin with)
    #[cfg(not(target_arch = "wasm32"))]
    if let Some(entry) = files
        .structure
        .to_str()
        .and_then(fetch::Entry::parse)
        .filter(|_| !files.structure.exists())
    {
        eprintln!("gizmol: {}", entry.describe());
        files.structure = fetch::fetch(&entry)?;
    }
    if look.conformations == Conformations::All && !files.run.is_empty() {
        let name = files.name();
        return Err(format!(
            "{name}: a run is of one conformation of each residue: leave out --all-conformations"
        ));
    }
    files.conformations = look.conformations;
    let read = models::load(&files)?;
    let stated = read.get().assemblies.len();
    if let Some(k) = look.assembly.filter(|&k| k > 0 && k >= stated) {
        let path = files.structure.display();
        return Err(format!("{path}: no assembly {}: it states {stated}", k + 1));
    }
    Ok(Source::Read(files, Box::new(read)))
}

/// What the command line asks to be shown: the structures, and how they are.
fn opened(files: Vec<PathBuf>, look: view::Look) -> Result<(Models, First), String> {
    // (a structure's are fetched as it is read: `source`)
    #[cfg(not(target_arch = "wasm32"))]
    for map in files.iter().filter(|path| !path.exists()) {
        if let Some(entry) = fetch::entry_at(map).filter(fetch::Entry::is_map) {
            let size = fetch::size_of(std::slice::from_ref(&entry))?;
            eprintln!("gizmol: {}, {}", entry.describe(), fetch::megabytes(size));
            fetch::fetch(&entry)?;
        }
    }
    #[cfg(not(target_arch = "wasm32"))]
    if let Some(path) = look.trust.as_ref().filter(|path| !path.exists()) {
        if let Some(fetch::Entry::AlphaFold(protein)) = path.to_str().and_then(fetch::Entry::parse)
        {
            let entry = fetch::Entry::AlignedError(protein);
            eprintln!("gizmol: {}", entry.describe());
            fetch::fetch(&entry)?;
        }
    }
    let Some(path) = session::among(&files)? else {
        let opened = maps::among(&files, true);
        let mut maps = maps::Maps::default();
        let shown = maps.open(&opened, &look.maps)?;
        let models = Models::read(sources(opened.others, &look)?)?;
        let maps = view::Mapped::of(maps, shown);
        return Ok((models, First::Look(Box::new(look), maps)));
    };
    if look.of_finish_alone() != look {
        return Err(format!(
            "{}: a session says how it is drawn; of those options only --background, --light, \
             --outlines, --depth-cue, --size, --key and --run go with it",
            path.display()
        ));
    }
    let mut session = Session::open(path)?;
    #[cfg(not(target_arch = "wasm32"))]
    for entry in session.missing() {
        eprintln!("gizmol: {}", entry.describe());
        fetch::fetch(&entry)?;
    }
    let pose = &mut session.state.pose;
    pose.background = look.background.unwrap_or(pose.background);
    pose.finish.light = look.light.unwrap_or(pose.finish.light);
    pose.finish.outlined |= look.outlined;
    pose.finish.faded |= look.faded;
    pose.page.paper = look.paper.or(pose.page.paper);
    pose.page.keyed |= look.keyed;
    let models = Models::of(&session.state.arranged)?;
    let first = First::Session(Box::new(session), path.into(), look.run);
    Ok((models, first))
}

/// A world that shows `models` as `first` says, with no window to draw it in.
fn set_up((models, first): (Models, First)) -> Result<World, String> {
    still::keep();
    let mut world = World::new();
    view::setup_on(
        &mut world,
        gizmo::renderer::text::FontId::UNRESOLVED,
        models,
    );
    view::begin(&mut world, first)?;
    Ok(world)
}

/// Does without a window what the scripts say that come with what is `shown`, and `then` this.
fn run(shown: (Models, First), then: Option<command::Command>) -> Result<(), String> {
    let mut world = set_up(shown)?;
    script::without_a_window(&mut world, then, |said| match said {
        Said::Nothing => {}
        Said::Note(note) => eprintln!("gizmol: {note}"),
        Said::Answer(answer) => println!("{answer}"),
    })
}

/// Says at a terminal how far a film is, on one line.
fn told() -> impl FnMut(usize, usize) {
    let is_watched = std::io::stderr().is_terminal();
    let mut last = None;
    move |drawn, count| {
        let part = 100 * drawn / count;
        if is_watched && last.replace(part) != Some(part) {
            let end = if drawn == count { "\n" } else { "" };
            eprint!("\rgizmol: {part} % of {count} pictures{end}");
        }
    }
}

fn give_up(error: String) -> ! {
    eprintln!("gizmol: {error}");
    std::process::exit(1);
}

#[cfg(not(target_arch = "wasm32"))]
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let command = parse(&args).unwrap_or_else(|e| {
        eprintln!("gizmol: {e}\n{USAGE}");
        std::process::exit(2);
    });
    let (files, look) = match command {
        Job::Version => {
            println!("gizmol {}", env!("CARGO_PKG_VERSION"));
            return;
        }
        Job::Help => {
            println!("{USAGE}");
            return;
        }
        Job::Test => gizmo::simple::run_self_test(selftest::run),
        Job::Image {
            files,
            look,
            out,
            size,
            transparent,
            interface,
        } => {
            let text = look.text;
            if !look.run.is_empty() {
                let picture = command::Command::Picture {
                    out,
                    size: size.map(|(wide, high)| Size::Pixels(wide, high)),
                    letters: None,
                    transparent,
                };
                let done = opened(files, look).and_then(|shown| run(shown, Some(picture)));
                return done.unwrap_or_else(|e| give_up(e));
            }
            let drawn = opened(files, look).and_then(|(models, first)| {
                let sheet = match interface {
                    true => Sheet::of_window(size, text),
                    false => Sheet::of(size, first.paper(), transparent),
                };
                still::write(models, first, &out, sheet)
            });
            return drawn.unwrap_or_else(|e| give_up(e));
        }
        Job::Film {
            files,
            look,
            out,
            size,
            of,
            seconds,
        } => {
            if !look.run.is_empty() {
                let film = command::Command::Film {
                    out,
                    of,
                    seconds,
                    size: size.map(|(wide, high)| Size::Pixels(wide, high)),
                    letters: None,
                };
                let done = opened(files, look).and_then(|shown| run(shown, Some(film)));
                return done.unwrap_or_else(|e| give_up(e));
            }
            let drawn = opened(files, look).and_then(|(models, first)| {
                let sheet = film::sheet(size, first.paper());
                film::write(models, first, &out, sheet, (of, seconds), told())
            });
            return drawn.unwrap_or_else(|e| give_up(e));
        }
        Job::Pipe(files, look) => {
            let done = opened(files, look).and_then(|shown| {
                let mut world = set_up(shown)?;
                let (asks, answers) = (std::io::stdin().lock(), std::io::stdout().lock());
                script::answered(&mut world, asks, answers)
            });
            return done.unwrap_or_else(|e| give_up(e));
        }
        Job::Run(files, look) => {
            let done = opened(files, look).and_then(|shown| run(shown, None));
            return done.unwrap_or_else(|e| give_up(e));
        }
        Job::View(files, look) => (files, look),
    };
    // What cannot be read is told where it was asked for: in the terminal, with no window; or, when
    // the file was dropped on the program, in the window.
    console::let_go_of_own();
    let text = look.text;
    let (shown, refused) = match opened(files, look) {
        Ok(opened) => (opened, None),
        Err(e) if console::is_there() => give_up(e),
        Err(e) => {
            let built_in = opened(Vec::new(), view::Look::default());
            (
                built_in.expect("the molecule built in is read from nothing"),
                Some(e),
            )
        }
    };
    window(shown, refused, text);
}

/// In a browser: the molecule built in, then what the page's address asks for and whatever is dropped
/// on it (`host::browser`).
#[cfg(target_arch = "wasm32")]
fn main() {
    // (started again as the page's worker, which reads what the page cannot: no window there)
    if host::browser::is_worker() {
        return host::browser::serve();
    }
    let built_in = opened(Vec::new(), view::Look::default());
    let shown = built_in.expect("the molecule built in is read from nothing");
    window(shown, None, None);
}

/// Opens the window, showing `models` as `first` says, and telling why what was asked for is not
/// shown, if it was `refused`; what is written `text` per cent as large, if that is given.
fn window((models, first): (Models, First), refused: Option<String>, text: Option<u32>) {
    App::<SimpleSceneState>::new("gizmol", 1280, 800)
        .add_plugin(gizmo::ui::UiPlugin)
        .with_icon(include_bytes!("../../packaging/gizmol.png"))
        .with_app_id("gizmol")
        // The menus say which letter does what: on every keyboard, that.
        .with_keys_by_letter()
        .with_simple_scene(move |scene, _state| {
            let font = prepare(scene.renderer);
            let misgiving = misgiving(scene.renderer).map(String::from);
            settings::begin(scene.world, text);
            view::setup_on(scene.world, font, models);
            key::setup(scene.world, font);
            square::ready(scene.world, scene.renderer);
            view::setup_panels(scene.world, font);
            let shown = view::begin(scene.world, first);
            view::keep_last(scene.world);
            if let Some(told) = refused.or(shown.err()).or(misgiving) {
                view::tell(scene.world, told);
            }
            #[cfg(target_arch = "wasm32")]
            {
                still::share(scene.renderer);
                view::in_browser(scene.world);
            }
        })
        .replace_update(view::update)
        .set_render_stage(RenderWorld::new().with_settings(finish::set))
        .run()
        .expect("the window could not be opened");
}

/// What to tell someone whose machine gets the colours wrong: Windows without a graphics driver, where
/// its own stand-in (WARP) draws. Seen with the one Windows 11 and Server 2025 carry (10.0.26100);
/// Microsoft's newer ones draw the same program right.
fn misgiving(renderer: &gizmo::renderer::Renderer) -> Option<&'static str> {
    let drawn_by = renderer.device.adapter_info().device_type;
    let stand_in = cfg!(windows) && drawn_by == gizmo::wgpu::DeviceType::Cpu;
    stand_in.then_some(
        "there is no graphics driver here, and Windows draws slowly and in wrong colours without \
         one: install your graphics card's",
    )
}

/// Readies the engine's renderer, for a window or a picture, and gives the font to write with: the
/// system's, or the one gizmol carries where there is none.
///
/// It draws every pixel of the window, as on a computer: a browser's engine starts by drawing a
/// game's 640 × 360 and stretching it, which blurs what is written and the thinnest bonds.
fn prepare(renderer: &mut gizmo::renderer::Renderer) -> gizmo::renderer::text::FontId {
    background::plain(renderer);
    renderer.set_render_budget(None);
    let font = renderer.default_font();
    match renderer.load_font(SYMBOLS.to_vec()) {
        Ok(symbols) => renderer.add_font_fallback(symbols),
        Err(e) => eprintln!("gizmol: its arrows and other signs could not be loaded: {e}"),
    }
    font
}

/// The signs gizmol writes that a font may lack, as the one a browser's engine has does: arrows, ≤, the
/// circles of the lists and the tick of the menus. `packaging/symbols.py` draws them.
const SYMBOLS: &[u8] = include_bytes!("symbols.ttf");

#[cfg(test)]
mod tests {
    use super::*;
    use gizmol_core::paper::Paper;

    #[test]
    fn every_sign_written_has_a_shape_in_a_browser_too() {
        use gizmo::renderer::text::{bundled, FontLibrary};
        let mut fonts = FontLibrary::new();
        let font = fonts.load(bundled::NOTO_SANS.to_vec()).expect("Noto Sans");
        let symbols = fonts.load(SYMBOLS.to_vec()).expect("symbols.ttf");
        fonts.add_fallback(symbols);
        let has = |sign: char| {
            let layout = fonts.layout(font, 16.0, &sign.to_string());
            layout.is_some_and(|l| l.glyphs.iter().all(|g| g.glyph != 0))
        };
        // Every sign beyond ASCII in the two crates' sources, but for what is said of them.
        let here = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
        let mut folders = vec![here.join("src"), here.join("../core/src")];
        let mut seen = std::collections::BTreeSet::new();
        while let Some(folder) = folders.pop() {
            for entry in std::fs::read_dir(folder).expect("a folder of sources") {
                let path = entry.expect("a file").path();
                if path.is_dir() {
                    folders.push(path);
                } else if path.extension().is_some_and(|e| e == "rs") {
                    let source = std::fs::read_to_string(path).expect("text");
                    let code = source.lines().filter(|l| !l.trim_start().starts_with("//"));
                    seen.extend(code.flat_map(str::chars).filter(|c| !c.is_ascii()));
                }
            }
        }
        assert!(seen.contains(&'↑') && seen.contains(&'≤'));
        let without: String = seen.into_iter().filter(|&sign| !has(sign)).collect();
        assert!(
            without.is_empty(),
            "no shape for {without}: packaging/symbols.py"
        );
    }

    fn parsed(line: &str) -> Result<Job, String> {
        // Words in single quotes are one argument, as in a shell.
        let quoted = line.split('\'').enumerate();
        let args = quoted.flat_map(|(k, text)| match k % 2 {
            0 => text.split_whitespace().map(String::from).collect(),
            _ => vec![text.to_string()],
        });
        parse(&args.collect::<Vec<String>>())
    }

    #[test]
    fn the_command_line_is_read_as_the_usage_says() {
        let plain = view::Look::default();
        assert_eq!(parsed(""), Ok(Job::View(Vec::new(), plain.clone())));
        assert_eq!(
            parsed("a.pdb"),
            Ok(Job::View(vec!["a.pdb".into()], plain.clone()))
        );
        assert_eq!(
            parsed("4hhb run.pdb --superpose"),
            Ok(Job::View(
                vec!["4hhb".into(), "run.pdb".into()],
                view::Look {
                    superpose: Some(By::Chains),
                    ..plain.clone()
                }
            ))
        );
        assert_eq!(
            parsed("1ejg.cif --all-conformations"),
            Ok(Job::View(
                vec!["1ejg.cif".into()],
                view::Look {
                    conformations: Conformations::All,
                    ..plain.clone()
                }
            ))
        );
        assert_eq!(
            parsed("md.gro --box --as-filed --fit 'chain A' --smooth 5 --plot all"),
            Ok(Job::View(
                vec!["md.gro".into()],
                view::Look {
                    boxed: true,
                    whole: false,
                    fit: Some(Selection::parse("chain A").expect("a chain")),
                    beside: 2,
                    plot: Some(Selection::all()),
                    ..plain.clone()
                }
            ))
        );
        assert_eq!(
            parsed("a.pdb --style ball-and-stick --colour rainbow --background white"),
            Ok(Job::View(
                vec!["a.pdb".into()],
                view::Look {
                    style: Some(Style::BallAndStick),
                    colouring: Colouring::Rainbow,
                    background: Some(Background::White),
                    ..plain.clone()
                }
            ))
        );
        assert_eq!(
            parsed("a.pdb --light soft --outlines --depth-cue"),
            Ok(Job::View(
                vec!["a.pdb".into()],
                view::Look {
                    light: Some(finish::Light::Soft),
                    outlined: true,
                    faded: true,
                    ..plain.clone()
                }
            ))
        );
        // What is drawn another way is in the colours of all, wherever they are said.
        let part = |of: &str, role| Part::new(Selection::parse(of).expect(of), role, 0);
        assert_eq!(
            parsed(
                "--draw 'HEM as licorice' --around 'chain A and 87' --colour chain --hide water \
                 --draw 'chain B as surface, rainbow' --label ligand --label-atoms HEM --contacts HEM --polar-contacts-percent 'chain A' \
                 --measure '#1 to #2'"
            ),
            Ok(Job::View(
                Vec::new(),
                view::Look {
                    colouring: Colouring::Chain,
                    parts: vec![
                        part("HEM", Role::Drawn(Style::Licorice, Colouring::Chain)),
                        part("chain B", Role::Drawn(Style::Surface, Colouring::Rainbow)),
                        part("residues within 5 of (chain A and 87)", Role::Site),
                        part("water", Role::Hidden),
                        part("ligand", Role::Named(Naming::Residues)),
                        part("HEM", Role::Named(Naming::Atoms)),
                        part("HEM", Role::Joined(Which::All, false)),
                        part("chain A", Role::Joined(Which::Polar, true)),
                    ],
                    measures: vec![Measured::read("#1 to #2").expect("two atoms")],
                    ..plain.clone()
                }
            ))
        );
        for (given, assembly) in [("1", Some(0)), ("12", Some(11)), ("none", None)] {
            let look = view::Look {
                assembly,
                ..plain.clone()
            };
            assert_eq!(
                parsed(&format!("--assembly {given}")),
                Ok(Job::View(Vec::new(), look))
            );
        }
        let look = view::Look {
            around: Some(Around::read("within 4.5 of chain A").expect("it is one")),
            ..plain.clone()
        };
        let frames = view::Look {
            ensemble: Some(Ensemble::read("1-1000 by 50").expect("it is one")),
            ..plain.clone()
        };
        assert_eq!(
            parsed("--frames '1-1000 by 50'"),
            Ok(Job::View(Vec::new(), frames))
        );
        let values = view::Look {
            values: Some(Given {
                file: "my scores.csv".into(),
                column: Some("grade".into()),
                ends: Some([1.0, 9.0]),
            }),
            colouring: Colouring::Values,
            ..plain.clone()
        };
        assert_eq!(
            parsed("--values '\"my scores.csv\" column grade from 1 to 9'"),
            Ok(Job::View(Vec::new(), values))
        );
        assert_eq!(
            parsed("--neighbours 'within 4.5 of chain A'"),
            Ok(Job::View(Vec::new(), look))
        );
        assert_eq!(
            parsed("a.pdb a.map b.map --level 2 --level '±3.5 as surface around ligand'"),
            Ok(Job::View(
                vec!["a.pdb".into(), "a.map".into(), "b.map".into()],
                view::Look {
                    maps: vec![
                        Asked::read("2").expect("a level"),
                        Asked::read("±3.5 as surface around ligand").expect("a level"),
                    ],
                    ..plain.clone()
                }
            ))
        );
        // Every style and colouring has its name there, spaces as dashes.
        for colouring in Colouring::ALL {
            let name = colouring.name().to_lowercase().replace(' ', "-");
            assert!(USAGE.contains(&name), "{name}");
            let look = view::Look {
                colouring,
                ..plain.clone()
            };
            assert_eq!(
                parsed(&format!("--colour {name}")),
                Ok(Job::View(Vec::new(), look))
            );
        }
        for style in Style::ALL {
            assert!(USAGE.contains(&style.name().replace(' ', "-")));
        }
        assert_eq!(parsed("a.pdb --test"), Ok(Job::Test));
        assert_eq!(parsed("-h"), Ok(Job::Help));
        assert_eq!(parsed("4hhb --version"), Ok(Job::Version));
        assert_eq!(
            parsed("a.pdb --image out.png"),
            Ok(Job::Image {
                files: vec!["a.pdb".into()],
                look: plain.clone(),
                out: "out.png".into(),
                size: None,
                transparent: false,
                interface: false,
            })
        );
        assert_eq!(
            parsed("--size 800x600 --image o.png --background transparent"),
            Ok(Job::Image {
                files: Vec::new(),
                look: plain.clone(),
                out: "o.png".into(),
                size: Some((800, 600)),
                transparent: true,
                interface: false,
            })
        );
        // In print, for a picture or for those a window draws.
        let column = view::Look {
            paper: Some(Paper {
                size: [85.0, 60.0],
                dpi: 600.0,
            }),
            keyed: true,
            ..plain
        };
        assert_eq!(
            parsed("--size 85x60mm@600dpi --key"),
            Ok(Job::View(Vec::new(), column.clone()))
        );
        assert_eq!(
            parsed("--size '85 x 60 mm 600 dpi' --key --image o.png"),
            Ok(Job::Image {
                files: Vec::new(),
                look: column,
                out: "o.png".into(),
                size: None,
                transparent: false,
                interface: false,
            })
        );
    }

    #[test]
    fn a_picture_has_the_pixels_asked_for_or_those_its_size_in_print_takes() {
        let paper = Paper::read("85x60mm").ok();
        let sheet = |size, paper| {
            let sheet = Sheet::of(size, paper, false);
            (sheet.size, sheet.paper)
        };
        assert_eq!(sheet(None, None), (still::USUAL_SIZE, None));
        assert_eq!(sheet(None, paper), ((1004, 709), paper));
        assert_eq!(sheet(Some((800, 600)), paper), ((800, 600), None));
    }

    #[test]
    fn a_wrong_command_line_says_what_is_wrong() {
        for (line, says) in [
            ("a.pdb --superpose", "two or more"),
            ("--image", "needs a value"),
            ("--size 800x600", "for --image"),
            ("--image o.png --size 800", "WIDTHxHEIGHT"),
            ("--image o.png --size 85mm", "as 85x60mm"),
            ("--size 900x600mm", "16 to 8192 a side"),
            ("--image o.png --size 85x60mm --size 800x600", "not both"),
            ("--image o.png --size 0x600", "16 to 8192"),
            ("--colour reddish", "no colouring `reddish`"),
            ("--background pink", "no background pink"),
            ("--background transparent", "for --image"),
            ("--light dim", "no light dim: standard, soft or flat"),
            ("--interface", "for --image"),
            (
                "--image o.png --interface --background transparent",
                "not for a transparent",
            ),
            ("--style sticks", "no style sticks"),
            ("--assembly 0", "give its number"),
            ("--assembly dimer", "give its number"),
            ("--neighbours ligand", "within 5 of ligand"),
            ("--shade dark", "no option --shade"),
            ("--draw ligand", "as in `ligand as licorice`"),
            ("--hide 'chain'", "chain: "),
            ("--measure '#1'", "two to four"),
            ("--image o.png --select ligand", "for a window"),
            ("--image o.png --plot all", "for a window"),
            ("--image o.png --pae s.json", "for a window"),
            ("--image o.png --ramachandran", "for a window"),
            ("--image o.png --rotamers", "--rotamers is for a window"),
            ("--image o.png --contact-map", "for a window"),
            ("--image o.png --clusters all", "for a window"),
            ("--smooth 4", "3, 5, 7"),
            ("--smooth some", "3, 5, 7"),
            ("--frames some", "every fiftieth"),
            ("a.pdb --level 1.5", "give its file too"),
            ("a.pdb --scale 5", "give its file too"),
            ("a.pdb a.dx --scale 0", "a number over 0"),
            ("a.pdb a.map --level high", "give a level"),
            ("a.pdb a.map --superpose", "two or more"),
        ] {
            let error = parsed(line).expect_err(line);
            assert!(error.contains(says), "{line}: {error}");
        }
    }
}
