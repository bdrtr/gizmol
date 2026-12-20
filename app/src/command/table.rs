//! The table of the commands that say something after their word ([`WORDS`]): what each takes,
//! what it does and how what comes after it is read; and the help and the hints made of it and of
//! the actions.

use super::reading::*;
use super::*;

/// A command's word, for those that say something after it.
pub(super) struct Word {
    pub(super) word: &'static str,
    /// What comes after it, as the help writes it.
    pub(super) takes: &'static str,
    /// What it does.
    does: &'static str,
    /// Reads what comes after it.
    pub(super) read: fn(&str) -> Result<Command, String>,
}

const fn word(
    word: &'static str,
    takes: &'static str,
    does: &'static str,
    read: fn(&str) -> Result<Command, String>,
) -> Word {
    Word {
        word,
        takes,
        does,
        read,
    }
}

/// The commands that say something after their word. Styles, colourings, backgrounds and lights are not
/// among them: each of those is an [`Action`].
pub(super) const WORDS: &[Word] = &[
    word(
        "open",
        "FILE or IDENTIFIER...",
        "opens them in place of what is shown",
        |rest| {
            let names = some_words(rest)?;
            match script::among(&names.iter().map(PathBuf::from).collect::<Vec<_>>())? {
                [script] => Ok(Command::Run(script.clone())),
                _ => Ok(Command::Open {
                    names,
                    beside: false,
                }),
            }
        },
    ),
    word(
        "add",
        "FILE or IDENTIFIER...",
        "opens them beside what is shown",
        |rest| {
            Ok(Command::Open {
                names: some_words(rest)?,
                beside: true,
            })
        },
    ),
    word("close", "NAME", "shows a structure no more", |rest| {
        Ok(Command::Close(one_word(rest)?))
    }),
    word(
        "call",
        "NAME NEW",
        "calls a structure something else",
        |rest| match &split(rest)?[..] {
            [name, new] => Ok(Command::Call(name.clone(), new.clone())),
            _ => Err("give what it is called, and what it is to be".into()),
        },
    ),
    word(
        "save",
        "FILE.gizmol or .gzs",
        "writes what is shown into a session, or what makes it into a script",
        |rest| Ok(Command::Save(one_word(rest)?.into())),
    ),
    word("run", "FILE", "does what a script says", |rest| {
        Ok(Command::Run(one_word(rest)?.into()))
    }),
    word(
        "assembly",
        "NUMBER or none [of NAME]",
        "shows an assembly the file states, or its atoms as listed",
        read_assembly,
    ),
    word(
        "neighbours",
        "within DISTANCE of SELECTION, or off",
        "shows what the crystal has beside it there",
        |rest| match rest {
            "off" => Ok(Command::Neighbours(None)),
            rest => Ok(Command::Neighbours(Some(Around::read(rest)?))),
        },
    ),
    word(
        "values",
        "FILE [column NAME] [from LOW to HIGH], or off",
        "colours residues by the numbers a table has for them",
        |rest| match rest {
            "off" => Ok(Command::Values(None)),
            rest => Ok(Command::Values(Some(read_values(rest)?))),
        },
    ),
    word(
        "conformations",
        "all or first",
        "of the residues that have several",
        |rest| match rest {
            "all" => Ok(Command::Turn(Action::Conformations, true)),
            "first" => Ok(Command::Turn(Action::Conformations, false)),
            _ => Err("give all or first".into()),
        },
    ),
    word(
        "superpose",
        "on, by SELECTION, or off",
        "lays the other structures over the first, by their chains or by this",
        |rest| match (rest, rest.strip_prefix("by ")) {
            ("on", _) => Ok(Command::Superpose(Some(By::Chains))),
            ("off", _) => Ok(Command::Superpose(None)),
            (_, Some(of)) => Ok(Command::Superpose(Some(By::Selected(selection(
                of.trim(),
            )?)))),
            _ => Err("give on, by SELECTION or off".into()),
        },
    ),
    word(
        "box",
        "on or off",
        "draws the box, or the unit cell",
        |rest| turn(Action::Box, rest),
    ),
    word(
        "whole",
        "on or off",
        "has a simulation's molecules whole across its box",
        |rest| turn(Action::Whole, rest),
    ),
    word(
        "fit",
        "SELECTION or off",
        "lays every frame of a run over the one shown",
        |rest| match rest {
            "off" => Ok(Command::Fit(None)),
            rest => Ok(Command::Fit(Some(selection(rest)?))),
        },
    ),
    word(
        "frames",
        "all, 1-20, 1, 5, 12 or 1-1000 by 50, or off",
        "draws these frames of a run at once",
        |rest| match rest {
            "off" => Ok(Command::Ensemble(None)),
            rest => Ok(Command::Ensemble(Some(Ensemble::read(rest)?))),
        },
    ),
    word(
        "smooth",
        "FRAMES or off",
        "draws each frame as the mean of 3, 5, 7… around it",
        |rest| {
            let beside = match rest {
                "off" => Some(0),
                rest => rest.parse().ok().and_then(beside_of),
            };
            let wrong = "give how many frames each is drawn the mean of: 3, 5, 7…, or off";
            Ok(Command::Smooth(beside.ok_or(wrong)?))
        },
    ),
    word(
        "pace",
        "NUMBER",
        "plays a run at so many frames a second",
        |rest| Ok(Command::Pace(number(rest, 1.0..=5000.0)?)),
    ),
    word(
        "select",
        "SELECTION",
        "selects it: styles and colours are for that then",
        |rest| Ok(Command::Select(selection(rest)?)),
    ),
    word(
        "draw",
        "SELECTION as STYLE[, COLOURING]",
        "draws some of it another way, over the rest",
        read_draw,
    ),
    word(
        "hide",
        "SELECTION or nothing",
        "draws it not at all",
        |rest| have(rest, Role::Hidden, Kind::Hidden),
    ),
    word(
        "around",
        "SELECTION or nothing",
        "draws only the residues within 5 Å of it",
        |rest| match have(rest, Role::Site, Kind::Around)? {
            Command::Have(of, role) => Ok(Command::Have(site::around(&of), role)),
            none => Ok(none),
        },
    ),
    word(
        "site",
        "SELECTION",
        "draws only this, and what is bound to it",
        |rest| Ok(Command::Have(selection(rest)?, Role::Site)),
    ),
    word(
        "label",
        "SELECTION or nothing",
        "writes its residues' names beside them",
        |rest| have(rest, Role::Named(Naming::Residues), Kind::Named),
    ),
    word(
        "label-atoms",
        "SELECTION",
        "writes its atoms' names beside them",
        |rest| Ok(Command::Have(selection(rest)?, Role::Named(Naming::Atoms))),
    ),
    word(
        "contacts",
        "SELECTION or nothing",
        "draws its contacts with the rest, of all kinds",
        |rest| have(rest, Role::Joined(Which::All, false), Kind::Joined),
    ),
    word(
        "polar-contacts",
        "SELECTION",
        "draws its hydrogen bonds and salt bridges",
        |rest| {
            Ok(Command::Have(
                selection(rest)?,
                Role::Joined(Which::Polar, false),
            ))
        },
    ),
    word(
        "contacts-percent",
        "SELECTION",
        "draws all, with the percentage of the run's frames that each is there in",
        |rest| {
            Ok(Command::Have(
                selection(rest)?,
                Role::Joined(Which::All, true),
            ))
        },
    ),
    word(
        "polar-contacts-percent",
        "SELECTION",
        "draws its hydrogen bonds and salt bridges, with the same",
        |rest| {
            Ok(Command::Have(
                selection(rest)?,
                Role::Joined(Which::Polar, true),
            ))
        },
    ),
    word(
        "base-pairs",
        "SELECTION or nothing",
        "draws the hydrogen bonds between those of its bases that pair",
        |rest| have(rest, Role::Paired, Kind::Paired),
    ),
    word(
        "polyhedra",
        "SELECTION or nothing",
        "draws the neighbours of each of its atoms as the corners of a solid, where it has four or more",
        |rest| have(rest, Role::Polyhedra, Kind::Polyhedra),
    ),
    word(
        "polyhedron-list",
        "",
        "a table of the polyhedra drawn: each one's atom, corners, their distance and its volume; `into FILE.csv` after it writes it there",
        |rest| read_table(&format!("all {rest}"), |_| Ok(Table::Polyhedra)),
    ),
    word(
        "pockets",
        "SELECTION or nothing",
        "draws the pockets between its atoms, each in a colour, the largest first",
        |rest| have(rest, Role::Pockets, Kind::Pockets),
    ),
    word(
        "part",
        "NUMBER on, off, up, down, remove or as ROLE",
        "changes a line of the list of what is drawn",
        |rest| {
            let (k, change) = numbered(rest)?;
            match change {
                Change::Way(_) | Change::Stay(_) | Change::Called(_) => Err(OF_A_PART.into()),
                change => Ok(Command::Part(k, change)),
            }
        },
    ),
    word(
        "clear",
        "",
        "draws everything in its usual style, and nothing else",
        |rest| alone(rest, Command::Clear),
    ),
    word(
        "defaults",
        "",
        "begins anew: clear, the background, light and all else as gizmol starts with",
        |rest| alone(rest, Command::Defaults),
    ),
    word(
        "measure",
        "ATOM to ATOM... or nothing",
        "a distance; between three atoms an angle, of four a dihedral",
        |rest| match rest {
            "nothing" => Ok(Command::HaveNone(Kind::Measured)),
            rest => Ok(Command::Measure(Measured::read(rest)?)),
        },
    ),
    word(
        "measurement",
        "NUMBER on, off or remove",
        "changes one of the measurements",
        |rest| {
            let (k, change) = numbered(rest)?;
            Ok(Command::Measurement(k, only_there(change)?))
        },
    ),
    word(
        "level",
        "[of NUMBER:] LEVEL [as SHAPE] [around SELECTION]",
        "draws a map at a level, as lines, surface or see-through surface",
        |rest| {
            let (map, rest) = of_map(rest)?;
            Ok(Command::Level(map, contour::Asked::read(rest)?))
        },
    ),
    word(
        "both-sides",
        "[of NUMBER:] on or off",
        "draws a map under its level's negative too",
        |rest| {
            let (map, rest) = of_map(rest)?;
            match rest {
                "on" => Ok(Command::BothSides(map, true)),
                "off" => Ok(Command::BothSides(map, false)),
                _ => Err("give on or off".into()),
            }
        },
    ),
    word(
        "near",
        "[of NUMBER:] SELECTION or nothing",
        "draws a map near it alone",
        |rest| {
            let (map, rest) = of_map(rest)?;
            let near = match rest {
                "nothing" => None,
                rest => Some(selection(rest)?),
            };
            Ok(Command::Near(map, near))
        },
    ),
    word(
        "scale",
        "[of NUMBER:] NUMBER or usual",
        "how far on either side of zero a potential's colours go",
        |rest| {
            let (map, rest) = of_map(rest)?;
            let scale = match rest {
                "usual" => None,
                rest => Some(over_zero(rest)?),
            };
            Ok(Command::Scale(map, scale))
        },
    ),
    word(
        "map",
        "NUMBER on, off or remove",
        "changes one of the maps",
        |rest| {
            let (k, change) = numbered(rest)?;
            Ok(Command::Map(k, only_there(change)?))
        },
    ),
    word(
        "outlines",
        "on or off",
        "lines round what is in front of something else",
        |rest| turn(Action::Outlines, rest),
    ),
    word(
        "depth-cue",
        "on or off",
        "has what is far fade into the background",
        |rest| turn(Action::Fade, rest),
    ),
    word(
        "colour",
        "orange, dark-green, #ff8c00…",
        "a colour of your own: the cartoon, surfaces and carbons in it",
        |rest| Ok(Command::Do(Action::Colour(Colouring::read(rest)?))),
    ),
    word("key", "on or off", "a key to the colours", |rest| {
        turn(Action::Key, rest)
    }),
    word(
        "size",
        "85x60mm, 3.5x2.5in 600dpi, or off",
        "a picture's size in print",
        |rest| match rest {
            "off" => Ok(Command::Size(None)),
            rest => Ok(Command::Size(Some(Paper::read(rest)?))),
        },
    ),
    word("frame", "NUMBER", "goes to a frame, from 1", |rest| {
        Ok(Command::Frame(from_one(rest)?))
    }),
    word(
        "camera",
        "turned YAW PITCH distance D centre X Y Z",
        "puts the camera where a session's [view] says",
        read_camera,
    ),
    word(
        "turn",
        "DEGREES [DEGREES up]",
        "turns it about the vertical, and over the horizon",
        |rest| {
            let angles = rest.split_whitespace().map(|a| number(a, -3600.0..=3600.0));
            let angles: Vec<f32> = angles.collect::<Result<_, _>>()?;
            match angles[..] {
                [about] => Ok(Command::Orbit(about, 0.0)),
                [about, up] => Ok(Command::Orbit(about, up)),
                _ => Err("give one or two angles, in degrees".into()),
            }
        },
    ),
    word("zoom", "TIMES", "goes so many times as near", |rest| {
        Ok(Command::Zoom(number(rest, 0.001..=1000.0)?))
    }),
    word(
        "centre",
        "SELECTION",
        "turns about it, near enough to hold it",
        |rest| Ok(Command::Centre(selection(rest)?)),
    ),
    word("keep", "NAME", "keeps the view under a name", |rest| {
        Ok(Command::Keep(one_word(rest)?))
    }),
    word(
        "view",
        "NAME or NUMBER [CHANGE]",
        "goes to a view kept; or way or stay SECONDS, called NAME, up, down, remove",
        read_view,
    ),
    word(
        "pae",
        "[FILE or ACCESSION], or off",
        "how far a prediction trusts where its parts lie to one another",
        |rest| match rest {
            "off" => Ok(Command::Trust(None)),
            rest => Ok(Command::Trust(Some(one_word(rest)?.into()))),
        },
    ),
    word(
        "clusters",
        "SELECTION [within N], or off",
        "which frames are alike, N Å from one, and what stands for them",
        |rest| match rest {
            "off" => Ok(Command::Clusters(None)),
            rest => Ok(Command::Clusters(Some(grouping(rest)?))),
        },
    ),
    word(
        "secondary",
        "SELECTION, or off",
        "which of its amino acids are in a helix or a strand in every frame, as a square",
        |rest| match rest {
            "off" => Ok(Command::Secondary(None)),
            rest => Ok(Command::Secondary(Some(selection(rest)?))),
        },
    ),
    word(
        "pca",
        "SELECTION [with mode 1], or off",
        "the motions it mostly makes through the run: its principal components, the frames along the first two, and one as arrows",
        |rest| match rest {
            "off" => Ok(Command::Pca(None)),
            rest => Ok(Command::Pca(Some(swayed(rest)?))),
        },
    ),
    word(
        "mode",
        "NUMBER of SELECTION into FILE.pdb or .cif [with 20 steps]",
        "writes the frames of the run that lie along one of those motions, one after another and back",
        read_mode,
    ),
    word(
        "ramachandran",
        "on or off",
        "how each amino acid's backbone is bent, over how others are",
        |rest| turn(Action::Ramachandran, rest),
    ),
    word(
        "rotamers",
        "on or off",
        "how each amino acid's side chain is bent, over how others are",
        |rest| turn(Action::Rotamers, rest),
    ),
    word(
        "contact-map",
        "on or off",
        "which residues touch which, and what of that differs in two structures",
        |rest| turn(Action::ContactMap, rest),
    ),
    word("plot", "SELECTION", "the plots of how it moves", |rest| {
        Ok(Command::Plot(selection(rest)?))
    }),
    word(
        "picture",
        "FILE.png [SIZE] [letters TIMES] [transparent]",
        "draws a picture, of 1600x1000 pixels or the SIZE in pixels or print",
        read_picture,
    ),
    word(
        "film",
        "FILE.mp4 [turn, run or views] [SECONDS s] [SIZE] [letters TIMES]",
        "draws a film",
        read_film,
    ),
    word(
        "atoms",
        "SELECTION [into FILE.csv]",
        "a table of its atoms, and where they are in this frame",
        |rest| read_table(rest, |of| Ok(Table::Atoms(selection(of)?))),
    ),
    word(
        "follow",
        "ATOM to ATOM... [into FILE.csv]",
        "a table of the distance or angle between them in every frame",
        |rest| read_table(rest, |of| Ok(Table::Followed(Measured::read(of)?))),
    ),
    word(
        "follow-contacts",
        "SELECTION [into FILE.csv]",
        "a table of its contacts with the rest, and in how much of the run each is there",
        |rest| read_table(rest, |of| Ok(Table::Contacts(selection(of)?))),
    ),
    word(
        "write",
        "SELECTION into FILE.pdb or .cif",
        "writes its atoms where they are shown, for other programs to read",
        read_write,
    ),
    word(
        "vibrations",
        "",
        "says how the molecule vibrates, as its file has it: how many modes, from which wavenumber to which",
        |rest| alone(rest, Command::Vibrations),
    ),
    word(
        "vibration",
        "NUMBER [into FILE.xyz], or off",
        "draws one of its vibrations as arrows on the atoms; into a file, writes it as a run that swings, and shows that",
        |rest| {
            if rest == "off" {
                return Ok(Command::HaveNone(Kind::Vibration));
            }
            let (which, out) = match rest.split_once(" into ") {
                Some((which, out)) => (which, Some(PathBuf::from(one_word(out)?))),
                None => (rest, None),
            };
            let which = which.trim().parse::<usize>().ok().filter(|k| *k > 0);
            let which = which.ok_or("say which, from 1: vibration 7")?;
            Ok(Command::Vibration(which, out))
        },
    ),
    word(
        "vibration-list",
        "",
        "a table of its vibrations: each one's wavenumber, how strongly it absorbs, and which atom goes furthest; `into FILE.csv` after it writes it there",
        |rest| read_table(&format!("all {rest}"), |_| Ok(Table::Vibrations)),
    ),
    word(
        "cells",
        "A B C into FILE.vasp",
        "writes the crystal's cell so many times along each of its edges as a POSCAR, and shows that",
        |rest| {
            let (counts, out) = rest.split_once(" into ").ok_or("say the file it goes into: 2 2 2 into FILE.vasp")?;
            let counts: Vec<u32> = counts.split_whitespace().filter_map(|n| n.parse().ok()).collect();
            let [a, b, c] = counts[..] else {
                return Err("say how many cells along each edge: 2 2 2".into());
            };
            Ok(Command::Cells([a, b, c], one_word(out)?.into()))
        },
    ),
    word(
        "morph",
        "into FILE.pdb or .cif [with 60 steps]",
        "writes the way from each structure to the next, where they lie, as frames",
        read_morph,
    ),
    word(
        "density",
        "SELECTION into FILE.dx [with cells of 1]",
        "writes where it is through the run as a map: how many of its atoms, per Å³, in cells so wide",
        |rest| read_density(rest, Command::Density),
    ),
    word(
        "pocket-density",
        "SELECTION into FILE.dx [with cells of 1]",
        "writes where the pockets between its atoms are through the run as a map: in how many of its frames, in percent",
        |rest| read_density(rest, Command::PocketDensity),
    ),
    word(
        "export",
        "FILE.glb or .stl",
        "writes what is drawn as a 3D model, for slides and printers",
        read_export,
    ),
    word(
        "area",
        "SELECTION [beside SELECTION]",
        "the area water can touch, as if there were nothing else but what is beside it",
        |rest| Ok(Command::Area(bare(rest)?)),
    ),
    word(
        "interface",
        "SELECTION with SELECTION",
        "how large the interface of the two is, what each buries of the other; and selects its residues",
        |rest| {
            let (first, second) = pair(rest)?;
            Ok(Command::Interface(first, second))
        },
    ),
    word(
        "interface-residues",
        "SELECTION with SELECTION [into FILE.csv]",
        "a table of the residues at the interface of the two, and how much of each is buried",
        |rest| {
            read_table(rest, |of| {
                let (first, second) = pair(of)?;
                Ok(Table::Interface(first, second))
            })
        },
    ),
    word(
        "interfaces",
        "on or off",
        "which chains lie against which, how large each interface is and how held, as a square",
        |rest| turn(Action::Interfaces, rest),
    ),
    word(
        "proteins",
        "SELECTION",
        "says which proteins of UniProt's its chains are, and which of each one's amino acids are here",
        |rest| Ok(Command::Proteins(selection(rest)?)),
    ),
    word(
        "features",
        "[FILE.json]",
        "what UniProt says of its proteins: fetched, or of one read from a file of UniProt's JSON",
        |rest| Ok(Command::Known(one_word(rest)?.into())),
    ),
    word(
        "validation",
        "[RSRZ, RSCC, clashes, geometry or outliers, or FILE.xml]",
        "the wwPDB's validation report: its entry's fetched, one read from a file, or the residues coloured by a number of it",
        |rest| {
            let word = one_word(rest)?;
            let lower = word.to_ascii_lowercase();
            Ok(Command::Validation(match lower.ends_with(".xml") || lower.ends_with(".xml.gz") {
                true => crate::command::Report::In(word.into()),
                false => crate::command::Report::By(word),
            }))
        },
    ),
    word(
        "validation-list",
        "SELECTION [into FILE.csv]",
        "a table of what the wwPDB's validation report says of its residues",
        |rest| read_table(rest, |of| Ok(Table::Validation(selection(of)?))),
    ),
    word(
        "variant-list",
        "SELECTION [into FILE.csv]",
        "a table of the variants UniProt knows of its proteins, each with the residue here that lies there",
        |rest| read_table(rest, |of| Ok(Table::Variants(selection(of)?))),
    ),
    word(
        "domains",
        "[FILE.json]",
        "the domains of its entry, as Pfam and CATH have them: fetched, or read from a file of PDBe's JSON",
        |rest| Ok(Command::Domains(one_word(rest)?.into())),
    ),
    word(
        "domain-list",
        "SELECTION [into FILE.csv]",
        "a table of the domains of its proteins: whose, where in the protein, how much of each is here",
        |rest| read_table(rest, |of| Ok(Table::Domains(selection(of)?))),
    ),
    word(
        "feature-list",
        "SELECTION [into FILE.csv]",
        "a table of what UniProt says of its proteins: each feature, where, and how much of it is here",
        |rest| read_table(rest, |of| Ok(Table::Features(selection(of)?))),
    ),
    word(
        "protein-numbers",
        "SELECTION [into FILE.csv]",
        "a table of its residues that are of a protein of UniProt's: which, and which of its amino acids",
        |rest| read_table(rest, |of| Ok(Table::Proteins(selection(of)?))),
    ),
    word(
        "base-pair-list",
        "SELECTION [into FILE.csv]",
        "a table of the base pairs of its DNA and RNA: which nucleotide with which, and how held",
        |rest| read_table(rest, |of| Ok(Table::BasePairs(selection(of)?))),
    ),
    word(
        "interface-list",
        "SELECTION [into FILE.csv]",
        "a table of the interfaces between its chains: every two that touch, how large and how held",
        |rest| read_table(rest, |of| Ok(Table::Interfaces(selection(of)?))),
    ),
    word(
        "interface-contacts",
        "SELECTION with SELECTION [into FILE.csv]",
        "a table of what crosses the interface of the two: hydrogen bonds, salt bridges and the other contacts",
        |rest| {
            read_table(rest, |of| {
                let (first, second) = pair(of)?;
                Ok(Table::Crossing(first, second))
            })
        },
    ),
    word(
        "areas",
        "SELECTION [beside SELECTION] [into FILE.csv]",
        "a table of that of each of its residues",
        |rest| read_table(rest, |of| Ok(Table::Areas(bare(of)?))),
    ),
    word(
        "follow-gyration",
        "SELECTION [into FILE.csv]",
        "a table of how compact it is in every frame: its radius of gyration, by its atoms' masses",
        |rest| read_table(rest, |of| Ok(Table::Gyration(selection(of)?))),
    ),
    word(
        "follow-secondary",
        "SELECTION [into FILE.csv]",
        "a table of which of its amino acids are in a helix or a strand in every frame",
        |rest| read_table(rest, |of| Ok(Table::Folds(selection(of)?))),
    ),
    word(
        "modes",
        "SELECTION [into FILE.csv]",
        "a table of the motions it mostly makes through the run, and how much of all its motion each is",
        |rest| read_table(rest, |of| Ok(Table::Modes(selection(of)?))),
    ),
    word(
        "follow-modes",
        "SELECTION [into FILE.csv]",
        "a table of where each frame is along the first five of those",
        |rest| read_table(rest, |of| Ok(Table::ModesFollowed(selection(of)?))),
    ),
    word(
        "follow-clusters",
        "SELECTION [within N] [into FILE.csv]",
        "a table of the cluster each frame is in",
        |rest| read_table(rest, |of| Ok(Table::Clusters(grouping(of)?))),
    ),
    word(
        "backbone",
        "SELECTION [into FILE.csv]",
        "a table of how each amino acid's backbone is bent, and whether others are so",
        |rest| read_table(rest, |of| Ok(Table::Backbone(selection(of)?))),
    ),
    word(
        "side-chains",
        "SELECTION [into FILE.csv]",
        "a table of how each amino acid's side chain is bent, and whether others are so",
        |rest| read_table(rest, |of| Ok(Table::SideChains(selection(of)?))),
    ),
    word(
        "touching",
        "SELECTION [into FILE.csv]",
        "a table of the residues that touch those, and in which of two structures",
        |rest| read_table(rest, |of| Ok(Table::Touching(selection(of)?))),
    ),
    word(
        "pocket-list",
        "SELECTION [into FILE.csv]",
        "a table of the pockets between its atoms: how large, whether open, between which residues",
        |rest| read_table(rest, |of| Ok(Table::Pockets(selection(of)?))),
    ),
    word(
        "q-scores",
        "SELECTION [into FILE.csv]",
        "a table of how well each residue fits the density shown",
        |rest| read_table(rest, |of| Ok(Table::QScores(selection(of)?))),
    ),
    word(
        "displacements",
        "SELECTION [into FILE.csv]",
        "a table of how far each residue lies from its like in the first structure",
        |rest| read_table(rest, |of| Ok(Table::Displacements(selection(of)?))),
    ),
    word(
        "follow-area",
        "SELECTION [beside SELECTION] [into FILE.csv]",
        "a table of the area in every frame",
        |rest| read_table(rest, |of| Ok(Table::AreaFollowed(bare(of)?))),
    ),
    word(
        "rmsd",
        "SELECTION [into FILE.csv]",
        "a table of how far it is in every frame from the one laid over",
        |rest| read_table(rest, |of| Ok(Table::Rmsd(selection(of)?))),
    ),
    word(
        "rmsf",
        "SELECTION [into FILE.csv]",
        "a table of how much each of its residues moves",
        |rest| read_table(rest, |of| Ok(Table::Rmsf(selection(of)?))),
    ),
    word(
        "list",
        "",
        "says what there is: structures, parts, maps, measurements, views",
        |rest| alone(rest, Command::List),
    ),
    word("help", "[COMMAND]", "says what the commands are", |rest| {
        let word = (!rest.is_empty()).then(|| rest.to_string());
        Ok(Command::Help(word))
    }),
];

const OF_A_PART: &str = "a part is on, off, up, down, remove, or as something: as cartoon, chain";

/// What is wrong with a line of these words, which are no command.
pub(super) fn unknown(first: &str, rest: &str) -> String {
    // A word of the actions with something else after it.
    let of_word = |action: &Action| {
        let text = action.command();
        let (word, after) = text.split_once(' ')?;
        (word == first).then(|| after.to_string())
    };
    let others: Vec<String> = Action::every().iter().filter_map(of_word).collect();
    if !others.is_empty() {
        return format!("{first} {rest}: {first} is one of {}", others.join(", "));
    }
    let near = words().into_iter().find(|word| is_near(word, first));
    match near {
        Some(word) => format!("no command {first}: is it {word}?"),
        None => format!("no command {first}: help lists them"),
    }
}

/// The first word of every command, each once, in the order of the alphabet.
pub fn words() -> Vec<String> {
    let actions = Action::every().into_iter().map(|action| {
        let text = action.command();
        text.split(' ').next().unwrap_or_default().to_string()
    });
    let mut words: Vec<String> = WORDS.iter().map(|w| w.word.into()).collect();
    words.extend(actions);
    words.sort();
    words.dedup();
    words
}

/// Whether one letter more, less or other makes one word of the other, or two that trade places.
fn is_near(a: &str, b: &str) -> bool {
    let (a, b): (Vec<char>, Vec<char>) = (a.chars().collect(), b.chars().collect());
    let same = a.iter().zip(&b).take_while(|(a, b)| a == b).count();
    let (a, b) = (&a[same..], &b[same..]);
    let after = |of: &[char], k: usize| of.get(k..).unwrap_or_default().to_vec();
    let trade = a.len() > 1 && b.len() > 1 && a[0] == b[1] && a[1] == b[0];
    same + a.len().max(b.len()) > 2
        && (after(a, 1) == after(b, 1)
            || after(a, 1) == b
            || a == after(b, 1)
            || trade && after(a, 2) == after(b, 2))
}

/// What the commands are, a line for each; or of one `word`.
pub fn help(word: Option<&str>) -> Result<String, String> {
    let is_it = |of: &str| word.is_none_or(|word| word == of);
    let mut lines = Vec::new();
    for known in words().iter().filter(|known| is_it(known)) {
        for word in WORDS.iter().filter(|w| w.word == *known) {
            let takes = [word.word, word.takes].join(" ");
            lines.push(format!("{:<58}{}", takes.trim(), word.does));
        }
        let of = |action: &Action| action.command().split(' ').next() == Some(known);
        let actions: Vec<Action> = Action::every().into_iter().filter(of).collect();
        for action in actions {
            let key = action.key().map(|key| format!(" ({key})"));
            let does = action.label() + &key.unwrap_or_default();
            lines.push(format!("{:<58}{does}", action.command()));
        }
    }
    match lines.is_empty() {
        true => Err(unknown(word.unwrap_or_default(), "")),
        false => Ok(lines.join("\n")),
    }
}
