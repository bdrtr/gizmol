//! Commands: everything gizmol does, in words, one to a line. Scripts are made of them, and so is what
//! is typed in the window; what a key or a menu's item does is one too ([`Action::command`]).
//!
//! A command is the word of the command line's option with the same after it: `--draw "ligand as
//! licorice"` is `draw ligand as licorice`. A word with nothing after it does what its key does, which
//! depends on what there is (`light` steps to the next, `hide` hides what is selected); with something
//! after it, exactly that, whatever there was before.
//!
//! [`WORDS`] is the table of those with something after them. [`Command::read`] reads a line and
//! `Display` writes it, such that the one reads what the other wrote; [`View::run`] does it.
//!
//! [`View::run`]: crate::view::View::run

use std::fmt::{self, Display, Formatter};
use std::path::PathBuf;

use gizmol_core::colour::Colouring;
use gizmol_core::contacts::Which;
use gizmol_core::contour;
use gizmol_core::notes::{Measured, Naming};
use gizmol_core::paper::{Paper, SIDES};
use gizmol_core::scene::{Part, Role};
use gizmol_core::select::Selection;
use gizmol_core::site;
use gizmol_core::style::Style;

use crate::controls::Action;
use crate::fetch::Entry;
use crate::film::Of;
use crate::models::beside_of;
use crate::orbit::Orbit;
use crate::script;
use crate::session::seen_from;
use crate::tabling::{Bare, Table};

/// Something gizmol is told to do.
#[derive(Clone, Debug, PartialEq)]
pub enum Command {
    /// What a key or a menu's item does.
    Do(Action),
    /// Has what such a one turns on and off be on, or off.
    Turn(Action, bool),
    /// Opens files, or entries of an archive by their identifiers, in place of what is shown or
    /// `beside` it.
    Open { names: Vec<String>, beside: bool },
    /// Shows a structure no more, by its name among the others.
    Close(String),
    /// Calls a structure something else.
    Call(String, String),
    /// Writes what is shown into a session's file, or what makes it into a script's.
    Save(PathBuf),
    /// Does what the lines of a file say.
    Run(PathBuf),
    /// Shows an assembly, from 0, or the atoms as the file lists them; of one structure or of all.
    Assembly(Option<usize>, Option<String>),
    /// Lays every frame over the one shown by this, or leaves them as they move.
    Fit(Option<Selection>),
    /// Draws each frame as the mean of it and so many on either side.
    Smooth(usize),
    /// Plays a run at so many frames a second.
    Pace(f32),
    /// Selects this.
    Select(Selection),
    /// Draws some of it in a style, and a colouring or the one everything has.
    Draw(Selection, Style, Option<Colouring>),
    /// Does with some of it what a part of the scene does otherwise: hides it, narrows to it, names it,
    /// draws its contacts.
    Have(Selection, Role),
    /// Has no part of the scene do that.
    HaveNone(Kind),
    /// Draws everything in its usual style, and nothing else.
    Clear,
    /// Has all that is not of a molecule as it is when gizmol starts, and draws that as `Clear` does.
    Defaults,
    /// Changes a part of the scene, from 0 in the list's order.
    Part(usize, Change),
    /// Measures between atoms.
    Measure(Measured),
    /// Changes a measurement, from 0: only on, off and gone.
    Measurement(usize, Change),
    /// Draws a map at a level: the one so many from the first, or the one the keys are for.
    Level(Option<usize>, contour::Asked),
    /// Draws a map under its level's negative too, or not.
    BothSides(Option<usize>, bool),
    /// Has a map drawn near this alone, or wherever it is.
    Near(Option<usize>, Option<Selection>),
    /// Has a potential's colours go so far, or as far as is usual.
    Scale(Option<usize>, Option<f64>),
    /// Changes a map, from 0: only on, off and gone.
    Map(usize, Change),
    /// Gives pictures a size in print, or the window's.
    Size(Option<Paper>),
    /// Goes to a frame, from 0.
    Frame(usize),
    /// Puts the camera somewhere.
    Camera(Orbit, [f64; 3]),
    /// Turns it, in degrees, about the vertical and up.
    Orbit(f32, f32),
    /// Goes so many times as near.
    Zoom(f32),
    /// Turns it about this, near enough to hold it.
    Centre(Selection),
    /// Keeps the view under a name.
    Keep(String),
    /// Goes to a view kept.
    View(Name),
    /// Changes one.
    Kept(Name, Change),
    /// Shows the plots of how a run moves, of this.
    Plot(Selection),
    /// Draws what is shown into a picture's file, what is written on it so many times as large as is
    /// usual.
    Picture {
        out: PathBuf,
        size: Option<Size>,
        letters: Option<f32>,
        transparent: bool,
    },
    /// Draws a film into a file.
    Film {
        out: PathBuf,
        of: Option<Of>,
        seconds: Option<f32>,
        size: Option<Size>,
        letters: Option<f32>,
    },
    /// Makes a table, into a file or as the answer.
    Table(Table, Option<PathBuf>),
    /// Says how much of something water can touch.
    Area(Bare),
    /// Says what there is: the structures, what is drawn, the maps, the measurements, the views.
    List,
    /// Says what the commands are, or one of them.
    Help(Option<String>),
}

/// Which parts of the scene, by what they are for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// Those that hide.
    Hidden,
    /// The one narrowed to.
    Around,
    /// The names written.
    Named,
    /// The contacts drawn.
    Joined,
    /// The measurements, which are not parts but are let go like them.
    Measured,
}

/// What is done to a thing in a list.
#[derive(Clone, Debug, PartialEq)]
pub enum Change {
    /// It is there, or is not for now.
    On(bool),
    /// It trades places with the one before it.
    Up,
    /// Or with the one after it.
    Down,
    /// It is gone.
    Remove,
    /// It does something else.
    As(Role),
    /// The way to it takes so many seconds.
    Way(f32),
    /// It is looked at for so many.
    Stay(f32),
    /// It has another name.
    Called(String),
}

/// What something in a list is named by.
#[derive(Clone, Debug, PartialEq)]
pub enum Name {
    /// Its place, from 0.
    Number(usize),
    /// What it is called.
    Called(String),
}

/// A picture's size.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Size {
    /// In pixels.
    Pixels(u32, u32),
    /// In print.
    Print(Paper),
}

/// A command's word, for those that say something after it.
struct Word {
    word: &'static str,
    /// What comes after it, as the help writes it.
    takes: &'static str,
    /// What it does.
    does: &'static str,
    /// Reads what comes after it.
    read: fn(&str) -> Result<Command, String>,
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

/// The commands that say something after their word. Styles, colours, backgrounds and lights are not
/// among them: each of those is an [`Action`].
const WORDS: &[Word] = &[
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
        "on or off",
        "lays the other structures over the first",
        |rest| turn(Action::Superpose, rest),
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
        |rest| have(rest, Role::Joined(Which::All), Kind::Joined),
    ),
    word(
        "polar-contacts",
        "SELECTION",
        "draws its hydrogen bonds and salt bridges",
        |rest| Ok(Command::Have(selection(rest)?, Role::Joined(Which::Polar))),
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
        |rest| table(rest, |of| Ok(Table::Atoms(selection(of)?))),
    ),
    word(
        "follow",
        "ATOM to ATOM... [into FILE.csv]",
        "a table of the distance or angle between them in every frame",
        |rest| table(rest, |of| Ok(Table::Followed(Measured::read(of)?))),
    ),
    word(
        "area",
        "SELECTION [beside SELECTION]",
        "the area water can touch, as if there were nothing else but what is beside it",
        |rest| Ok(Command::Area(bare(rest)?)),
    ),
    word(
        "areas",
        "SELECTION [beside SELECTION] [into FILE.csv]",
        "a table of that of each of its residues",
        |rest| table(rest, |of| Ok(Table::Areas(bare(of)?))),
    ),
    word(
        "follow-area",
        "SELECTION [beside SELECTION] [into FILE.csv]",
        "a table of the area in every frame",
        |rest| table(rest, |of| Ok(Table::AreaFollowed(bare(of)?))),
    ),
    word(
        "rmsd",
        "SELECTION [into FILE.csv]",
        "a table of how far it is in every frame from the one laid over",
        |rest| table(rest, |of| Ok(Table::Rmsd(selection(of)?))),
    ),
    word(
        "rmsf",
        "SELECTION [into FILE.csv]",
        "a table of how much each of its residues moves",
        |rest| table(rest, |of| Ok(Table::Rmsf(selection(of)?))),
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

impl Command {
    /// Reads a line; none for one that is empty or a remark, which begins with `#`. An error says what
    /// is wrong with it.
    pub fn read(line: &str) -> Result<Option<Command>, String> {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            return Ok(None);
        }
        let (first, rest) = line.split_once(char::is_whitespace).unwrap_or((line, ""));
        let (first, rest) = (first.to_ascii_lowercase(), rest.trim());
        let first = match first.as_str() {
            "color" => "colour",
            "center" => "centre",
            first => first,
        };
        if let Some(action) = read_action(first, rest) {
            return Ok(Some(Command::Do(action)));
        }
        let word = WORDS.iter().find(|w| w.word == first);
        match word {
            Some(word) if rest.is_empty() && !word.takes.is_empty() && first != "help" => {
                Err(format!("{first} needs something after it: {}", word.takes))
            }
            // (an error that begins with what was wrong is not to say it twice)
            Some(word) => (word.read)(rest).map(Some).map_err(|e| match rest {
                "" => format!("{first}: {e}"),
                rest if e.starts_with(rest) => format!("{first} {e}"),
                rest => format!("{first} {rest}: {e}"),
            }),
            None => Err(unknown(first, rest)),
        }
    }
}

impl Command {
    /// It with its files named as seen from `folder`, the script's that has it: an entry of an archive by
    /// its identifier, unless there is a file of that name.
    pub fn in_folder(mut self, folder: &std::path::Path) -> Command {
        if let Command::Open { names, .. } = &mut self {
            for name in names {
                let path = folder.join(&name);
                if path.exists() || Entry::parse(name).is_none() {
                    *name = path.to_string_lossy().into();
                }
            }
        }
        // (`-` is standard input, and in no folder)
        if let Some(path) = self.path().filter(|path| path.as_os_str() != "-") {
            *path = folder.join(&path);
        }
        self
    }

    /// Whether it makes a file.
    pub fn writes_a_file(&self) -> bool {
        matches!(
            self,
            Command::Save(_)
                | Command::Picture { .. }
                | Command::Film { .. }
                | Command::Table(_, Some(_))
        )
    }

    /// The other way round: it as a script in `folder` has it, its files named by whole paths now.
    pub fn named_from(mut self, folder: &std::path::Path) -> Result<Command, String> {
        if let Command::Open { names, .. } = &mut self {
            for name in names {
                let path = std::path::Path::new(&name);
                *name = match crate::fetch::entry_at(path) {
                    Some(entry) => entry.id().to_ascii_lowercase(),
                    None => seen_from(path, folder)?,
                };
            }
        }
        if let Some(path) = self.path() {
            *path = seen_from(path, folder)?.into();
        }
        Ok(self)
    }

    /// The file it is for, if that is one of its own.
    fn path(&mut self) -> Option<&mut PathBuf> {
        match self {
            Command::Save(path) | Command::Run(path) => Some(path),
            Command::Picture { out, .. } | Command::Film { out, .. } => Some(out),
            Command::Table(_, out) => out.as_mut(),
            _ => None,
        }
    }
}

/// The action the words `first` and `rest` are, if they are one's.
fn read_action(first: &str, rest: &str) -> Option<Action> {
    let named = |name: &str| name.to_ascii_lowercase().replace('-', " ");
    let of = |action: &Action| {
        let text = action.command();
        let (word, after) = text.split_once(' ').unwrap_or((text.as_str(), ""));
        word == first && named(after) == named(rest)
    };
    // A style and a colouring by any of their names.
    match first {
        "style" => Style::named(rest).map(Action::Style),
        "colour" => Colouring::named(rest).map(Action::Colour),
        _ => None,
    }
    .or_else(|| Action::every().into_iter().find(of))
}

/// What is wrong with a line of these words, which are no command.
fn unknown(first: &str, rest: &str) -> String {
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

/// `text` cut at its blanks, but for those in quotation marks; a mark in those, or a `\`, has a `\`
/// before it.
fn split(text: &str) -> Result<Vec<String>, String> {
    let mut words = Vec::new();
    let mut word: Option<String> = None;
    let mut letters = text.chars();
    while let Some(c) = letters.next() {
        match c {
            '"' => {
                let word = word.get_or_insert_default();
                loop {
                    match letters.next().ok_or("a quotation mark is not closed")? {
                        '"' => break,
                        // (of a path on Windows it is a part)
                        '\\' if matches!(letters.as_str().chars().next(), Some('"' | '\\')) => {
                            word.extend(letters.next())
                        }
                        c => word.push(c),
                    }
                }
            }
            c if c.is_whitespace() => words.extend(word.take()),
            c => word.get_or_insert_default().push(c),
        }
    }
    words.extend(word);
    Ok(words)
}

fn some_words(text: &str) -> Result<Vec<String>, String> {
    let words = split(text)?;
    match words.is_empty() {
        true => Err("give a file, or an identifier such as 4hhb".into()),
        false => Ok(words),
    }
}

/// The one word `text` is: one with blanks in it has quotation marks round it.
fn one_word(text: &str) -> Result<String, String> {
    let mut words = split(text)?;
    match words.len() {
        1 => Ok(words.remove(0)),
        _ => Err("give one name, in quotation marks if it has blanks in it".into()),
    }
}

/// `text` as [`split`] reads it: in quotation marks where it needs them.
fn written(text: &str) -> String {
    let is_plain = |c: char| !c.is_whitespace() && c != '"';
    match !text.is_empty() && text.chars().all(is_plain) {
        true => text.into(),
        false => quoted(text),
    }
}

/// The same in quotation marks whether it needs them or not.
fn quoted(text: &str) -> String {
    format!("\"{}\"", text.replace('\\', "\\\\").replace('"', "\\\""))
}

fn selection(text: &str) -> Result<Selection, String> {
    Selection::parse(text).map_err(|e| e.to_string())
}

/// What an area is of, and what is beside it.
fn bare(text: &str) -> Result<Bare, String> {
    let (of, beside) = match text.rsplit_once(" beside ") {
        Some((of, beside)) => (of, Some(selection(beside)?)),
        None => (text, None),
    };
    Ok(Bare {
        of: selection(of)?,
        beside,
    })
}

/// The table `of` says it is of, and the file it goes into.
fn table(rest: &str, of: fn(&str) -> Result<Table, String>) -> Result<Command, String> {
    let (what, out) = match rest.rsplit_once(" into ") {
        Some((what, out)) => (what.trim(), Some(PathBuf::from(one_word(out)?))),
        None => (rest, None),
    };
    Ok(Command::Table(of(what)?, out))
}

fn alone(rest: &str, command: Command) -> Result<Command, String> {
    match rest {
        "" => Ok(command),
        _ => Err("nothing comes after it".into()),
    }
}

fn turn(action: Action, rest: &str) -> Result<Command, String> {
    match rest {
        "on" => Ok(Command::Turn(action, true)),
        "off" => Ok(Command::Turn(action, false)),
        _ => Err("give on or off".into()),
    }
}

/// A part for `role`, of what `rest` says; or of nothing, none of that `kind`.
fn have(rest: &str, role: Role, kind: Kind) -> Result<Command, String> {
    match rest {
        "nothing" => Ok(Command::HaveNone(kind)),
        rest => Ok(Command::Have(selection(rest)?, role)),
    }
}

/// A number in `range`.
fn number(text: &str, range: std::ops::RangeInclusive<f32>) -> Result<f32, String> {
    let number = text.parse().ok().filter(|n| range.contains(n));
    let (least, most) = (range.start(), range.end());
    number.ok_or_else(|| format!("{text}: give a number from {least} to {most}"))
}

fn over_zero(text: &str) -> Result<f64, String> {
    let number = text.parse::<f64>().ok();
    let number = number.filter(|v| v.is_finite() && *v > 0.0);
    number.ok_or_else(|| format!("{text}: give a number over 0"))
}

/// A number counted from 1, from 0.
fn from_one(text: &str) -> Result<usize, String> {
    let number = text.parse::<usize>().ok();
    let number = number.and_then(|number| number.checked_sub(1));
    number.ok_or_else(|| format!("{text}: give a number, from 1"))
}

/// `2 off`: the number, from 0, and what is done to the thing that has it.
fn numbered(rest: &str) -> Result<(usize, Change), String> {
    let (number, change) = rest.split_once(char::is_whitespace).unwrap_or((rest, ""));
    Ok((from_one(number)?, read_change(change.trim())?))
}

fn read_change(text: &str) -> Result<Change, String> {
    let (first, rest) = text.split_once(char::is_whitespace).unwrap_or((text, ""));
    let rest = rest.trim();
    let seconds = |rest: &str| number(rest, 0.0..=3600.0);
    match (first, rest) {
        ("on", "") => Ok(Change::On(true)),
        ("off", "") => Ok(Change::On(false)),
        ("up", "") => Ok(Change::Up),
        ("down", "") => Ok(Change::Down),
        ("remove", "") => Ok(Change::Remove),
        ("as", role) => Ok(Change::As(Role::read(role)?)),
        ("way", rest) => Ok(Change::Way(seconds(rest)?)),
        ("stay", rest) => Ok(Change::Stay(seconds(rest)?)),
        ("called", rest) => Ok(Change::Called(one_word(rest)?)),
        _ => Err("say what is done to it: on, off, up, down or remove".into()),
    }
}

/// `change`, if it is one for what has no place to change nor a name.
fn only_there(change: Change) -> Result<Change, String> {
    match change {
        Change::On(_) | Change::Remove => Ok(change),
        _ => Err("it can be on, off or removed".into()),
    }
}

/// `of 2: REST`: which map, from 0, and the rest; or the map the keys are for, and all of it.
fn of_map(text: &str) -> Result<(Option<usize>, &str), String> {
    let of = text.strip_prefix("of ").and_then(|t| t.split_once(':'));
    match of {
        Some((number, rest)) => Ok((Some(from_one(number.trim())?), rest.trim())),
        None => Ok((None, text)),
    }
}

fn read_assembly(rest: &str) -> Result<Command, String> {
    let (which, of) = match rest.split_once(" of ") {
        Some((which, of)) => (which.trim(), Some(one_word(of)?)),
        None => (rest, None),
    };
    let which = match which {
        "none" => None,
        number => Some(from_one(number).map_err(|e| e + ", or none")?),
    };
    Ok(Command::Assembly(which, of))
}

fn read_draw(rest: &str) -> Result<Command, String> {
    let part = Part::read(rest, Colouring::default())?;
    let said = rest.rsplit_once(" as ").map_or("", |(_, look)| look);
    let (style, colouring) = part.look().expect("what is drawn");
    let colouring = said.contains(',').then_some(colouring);
    Ok(Command::Draw(part.of, style, colouring))
}

fn read_camera(rest: &str) -> Result<Command, String> {
    let words: Vec<&str> = rest.split_whitespace().collect();
    let wrong = || "give turned YAW PITCH distance D centre X Y Z, as a session has them";
    let ["turned", yaw, pitch, "distance", distance, "centre", x, y, z] = words[..] else {
        return Err(wrong().into());
    };
    let near = |text: &str| text.parse::<f32>().ok().filter(|v| v.is_finite());
    let place = |text: &str| text.parse::<f64>().ok().filter(|v| v.is_finite());
    let orbit = near(yaw)
        .zip(near(pitch))
        .zip(near(distance).filter(|d| *d > 0.0));
    let centre = place(x).zip(place(y)).zip(place(z));
    let (((yaw, pitch), distance), ((x, y), z)) = orbit.zip(centre).ok_or_else(wrong)?;
    let orbit = Orbit {
        yaw,
        pitch,
        distance,
    };
    Ok(Command::Camera(orbit, [x, y, z]))
}

/// Its name, or its number, and what follows it.
fn read_view(rest: &str) -> Result<Command, String> {
    let words = split(rest)?;
    let [name, change @ ..] = &words[..] else {
        return Err("give its name or its number".into());
    };
    let is_quoted = rest.starts_with('"');
    let name = match from_one(name) {
        Ok(k) if !is_quoted => Name::Number(k),
        _ => Name::Called(name.clone()),
    };
    if change.is_empty() {
        return Ok(Command::View(name));
    }
    let change = change.iter().map(|word| written(word));
    let change = read_change(&change.collect::<Vec<_>>().join(" "))?;
    match change {
        Change::On(_) | Change::As(_) => {
            Err("a view is changed with way, stay, called, up, down or remove".into())
        }
        change => Ok(Command::Kept(name, change)),
    }
}

/// A picture's size: pixels, or in print where it says a unit.
pub fn read_size(text: &str) -> Result<Size, String> {
    if text.contains(|c: char| c.is_alphabetic() && !c.eq_ignore_ascii_case(&'x')) {
        return Ok(Size::Print(Paper::read(text)?));
    }
    let (least, most) = SIDES;
    let bad =
        || format!("{text}: give WIDTHxHEIGHT, each {least} to {most}, as 1600x1000; or 85x60mm");
    let (w, h) = text.split_once(['x', 'X']).ok_or_else(bad)?;
    let side = |s: &str| s.parse().ok().filter(|v| (least..=most).contains(v));
    Ok(Size::Pixels(
        side(w).ok_or_else(bad)?,
        side(h).ok_or_else(bad)?,
    ))
}

/// What a file that is drawn into is called, with its `kind`'s ending; and the words after it.
fn drawn_into(rest: &str, kind: &str) -> Result<(PathBuf, Vec<String>), String> {
    let mut words = some_words(rest)?;
    let out = PathBuf::from(words.remove(0));
    let is_one = |e: &std::ffi::OsStr| e.eq_ignore_ascii_case(kind);
    match out.extension().is_some_and(is_one) {
        true => Ok((out, words)),
        false => Err(format!("{}: name it .{kind}", out.display())),
    }
}

fn read_picture(rest: &str) -> Result<Command, String> {
    let (out, mut words) = drawn_into(rest, "png")?;
    let transparent = words.last().is_some_and(|word| word == "transparent");
    words.truncate(words.len() - usize::from(transparent));
    let (size, letters) = read_sized(&words)?;
    Ok(Command::Picture {
        out,
        size,
        letters,
        transparent,
    })
}

/// A size, and after it how large the letters are: either may be left out.
fn read_sized(words: &[String]) -> Result<(Option<Size>, Option<f32>), String> {
    let (size, letters) = match words {
        [size @ .., word, times] if word == "letters" => (size, Some(number(times, 0.1..=10.0)?)),
        size => (size, None),
    };
    let size = (!size.is_empty()).then(|| read_size(&size.join(" ")));
    Ok((size.transpose()?, letters))
}

fn read_film(rest: &str) -> Result<Command, String> {
    let (out, words) = drawn_into(rest, "mp4")?;
    let mut words = words.as_slice();
    let named = |word: &String| Of::ALL.into_iter().find(|of| of.name() == word);
    let of = words.first().and_then(named);
    words = &words[usize::from(of.is_some())..];
    let mut seconds = None;
    if let [number_of, unit, rest @ ..] = words {
        if unit == "s" {
            seconds = Some(number(number_of, 0.1..=3600.0)?);
            words = rest;
        }
    }
    let (size, letters) = read_sized(words)?;
    Ok(Command::Film {
        out,
        of,
        seconds,
        size,
        letters,
    })
}

impl Display for Command {
    fn fmt(&self, f: &mut Formatter) -> fmt::Result {
        let on = |on: &bool| if *on { "on" } else { "off" };
        match self {
            Command::Do(action) => f.write_str(&action.command()),
            Command::Turn(Action::Conformations, every) => {
                let which = if *every { "all" } else { "first" };
                write!(f, "conformations {which}")
            }
            Command::Turn(action, is_on) => write!(f, "{} {}", action.command(), on(is_on)),
            Command::Open { names, beside } => {
                f.write_str(if *beside { "add" } else { "open" })?;
                names
                    .iter()
                    .try_for_each(|name| write!(f, " {}", written(name)))
            }
            Command::Close(name) => write!(f, "close {}", written(name)),
            Command::Call(name, new) => write!(f, "call {} {}", written(name), written(new)),
            Command::Save(path) => write!(f, "save {}", Path(path)),
            Command::Run(path) => write!(f, "run {}", Path(path)),
            Command::Assembly(which, of) => {
                match which {
                    Some(k) => write!(f, "assembly {}", k + 1)?,
                    None => f.write_str("assembly none")?,
                }
                of.iter()
                    .try_for_each(|of| write!(f, " of {}", written(of)))
            }
            Command::Fit(None) => f.write_str("fit off"),
            Command::Fit(Some(by)) => write!(f, "fit {}", by.text()),
            Command::Smooth(0) => f.write_str("smooth off"),
            Command::Smooth(beside) => write!(f, "smooth {}", 2 * beside + 1),
            Command::Pace(speed) => write!(f, "pace {speed}"),
            Command::Select(of) => write!(f, "select {}", of.text()),
            Command::Draw(of, style, colouring) => {
                write!(f, "draw {} as {}", of.text(), style.name())?;
                colouring
                    .iter()
                    .try_for_each(|c| write!(f, ", {}", c.name()))
            }
            Command::Have(of, Role::Site) => match reached_from(of) {
                Some(from) => write!(f, "around {from}"),
                None => write!(f, "site {}", of.text()),
            },
            Command::Have(of, role) => write!(f, "{} {}", word_of(*role), of.text()),
            Command::HaveNone(kind) => {
                let word = match kind {
                    Kind::Hidden => "hide",
                    Kind::Around => "around",
                    Kind::Named => "label",
                    Kind::Joined => "contacts",
                    Kind::Measured => "measure",
                };
                write!(f, "{word} nothing")
            }
            Command::Defaults => write!(f, "defaults"),
            Command::Clear => f.write_str("clear"),
            Command::Part(k, change) => write!(f, "part {} {change}", k + 1),
            Command::Measure(measured) => write!(f, "measure {}", Between(measured)),
            Command::Measurement(k, change) => write!(f, "measurement {} {change}", k + 1),
            Command::Level(map, asked) => write!(f, "level {}{asked}", OfMap(map)),
            Command::BothSides(map, both) => write!(f, "both-sides {}{}", OfMap(map), on(both)),
            Command::Near(map, Some(of)) => write!(f, "near {}{}", OfMap(map), of.text()),
            Command::Near(map, None) => write!(f, "near {}nothing", OfMap(map)),
            Command::Scale(map, Some(scale)) => write!(f, "scale {}{scale}", OfMap(map)),
            Command::Scale(map, None) => write!(f, "scale {}usual", OfMap(map)),
            Command::Map(k, change) => write!(f, "map {} {change}", k + 1),
            Command::Size(None) => f.write_str("size off"),
            Command::Size(Some(paper)) => write!(f, "size {paper}"),
            Command::Frame(k) => write!(f, "frame {}", k + 1),
            Command::Camera(orbit, [x, y, z]) => {
                let Orbit {
                    yaw,
                    pitch,
                    distance,
                } = orbit;
                write!(
                    f,
                    "camera turned {yaw:?} {pitch:?} distance {distance:?} centre {x:?} {y:?} {z:?}"
                )
            }
            Command::Orbit(about, 0.0) => write!(f, "turn {about}"),
            Command::Orbit(about, up) => write!(f, "turn {about} {up}"),
            Command::Zoom(times) => write!(f, "zoom {times}"),
            Command::Centre(of) => write!(f, "centre {}", of.text()),
            Command::Keep(name) => write!(f, "keep {}", quoted(name)),
            Command::View(name) => write!(f, "view {name}"),
            Command::Kept(name, change) => write!(f, "view {name} {change}"),
            Command::Plot(of) => write!(f, "plot {}", of.text()),
            Command::Picture {
                out,
                size,
                letters,
                transparent,
            } => {
                write!(f, "picture {}", Path(out))?;
                size.iter().try_for_each(|size| write!(f, " {size}"))?;
                letters.iter().try_for_each(|t| write!(f, " letters {t}"))?;
                f.write_str(if *transparent { " transparent" } else { "" })
            }
            Command::Film {
                out,
                of,
                seconds,
                size,
                letters,
            } => {
                write!(f, "film {}", Path(out))?;
                of.iter().try_for_each(|of| write!(f, " {}", of.name()))?;
                seconds.iter().try_for_each(|s| write!(f, " {s} s"))?;
                size.iter().try_for_each(|size| write!(f, " {size}"))?;
                letters.iter().try_for_each(|t| write!(f, " letters {t}"))
            }
            Command::Table(table, out) => {
                match table {
                    Table::Rmsd(of) => write!(f, "rmsd {}", of.text()),
                    Table::Rmsf(of) => write!(f, "rmsf {}", of.text()),
                    Table::Atoms(of) => write!(f, "atoms {}", of.text()),
                    Table::Followed(of) => write!(f, "follow {}", Between(of)),
                    Table::Areas(of) => write!(f, "areas {of}"),
                    Table::AreaFollowed(of) => write!(f, "follow-area {of}"),
                }?;
                out.iter()
                    .try_for_each(|out| write!(f, " into {}", Path(out)))
            }
            Command::Area(of) => write!(f, "area {of}"),
            Command::List => f.write_str("list"),
            Command::Help(None) => f.write_str("help"),
            Command::Help(Some(word)) => write!(f, "help {word}"),
        }
    }
}

impl Display for Bare {
    fn fmt(&self, f: &mut Formatter) -> fmt::Result {
        f.write_str(self.of.text())?;
        let mut beside = self.beside.iter();
        beside.try_for_each(|beside| write!(f, " beside {}", beside.text()))
    }
}

/// What `of` is the residues around, if it is that as `around` finds it.
fn reached_from(of: &Selection) -> Option<&str> {
    let (_, from) = of.text().split_once('(')?;
    let from = from.strip_suffix(')')?;
    let is_it = |from: Selection| site::around(&from) == *of;
    Selection::parse(from).is_ok_and(is_it).then_some(from)
}

/// The word that has a part for `role`.
fn word_of(role: Role) -> &'static str {
    match role {
        Role::Drawn(..) => "draw",
        Role::Hidden => "hide",
        Role::Site => "site",
        Role::Named(Naming::Residues) => "label",
        Role::Named(Naming::Atoms) => "label-atoms",
        Role::Joined(Which::All) => "contacts",
        Role::Joined(Which::Polar) => "polar-contacts",
    }
}

/// A path as [`split`] reads it.
struct Path<'a>(&'a std::path::Path);

impl Display for Path<'_> {
    fn fmt(&self, f: &mut Formatter) -> fmt::Result {
        f.write_str(&written(&self.0.to_string_lossy()))
    }
}

/// The atoms of a measurement, as [`Measured::read`] reads them.
struct Between<'a>(&'a Measured);

impl Display for Between<'_> {
    fn fmt(&self, f: &mut Formatter) -> fmt::Result {
        let between = self.0.between.iter().map(Selection::text);
        f.write_str(&between.collect::<Vec<_>>().join(" to "))
    }
}

/// Which map, as [`of_map`] reads it.
struct OfMap<'a>(&'a Option<usize>);

impl Display for OfMap<'_> {
    fn fmt(&self, f: &mut Formatter) -> fmt::Result {
        self.0.iter().try_for_each(|k| write!(f, "of {}: ", k + 1))
    }
}

impl Display for Change {
    fn fmt(&self, f: &mut Formatter) -> fmt::Result {
        match self {
            Change::On(true) => f.write_str("on"),
            Change::On(false) => f.write_str("off"),
            Change::Up => f.write_str("up"),
            Change::Down => f.write_str("down"),
            Change::Remove => f.write_str("remove"),
            Change::As(role) => write!(f, "as {}", role.text()),
            Change::Way(seconds) => write!(f, "way {seconds}"),
            Change::Stay(seconds) => write!(f, "stay {seconds}"),
            Change::Called(name) => write!(f, "called {}", written(name)),
        }
    }
}

impl Display for Name {
    fn fmt(&self, f: &mut Formatter) -> fmt::Result {
        match self {
            Name::Number(k) => write!(f, "{}", k + 1),
            Name::Called(name) => f.write_str(&quoted(name)),
        }
    }
}

impl Display for Size {
    fn fmt(&self, f: &mut Formatter) -> fmt::Result {
        match self {
            Size::Pixels(wide, high) => write!(f, "{wide}x{high}"),
            Size::Print(paper) => write!(f, "{paper}"),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read(line: &str) -> Command {
        let read = Command::read(line).unwrap_or_else(|why| panic!("{line}: {why}"));
        read.unwrap_or_else(|| panic!("{line}: is no command"))
    }

    fn wrong(line: &str) -> String {
        let Err(why) = Command::read(line) else {
            panic!("{line}: is read");
        };
        why
    }

    #[test]
    fn what_every_key_and_menu_does_has_a_command_of_its_own() {
        for action in Action::every() {
            assert_eq!(read(&action.command()), Command::Do(action));
        }
        // (a style by its other names too)
        assert_eq!(read("style Surface"), read("style surface"));
        assert_eq!(read("color Chain"), read("colour chain"));
    }

    #[test]
    fn a_command_written_is_read_as_it_was() {
        // Each as it is written, so that this is what a script saved has.
        for line in [
            "open 4hhb \"my run.gro\" C:\\runs\\md.xtc",
            "add 1abc",
            "close 4hhb-2",
            "call 4hhb \"the old one\"",
            "save \"two words.gizmol\"",
            "run \"a \\\"b\\\" \\\\ c.gzs\"",
            "assembly 2",
            "assembly none of 4hhb",
            "conformations all",
            "conformations first",
            "superpose on",
            "box off",
            "whole on",
            "fit protein and name CA",
            "fit off",
            "smooth 5",
            "smooth off",
            "pace 12.5",
            "select chain A and 10-20",
            "draw ligand as licorice",
            "draw chain A as surface, B factor",
            "hide water",
            "hide nothing",
            "around nothing",
            "site ligand",
            "around ligand and chain A",
            "label chain A and 87",
            "label nothing",
            "label-atoms ligand",
            "contacts ligand",
            "contacts nothing",
            "polar-contacts ligand",
            "part 2 off",
            "part 1 up",
            "part 3 as hidden",
            "part 3 as cartoon, chain",
            "part 3 remove",
            "clear",
            "measure chain A and 87 and name NE2 to ligand and name FE",
            "measure nothing",
            "measurement 1 off",
            "level ±0.02",
            "level of 2: 1.5 as surface around ligand",
            "both-sides on",
            "both-sides of 2: off",
            "near ligand",
            "near of 1: nothing",
            "scale 5",
            "scale of 2: 0.5",
            "map 1 remove",
            "outlines on",
            "depth-cue off",
            "key on",
            "size 85 x 60 mm, 600 dpi",
            "size off",
            "frame 12",
            "camera turned 0.6 0.35 distance 40.5 centre 1.0 -2.5 1e-7",
            "turn 90",
            "turn -45.5 10",
            "zoom 2",
            "centre ligand",
            "keep \"the \\\"front\\\"\"",
            "view 2",
            "view \"2\"",
            "view \"next\"",
            "view 1 way 2.5",
            "view \"the front\" stay 0",
            "view 1 called \"the back\"",
            "view 1 down",
            "plot protein and name CA",
            "picture out.png",
            "picture \"my figure.png\" 800x600 transparent",
            "picture out.png 800x600 letters 1.5 transparent",
            "picture out.png letters 0.75",
            "film out.mp4 turn 8 s 1280x720 letters 2",
            "picture out.png 85 x 60 mm, 300 dpi",
            "film out.mp4",
            "film out.mp4 turn 8 s 1280x720",
            "film out.mp4 2.5 s",
            "atoms ligand",
            "atoms ligand into \"the atoms.csv\"",
            "follow #12 to #40 into d.csv",
            "area protein",
            "area chain A beside chain A or chain B",
            "areas 12-40 beside protein into \"the areas.csv\"",
            "follow-area ligand beside all",
            "follow-area protein into area.csv",
            "rmsd protein",
            "rmsf chain A into rmsf.csv",
            "list",
            "help",
            "help draw",
        ] {
            let command = read(line);
            assert_eq!(read(&command.to_string()), command, "{line}");
            // (a paper writes its own size in its own way)
            if !line.contains(" mm") {
                assert_eq!(command.to_string(), line);
            }
        }
    }

    #[test]
    fn files_are_named_from_the_folder_of_their_script() {
        let folder = std::env::temp_dir().join("figures");
        let whole = folder.join("run").join("a b.gro");
        let names = |command: &Command| match command {
            Command::Open { names, .. } => names.iter().map(PathBuf::from).collect(),
            Command::Picture { out, .. } => vec![out.clone()],
            _ => Vec::new(),
        };
        // (an identifier is no file there, and stays one)
        let opened = read("open \"run/a b.gro\" 4hhb").in_folder(&folder);
        assert_eq!(names(&opened), [whole.clone(), "4hhb".into()]);
        let picture = read("picture \"run/a b.png\"").in_folder(&folder);
        assert_eq!(names(&picture), [whole.with_extension("png")]);
        assert_eq!(read("run -").in_folder(&folder), read("run -"));
        // The other way round, what was opened being whole paths; one elsewhere stays as it is.
        let back = |command: Command, folder: &std::path::Path| {
            let named = command.named_from(folder);
            named.expect("names of letters").to_string()
        };
        assert_eq!(back(picture, &folder), "picture \"run/a b.png\"");
        let entry = crate::fetch::path_of(&Entry::parse("4hhb").expect("an identifier"));
        let paths = [whole.clone(), entry].map(|path| path.to_string_lossy().into());
        let opened = Command::Open {
            names: paths.into(),
            beside: false,
        };
        assert_eq!(back(opened, &folder), "open \"run/a b.gro\" 4hhb");
        let far = back(Command::Save(whole.clone()), &folder.join("another"));
        assert_eq!(read(&far), Command::Save(whole));
    }

    #[test]
    fn around_is_the_residues_near_it() {
        let Command::Have(of, Role::Site) = read("around ligand") else {
            panic!("a site");
        };
        assert_eq!(of, gizmol_core::site::around(&selection("ligand").unwrap()));
        let same = read(&Command::Have(of.clone(), Role::Site).to_string());
        assert_eq!(same, Command::Have(of, Role::Site));
    }

    #[test]
    fn blanks_remarks_and_the_case_of_a_word_are_nothing() {
        assert_eq!(Command::read(""), Ok(None));
        assert_eq!(Command::read("   # the front"), Ok(None));
        assert_eq!(
            read("  Draw   ligand as licorice "),
            read("draw ligand as licorice")
        );
    }

    #[test]
    fn a_wrong_line_is_told_what_is_wrong() {
        for (line, told) in [
            ("drwa ligand as licorice", "is it draw?"),
            ("flurb", "help lists them"),
            ("style blob", "cartoon"),
            ("draw ligand", "draw ligand: "),
            ("select ligand and", "select ligand and: "),
            ("outlines maybe", "give on or off"),
            ("frame 0", "from 1"),
            ("pace 0", "from 1 to"),
            ("frame", "frame needs"),
            ("picture out.jpg", "name it .png"),
            ("film out.mp4 turn 8 s 1", "WIDTHxHEIGHT"),
            ("view 2 sideways", "say what is done to it"),
            ("part 1 called \"x\"", "a part is on"),
            ("map 1 up", "on, off or removed"),
            ("open \"a b", "not closed"),
            ("save a b", "quotation marks"),
            ("clear all", "nothing comes after it"),
            ("smooth 4", "3, 5, 7"),
        ] {
            let why = wrong(line);
            assert!(why.contains(told), "{line}: {why}");
        }
    }

    #[test]
    fn the_guide_has_every_word() {
        let guide = include_str!("../../docs/GUIDE.md");
        let scripts = guide
            .split("\n## ")
            .find(|part| part.starts_with("Scripts"));
        let scripts = scripts.expect("a part on scripts");
        for word in words() {
            let is_there = |mark: &str| scripts.contains(&format!("`{word}{mark}"));
            assert!(is_there(" ") || is_there("`"), "{word}");
        }
    }

    #[test]
    fn the_help_has_every_word_and_names_one_close_to_a_wrong_one() {
        let all = help(None).unwrap();
        for word in words() {
            assert!(all.lines().any(|line| line.starts_with(&word)), "{word}");
            assert!(help(Some(&word)).is_ok(), "{word}");
        }
        assert!(help(Some("hlep")).unwrap_err().contains("is it help?"));
    }
}
