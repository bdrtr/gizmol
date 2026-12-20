//! Commands: everything gizmol does, in words, one to a line. Scripts are made of them, and so is what
//! is typed in the window; what a key or a menu's item does is one too ([`Action::command`]).
//!
//! A command is the word of the command line's option with the same after it: `--draw "ligand as
//! licorice"` is `draw ligand as licorice`. A word with nothing after it does what its key does, which
//! depends on what there is (`light` steps to the next, `hide` hides what is selected); with something
//! after it, exactly that, whatever there was before.
//!
//! [`WORDS`] is the table of those with something after them ([`table`]). [`Command::read`] reads a
//! line, what is after its word read in [`reading`], and `Display` writes it ([`writing`]), such
//! that the one reads what the other wrote; [`View::run`] does it.
//!
//! [`View::run`]: crate::view::View::run

use std::fmt::{self, Display, Formatter};
use std::path::PathBuf;

use gizmol_core::colour::Colouring;
use gizmol_core::contacts::Which;
use gizmol_core::contour;
use gizmol_core::crystal::Around;
use gizmol_core::density::{self, Counts};
use gizmol_core::ensemble::Ensemble;
use gizmol_core::morph;
use gizmol_core::notes::{Measured, Naming};
use gizmol_core::paper::{Paper, SIDES};
use gizmol_core::scene::{Part, Role};
use gizmol_core::select::Selection;
use gizmol_core::site;
use gizmol_core::style::Style;
use gizmol_core::superpose::By;
use gizmol_core::values::Given;

use crate::controls::Action;
use crate::fetch::Entry;
use crate::film::Of;
use crate::models::beside_of;
use crate::orbit::Orbit;
use crate::script;
use crate::session::seen_from;
use crate::tabling::{Bare, Grouping, Table};

mod reading;
mod table;
mod writing;

pub use reading::{grouping, read_size, read_values, swayed};
use reading::{read_action, without_remark};
pub use table::help;
use table::{unknown, WORDS};

/// What is asked of a validation report.
#[derive(Clone, Debug, PartialEq)]
pub enum Report {
    /// That the residues be coloured by this of its numbers.
    By(String),
    /// That it be read from this file, one's own.
    In(PathBuf),
}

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
    /// Shows what crystals' symmetry puts beside the structures, or nothing of it.
    Neighbours(Option<Around>),
    /// Lays the other structures over the first by this, or leaves them where their files have them.
    Superpose(Option<By>),
    /// Gives the residues the values of a table and colours by them, or takes them away.
    Values(Option<Given>),
    /// Lays every frame over the one shown by this, or leaves them as they move.
    Fit(Option<Selection>),
    /// Draws these frames of every run at once, or one at a time.
    Ensemble(Option<Ensemble>),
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
    /// Shows the predicted aligned error in a file, or of a protein of AlphaFold's database; or no more.
    Trust(Option<PathBuf>),
    /// Shows the plots of how a run moves, of this.
    Plot(Selection),
    /// Shows the clusters of the run; or no more.
    Clusters(Option<Grouping>),
    /// Shows the helices and strands of the run, of the amino acids of something; or no more.
    Secondary(Option<Selection>),
    /// Shows the motions the run mostly makes, by something, and one of them, from 0, as arrows if it is
    /// said; or no more.
    Pca(Option<(Selection, Option<usize>)>),
    /// Writes the frames of the run that lie along one of those motions, from 0, by something, into a file,
    /// in so many steps from one end to the other.
    Mode(usize, Selection, PathBuf, usize),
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
    /// Writes the atoms of something, where they are shown, into a file other programs read.
    Write(Selection, PathBuf),
    /// Writes what is drawn into a file, as a 3D model.
    Model(PathBuf),
    /// Writes the way from each structure to the next into a file, with so many steps between two.
    Morph(PathBuf, usize),
    /// Writes where the atoms of something are through the run into a file, as a map in cells so wide, Å.
    Density(Selection, PathBuf, f64),
    /// Writes where the pockets between the atoms of something are through the run, likewise.
    PocketDensity(Selection, PathBuf, f64),
    /// Says how much of something water can touch.
    Area(Bare),
    /// Says how large the interface of something with something else is, and selects its residues.
    Interface(Selection, Selection),
    /// Colours the residues by a number of the wwPDB's validation report, or reads the report from a file.
    Validation(Report),
    /// Says how the molecule vibrates, as its file has it.
    Vibrations,
    /// Draws one of its vibrations as arrows, from 1; or writes it as a run into a file and shows that.
    Vibration(usize, Option<PathBuf>),
    /// Writes the crystal's cell so many times along each edge into a POSCAR, and shows that.
    Cells([u32; 3], PathBuf),
    /// Reads the domains of an entry from a file of PDBe's JSON.
    Domains(PathBuf),
    /// Reads what UniProt says of a protein from a file of its JSON.
    Known(PathBuf),
    /// Says which proteins of UniProt's the chains of something are, and which of their amino acids it has.
    Proteins(Selection),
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
    /// The pockets drawn.
    Pockets,
    /// The base pairs drawn.
    Paired,
    /// The polyhedra drawn.
    Polyhedra,
    /// The vibration drawn.
    Vibration,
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

impl Command {
    /// Reads a line; none for one that is empty or a remark. An error says what is wrong with it.
    pub fn read(line: &str) -> Result<Option<Command>, String> {
        let line = without_remark(line.trim());
        if line.is_empty() {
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
                if crate::host::is_there(&path) || Entry::parse(name).is_none() {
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
                | Command::Write(..)
                | Command::Model(_)
                | Command::Morph(..)
                | Command::Density(..)
                | Command::PocketDensity(..)
                | Command::Mode(..)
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
            Command::Save(path)
            | Command::Run(path)
            | Command::Write(_, path)
            | Command::Model(path)
            | Command::Morph(path, _)
            | Command::Density(_, path, _)
            | Command::PocketDensity(_, path, _)
            | Command::Mode(_, _, path, _) => Some(path),
            Command::Picture { out, .. } | Command::Film { out, .. } => Some(out),
            Command::Table(_, out) => out.as_mut(),
            Command::Trust(path) => path.as_mut(),
            Command::Known(path) | Command::Domains(path) | Command::Cells(_, path) => Some(path),
            Command::Vibration(_, out) => out.as_mut(),
            Command::Validation(Report::In(path)) => Some(path),
            Command::Values(from) => from.as_mut().map(|from| &mut from.file),
            _ => None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::reading::selection;
    use super::table::words;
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
        // A colour's number is no remark, and its name is written where it has one.
        let own = |line: &str| read(line).to_string();
        assert_eq!(own("colour #FFA500 # the front"), "colour orange");
        assert_eq!(
            own("draw ligand as licorice, #12ab0f"),
            "draw ligand as licorice, #12ab0f"
        );
    }

    #[test]
    fn a_command_written_is_read_as_it_was() {
        let kept = include_str!("../formats/1/commands.gzs");
        for word in words() {
            let has_it = |line: &str| line.split(' ').next() == Some(&word);
            assert!(kept.lines().any(has_it), "{word} is not in formats/1");
        }
        // Each as it is written, so that this is what a script saved has.
        for line in kept.lines().skip(1) {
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
        let table = |name: &str| read(&format!("values {name} from 1 to 9"));
        let table_there = super::writing::written(&whole.with_extension("csv").to_string_lossy());
        assert_eq!(
            table("\"run/a b.csv\"").in_folder(&folder),
            table(&table_there)
        );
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
            ("colour blob", "colour blob: no colouring `blob`: standard"),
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
            ("write ligand", "into FILE.pdb or .cif"),
            ("write ligand into it.xyz", "it.xyz: give a .pdb or a .cif"),
            ("density water", "into FILE.dx"),
            ("density water into it.cube", "it.cube: give a .dx"),
            (
                "density water into it.dx with cells of 0",
                "from 0.1 to 10 Å",
            ),
            ("density water into it.dx in 2", "with cells of 0.5"),
            ("pocket-density protein", "into FILE.dx"),
            ("mode 0 of protein into m.pdb", "from 1"),
            ("interface chain A", "say both: chain A with chain B"),
            ("mode 1 protein into m.pdb", "mode 1 of SELECTION"),
            ("mode 1 of protein into m.xyz", "give a .pdb or a .cif"),
            ("clear all", "nothing comes after it"),
            ("smooth 4", "3, 5, 7"),
            (
                "camera turned 0 0 distance NaN centre 0 0 0",
                "distance NaN: give a number over 0",
            ),
            (
                "camera turned 0 0 distance 10 centre inf 0 0",
                "centre inf 0.0 0.0: give three numbers",
            ),
        ] {
            let why = wrong(line);
            assert!(why.contains(told), "{line}: {why}");
        }
    }

    #[test]
    fn a_remark_may_stand_behind_a_command() {
        let same = |line: &str, without: &str| assert_eq!(read(line), read(without), "{line}");
        same("area protein   # 11794.9 Å²", "area protein");
        same("measure #1 to #2 # a bond", "measure #1 to #2");
        same("style cartoon #", "style cartoon");
        for line in ["# area protein", "#area protein", "  #"] {
            assert_eq!(Command::read(line), Ok(None), "{line}");
        }
        // No remarks: an atom, and a name.
        assert_eq!(read("select #12").to_string(), "select #12");
        let called = Command::Call("a # b".into(), "#".into());
        assert_eq!(called.to_string(), r##"call "a # b" "#""##);
        assert_eq!(read(&called.to_string()), called);
    }

    #[test]
    fn the_scripts_in_the_documents_can_be_read() {
        // (git may write them with Windows's ends of lines there)
        let documents = [
            include_str!("../../docs/FIRST-STEPS.md"),
            include_str!("../../docs/GUIDE.md"),
        ]
        .map(|text| text.replace('\r', ""));
        let blocks = documents
            .iter()
            .flat_map(|text| text.split("```text\n").skip(1));
        let blocks = blocks.map(|rest| rest.split("```").next().unwrap_or_default());
        let is_script =
            |text: &&str| text.starts_with("# ") && text.contains(".") || text.starts_with("open ");
        let scripts: Vec<&str> = blocks.filter(is_script).collect();
        assert_eq!(scripts.len(), 6);
        for line in scripts.into_iter().flat_map(str::lines) {
            Command::read(line).unwrap_or_else(|why| panic!("{line}: {why}"));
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
