//! What the viewer can be told to do, the keys that do it and the menus that list it, in one
//! place: a key and its menu's item do the same, and the menu says which key it is.

use gizmo::prelude::KeyCode;
use gizmol_core::colour::Colouring;
use gizmol_core::contour::Shape;
use gizmol_core::style::Style;

use gizmol_core::select::Selection;
use gizmol_core::site;

use crate::background::Background;
use crate::film::Of;
use crate::finish::Light;
use crate::settings::Text;

/// What the menu selects: what most files have, or what is selected changed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Choice {
    /// What is neither a chain nor water nor an ion.
    Ligands,
    /// The proteins.
    Protein,
    /// DNA and RNA.
    Nucleic,
    /// The waters.
    Water,
    /// The residues around what is selected, and it.
    Around,
    /// The whole chains of what is selected.
    Chains,
    /// What is not selected.
    Others,
}

impl Choice {
    const ALL: [Choice; 7] = [
        Choice::Ligands,
        Choice::Protein,
        Choice::Nucleic,
        Choice::Water,
        Choice::Around,
        Choice::Chains,
        Choice::Others,
    ];

    /// What it selects where `selected` is; none where it needs that and there is none.
    pub fn text(self, selected: Option<&Selection>) -> Option<String> {
        let of = |word: &str| Some(format!("{word} ({})", selected?.text()));
        match self {
            Choice::Ligands => Some("ligand".into()),
            Choice::Protein => Some("protein".into()),
            Choice::Nucleic => Some("nucleic".into()),
            Choice::Water => Some("water".into()),
            Choice::Around => Some(site::around(selected?).text().into()),
            Choice::Chains => of("chains"),
            Choice::Others => of("not"),
        }
    }
}

/// Something the viewer does, on a key or from a menu.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Action {
    /// What is drawn as it was before the last step.
    Undo,
    /// The last step undone, again.
    Redo,
    /// Plays or pauses the frames.
    TogglePlay,
    /// One frame on.
    Next,
    /// One frame back.
    Previous,
    /// To the first frame.
    First,
    /// To the last frame.
    Last,
    /// The camera back to where it framed the system.
    ResetView,
    /// Draws with a style.
    Style(Style),
    /// Lets go of the picked atoms and of what is selected.
    ClearPicks,
    /// Goes to the field a command is typed into.
    Command,
    /// Goes to the field a selection is typed into.
    Words,
    /// Selects one of the menu's choices.
    Select(Choice),
    /// Turns the camera about what is selected, near enough to hold it; or about everything.
    Centre,
    /// Colours by a colouring.
    Colour(Colouring),
    /// Colours by the next colouring.
    NextColouring,
    /// Goes to the field a colour of one's own is typed into.
    OwnColour,
    /// Colours by the numbers that a table, to be chosen, has for the residues.
    Values,
    /// Writes what is shown into the session's file, or if it has none yet into one to be chosen.
    Save,
    /// The same, into a file to be chosen.
    SaveAs,
    /// Opens what was shown when gizmol was last open.
    Resume,
    /// Writes what was done, and leads to what is shown, into a script to be chosen.
    SaveScript,
    /// Writes the atoms selected, or all, into a PDB or mmCIF file to be chosen.
    Write,
    /// Asks for a file what is drawn is written in, as a 3D model.
    Export,
    /// Shows the way from each structure to the next as a run, written in a file.
    Morph,
    /// Shows where what is selected, or water, is through the run as a map, written in a file.
    Density,
    /// Shows where the pockets between what is selected, or the proteins, are through the run, likewise.
    PocketDensity,
    /// Draws what is shown into a picture file.
    Picture,
    /// The same with nothing behind the molecule: the picture is transparent there.
    CutOut,
    /// Draws a film into a file.
    Film(Of),
    /// Stops drawing it.
    StopFilm,
    /// Keeps the view: what is shown, and from where.
    KeepView,
    /// Keeps it in place of the one last gone to.
    KeepInPlace,
    /// Goes to the next of the views kept.
    NextView,
    /// Goes from one of them to the next, as their film does.
    PlayViews,
    /// Goes to the field a picture's size on paper is typed into.
    Paper,
    /// Shows the key to the colours, or takes it away.
    Key,
    /// Draws on a background.
    Background(Background),
    /// Draws on the next background.
    NextBackground,
    /// Draws in a light.
    Light(Light),
    /// Draws in the next light.
    NextLight,
    /// Draws lines round what stands in front of something else, or none.
    Outlines,
    /// Has what is far fade into the background, or not.
    Fade,
    /// Narrows the drawing to the residues around what is selected, or widens it again.
    Site,
    /// Opens other files, chosen in the platform's dialog.
    Open,
    /// The same, beside what is shown.
    Add,
    /// Goes to the field an identifier is typed into.
    Fetch,
    /// The same, for an entry beside what is shown.
    FetchBeside,
    /// Fetches the maps of the entry shown, to be laid on it.
    FetchMaps,
    /// Hides what is selected, of picked atoms their whole chains; with nothing, shows what is
    /// hidden again.
    Hide,
    /// Writes the names of what is selected beside it: its residues', then its atoms', then none.
    Name,
    /// Draws what holds what is selected, or the ligands, to the others: hydrogen bonds and salt
    /// bridges, then every other kind too, then none.
    Contacts,
    /// Writes beside the contacts drawn in how much of the run each is there, or no more.
    Share,
    /// Draws the pockets between what is selected, or the proteins, DNA and RNA; or no more.
    Pockets,
    /// Draws the base pairs of what is selected, or of all the DNA and RNA; or no more.
    BasePairs,
    /// Draws polyhedra about what is selected, or about the metals; or no more.
    Polyhedra,
    /// Takes in what UniProt says of the proteins shown, fetched where it is not kept.
    Features,
    /// Takes in the domains of the entries shown, as Pfam and CATH have them, fetched where not kept.
    Domains,
    /// Takes in the wwPDB's validation report of the entry shown, fetched where it is not kept.
    Validation,
    /// Keeps the measurement between the atoms picked on the molecule.
    Keep,
    /// Shows the sequence panel, or hides it.
    Sequence,
    /// Shows the list of what is drawn, or hides it.
    Parts,
    /// Says what is shown in the window's corner, or only what was asked for last.
    Corner,
    /// Has what is written in the window larger, smaller, or as large as usual.
    Text(Text),
    /// Shows the next of the biological assemblies the file states, or what it lists.
    NextAssembly,
    /// Shows what the crystal has beside what is selected, or takes it away.
    Neighbours,
    /// Shows every conformation of the residues that have several, or the first of each.
    Conformations,
    /// Lays the structures shown over the first of them, or back where their files have them.
    Superpose,
    /// Draws the box of a simulation or of a crystal, or takes it away.
    Box,
    /// Draws the frames of a run at once, or one at a time.
    Ensemble,
    /// Has a simulation's molecules whole, or as its box breaks them.
    Whole,
    /// Lays every frame over the one shown, by what is selected; or leaves them as they move.
    Fit,
    /// Shows the plots of how the run moves, of what is selected; or takes them away.
    Plots,
    /// Plays the frames at the next faster pace.
    Faster,
    /// At the next slower.
    Slower,
    /// Draws each frame as the mean of more of those around it.
    Smoother,
    /// Of fewer, down to it alone.
    LessSmooth,
    /// Raises the level of the map chosen in the list, or else of the first.
    Higher,
    /// Lowers it.
    Lower,
    /// Shows which frames of the run are alike; or no more.
    Clusters,
    /// Shows which amino acids are in a helix or a strand in every frame of the run; or no more.
    Secondary,
    /// Shows the motions the run mostly makes; or no more.
    Pca,
    /// Shows how each amino acid's backbone is bent; or no more.
    Ramachandran,
    /// Shows how each amino acid's side chain is bent; or no more.
    Rotamers,
    /// Shows which residues touch which, and what of that differs in two structures; or no more.
    ContactMap,
    /// Shows which chains lie against which, and how large each interface is; or no more.
    Interfaces,
    /// Shows how far a prediction trusts where its parts lie to one another; or no more.
    Trust,
    /// Draws that map as lines, or a surface.
    Shape(Shape),
    /// Draws it as the next of these.
    NextShape,
    /// Draws it under its level's negative too, or no more.
    BothSides,
    /// Draws it near what is selected alone; with nothing selected, wherever it was.
    Near,
}

impl Action {
    /// Whether the action only means something for a trajectory of several frames.
    pub fn needs_frames(self) -> bool {
        let of_the_run = matches!(
            self,
            Action::TogglePlay
                | Action::Fit
                | Action::Ensemble
                | Action::Plots
                | Action::Clusters
                | Action::Secondary
                | Action::Pca
                | Action::Density
                | Action::PocketDensity
                | Action::Faster
                | Action::Slower
                | Action::Smoother
                | Action::LessSmooth
                | Action::Film(Of::Run)
        );
        of_the_run || self.goes_to_a_frame()
    }

    /// Whether the action is one for a map alone.
    pub fn needs_a_map(self) -> bool {
        matches!(
            self,
            Action::Higher
                | Action::Lower
                | Action::Shape(_)
                | Action::NextShape
                | Action::BothSides
                | Action::Near
        )
    }

    /// Whether it goes to another frame, and so ends the playing.
    pub fn goes_to_a_frame(self) -> bool {
        matches!(
            self,
            Action::Next | Action::Previous | Action::First | Action::Last
        )
    }

    /// Whether it asks for something in the window, or shows something of the window's alone.
    pub fn needs_a_window(self) -> bool {
        matches!(
            self,
            Action::SaveAs
                | Action::SaveScript
                | Action::Write
                | Action::Export
                | Action::Open
                | Action::Resume
                | Action::Add
                | Action::Fetch
                | Action::FetchBeside
                | Action::Command
                | Action::Words
                | Action::Paper
                | Action::OwnColour
                | Action::Values
                | Action::Sequence
                | Action::Parts
                | Action::Corner
                | Action::Text(_)
        )
    }

    /// Whether it puts the camera somewhere else.
    pub fn moves_the_view(self) -> bool {
        matches!(self, Action::ResetView | Action::Centre | Action::Site)
    }

    /// Every action there is: those the menus list, and those with a key alone.
    pub fn every() -> Vec<Action> {
        let mut every: Vec<Action> = menus().into_iter().flat_map(|menu| menu.actions).collect();
        let others = BINDINGS.iter().map(|binding| binding.action);
        let others: Vec<Action> = others.filter(|action| !every.contains(action)).collect();
        every.extend(others);
        every
    }

    /// The command that does it ([`crate::command`]).
    pub fn command(self) -> String {
        let command = match self {
            Action::Undo => "undo",
            Action::Redo => "redo",
            Action::TogglePlay => "play",
            Action::Next => "frame next",
            Action::Previous => "frame previous",
            Action::First => "frame first",
            Action::Last => "frame last",
            Action::ResetView => "reset",
            Action::Style(style) => return format!("style {}", style.name()),
            Action::ClearPicks => "select nothing",
            Action::Command => "command",
            Action::Words => "select",
            Action::Select(Choice::Ligands) => "select ligand",
            Action::Select(Choice::Protein) => "select protein",
            Action::Select(Choice::Nucleic) => "select nucleic",
            Action::Select(Choice::Water) => "select water",
            Action::Select(Choice::Around) => "extend around",
            Action::Select(Choice::Chains) => "extend chains",
            Action::Select(Choice::Others) => "invert",
            Action::Centre => "centre",
            Action::Colour(colouring) => return format!("colour {}", colouring.name()),
            Action::NextColouring => "colour next",
            Action::OwnColour => "colour",
            Action::Values => "values",
            Action::Save => "save",
            Action::SaveAs => "save as",
            Action::Resume => "resume",
            Action::SaveScript => "save script",
            Action::Write => "write",
            Action::Export => "export",
            Action::Morph => "morph",
            Action::Density => "density",
            Action::PocketDensity => "pocket-density",
            Action::Picture => "picture",
            Action::CutOut => "picture transparent",
            Action::Film(of) => return format!("film {}", of.name()),
            Action::StopFilm => "film stop",
            Action::KeepView => "keep",
            Action::KeepInPlace => "keep in place",
            Action::NextView => "view next",
            Action::PlayViews => "view all",
            Action::Paper => "size",
            Action::Key => "key",
            Action::Background(background) => return format!("background {}", background.name()),
            Action::NextBackground => "background next",
            Action::Light(light) => return format!("light {}", light.name()),
            Action::NextLight => "light next",
            Action::Outlines => "outlines",
            Action::Fade => "depth-cue",
            Action::Site => "around",
            Action::Open => "open",
            Action::Add => "add",
            Action::Fetch => "fetch",
            Action::FetchBeside => "fetch beside",
            Action::FetchMaps => "fetch maps",
            Action::Hide => "hide",
            Action::Name => "label",
            Action::Contacts => "contacts",
            Action::Pockets => "pockets",
            Action::BasePairs => "base-pairs",
            Action::Polyhedra => "polyhedra",
            Action::Features => "features",
            Action::Domains => "domains",
            Action::Validation => "validation",
            Action::Share => "contacts-percent",
            Action::Keep => "measure",
            Action::Sequence => "panel sequence",
            Action::Parts => "panel list",
            Action::Corner => "panel text",
            Action::Text(Text::Larger) => "text larger",
            Action::Text(Text::Smaller) => "text smaller",
            Action::Text(Text::Usual) => "text usual",
            Action::NextAssembly => "assembly next",
            Action::Neighbours => "neighbours",
            Action::Conformations => "conformations",
            Action::Superpose => "superpose",
            Action::Box => "box",
            Action::Whole => "whole",
            Action::Fit => "fit",
            Action::Ensemble => "frames",
            Action::Plots => "plot",
            Action::Clusters => "clusters",
            Action::Secondary => "secondary",
            Action::Pca => "pca",
            Action::Trust => "pae",
            Action::ContactMap => "contact-map",
            Action::Interfaces => "interfaces",
            Action::Ramachandran => "ramachandran",
            Action::Rotamers => "rotamers",
            Action::Faster => "pace faster",
            Action::Slower => "pace slower",
            Action::Smoother => "smooth more",
            Action::LessSmooth => "smooth less",
            Action::Higher => "level higher",
            Action::Lower => "level lower",
            Action::Shape(shape) => return format!("level as {}", shape.name()),
            Action::NextShape => "level as next",
            Action::BothSides => "both-sides",
            Action::Near => "near",
        };
        command.into()
    }

    /// What it does, as its menu's item says it.
    pub fn label(self) -> String {
        let name;
        let label = match self {
            Action::Undo => "undo",
            Action::Redo => "redo",
            Action::TogglePlay => "play or pause",
            Action::Next => "next frame",
            Action::Previous => "previous frame",
            Action::First => "first frame",
            Action::Last => "last frame",
            Action::ResetView => "everything in view",
            Action::Style(style) => style.name(),
            Action::ClearPicks => "nothing",
            Action::Command => "a command, typed…",
            Action::Words => "in words…",
            Action::Select(Choice::Ligands) => "ligands",
            Action::Select(Choice::Protein) => "protein",
            Action::Select(Choice::Nucleic) => "DNA and RNA",
            Action::Select(Choice::Water) => "water",
            Action::Select(Choice::Around) => "the residues around it too",
            Action::Select(Choice::Chains) => "its whole chains",
            Action::Select(Choice::Others) => "all but it",
            Action::Centre => "what is selected, near",
            Action::Colour(Colouring::Standard) => "elements, and helices and strands",
            Action::Colour(Colouring::Structure) => "each structure, of several",
            Action::Colour(Colouring::Potential) => "electrostatic potential, of surfaces",
            Action::Colour(Colouring::Values) => "values of your own",
            Action::Colour(Colouring::QScore) => "Q-score: how well it fits its density",
            Action::Colour(Colouring::Displacement) => "displacement from the first structure",
            Action::Colour(Colouring::Pfam) => "Pfam's domains",
            Action::Colour(Colouring::Cath) => "CATH's domains",
            Action::Colour(colouring) => {
                name = colouring.name();
                &name
            }
            Action::NextColouring => "the next of these",
            Action::OwnColour => "a colour of your own…",
            Action::Values => "by the values in a table…",
            Action::Save => "save the session",
            Action::SaveAs => "save the session as…",
            Action::Resume => "as it was the last time",
            Action::SaveScript => "save as a script…",
            Action::Write => "what is selected, or all, as PDB or mmCIF…",
            Action::Export => "what is drawn, as a 3D model…",
            Action::Morph => "a morph of the structures, as a run",
            Action::Density => "density: where what is selected, or water, is through the run",
            Action::PocketDensity => "pockets through the run: where there is room, and how often",
            Action::Picture => "picture",
            Action::CutOut => "picture, transparent",
            Action::Film(Of::Turn) => "film of a full turn",
            Action::Film(Of::Run) => "film of every frame",
            Action::Film(Of::Views) => "film from view to view",
            Action::StopFilm => "stop drawing the film",
            Action::KeepView => "keep this view",
            Action::KeepInPlace => "keep it in place of the last",
            Action::NextView => "the next view kept",
            Action::PlayViews => "from view to view",
            Action::Paper => "its size on paper…",
            Action::Key => "the key to its colours",
            Action::Background(background) => background.name(),
            Action::NextBackground => "the next of these",
            Action::Light(light) => light.describe(),
            Action::NextLight => "the next of these",
            Action::Outlines => "outlines",
            Action::Fade => "what is far fades",
            Action::Site => "only around what is selected",
            Action::Open => "open files…",
            Action::Add => "add files to what is shown…",
            Action::Fetch => "fetch by identifier…",
            Action::FetchBeside => "add by identifier…",
            Action::FetchMaps => "fetch the map of the entry shown",
            Action::Hide => "hide what is selected, or show all",
            Action::Name => "its residues' names, its atoms', none",
            Action::Contacts => "its hydrogen bonds, all its contacts, none",
            Action::Pockets => "pockets: the room between its atoms",
            Action::BasePairs => "base pairs: which base holds which",
            Action::Polyhedra => "polyhedra: an atom's neighbours as a solid",
            Action::Features => "what UniProt says of its proteins",
            Action::Domains => "domains: Pfam's and CATH's",
            Action::Validation => "the wwPDB's validation report of it",
            Action::Share => "in how much of the run each is there",
            Action::Keep => "keep what is measured",
            Action::Sequence => "sequence",
            Action::Parts => "the list of what is drawn",
            Action::Corner => "what is shown, in words",
            Action::Text(Text::Larger) => "larger text",
            Action::Text(Text::Smaller) => "smaller text",
            Action::Text(Text::Usual) => "text as large as usual",
            Action::NextAssembly => "the next assembly, or the file's atoms",
            Action::Neighbours => "what its crystal has beside it",
            Action::Conformations => "every conformation of its residues",
            Action::Superpose => "structures laid over the first",
            Action::Box => "the box, or the unit cell",
            Action::Whole => "molecules whole across the box",
            Action::Fit => "every frame laid over this one",
            Action::Ensemble => "its frames, or models, at once",
            Action::Plots => "plots of how it moves",
            Action::Clusters => "clusters: the frames that are alike",
            Action::Secondary => "helices and strands through the run",
            Action::Pca => "motions: the ways the run mostly moves",
            Action::Trust => "predicted aligned error (PAE)",
            Action::ContactMap => "contact map: which residues touch",
            Action::Interfaces => "interfaces: which chains lie against which",
            Action::Ramachandran => "Ramachandran plot",
            Action::Rotamers => "rotamers of the side chains",
            Action::Faster => "play faster",
            Action::Slower => "play slower",
            Action::Smoother => "smoother: the mean of more frames",
            Action::LessSmooth => "less smooth, down to each frame alone",
            Action::Higher => "a higher level · Ctrl+wheel",
            Action::Lower => "a lower level",
            Action::Shape(shape) => shape.name(),
            Action::NextShape => "the next of these",
            Action::BothSides => "under the level's negative too",
            Action::Near => "only near what is selected, or all",
        };
        let mut letters = label.chars();
        let first = letters.next().map(|c| c.to_uppercase().to_string());
        first.unwrap_or_default() + letters.as_str()
    }

    /// The key that does it, as a menu writes it, if there is one.
    pub fn key(self) -> Option<&'static str> {
        BINDINGS
            .iter()
            .find(|b| b.action == self)
            .map(|b| b.written)
    }
}

/// What is held down with a key.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Held {
    /// Neither Ctrl nor the Mac's Command; perhaps Shift.
    Nothing,
    /// One of those.
    Command,
    /// One of those, and Shift.
    CommandShift,
}

impl Held {
    /// What is held, where Ctrl or Command is or is not, and Shift.
    pub fn now(command: bool, shift: bool) -> Held {
        match (command, shift) {
            (false, _) => Held::Nothing,
            (true, false) => Held::Command,
            (true, true) => Held::CommandShift,
        }
    }
}

/// A key and the action it does.
pub struct Binding {
    /// The key.
    pub key: KeyCode,
    /// What is held down with it.
    pub with: Held,
    /// What it does.
    pub action: Action,
    /// The key as a menu writes it.
    pub written: &'static str,
}

impl Binding {
    /// Whether it is this key's with `held` down.
    pub fn is_with(&self, held: Held) -> bool {
        self.with == held
    }
}

const fn bind(key: KeyCode, action: Action, written: &'static str) -> Binding {
    bind_with(Held::Nothing, key, action, [written; 2])
}

/// The same with more held down, written as a Mac has it and as others do.
const fn bind_with(
    with: Held,
    key: KeyCode,
    action: Action,
    written: [&'static str; 2],
) -> Binding {
    let [mac, others] = written;
    Binding {
        key,
        with,
        action,
        written: if cfg!(target_os = "macos") {
            mac
        } else {
            others
        },
    }
}

/// Every key the viewer answers, but for those that [turn the camera](TURNING) and go about the
/// [menus](crate::menu::steer). Of two for one action the menu says the first.
pub const BINDINGS: &[Binding] = &[
    bind_with(
        Held::Command,
        KeyCode::KeyZ,
        Action::Undo,
        ["Cmd+Z", "Ctrl+Z"],
    ),
    bind_with(
        Held::CommandShift,
        KeyCode::KeyZ,
        Action::Redo,
        ["Cmd+Shift+Z", "Ctrl+Shift+Z"],
    ),
    bind_with(
        Held::Command,
        KeyCode::KeyY,
        Action::Redo,
        ["Cmd+Y", "Ctrl+Y"],
    ),
    bind_with(
        Held::Command,
        KeyCode::KeyS,
        Action::Save,
        ["Cmd+S", "Ctrl+S"],
    ),
    bind_with(
        Held::CommandShift,
        KeyCode::KeyS,
        Action::SaveAs,
        ["Cmd+Shift+S", "Ctrl+Shift+S"],
    ),
    bind_with(
        Held::Command,
        KeyCode::KeyX,
        Action::Share,
        ["Cmd+X", "Ctrl+X"],
    ),
    bind_with(
        Held::Command,
        KeyCode::KeyB,
        Action::Neighbours,
        ["Cmd+B", "Ctrl+B"],
    ),
    bind_with(
        Held::Command,
        KeyCode::KeyG,
        Action::Ensemble,
        ["Cmd+G", "Ctrl+G"],
    ),
    bind_with(
        Held::Command,
        KeyCode::KeyE,
        Action::Write,
        ["Cmd+E", "Ctrl+E"],
    ),
    bind_with(
        Held::Command,
        KeyCode::KeyP,
        Action::Paper,
        ["Cmd+P", "Ctrl+P"],
    ),
    bind_with(
        Held::CommandShift,
        KeyCode::KeyC,
        Action::OwnColour,
        ["Cmd+Shift+C", "Ctrl+Shift+C"],
    ),
    bind_with(
        Held::Command,
        KeyCode::KeyK,
        Action::Key,
        ["Cmd+K", "Ctrl+K"],
    ),
    bind_with(
        Held::Command,
        KeyCode::KeyD,
        Action::KeepView,
        ["Cmd+D", "Ctrl+D"],
    ),
    bind_with(
        Held::CommandShift,
        KeyCode::KeyD,
        Action::KeepInPlace,
        ["Cmd+Shift+D", "Ctrl+Shift+D"],
    ),
    bind(KeyCode::Tab, Action::NextView, "Tab"),
    // (a plus is the number pad's wherever it is written, with Shift or without; where it is over an
    // equals sign, that does as well)
    bind_with(
        Held::Command,
        KeyCode::NumpadAdd,
        Action::Text(Text::Larger),
        ["Cmd +", "Ctrl +"],
    ),
    bind_with(
        Held::CommandShift,
        KeyCode::NumpadAdd,
        Action::Text(Text::Larger),
        ["Cmd +", "Ctrl +"],
    ),
    bind_with(
        Held::Command,
        KeyCode::Equal,
        Action::Text(Text::Larger),
        ["Cmd +", "Ctrl +"],
    ),
    bind_with(
        Held::Command,
        KeyCode::NumpadSubtract,
        Action::Text(Text::Smaller),
        ["Cmd −", "Ctrl −"],
    ),
    bind_with(
        Held::Command,
        KeyCode::Digit0,
        Action::Text(Text::Usual),
        ["Cmd+0", "Ctrl+0"],
    ),
    bind_with(
        Held::Command,
        KeyCode::KeyI,
        Action::Corner,
        ["Cmd+I", "Ctrl+I"],
    ),
    bind(KeyCode::Digit1, Action::Style(Style::ALL[0]), "1"),
    bind(KeyCode::Digit2, Action::Style(Style::ALL[1]), "2"),
    bind(KeyCode::Digit3, Action::Style(Style::ALL[2]), "3"),
    bind(KeyCode::Digit4, Action::Style(Style::ALL[3]), "4"),
    bind(KeyCode::Digit5, Action::Style(Style::ALL[4]), "5"),
    bind(KeyCode::Digit6, Action::Style(Style::ALL[5]), "6"),
    bind_with(
        Held::Command,
        KeyCode::Digit4,
        Action::Style(Style::Symbols),
        ["Cmd+4", "Ctrl+4"],
    ),
    bind(KeyCode::KeyC, Action::NextColouring, "C"),
    bind(KeyCode::KeyR, Action::ResetView, "R"),
    bind(KeyCode::KeyN, Action::Site, "N"),
    bind(KeyCode::KeyH, Action::Hide, "H"),
    bind(KeyCode::KeyI, Action::Name, "I"),
    bind(KeyCode::KeyX, Action::Contacts, "X"),
    bind(KeyCode::KeyK, Action::Keep, "K"),
    bind(KeyCode::KeyS, Action::Sequence, "S"),
    bind(KeyCode::KeyL, Action::Parts, "L"),
    bind(KeyCode::KeyA, Action::NextAssembly, "A"),
    bind(KeyCode::Digit0, Action::Conformations, "0"),
    bind(KeyCode::KeyB, Action::NextBackground, "B"),
    bind(KeyCode::Digit7, Action::Outlines, "7"),
    bind(KeyCode::Digit8, Action::Fade, "8"),
    bind(KeyCode::Digit9, Action::NextLight, "9"),
    bind(KeyCode::KeyP, Action::Picture, "P"),
    bind(KeyCode::KeyT, Action::CutOut, "T"),
    bind(KeyCode::KeyO, Action::Open, "O"),
    bind(KeyCode::KeyD, Action::Add, "D"),
    bind(KeyCode::KeyF, Action::Fetch, "F"),
    bind(KeyCode::KeyM, Action::Superpose, "M"),
    bind(KeyCode::KeyU, Action::Box, "U"),
    bind(KeyCode::KeyJ, Action::Whole, "J"),
    bind(KeyCode::KeyG, Action::Fit, "G"),
    bind(KeyCode::KeyV, Action::Plots, "V"),
    bind(KeyCode::KeyW, Action::Words, "W"),
    bind(KeyCode::KeyZ, Action::Centre, "Z"),
    bind(KeyCode::Escape, Action::ClearPicks, "Esc"),
    bind(KeyCode::Space, Action::TogglePlay, "Space"),
    bind(KeyCode::ArrowRight, Action::Next, "→"),
    bind(KeyCode::Enter, Action::Command, "Enter"),
    bind(KeyCode::ArrowLeft, Action::Previous, "←"),
    bind(KeyCode::Home, Action::First, "Home"),
    bind(KeyCode::End, Action::Last, "End"),
    bind(KeyCode::ArrowUp, Action::Faster, "↑"),
    bind(KeyCode::ArrowDown, Action::Slower, "↓"),
    bind(KeyCode::KeyE, Action::Smoother, "E"),
    bind(KeyCode::KeyQ, Action::LessSmooth, "Q"),
    bind(KeyCode::PageUp, Action::Higher, "PgUp"),
    bind(KeyCode::PageDown, Action::Lower, "PgDn"),
    bind(KeyCode::KeyY, Action::NextShape, "Y"),
];

/// A menu: its title in the bar, and what it lists.
pub struct Menu {
    /// Its title.
    pub title: &'static str,
    /// What it lists, from the top.
    pub actions: Vec<Action>,
}

/// Every menu, in the order the bar has them. The last two are for what is not always there: a map,
/// and a trajectory of several frames.
pub fn menus() -> Vec<Menu> {
    let styles = Style::ALL.into_iter().map(Action::Style);
    let colours = Colouring::ALL.into_iter().map(Action::Colour);
    let backgrounds = Background::ALL.into_iter().map(Action::Background);
    let lights = Light::ALL.into_iter().map(Action::Light);
    let shapes = Shape::ALL.into_iter().map(Action::Shape);
    vec![
        Menu {
            title: "File",
            actions: vec![
                Action::Open,
                Action::Add,
                Action::Fetch,
                Action::FetchBeside,
                Action::FetchMaps,
                Action::Resume,
                Action::Save,
                Action::SaveAs,
                Action::SaveScript,
                Action::Write,
                Action::Export,
            ],
        },
        Menu {
            title: "Edit",
            actions: vec![Action::Undo, Action::Redo, Action::Command],
        },
        Menu {
            title: "Style",
            actions: styles.collect(),
        },
        Menu {
            title: "Colour",
            actions: colours
                .chain([Action::NextColouring, Action::OwnColour, Action::Values])
                .collect(),
        },
        Menu {
            title: "Select",
            actions: [Action::Words]
                .into_iter()
                .chain(Choice::ALL.map(Action::Select))
                .chain([Action::ClearPicks])
                .collect(),
        },
        Menu {
            title: "Show",
            actions: vec![
                Action::ResetView,
                Action::Centre,
                Action::Site,
                Action::Hide,
                Action::Name,
                Action::Contacts,
                Action::Share,
                Action::Pockets,
                Action::BasePairs,
                Action::Polyhedra,
                Action::Features,
                Action::Domains,
                Action::Validation,
                Action::Keep,
                Action::NextAssembly,
                Action::Neighbours,
                Action::Conformations,
                Action::Superpose,
                Action::Morph,
                Action::Box,
                Action::Whole,
                Action::Ramachandran,
                Action::Rotamers,
                Action::ContactMap,
                Action::Interfaces,
                Action::Trust,
                Action::Parts,
                Action::Sequence,
                Action::Corner,
                Action::Text(Text::Larger),
                Action::Text(Text::Smaller),
                Action::Text(Text::Usual),
            ],
        },
        Menu {
            title: "Background",
            actions: backgrounds.chain([Action::NextBackground]).collect(),
        },
        Menu {
            title: "Light",
            actions: lights
                .chain([Action::NextLight, Action::Outlines, Action::Fade])
                .collect(),
        },
        Menu {
            title: "Picture",
            actions: vec![
                Action::Picture,
                Action::CutOut,
                Action::Paper,
                Action::Key,
                Action::Film(Of::Turn),
                Action::Film(Of::Views),
                Action::StopFilm,
            ],
        },
        Menu {
            title: "Views",
            actions: vec![
                Action::KeepView,
                Action::KeepInPlace,
                Action::NextView,
                Action::PlayViews,
            ],
        },
        Menu {
            title: "Map",
            actions: [Action::Higher, Action::Lower]
                .into_iter()
                .chain(shapes)
                .chain([Action::NextShape, Action::Near, Action::BothSides])
                .collect(),
        },
        Menu {
            title: "Frames",
            actions: vec![
                Action::TogglePlay,
                Action::Next,
                Action::Previous,
                Action::First,
                Action::Last,
                Action::Faster,
                Action::Slower,
                Action::Fit,
                Action::Ensemble,
                Action::Smoother,
                Action::LessSmooth,
                Action::Plots,
                Action::Clusters,
                Action::Secondary,
                Action::Pca,
                Action::Density,
                Action::PocketDensity,
                Action::Film(Of::Run),
            ],
        },
    ]
}

/// What the mouse does, for the HUD: the rest is in the menus.
pub const MOUSE: &str =
    "drag: turn · right drag: move · wheel: zoom · click: pick · Ctrl+click: select more · double click: centre · F10: menus";

/// The keys that turn the camera with Shift, and move it with Ctrl or the Mac's Command, for as long as
/// they are held: which way each goes, right and up.
pub const TURNING: [(KeyCode, [f32; 2]); 4] = [
    (KeyCode::ArrowRight, [1.0, 0.0]),
    (KeyCode::ArrowLeft, [-1.0, 0.0]),
    (KeyCode::ArrowUp, [0.0, 1.0]),
    (KeyCode::ArrowDown, [0.0, -1.0]),
];

/// Those that take it nearer and farther.
pub const ZOOMING: [(KeyCode, f32); 3] = [
    (KeyCode::NumpadAdd, 1.0),
    (KeyCode::Equal, 1.0),
    (KeyCode::NumpadSubtract, -1.0),
];

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_key_is_in_a_menu_and_bound_once() {
        let listed: Vec<Action> = menus().into_iter().flat_map(|m| m.actions).collect();
        for (i, a) in BINDINGS.iter().enumerate() {
            assert!(listed.contains(&a.action), "{:?}", a.action);
            let again = |b: &Binding| (b.key, b.with) == (a.key, a.with);
            assert!(!BINDINGS[..i].iter().any(again), "{:?}", a.key);
        }
        for (i, a) in listed.iter().enumerate() {
            assert!(!listed[..i].contains(a), "{a:?} twice");
        }
    }

    #[test]
    fn every_style_colouring_and_background_is_in_a_menu_and_every_style_has_a_key() {
        let listed: Vec<Action> = menus().into_iter().flat_map(|m| m.actions).collect();
        for style in Style::ALL {
            assert!(listed.contains(&Action::Style(style)));
            assert!(Action::Style(style).key().is_some(), "{}", style.name());
        }
        for colouring in Colouring::ALL {
            assert!(listed.contains(&Action::Colour(colouring)));
        }
        for light in Light::ALL {
            assert!(listed.contains(&Action::Light(light)));
        }
        for background in Background::ALL {
            assert!(listed.contains(&Action::Background(background)));
        }
        assert_eq!(Action::Style(Style::BallAndStick).label(), "Ball and stick");
        assert_eq!(Action::Colour(Colouring::BFactor).label(), "B factor");
    }

    #[test]
    fn the_last_menus_alone_are_for_a_map_and_for_frames() {
        let menus = menus();
        let [others @ .., map, frames] = &menus[..] else {
            panic!("menus");
        };
        assert!(frames.actions.iter().all(|a| a.needs_frames()));
        assert!(map.actions.iter().all(|a| a.needs_a_map()));
        let any = |a: &Action| a.needs_frames() || a.needs_a_map();
        assert!(!others.iter().any(|m| m.actions.iter().any(any)));
    }
}
