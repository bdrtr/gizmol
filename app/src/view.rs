//! The viewer's state and its frame: a trajectory drawn in a style, played frame by frame, and
//! read again whenever its file changes — so a running simulation can be watched as it writes.
//!
//! Each frame [`update`] takes in what changed (a reloaded file, keys, the mouse), then
//! [`refresh`] brings the drawing up to date when the atoms, bonds, style or frame changed. A
//! click picks the atom under the cursor; the picked atoms are marked ([`Marks`]) and measured in
//! the HUD; a double click turns the camera about the atom, and a drag of the right button moves
//! the view. What is drawn is a list ([`Scene`]): with something selected ([`Selected`]), as the
//! residues of the atoms picked are, a style or a colouring is for it alone, over the rest's. N
//! narrows the drawing to the residues around it and turns the camera about them; H hides it. P
//! draws what is shown into a picture ([`still::Picture`]) while the window goes on; O opens another file ([`Choosing`],
//! [`View::open`]), and F fetches an entry of an archive ([`Fetching`]). What keys do, the menus
//! do too ([`menu`]). What it has of maps is in [`maps`].

mod commands;
mod maps;
mod tour;

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use gizmo::core::input::{mouse, Input};
use gizmo::core::window::WindowInfo;
use gizmo::prelude::*;
use gizmo::renderer::components::{Text, TextAnchor};
use gizmo::renderer::text::FontId;
use gizmo::simple::{sync_transforms, SimpleSceneState};
use gizmol_core::colour::Colouring;
use gizmol_core::conformations::Conformations;
use gizmol_core::contacts::{Chemistry, Contact, Which};
use gizmol_core::contour::Asked as AskedOfMap;
use gizmol_core::key::{self as colour_key, Entry as KeyEntry};
use gizmol_core::mesh::TriMesh;
use gizmol_core::model::distance;
use gizmol_core::notes::{Measured, Naming};
use gizmol_core::paper::Paper;
use gizmol_core::pick::{self, Picks};
use gizmol_core::polymer::Polymer;
use gizmol_core::scene::{Part, Plan, Role, Scene};
use gizmol_core::secondary::{self, Secondary};
use gizmol_core::select::{self, SelectError, Selection};
use gizmol_core::site;
use gizmol_core::sky::Sky;
use gizmol_core::style::{Ball, Shapes, Stick, Style};
use gizmol_core::whole::Unmade;
use gizmol_core::{bonds, cartoon, surface, Trajectory};

use crate::background::{Background, EXPOSURE};
use crate::command::Command;
use crate::controls::{self, Action, Choice, Held, BINDINGS};
use crate::copies::Seen;
use crate::draw::{self, Drawing};
use crate::fetch::{Entry, Fetching};
use crate::film::Film;
use crate::finish::{Finish, Light};
use crate::history::{History, State, Way};
use crate::hud;
use crate::key;
use crate::last::Last;
use crate::marks::Marks;
use crate::menu::{self, Asked};
use crate::models::{folder_of, Files, Model, Models, Onto, Source};
use crate::notes::Notes;
use crate::open::Choosing;
use crate::orbit::{Orbit, HALF_FOV};
use crate::outline::Outline;
use crate::pace::Pace;
use crate::page::{self, Page, Room};
use crate::parts;
use crate::plots;
use crate::prompt::{self, Log};
use crate::record::{self, Record};
use crate::script::{self, Outcome, Said, Script};
use crate::selected::{self, Chosen, Found, Selected};
use crate::sequence;
use crate::session::{self, Session};
use crate::settings;
use crate::skin::{Of, Paint, Skin, Skins, Wanted};
use crate::still::{self, Picture, Sheet};
use crate::tabling::Tabling;
use crate::timeline;
use crate::tour::{Stop, Trip};
use crate::widgets;

pub use maps::Mapped;

/// How far, in pixels, the mouse may move between a press and its release for them to be a click
/// rather than a drag.
const CLICK_TRAVEL: f32 = 4.0;

/// Why nothing was done that is done to what is selected.
const NOTHING_SELECTED: &str = "nothing is selected yet: click an atom, or say it in words with W";

/// How long after a click on an atom another on it makes the two a double click, seconds.
const DOUBLE_CLICK: f32 = 0.4;

/// How long the HUD says where a picture went, seconds.
const NOTICE_SECONDS: f32 = 8.0;

/// How fast the keys held turn the camera, radians a second; move it, of the window's height; and take it
/// nearer, notches of the wheel.
const SPIN: f32 = 1.6;
const SLIDE: f32 = 0.5;
const NOTCHES: f32 = 8.0;

/// What is said where something needs several frames.
const NO_RUN: &str = "there is one frame here, and no run";

/// The nearest the camera's near plane comes, Å: the engine's default.
const NEAREST: f32 = 0.1;

/// How many frames on either side there may be in the mean a frame is drawn as: none, for each as it
/// is.
const BESIDE: [usize; 7] = [0, 1, 2, 3, 5, 10, 15];

/// Room left before and behind what the camera holds, Å: a ball's radius, and some.
const CLIP_MARGIN: f32 = 2.5;

/// How a system is first shown, where the command line says: which of its assemblies, a style in
/// place of the one chosen for it, a colouring and a background.
#[derive(Clone, Debug, PartialEq)]
pub struct Look {
    /// The assembly, from 0; none for the atoms as the file lists them.
    pub assembly: Option<usize>,
    /// Which conformations are read of the residues that have several.
    pub conformations: Conformations,
    /// Whether the structures are laid over the first.
    pub superpose: bool,
    /// Whether the box is drawn.
    pub boxed: bool,
    /// Whether a simulation's molecules are whole, and not as its box breaks them.
    pub whole: bool,
    /// What every frame of a run is laid over the first by, if they are.
    pub fit: Option<Selection>,
    /// How many frames on either side are in the mean each is drawn as.
    pub beside: usize,
    /// What the plots are of, if they are shown.
    pub plot: Option<Selection>,
    /// The style, if not the default for what is shown ([`Style::default_for`]).
    pub style: Option<Style>,
    /// The colouring.
    pub colouring: Colouring,
    /// What of it is drawn another way, or not at all.
    pub parts: Vec<Part>,
    /// What is measured on it.
    pub measures: Vec<Measured>,
    /// How the maps opened with it are drawn, in their order; those past the last, as is usual.
    pub maps: Vec<AskedOfMap>,
    /// How far a surface's colours by a potential go, if not as usual.
    pub scale: Option<f64>,
    /// What is selected.
    pub selected: Option<Selection>,
    /// What is behind it, if not the usual.
    pub background: Option<Background>,
    /// What light it is seen in, if not the usual.
    pub light: Option<Light>,
    /// Whether there are lines round what stands in front of something else.
    pub outlined: bool,
    /// Whether what is far fades.
    pub faded: bool,
    /// A picture's size in print, if it is to have one.
    pub paper: Option<Paper>,
    /// Whether the key to the colours is there.
    pub keyed: bool,
    /// How large what is written in the window is, per cent of what is usual, if not as it was last.
    pub text: Option<u32>,
    /// The scripts to be done once all this is shown.
    pub run: Vec<PathBuf>,
}

impl Look {
    /// It with nothing said but what is behind the molecule, how its drawing is finished, the page
    /// that is on, and the scripts.
    pub fn of_finish_alone(&self) -> Look {
        Look {
            background: self.background,
            light: self.light,
            outlined: self.outlined,
            faded: self.faded,
            paper: self.paper,
            keyed: self.keyed,
            run: self.run.clone(),
            ..Look::default()
        }
    }
}

impl Default for Look {
    /// The first assembly: what the authors say the molecule is, where they say it.
    fn default() -> Look {
        Look {
            assembly: Some(0),
            conformations: Conformations::First,
            superpose: false,
            boxed: false,
            whole: true,
            fit: None,
            beside: 0,
            plot: None,
            style: None,
            colouring: Colouring::default(),
            parts: Vec::new(),
            measures: Vec::new(),
            maps: Vec::new(),
            scale: None,
            selected: None,
            background: None,
            light: None,
            outlined: false,
            faded: false,
            paper: None,
            keyed: false,
            text: None,
            run: Vec::new(),
        }
    }
}

/// How the view first shows what it shows.
pub enum First {
    /// As the command line says, with these maps.
    Look(Box<Look>, Mapped),
    /// As a session does, from its file; then these scripts are done.
    Session(Box<Session>, PathBuf, Vec<PathBuf>),
}

impl First {
    /// The size in print that its pictures have, if it gives one.
    pub fn paper(&self) -> Option<Paper> {
        match self {
            First::Look(look, _) => look.paper,
            First::Session(session, ..) => session.state.pose.page.paper,
        }
    }
}

/// Shows the view in `world` as `first` says, from the next frame ([`View::begin`]).
pub fn begin(world: &mut World, first: First) -> Result<(), String> {
    let view = world.get_resource_mut::<View>();
    view.map_or(Ok(()), |mut view| view.begin(first))
}

/// Says `what` in the window, long enough to be read there first.
pub fn tell(world: &mut World, what: String) {
    if let Some(mut view) = world.get_resource_mut::<View>() {
        view.notice = Some((what, 60.0));
    }
}

/// How the view shows what it shows, as a picture keeps it: what is drawn and how, the frame, where
/// the camera is and what it turns about.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Pose {
    /// What is drawn, and how.
    pub scene: Scene,
    /// What is behind it.
    pub background: Background,
    /// Its light, its lines, and whether what is far fades.
    pub finish: Finish,
    /// A picture's size in print, and whether the key to the colours is there.
    pub page: Page,
    /// Whether the box is drawn.
    pub boxed: bool,
    /// Which maps are, and how.
    pub maps: Vec<crate::maps::Shown>,
    /// The frame.
    pub frame: usize,
    /// The camera.
    pub orbit: Orbit,
    /// The point drawn at the origin, which the camera turns about.
    pub centre: [f64; 3],
}

/// What a key was made of. Another trajectory comes with another plan.
struct KeyedFor {
    plan: Arc<Plan>,
    structure: Vec<Vec<Secondary>>,
    potential: Option<colour_key::Potential>,
}

/// What is done with files once they are chosen or fetched.
enum Then {
    /// They are shown in place of what is.
    Open,
    /// They are shown beside it.
    Beside,
    /// The session at this path, which names them, is shown.
    Session(PathBuf),
    /// These files, some of which they are, are shown, beside what is or in its place.
    These(Vec<PathBuf>, bool),
    /// What is shown is saved in the one.
    Save,
    /// The script that makes it is.
    SaveScript,
}

/// The scene, kept as a resource.
pub struct View {
    /// The structures shown, and where they are from.
    models: Models,
    /// The steps made, for undo and redo.
    history: History,
    /// Which of the things opened one in place of another this is, how many there were, and the
    /// files their sessions are in: going back to one before, Ctrl+S must not write it over the
    /// session of the next.
    document: u64,
    documents: u64,
    saved: BTreeMap<u64, PathBuf>,
    /// What keeps it all for the next time, in a window.
    pub last: Option<Last>,
    /// What is drawn: all of them, as one system.
    pub trajectory: Arc<Trajectory>,
    /// The elements in it that stand-ins are drawn for, their radius or colour not being known.
    pub unknown: Vec<&'static str>,
    /// The bonds drawn: [`bonds::of`] the trajectory.
    pub bonds: Vec<(u32, u32)>,
    /// The contacts drawn, of the frame on the screen.
    pub contacts: Vec<Contact>,
    /// What contacts are found by, once any are drawn.
    chemistry: Option<Chemistry>,
    /// Whether its frames are of several molecules, one each ([`Trajectory::is_of_several`]).
    pub is_of_several: bool,
    /// Its proteins.
    pub polymer: Polymer,
    /// Their amino acids' structure in the frame drawn, while the cartoon is: as the file states
    /// it, else from hydrogen bonds. Empty in other styles.
    pub structure: Vec<Vec<Secondary>>,
    /// The molecular surfaces last made, and those being made.
    skins: Skins,
    /// What of them is drawn, as it is drawn, and whether it is seen through: what a click can meet.
    pub surfaces: Vec<(Arc<TriMesh>, bool)>,
    /// What is drawn, and how: a list of selections, each in a style and a colouring.
    pub scene: Scene,
    /// Which part of the scene draws what of the trajectory.
    pub plan: Arc<Plan>,
    /// What is selected, for the keys of styles and colours, N and H to act on.
    selected: Selected,
    /// What its dots were drawn for: the selection's count, and the drawing's.
    dotted: (u64, u64),
    /// How many times the drawing was made.
    drawn: u64,
    /// What is behind it.
    pub background: Background,
    /// Its light, its lines, and whether what is far fades.
    pub finish: Finish,
    /// A picture's size in print, and whether the key to the colours is there.
    pub page: Page,
    /// How far from the eye what is held begins and ends, along the way it looks: what is far fades
    /// between them.
    pub depths: (f32, f32),
    /// Whether the box of the frame shown is drawn, if it has one.
    pub boxed: bool,
    /// What the plots are of and the frame its distances are measured in, while they are shown.
    pub plotted: Option<(Selection, usize)>,
    /// What the colours drawn say ([`Colouring::legend`]).
    pub legend: Vec<String>,
    /// The key to them, while it is shown; whether some of a surface is beyond the potential's map
    /// that colours it.
    pub key: Vec<KeyEntry>,
    is_beyond: bool,
    /// What that was made of: the frames of a run mostly have the same.
    keyed: Option<KeyedFor>,
    /// The instance sets drawing them.
    pub drawing: Drawing,
    /// The atoms picked, to be described and measured.
    pub picks: Picks,
    /// How many times a trajectory has been loaded: what the sequence panel watches to read its
    /// chains again.
    pub loaded: u64,
    /// Where in the window the picture is, over the panels along its foot: the molecule is in the
    /// middle of that.
    pub room: Room,
    /// Whether the button went down on the menus or the sequence panel: the gesture is theirs, and
    /// turns and picks nothing here.
    on_panel: bool,
    /// Their halos and numbers.
    pub marks: Marks,
    /// The names and the values written on the molecule.
    pub notes: Notes,
    /// The maps, and what draws them.
    mapped: Mapped,
    /// What they were made for: the drawing's count, whether the box was drawn, and the background
    /// their ink is for.
    noted: (u64, bool, Background),
    /// The box's lines.
    pub outline: Outline,
    /// That background, if not the one there is.
    pub inked_for: Option<Background>,
    /// How many times as large as in a window they are written: larger in a picture for print.
    pub letters: f32,
    /// The frame shown, from 0.
    pub frame: usize,
    /// Whether the frames advance by themselves.
    pub playing: bool,
    /// How fast they do.
    pub pace: Pace,
    /// The camera's place.
    pub orbit: Orbit,
    /// The camera.
    pub camera: Entity,
    /// What the camera turns about, and is drawn at the origin when the drawing is next made: the
    /// middle of what was drawn first, until the view is moved or centred on something.
    centre: [f64; 3],
    /// What the whole view frames: the middle of what was drawn when the atoms were read or R was
    /// last pressed, and the radius about it that holds that, Å.
    framed: ([f64; 3], f32),
    /// The middle of every atom, drawn or not, and the radius that holds them all, Å.
    extent: ([f64; 3], f32),
    /// Whether the drawing must be made again: new atoms, bonds or style.
    stale: bool,
    /// What the drawing shows; none before the first.
    placed: Option<Placed>,
    /// The lamp, turned with the camera so the side in view is always lit.
    lamp: Entity,
    hud: Entity,
    /// Whether the text is shown: not in an image (`--image`).
    pub text: bool,
    /// Where pictures are written: the first file's folder, else the current one.
    folder: PathBuf,
    /// The picture being drawn, if one is, and the film.
    picture: Option<Picture>,
    film: Option<Film>,
    /// The views kept, and which was last gone to or kept.
    stops: Arc<Vec<Stop>>,
    stop: Option<usize>,
    /// The way being gone from one to another.
    trip: Option<Trip>,
    /// What was drawn into files and saved, for a script to do it again; and where the camera was when
    /// the files of each document were opened.
    record: Record,
    opened: BTreeMap<u64, (Vec<PathBuf>, record::Camera)>,
    /// What was typed into the command line, and what came of that.
    pub log: Log,
    /// The commands to be done, and how what one of them began ended.
    pub script: Script,
    ended: Option<Outcome>,
    /// A table being made.
    table: Option<Tabling>,
    /// The file dialog, if it is open, and what is to be done with what is chosen.
    choosing: Option<(Choosing, Then)>,
    /// The entries being fetched, if some are, and the same of them.
    fetching: Option<(Fetching, Then)>,
    /// What the HUD says of the last picture, or of a file refused, and for how many seconds more.
    notice: Option<(String, f32)>,
    /// How far the mouse has moved since the left button went down, pixels.
    moved: f32,
    /// Where the cursor was in the last frame of a drag that moves the view, window pixels.
    grip: Option<(f32, f32)>,
    /// The last click, while another can make it a double click.
    last_click: Option<LastClick>,
}

/// A click on an atom, kept to tell whether the next is the second of a double click.
struct LastClick {
    atom: u32,
    /// Seconds since.
    ago: f32,
    /// What was picked before it, and what was said to be selected.
    picks: Picks,
    said: Option<(Selection, usize)>,
}

/// What the drawing on the screen shows: what the view asks for, but for the moments a surface is
/// being made, when the last drawing stays ([`View::is_behind`]). The camera, the picked atoms'
/// marks and a click go by this, so all on the screen is of one frame and one scene.
#[derive(Clone, Debug)]
struct Placed {
    plan: Arc<Plan>,
    frame: usize,
    /// What is drawn at the origin.
    centre: [f64; 3],
    /// The light its colours are for.
    light: Light,
}

impl View {
    /// The structures shown.
    pub fn models(&self) -> &Models {
        &self.models
    }

    /// What is shown, to be shown again.
    pub fn state(&self) -> State {
        State {
            arranged: self.models.arranged(),
            pose: self.pose(),
            chosen: Chosen {
                picks: self.picks.clone(),
                said: self.selected.said().cloned(),
                part: self.selected.part(),
            },
            stops: self.stops.clone(),
            document: self.document,
        }
    }

    /// What is shown, to be saved.
    pub fn session(&self) -> Session {
        let picked = self.picks.atoms().iter();
        let picked = picked.map(|&a| select::of_atom(&self.trajectory, &self.polymer, a));
        Session {
            picked: picked.collect(),
            state: self.state(),
        }
    }

    /// Shows what `session`, read from `path`, was saved of. An error says what of that its files
    /// no longer have ([`amiss`](Self::amiss)), or why one cannot be read; then nothing changes.
    fn show_session(&mut self, session: &Session, path: &Path) -> Result<(), String> {
        self.restore(&session.state, true)?;
        for of in &session.picked {
            let atoms = of.atoms(&self.trajectory, &self.polymer, 0);
            let atom = atoms.ok().and_then(|atoms| atoms.iter().position(|&a| a));
            self.picks.click(atom.map(|a| a as u32));
        }
        self.new_document();
        // (one that was kept by itself is in no file of someone's)
        if !self.last.as_ref().is_some_and(|last| last.is_before(path)) {
            self.saved.insert(self.document, path.into());
        }
        Ok(())
    }

    /// Keeps what is shown for the next time, once that is due. If it cannot be, that is said once.
    fn keep_last(&mut self, dt: f32) {
        let Some(mut last) = self.last.take() else {
            return;
        };
        if last.is_due(dt) && self.models.are_files() {
            if let Err(why) = last.keep(&self.session()) {
                return self.say(format!("not kept for the next time: {why}"));
            }
        }
        self.last = Some(last);
    }

    /// Shows what was shown when gizmol was last open.
    pub fn resume(&mut self) -> Result<(), String> {
        let before = self.last.as_ref().and_then(|last| last.before());
        let before = before.ok_or("nothing is kept of the last time")?;
        self.open(&[before.into()], false)
    }

    /// Takes in that something else was opened in place of what was shown.
    fn new_document(&mut self) {
        self.documents += 1;
        self.document = self.documents;
    }

    /// Saves what is shown in its session's file; or, if it has none or `anew`, in one to be chosen.
    fn save(&mut self, anew: bool) -> Result<(), String> {
        if !self.models.are_files() {
            return Err(
                "a session names files, and this molecule is in none: open one first".into(),
            );
        }
        match self.saved_in().filter(|_| !anew) {
            Some(path) => self.save_in(path.into())?,
            None if self.choosing.is_none() => {
                let name = &self.models.each()[0].called;
                let choosing = Choosing::to_save(&self.folder, name);
                self.choosing = Some((choosing, Then::Save));
            }
            None => {}
        }
        Ok(())
    }

    /// Saves the script that does what was done and shows what is shown, in a file to be chosen.
    fn save_as_script(&mut self) {
        if self.choosing.is_none() {
            let name = &self.models.each()[0].called;
            let choosing = Choosing::to_save_script(&self.folder, name);
            self.choosing = Some((choosing, Then::SaveScript));
        }
    }

    /// The file its session is in, if it was saved in one or opened from it.
    pub fn saved_in(&self) -> Option<&Path> {
        self.saved.get(&self.document).map(PathBuf::as_path)
    }

    /// Saves what is shown in the session at `path`, and from then on there.
    pub fn save_in(&mut self, path: PathBuf) -> Result<(), String> {
        let saved = self.session().save(&path);
        saved.map_err(|e| format!("not saved: {e}"))?;
        self.say(format!("saved: {}", path.display()));
        self.note_done(Command::Save(path.clone()));
        self.saved.insert(self.document, path);
        Ok(())
    }

    /// Shows what `state` was of; or says why a structure of it cannot be read again, and changes
    /// nothing. The camera stays where it is unless it is `seen` from where it was.
    pub fn restore(&mut self, state: &State, seen: bool) -> Result<(), String> {
        self.mapped.files_of(&state.pose.maps)?;
        if state.arranged != self.models.arranged() {
            self.models.arrange(&state.arranged)?;
            self.folder = folder_of(self.models.each()[0].path());
            self.surfaces.clear();
            (self.playing, self.last_click) = (false, None);
            self.read();
        }
        self.document = state.document;
        self.stops = state.stops.clone();
        self.trip = None;
        self.scene = state.pose.scene.clone();
        self.background = state.pose.background;
        self.finish = state.pose.finish;
        self.set_page(state.pose.page);
        self.boxed = state.pose.boxed;
        self.mapped.restore(&state.pose.maps);
        self.replan();
        if seen {
            self.frame_drawn();
            self.frame = state.pose.frame.min(self.trajectory.frames.count() - 1);
            (self.orbit, self.centre) = (state.pose.orbit, state.pose.centre);
        }
        let chosen = state.chosen.clone();
        self.picks = chosen.picks.within(self.trajectory.elements.len());
        match chosen.part {
            Some(k) => self.selected.say_part(k, chosen.said),
            None => self.selected.say(chosen.said),
        }
        Ok(())
    }

    /// Undoes the last step, or does the last undone again.
    pub fn go(&mut self, way: Way) -> Result<(), String> {
        let now = self.state();
        let nothing = match way {
            Way::Back => "there is nothing to undo",
            Way::On => "there is nothing undone to do again",
        };
        let next = self.history.next(way).cloned().ok_or(nothing)?;
        let shown = self.restore(&next, next.is_seen_apart(&now));
        shown.map_err(|e| format!("not shown again: {e}"))?;
        self.history.went(way, self.state());
        Ok(())
    }

    /// Takes in what the structures shown are now, as one system.
    fn read(&mut self) {
        let system = self.models.system();
        self.load(system);
    }

    /// The same once a file was read again. The picks stay if the atoms are the same, as a running
    /// simulation's are, so its measurements are followed; other atoms let them go.
    fn read_again(&mut self) {
        let system = self.models.system();
        if system.elements != self.trajectory.elements {
            self.let_go();
        }
        // At the last frame, stay at the last: a simulation appending frames is followed.
        let following = self.frame + 1 == self.trajectory.frames.count();
        self.load(system);
        if following {
            self.frame = self.trajectory.frames.count() - 1;
        }
        self.history.take_in(self.state());
    }

    /// Which structure's assemblies A goes through: the one of what is selected, else the first
    /// that has several.
    pub fn assembled(&self) -> usize {
        let found = self.selected.found();
        let atom = found.and_then(|found| found.set.atoms.iter().position(|&a| a));
        let selected = atom.map(|atom| self.trajectory.structure_of(atom));
        let models = self.models.each();
        let has_several = || models.iter().position(|m| m.next_assembly().is_ok());
        selected.or_else(has_several).unwrap_or(0)
    }

    /// Shows the next of the assemblies a file states, and after the last the atoms as it lists them,
    /// from the same side ([`assembled`](Self::assembled) says of which).
    fn next_assembly(&mut self) -> Result<(), String> {
        let k = self.assembled();
        let which = self.models.each()[k].next_assembly()?;
        self.show_assembly(k..k + 1, which);
        Ok(())
    }

    /// Shows assembly `which` of the structures in places `of`, or their atoms as their files list them.
    fn show_assembly(&mut self, of: std::ops::Range<usize>, which: Option<usize>) {
        of.for_each(|k| self.models.get_mut(k).show_assembly(which));
        self.let_go();
        self.read();
        self.hold_all();
    }

    /// Shows every conformation of the residues that have several, or the first of each: what is
    /// drawn another way stays so, and the camera where it is.
    fn toggle_conformations(&mut self) -> Result<(), String> {
        let Some(has_every) = self.models.has_every_conformation() else {
            let has_run = |m: &Model| m.files().is_some_and(|files| !files.run.is_empty());
            let said = match self.models.each().iter().any(has_run) {
                true => "a run is of one conformation of each residue",
                false => "the file has one conformation of each residue",
            };
            return Err(said.into());
        };
        let shown = self.models.show_every_conformation(!has_every);
        // (an atom has another place among them now)
        self.picks.clear();
        self.last_click = None;
        self.surfaces.clear();
        self.read();
        shown
    }

    /// Lays the structures over the first, or back where their files have them.
    fn superpose(&mut self) -> Result<(), String> {
        if self.models.each().len() < 2 {
            return Err(
                "one structure is shown: add another with D, to lay it over this one".into(),
            );
        }
        self.models.superpose(!self.models.are_superposed());
        self.read();
        self.hold_all();
        Ok(())
    }

    /// Draws the box, with the camera far enough to hold it, or takes it away.
    fn toggle_box(&mut self) -> Result<(), String> {
        if !self.boxed && self.trajectory.frames.at(self.frame).cell.is_none() {
            return Err("the file states no box, nor a unit cell".into());
        }
        self.boxed = !self.boxed;
        if self.boxed {
            self.hold_all();
        }
        Ok(())
    }

    /// Has the molecules of every simulation shown whole, or as their files have them.
    fn toggle_whole(&mut self) -> Result<(), String> {
        let are_whole = self.models.are_whole().ok_or(Unmade::NoBox.to_string())?;
        self.models.show_whole(!are_whole);
        self.surfaces.clear();
        self.read();
        self.hold_all();
        Ok(())
    }

    /// Lays every frame over the one shown, by what is selected or, with nothing, by everything that
    /// stands for a protein, DNA or RNA; or leaves them as they move.
    fn toggle_fit(&mut self) -> Result<(), String> {
        let by = (!self.models.are_fitted()).then(|| self.said_or_all().0);
        self.fit(by)
    }

    /// Lays every frame over the one shown `by` this, or leaves them as they move.
    fn fit(&mut self, by: Option<Selection>) -> Result<(), String> {
        let frame = self.frame;
        let onto = by.map(|by| Onto { frame, by });
        let laid = self.models.lay_frames(onto.as_ref());
        laid.map_err(|why| format!("not laid over one another: {why}"))?;
        self.surfaces.clear();
        self.read();
        Ok(())
    }

    /// Draws each frame as the mean of it and of `beside` on either side.
    fn smooth(&mut self, beside: usize) -> Result<(), String> {
        if let Some(why) = self.models.no_run().filter(|_| beside > 0) {
            return Err(format!("not smoothed: {why}"));
        }
        self.models.smooth(beside);
        self.surfaces.clear();
        self.read();
        Ok(())
    }

    /// What is selected and the frame its distances are measured in; with nothing, everything.
    pub fn said_or_all(&self) -> (Selection, usize) {
        let found = self.selected.found();
        found.map_or((Selection::all(), self.frame), |f| (f.of.clone(), f.frame))
    }

    /// Goes to frame `k`, and stays there.
    pub fn go_to(&mut self, k: usize) {
        self.frame = k.min(self.trajectory.frames.count() - 1);
        (self.playing, self.trip) = (false, None);
    }

    /// The folder pictures and tables are written to.
    pub fn folder(&self) -> &Path {
        &self.folder
    }

    /// Says `what` in the HUD, for a while.
    pub fn say(&mut self, what: String) {
        self.notice = Some((what, NOTICE_SECONDS));
    }

    /// Shows the structure in place `k` no more, nor the parts of the scene that were of it alone.
    /// The last one stays.
    pub fn close(&mut self, k: usize) -> Result<(), String> {
        if self.models.each().len() < 2 {
            return Err("it is the only one shown: open another in its place".into());
        }
        let some = |found: &Result<Vec<bool>, SelectError>| {
            let atoms = found.as_ref();
            atoms.is_ok_and(|atoms| atoms.contains(&true))
        };
        let had: Vec<bool> = self.plan.found.iter().map(some).collect();
        self.models.remove(k);
        self.select_nothing();
        self.last_click = None;
        self.surfaces.clear();
        self.read();
        let has = self.plan.found.iter().map(some);
        let mut stays = had.into_iter().zip(has).map(|(had, has)| has || !had);
        self.scene.parts.retain(|_| stays.next() != Some(false));
        let mut stays = self.plan.measures.iter().map(Result::is_ok);
        self.scene.measures.retain(|_| stays.next() == Some(true));
        self.replan();
        self.hold_all();
        Ok(())
    }

    /// Has the camera hold everything drawn, from the side it is on; on a site, it stays there.
    fn hold_all(&mut self) {
        self.frame_drawn();
        if self.plan.site.is_none() {
            self.centre = self.framed.0;
            self.orbit.distance = Orbit::framing(self.framed.1).distance;
        }
    }

    /// Lets go of all that was of the atoms shown: they are about to be others.
    fn let_go(&mut self) {
        self.select_nothing();
        self.last_click = None;
        self.scene.let_go(Role::Site);
        self.scene.let_go(Role::Hidden);
        // A surface still on the screen is of atoms that are gone: nothing to click.
        self.surfaces.clear();
        self.centre = self.framed.0;
    }

    /// Takes `trajectory` in: its bonds and bounds, and the drawing made again. The frame is
    /// kept if the new trajectory has it.
    fn load(&mut self, trajectory: Arc<Trajectory>) {
        // Atoms picked are numbers, which are of others where not the same ones come first: a run opened
        // over an assembly is of the atoms the file lists.
        if !trajectory.elements.starts_with(&self.trajectory.elements) {
            self.picks.clear();
            self.last_click = None;
        }
        self.bonds = bonds::of(&trajectory);
        self.is_of_several = trajectory.is_of_several();
        self.polymer = Polymer::of(&trajectory);
        self.chemistry = None;
        self.frame = self.frame.min(trajectory.frames.count() - 1);
        self.unknown = unknown_in(&trajectory);
        self.trajectory = trajectory;
        // The helices and strands drawn last were the other atoms'.
        self.structure.clear();
        self.loaded += 1;
        self.replan();
        self.frame_drawn();
    }

    /// Has the whole view frame what is drawn now. A view centred elsewhere, on a site or by hand,
    /// stays there.
    fn frame_drawn(&mut self) {
        let [framed, extent] = self.bounds();
        if self.plan.site.is_none() && self.centre == self.framed.0 {
            self.centre = framed.0;
        }
        (self.framed, self.extent) = (framed, extent);
    }

    /// The middle and the radius of what is drawn now, and of everything there is.
    fn bounds(&self) -> [([f64; 3], f32); 2] {
        let drawn = self.plan.drawn(&self.polymer);
        let no_atoms = self.trajectory.elements.is_empty();
        let maps = self.mapped.corners(no_atoms);
        let of_map = || self.mapped.bounds().filter(|_| no_atoms);
        let (centre, radius) = match drawn.contains(&true) {
            true => self.trajectory.bounds_of(&drawn),
            false => of_map().unwrap_or_else(|| self.trajectory.bounds()),
        };
        let whole = of_map().unwrap_or_else(|| self.trajectory.bounds());
        // The box's corners too, which may be far from a crystal's atoms.
        let cell = self.trajectory.frames.first().cell.filter(|_| self.boxed);
        let corners: Vec<[f64; 3]> = cell.map_or(Vec::new(), |c| c.outline().concat());
        let (centre, radius) = with_points((centre, radius), &corners);
        let (middle, reach) = with_points(whole, &[corners, maps].concat());
        [(centre, radius as f32), (middle, reach as f32)]
    }

    /// Takes in a scene changed, or other atoms: which of its parts draws what of them, and the
    /// drawing made again.
    fn replan(&mut self) {
        self.plan = Arc::new(self.scene.plan(&self.trajectory, &self.polymer));
        self.stale = true;
    }

    /// Takes in other atoms picked, something else said, or drawn another way: what is selected.
    pub fn follow_selection(&mut self) {
        let (system, plan) = ((&*self.trajectory, &self.polymer), &self.plan);
        self.selected
            .update(system, &self.picks, plan, self.frame, &self.scene);
    }

    /// What is selected, if something is: what the keys and menus of styles and colours act on.
    pub fn selected(&self) -> Option<&Found> {
        self.selected.found()
    }

    /// A number that changes when what is selected may have.
    pub fn selection_version(&self) -> u64 {
        self.selected.version()
    }

    /// How what is selected is drawn, or, with nothing, everything: its style and its colouring.
    pub fn look(&self) -> (Style, Colouring) {
        self.selected.look()
    }

    /// Selects what `text` says, in place of what is; nothing, if it says nothing. An error says
    /// why it is not a selection, or is one of nothing here; what is selected stays.
    pub fn select(&mut self, text: &str) -> Result<(), String> {
        if text.trim().is_empty() {
            self.select_nothing();
            return Ok(());
        }
        let text = text.trim();
        let of = Selection::parse(text).map_err(|e| format!("{text}: {e}"))?;
        let found = Found::new(of, &self.trajectory, &self.polymer, self.frame)?;
        self.picks.clear();
        self.selected.say(Some((found.of, found.frame)));
        Ok(())
    }

    /// Selects the residues of `atoms` with what `before` was, in place of what is selected.
    pub fn select_with(&mut self, before: Option<&Found>, atoms: &[u32]) {
        self.change_selection(before, atoms, true);
    }

    /// Adds the residue `atom` is in to what is selected, or takes it out: Ctrl and a click.
    pub fn gather(&mut self, atom: u32) {
        self.follow_selection();
        let before = self.selected.found().cloned();
        let in_it = before.as_ref();
        let in_it = in_it.is_some_and(|found| found.set.atoms[atom as usize]);
        self.change_selection(before.as_ref(), &[atom], !in_it);
    }

    fn change_selection(&mut self, before: Option<&Found>, atoms: &[u32], add: bool) {
        let frame = before.map_or(self.frame, |found| found.frame);
        let selected = before.map(|found| (&found.of, found.set.atoms.as_slice()));
        let changed = select::changed(&self.trajectory, selected, atoms, add);
        self.picks.clear();
        self.selected.say(changed.map(|of| (of, frame)));
    }

    /// Lets go of what is selected and of the atoms picked.
    fn select_nothing(&mut self) {
        self.picks.clear();
        self.selected.say(None);
    }

    /// Selects one of the menu's choices.
    fn choose(&mut self, choice: Choice) -> Result<(), String> {
        let selected = self.selected.found().map(|found| &found.of);
        self.select(&choice.text(selected).ok_or(NOTHING_SELECTED)?)
    }

    /// The part of the scene selected, if its row of the list was clicked.
    pub fn chosen_part(&self) -> Option<usize> {
        self.selected.part()
    }

    /// Selects what part `k` of the scene is of, for styles and colours to be that part's: a click
    /// on its row of the list. A second lets it go.
    pub fn choose_part(&mut self, k: usize) {
        if self.selected.part() == Some(k) {
            return self.select_nothing();
        }
        self.picks.clear();
        let part = &self.scene.parts[k];
        let said = (!part.of.is_all()).then(|| (part.of.clone(), part.frame));
        self.selected.say_part(k, said);
    }

    /// Turns part `k` of the scene off, or on again.
    pub fn toggle_part(&mut self, k: usize) {
        let part = &mut self.scene.parts[k];
        part.on = !part.on;
        self.replan();
    }

    /// Has part `k` of the scene and the one after it trade places.
    pub fn swap_parts(&mut self, k: usize) {
        self.scene.parts.swap(k, k + 1);
        self.selected.move_part(|part| match part {
            part if part == k => Some(k + 1),
            part if part == k + 1 => Some(k),
            part => Some(part),
        });
        self.replan();
    }

    /// Takes part `k` out of the scene.
    pub fn remove_part(&mut self, k: usize) {
        self.scene.parts.remove(k);
        self.selected.move_part(|part| match part {
            part if part == k => None,
            part => Some(part - usize::from(part > k)),
        });
        self.replan();
    }

    /// Draws what is selected as `look`, or, with nothing, everything.
    fn restyle(&mut self, look: (Style, Colouring)) {
        let before = self.scene.clone();
        if look.1 == Colouring::Potential && !self.is_coloured_by_potential() {
            self.mapped.give_way();
        }
        let part = self.selected.part().map(|k| &mut self.scene.parts[k]);
        match (
            part.filter(|part| part.look().is_some()),
            self.selected.found(),
        ) {
            (Some(part), _) => part.role = Role::Drawn(look.0, look.1),
            (None, Some(found)) => {
                self.scene.draw(found.of.clone(), look, found.frame);
                self.selected.move_part(|_| None);
            }
            (None, None) => self.scene.draw_all(look),
        }
        if self.scene != before {
            self.replan();
        }
    }

    /// Writes the names of what is selected beside it: its residues', then its atoms', then none. With
    /// nothing selected, takes every name away.
    fn name(&mut self) -> Result<(), String> {
        let Some(found) = self.selected.found() else {
            let had = self.scene.write_nothing();
            let said = "select what to name first: I writes its residues' names, then its atoms'";
            return had.then_some(()).ok_or(said.into());
        };
        let next = match self.scene.naming(&found.of) {
            None => Some(Naming::Residues),
            Some(Naming::Residues) => Some(Naming::Atoms),
            Some(Naming::Atoms) => None,
        };
        self.scene.write(found.of.clone(), next, found.frame);
        self.selected.move_part(|_| None);
        Ok(())
    }

    /// What is looked at where nothing is selected: the ligands, if there are any beside something else.
    fn ligands(&self) -> Option<Selection> {
        let ligands = Selection::parse("ligand").expect("a word of the language");
        let found = ligands.atoms(&self.trajectory, &self.polymer, self.frame);
        let has_both = found.is_ok_and(|of| of.contains(&true) && of.contains(&false));
        has_both.then_some(ligands)
    }

    /// Draws the polar contacts of what is selected, then all of them, then none. With nothing selected,
    /// takes away those drawn of anything, or draws the ligands'; everything's where there is none.
    fn join(&mut self) {
        let (of, frame) = match self.selected.found() {
            Some(found) => (found.of.clone(), found.frame),
            None => {
                let of = self.ligands().unwrap_or_else(Selection::all);
                if self.scene.contacts(&of).is_none() && self.scene.join_nothing() {
                    return;
                }
                (of, self.frame)
            }
        };
        let next = match self.scene.contacts(&of) {
            None => Some(Which::Polar),
            Some(Which::Polar) => Some(Which::All),
            Some(Which::All) => None,
        };
        self.scene.join(of, next, frame);
        self.selected.move_part(|_| None);
    }

    /// Selects the atoms measurement `k` is between: a click on its row of the list. A second lets
    /// them go.
    pub fn choose_measure(&mut self, k: usize) {
        if self.chosen_measure() == Some(k) {
            return self.select_nothing();
        }
        let of = self.scene.measures[k].of();
        self.picks.clear();
        self.selected.say(Some((of, 0)));
    }

    /// Which measurement's atoms are what is selected.
    pub fn chosen_measure(&self) -> Option<usize> {
        let (said, _) = self.selected.said()?;
        self.scene.measures.iter().position(|m| m.of() == *said)
    }

    /// Turns measurement `k` off, or on again.
    pub fn toggle_measure(&mut self, k: usize) {
        let measure = &mut self.scene.measures[k];
        measure.on = !measure.on;
        self.replan();
    }

    /// Measures `k` no more.
    pub fn remove_measure(&mut self, k: usize) {
        self.scene.measures.remove(k);
        self.replan();
    }

    /// Does `action`, if it needs the view alone, or says why not; [`perform`](Self::perform) does the
    /// others.
    pub fn act(&mut self, action: Action) {
        if let Err(why) = self.attempt(action) {
            self.say(why);
        }
    }

    /// Does `action`, or not, and why.
    fn attempt(&mut self, action: Action) -> Result<(), String> {
        self.follow_selection();
        let last = self.trajectory.frames.count() - 1;
        if action.needs_frames() && last == 0 {
            return Err(NO_RUN.into());
        }
        match action {
            Action::TogglePlay => {
                // (from view to view, it is that which stops)
                self.playing = !self.playing && self.trip.is_none();
                self.trip = None;
                self.pace.begin();
            }
            Action::Next => self.frame = (self.frame + 1).min(last),
            Action::Previous => self.frame = self.frame.saturating_sub(1),
            Action::First => self.frame = 0,
            Action::Last => self.frame = last,
            Action::ResetView => {
                if self.plan.site.is_some() {
                    self.scene.let_go(Role::Site);
                    self.selected.move_part(|_| None);
                    self.replan();
                }
                self.frame_drawn();
                self.centre = self.framed.0;
                self.orbit = Orbit::framing(self.framed.1);
            }
            // What is selected hidden too, of atoms picked their whole chains, and let go; with
            // nothing, all that is hidden shown again.
            Action::Hide => {
                let chains = select::of_chains(&self.trajectory, self.picks.atoms());
                let chains = chains.and_then(|text| Selection::parse(&text).ok());
                let found = self.selected.found();
                match (chains, found) {
                    (Some(chains), _) => self.scene.hide(chains, self.frame),
                    (None, Some(found)) => self.scene.hide(found.of.clone(), found.frame),
                    (None, None) => self.scene.let_go(Role::Hidden),
                }
                self.select_nothing();
                self.replan();
            }
            Action::Site => {
                if self.plan.site.is_some() {
                    self.scene.let_go(Role::Site);
                } else if let Some(found) = self.selected.found() {
                    self.scene.narrow(site::around(&found.of), found.frame);
                } else {
                    let ligands = self.ligands().ok_or(NOTHING_SELECTED)?;
                    self.scene.narrow(site::around(&ligands), self.frame);
                }
                self.selected.move_part(|_| None);
                self.replan();
                self.turn_about_site();
            }
            Action::Undo => self.go(Way::Back)?,
            Action::Redo => self.go(Way::On)?,
            Action::Name => {
                self.name()?;
                self.replan();
            }
            Action::Contacts => {
                self.join();
                self.replan();
            }
            Action::Keep => {
                let picked = self.picks.atoms();
                let measured = Measured::new(&self.trajectory, &self.polymer, picked);
                let nothing = "pick two to four atoms first: K keeps what is measured there";
                self.scene.measures.push(measured.ok_or(nothing)?);
                self.select_nothing();
                self.replan();
            }
            Action::Style(style) => self.restyle((style, self.look().1)),
            Action::ClearPicks => {
                self.trip = None;
                self.select_nothing();
            }
            Action::Select(choice) => self.choose(choice)?,
            Action::Centre => {
                let found = self.selected.found();
                let found = found.map(|found| (found.set.centre, found.set.radius as f32));
                self.turn_about(found.unwrap_or(self.framed));
            }
            Action::Colour(colouring) => self.restyle((self.look().0, colouring)),
            Action::NextColouring => {
                let (style, colouring) = self.look();
                self.restyle((style, colouring.next(|c| self.suits(c))));
            }
            Action::NextAssembly => self.next_assembly()?,
            Action::Conformations => self.toggle_conformations()?,
            Action::Superpose => self.superpose()?,
            Action::Box => self.toggle_box()?,
            Action::Whole => self.toggle_whole()?,
            Action::Fit => self.toggle_fit()?,
            Action::Faster => self.pace.change(true),
            Action::Slower => self.pace.change(false),
            Action::Smoother | Action::LessSmooth => {
                let now = self.models.beside();
                let next = match action {
                    Action::Smoother => BESIDE.iter().find(|b| **b > now),
                    _ => BESIDE.iter().rev().find(|b| **b < now),
                };
                if let Some(&beside) = next {
                    self.smooth(beside)?;
                }
            }
            Action::Plots => {
                self.plotted = match self.plotted {
                    Some(_) => None,
                    None => Some(self.said_or_all()),
                }
            }
            Action::Higher
            | Action::Lower
            | Action::Shape(_)
            | Action::NextShape
            | Action::BothSides
            | Action::Near => self.act_on_map(action)?,
            Action::Light(light) => self.finish.light = light,
            Action::NextLight => self.finish.light = self.finish.light.next(),
            Action::Outlines => self.finish.outlined ^= true,
            Action::Fade => self.finish.faded ^= true,
            Action::Key => self.set_page(Page {
                keyed: !self.page.keyed,
                ..self.page
            }),
            Action::Background(background) => self.background = background,
            Action::NextBackground => self.background = self.background.next(),
            Action::KeepView => self.keep(false),
            Action::KeepInPlace => self.keep(true),
            Action::NextView => self.go_to_next_stop()?,
            Action::PlayViews => self.play_stops()?,
            Action::StopFilm => self.stop_film()?,
            // Done by `perform`, as they need the world.
            Action::Save
            | Action::SaveAs
            | Action::Resume
            | Action::SaveScript
            | Action::Picture
            | Action::CutOut
            | Action::Film(_)
            | Action::Paper
            | Action::Open
            | Action::Add
            | Action::Fetch
            | Action::FetchBeside
            | Action::Command
            | Action::Words
            | Action::Parts
            | Action::Sequence
            | Action::Corner
            | Action::Text(_) => {}
        }
        if action.goes_to_a_frame() {
            self.playing = false;
        }
        if action.goes_to_a_frame() || action.moves_the_view() {
            self.trip = None;
        }
        Ok(())
    }

    /// Turns the camera about the site, near enough to hold it; with none, about everything.
    fn turn_about_site(&mut self) {
        let (centre, radius) = match &self.plan.site {
            Some(site) => (site.centre, site.radius as f32),
            None => self.framed,
        };
        self.turn_about((centre, radius));
    }

    /// Turns the camera about the middle of a sphere, near enough to hold it.
    fn turn_about(&mut self, (centre, radius): ([f64; 3], f32)) {
        self.centre = centre;
        self.orbit.distance = Orbit::framing(radius).distance;
    }

    /// A click on `atom`, or on nothing: picks the atom or lets it go, or lets them all go
    /// ([`Picks::click`]). The second of a double click on an atom turns the camera about it
    /// instead, and leaves picked what was before the first.
    pub fn click(&mut self, atom: Option<u32>) {
        let first = self.last_click.take();
        if let Some(first) = first.filter(|c| Some(c.atom) == atom && c.ago < DOUBLE_CLICK) {
            self.picks = first.picks;
            self.selected.say(first.said);
            self.centre =
                self.trajectory.frames.at(self.on_screen().frame).positions[first.atom as usize];
            return;
        }
        self.last_click = atom.map(|atom| LastClick {
            atom,
            ago: 0.0,
            picks: self.picks.clone(),
            said: self.selected.said().cloned(),
        });
        self.selected.say(None);
        self.picks.click(atom);
    }

    /// Moves the view with a drag of the cursor from `from` to `to`, window pixels: what is as far
    /// away as the point turned about stays under it.
    fn slide(&mut self, world: &World, from: (f32, f32), to: (f32, f32)) {
        let forward = self.orbit.rotation() * Vec3::NEG_Z;
        let held = |at| {
            let along = Vec3::from(gizmo::pointer::screen_ray(world, at)?.direction);
            Some(along * (self.orbit.away(self.room.place) / along.dot(forward)))
        };
        let Some((from, to)) = held(from).zip(held(to)) else {
            return;
        };
        let moved = (to - from).to_array();
        self.centre = [0, 1, 2].map(|k| self.centre[k] - f64::from(moved[k]));
    }

    /// Turns the camera, moves it and takes it nearer and farther for `dt` seconds, by the keys held.
    fn steer(&mut self, world: &World, input: &Input, dt: f32) {
        let is_held = |key: KeyCode| input.is_key_pressed(key as u32);
        let (command, shift) = (commanding(input), shifting(input));
        let zoom = controls::ZOOMING.into_iter().filter(|_| !command);
        let zoom = zoom.filter(|&(key, _)| is_held(key));
        let nearer: f32 = zoom.map(|(_, nearer)| nearer).sum();
        let ways = controls::TURNING.into_iter().filter(|_| command || shift);
        let ways = ways.filter(|&(key, _)| is_held(key)).map(|(_, way)| way);
        let [right, up] = ways.fold([0.0; 2], |sum, way| [0, 1].map(|k| sum[k] + way[k]));
        if [nearer, right, up] == [0.0; 3] {
            return;
        }
        self.trip = None;
        self.orbit.zoom(nearer * NOTCHES * dt);
        if command {
            let [wide, high] = window_pixels(world);
            let (from, by) = ((wide / 2.0, high / 2.0), SLIDE * high * dt);
            self.slide(world, from, (from.0 + right * by, from.1 - up * by));
        } else {
            self.orbit.turn(-right * SPIN * dt, -up * SPIN * dt);
        }
    }

    /// Does `action`, or says why not.
    fn perform(&mut self, world: &mut World, action: Action) {
        if let Err(why) = self.attempt_in(world, action) {
            self.say(why);
        }
    }

    /// Does `action`, or not, and why.
    fn attempt_in(&mut self, world: &mut World, action: Action) -> Result<(), String> {
        match action {
            Action::Save => self.save(false)?,
            Action::SaveAs => self.save(true)?,
            Action::Resume => self.resume()?,
            Action::SaveScript => self.save_as_script(),
            Action::Picture => self.start_picture(world, false)?,
            Action::CutOut => self.start_picture(world, true)?,
            Action::Film(what) => self.start_film(world, what)?,
            Action::Open => self.start_choosing(Then::Open),
            Action::Add => self.start_choosing(Then::Beside),
            Action::Fetch => menu::type_identifier(world, false),
            Action::FetchBeside => menu::type_identifier(world, true),
            Action::Command => prompt::open(world),
            Action::Words => menu::type_selection(world, None),
            Action::Paper => {
                let now = self.page.paper.map(|paper| paper.to_string());
                menu::type_paper(world, now.unwrap_or_default());
            }
            Action::Sequence => sequence::toggle(world),
            Action::Parts => parts::toggle(world),
            Action::Corner => {
                if let Some(why) = settings::turn_corner(world) {
                    self.say(why);
                }
            }
            Action::Text(text) => self.say(settings::resize(world, text)),
            action => self.attempt(action)?,
        }
        Ok(())
    }

    /// Whether what `action` does is so now, for its menu to mark.
    fn is_on(&self, action: Action, panels: Panels) -> bool {
        match action {
            Action::Style(style) => self.look().0 == style,
            Action::Colour(colouring) => self.look().1 == colouring,
            Action::Background(background) => self.background == background,
            Action::Light(light) => self.finish.light == light,
            Action::Outlines => self.finish.outlined,
            Action::Fade => self.finish.faded,
            Action::Paper => self.page.paper.is_some(),
            Action::Key => self.page.keyed,
            Action::Site => self.plan.site.is_some(),
            Action::Conformations => self.models.has_every_conformation() == Some(true),
            Action::Superpose => self.models.are_superposed(),
            Action::Box => self.boxed,
            Action::Whole => self.models.are_whole() == Some(true),
            Action::Fit => self.models.are_fitted(),
            Action::Plots => self.plotted.is_some(),
            Action::Sequence => panels.sequence,
            Action::Parts => panels.parts,
            Action::Corner => panels.corner,
            Action::TogglePlay => self.playing,
            action if action.needs_a_map() => self.is_map_drawn(action),
            _ => false,
        }
    }

    /// Shows it as `first` says, from the next frame. An error says what it asks for that its files
    /// do not have; the rest is shown.
    pub fn begin(&mut self, first: First) -> Result<(), String> {
        match first {
            First::Look(look, maps) => {
                self.mapped = maps;
                self.add_scripts(&look.run);
                self.show(*look)
            }
            First::Session(session, path, scripts) => {
                self.show_session(&session, &path)?;
                self.add_scripts(&scripts);
                self.amiss(Vec::new())
            }
        }
    }

    /// Shows it as `look` says, from the next frame. An error says which of its parts are of
    /// nothing the file has; the rest is shown.
    pub fn show(&mut self, look: Look) -> Result<(), String> {
        let others = |m: &Model| (m.assembly, m.whole) != (look.assembly, look.whole);
        if self.models.each().iter().any(others) || look.superpose != self.models.are_superposed() {
            for k in 0..self.models.each().len() {
                let model = self.models.get_mut(k);
                model.whole = look.whole;
                model.show_assembly(look.assembly);
            }
            self.models.superpose(look.superpose);
            self.let_go();
            self.read();
        }
        let style = look.style.unwrap_or(self.scene.look().0);
        self.scene = Scene::of_all(style, look.colouring);
        self.scene.parts.extend(look.parts);
        self.scene.measures = look.measures;
        self.mapped.set_scale(look.scale);
        if self.is_coloured_by_potential() {
            let k = self.mapped.potential();
            let level = k.and_then(|k| look.maps.get(k)?.level);
            if level.is_none() {
                self.mapped.give_way();
            }
        }
        self.background = look.background.unwrap_or_default();
        self.finish = Finish {
            light: look.light.unwrap_or_default(),
            outlined: look.outlined,
            faded: look.faded,
        };
        self.page = Page {
            paper: look.paper,
            keyed: look.keyed,
        };
        self.boxed = look.boxed;
        let mut amiss = Vec::new();
        if let Some(by) = look.fit {
            let onto = Onto { frame: 0, by };
            match self.models.lay_frames(Some(&onto)) {
                Ok(()) => self.read(),
                Err(why) => amiss.push(format!("not laid over one another: {why}")),
            }
        }
        if look.beside != self.models.beside() {
            amiss.extend(self.smooth(look.beside).err());
        }
        self.plotted = look.plot.map(|of| (of, 0));
        self.replan();
        match self.plan.site.is_some() {
            true => self.turn_about_site(),
            false => self.hold_all(),
        }
        let selected = look.selected.map(|of| self.select(of.text()));
        amiss.extend(selected.and_then(Result::err));
        if self.is_coloured_by_potential() && self.mapped.potential().is_none() {
            amiss.push(maps::NO_POTENTIAL.into());
        }
        self.amiss(amiss)
    }

    /// An error where parts of the scene or measurements are of nothing there is, a line for each,
    /// and after them `more`.
    fn amiss(&self, more: Vec<String>) -> Result<(), String> {
        let parts = self.scene.parts.iter().zip(&self.plan.found);
        let amiss = parts.filter_map(|(part, found)| {
            let error = found.as_ref().err()?;
            Some(format!("{}: {error}", part.of.text()))
        });
        let measures = self.plan.measures.iter().filter_map(|m| m.clone().err());
        let amiss: Vec<String> = amiss.chain(measures).chain(more).collect();
        match amiss.is_empty() {
            true => Ok(()),
            false => Err(amiss.join("\n")),
        }
    }

    /// Finds where in the window the picture is, and in that the drawing: over the panels along the
    /// foot, and clear of the key.
    fn arrange(&mut self, world: &World) {
        let panels = [
            timeline::height,
            sequence::height,
            plots::height,
            prompt::height,
        ];
        let under: f32 = panels.iter().map(|height| height(world)).sum();
        self.room = Room::of(
            widgets::window(world),
            under,
            page::menu_height(world),
            self.page.paper,
            self.letters,
            key::size(self),
        );
    }

    /// Has the picture on `page`, and the key to the colours if that has it.
    fn set_page(&mut self, page: Page) {
        self.page = page;
        // What is about to be drawn otherwise has its key made then.
        if !self.is_stale() {
            self.make_key();
        }
    }

    /// Makes the key to the colours of what is drawn, if it is shown.
    fn make_key(&mut self) {
        if !self.page.keyed {
            (self.key, self.keyed) = (Vec::new(), None);
            return;
        }
        let potential = self.potential_keyed(self.is_beyond);
        let is_same = |of: &KeyedFor| {
            Arc::ptr_eq(&of.plan, &self.plan)
                && of.structure == self.structure
                && of.potential == potential
        };
        if self.keyed.as_ref().is_some_and(is_same) {
            return;
        }
        let (plan, t, polymer) = (&self.plan, &self.trajectory, &self.polymer);
        self.key = colour_key::of(plan, t, polymer, &self.structure, potential);
        self.keyed = Some(KeyedFor {
            plan: self.plan.clone(),
            structure: self.structure.clone(),
            potential,
        });
    }

    /// How it shows what it shows now.
    pub fn pose(&self) -> Pose {
        Pose {
            scene: self.scene.clone(),
            background: self.background,
            finish: self.finish,
            page: self.page,
            boxed: self.boxed,
            maps: self.mapped.shown().to_vec(),
            frame: self.frame,
            orbit: self.orbit,
            centre: self.centre,
        }
    }

    /// Shows what it shows as `pose` says, from the next frame; the frame if the trajectory has
    /// it, else the last. Its maps are read already ([`take_maps`](Self::take_maps)).
    pub fn set_pose(&mut self, pose: Pose) {
        self.scene = pose.scene;
        self.background = pose.background;
        self.finish = pose.finish;
        self.page = pose.page;
        self.boxed = pose.boxed;
        self.mapped.restore(&pose.maps);
        self.frame = pose.frame.min(self.trajectory.frames.count() - 1);
        self.orbit = pose.orbit;
        self.centre = pose.centre;
        self.replan();
    }

    /// What a picture of it is drawn from: the atoms with the first frame, which bonds and chains
    /// are found from, the frame shown and those the scene's selections are found in (not the rest
    /// of a long trajectory); and how they are shown.
    pub fn snapshot(&self) -> (Source, Pose) {
        let mut pose = self.pose();
        let last = self.trajectory.frames.count() - 1;
        let near = pose.maps.iter().filter_map(|m| m.contour.near.as_ref());
        let found_in = pose.scene.parts.iter().map(|part| part.frame);
        let found_in = found_in.chain(near.map(|(_, frame)| *frame));
        let found_in = found_in.chain([0, self.frame]).map(|frame| frame.min(last));
        let mut kept: Vec<usize> = found_in.collect();
        kept.sort_unstable();
        kept.dedup();
        let place = |frame: usize| kept.partition_point(|&k| k < frame.min(last));
        for part in &mut pose.scene.parts {
            part.frame = place(part.frame);
        }
        let near = pose.maps.iter_mut().filter_map(|m| m.contour.near.as_mut());
        near.for_each(|(_, frame)| *frame = place(*frame));
        pose.frame = place(self.frame);
        let copy = self.trajectory.with_frames(&kept);
        (Source::Memory(self.models.names(), Box::new(copy)), pose)
    }

    /// The same for a film: with every frame.
    pub fn whole(&self) -> (Source, Pose) {
        let copy = Box::new((*self.trajectory).clone());
        (Source::Memory(self.models.names(), copy), self.pose())
    }

    /// Selects the structure in place `k`: a click on its row of the list. A second lets it go.
    pub fn choose_structure(&mut self, k: usize) {
        let of = Selection::all().in_structure(&self.models.each()[k].called);
        if self.chosen_structure() == Some(k) {
            return self.select_nothing();
        }
        self.picks.clear();
        self.selected.say(Some((of, 0)));
    }

    /// Which structure, of several, is what is selected.
    pub fn chosen_structure(&self) -> Option<usize> {
        let (said, _) = self.selected.said()?;
        let named = |m: &Model| Selection::all().in_structure(&m.called) == *said;
        let k = self.models.each().iter().position(named)?;
        (self.models.each().len() > 1).then_some(k)
    }

    /// Opens the files at `paths` in place of what is shown: their atoms in the style chosen for
    /// them, framed afresh, nothing picked; the colouring kept. Or `beside` it, unless that is the
    /// molecule built in. They are watched from then on. If one cannot be read the view is left as
    /// it was, and the error says why. A session is shown as it was saved, once entries of archives
    /// it names are fetched.
    pub fn open(&mut self, paths: &[PathBuf], beside: bool) -> Result<(), String> {
        if paths.iter().any(|path| script::is_one(path)) {
            self.add_scripts(script::among(paths)?);
            return Ok(());
        }
        if let Some(path) = session::among(paths)? {
            if beside {
                return Err("a session is opened in place of what is shown: with O".into());
            }
            let session = Session::open(path)?;
            let missing = session.missing();
            if missing.is_empty() {
                return self.show_session(&session, path);
            }
            self.start_fetching(missing, Then::Session(path.into()));
            return Ok(());
        }
        // A map by itself is laid on the atoms shown; where there are none, it is all there is.
        let has_atoms = self.models.are_files() && !self.trajectory.elements.is_empty();
        let opened = crate::maps::among(paths, !has_atoms);
        if opened.others.is_empty() {
            return self.open_maps(&opened);
        }
        let files = match Files::among(&opened.others) {
            Ok(files) => files,
            Err(run) => {
                self.follow_run(&run, beside)?;
                return self.open_maps(&opened);
            }
        };
        let read = files.into_iter().map(|f| Model::new(Source::File(f)));
        let read: Vec<Model> = read.collect::<Result<_, _>>()?;
        self.mapped.read(&opened)?;
        if beside && self.models.are_files() {
            self.show_beside(read);
            return self.open_maps(&opened);
        }
        let mut read = read.into_iter();
        let Some(first) = read.next() else {
            return Ok(());
        };
        self.folder = folder_of(first.path());
        self.models = Models::new(first, read.collect());
        self.mapped.clear();
        self.mapped.open(&opened)?;
        (self.playing, self.frame) = (false, 0);
        self.plotted = self.plotted.take().map(|_| (Selection::all(), 0));
        self.let_go();
        (self.stops, self.stop, self.trip) = (Arc::default(), None, None);
        let colouring = self.scene.look().1;
        self.scene = Scene::default();
        self.read();
        self.new_document();
        self.scene = Scene::of_all(Style::default_for(&self.polymer), colouring);
        self.replan();
        self.frame_drawn();
        self.orbit = Orbit::framing(self.framed.1);
        self.note_opened();
        Ok(())
    }

    /// Shows the maps `opened` too.
    fn open_maps(&mut self, opened: &crate::maps::Opened) -> Result<(), String> {
        self.mapped.open(opened)?;
        self.frame_drawn();
        Ok(())
    }

    /// Opens the files of a `run` over the structure that is selected or, with none, the last whose
    /// atoms they are of: in place of its frames, or `after` the run it has. All that is drawn stays
    /// drawn so.
    fn follow_run(&mut self, run: &[PathBuf], after: bool) -> Result<(), String> {
        let k = self.models.follow(run, self.chosen_structure(), after)?;
        let name = self.models.each()[k].name.clone();
        self.surfaces.clear();
        if !after {
            (self.playing, self.frame) = (false, 0);
        }
        self.read();
        self.hold_all();
        self.notice = Some((name, NOTICE_SECONDS));
        Ok(())
    }

    /// Shows `models` beside what is shown, in the style and colours of everything; what was drawn
    /// another way stays so, and is not said of the new ones.
    fn show_beside(&mut self, models: Vec<Model>) {
        if let [alone] = &self.trajectory.structures[..] {
            let name = alone.name.clone();
            let parts = self.scene.parts.iter_mut();
            for part in parts.filter(|part| !part.of.is_all()) {
                part.of = part.of.in_structure(&name);
            }
            let measures = self.scene.measures.iter_mut();
            for atom in measures.flat_map(|m| &mut m.between) {
                *atom = atom.in_structure(&name);
            }
            let said = self.selected.said();
            if let Some((of, frame)) = said.map(|(of, frame)| (of.in_structure(&name), *frame)) {
                self.selected.say(Some((of, frame)));
            }
        }
        let usual = Style::default_for(&self.polymer);
        models.into_iter().for_each(|model| self.models.add(model));
        self.read();
        // A ligand's balls and sticks are not what a protein beside it is seen best in.
        let now = Style::default_for(&self.polymer);
        for part in self.scene.parts.iter_mut().filter(|part| part.of.is_all()) {
            if let Role::Drawn(style, _) = &mut part.role {
                *style = if *style == usual { now } else { *style };
            }
        }
        self.replan();
        self.hold_all();
    }

    /// What the HUD says of the file dialog, the entry being fetched or the picture being drawn,
    /// or of the last of them, for a while.
    pub fn notice(&self) -> Option<String> {
        if let Some((_, then)) = &self.choosing {
            return Some(match then {
                Then::Save | Then::SaveScript => "save: choosing a file…".into(),
                _ => "open: choosing files…".into(),
            });
        }
        if let Some((fetching, _)) = &self.fetching {
            return Some(format!("fetching {}…", fetching.describe()));
        }
        if self.picture.is_some() {
            return Some("picture: drawing…".into());
        }
        if let (Some(film), None) = (&self.film, &self.notice) {
            return Some(film.said());
        }
        self.notice.as_ref().map(|(text, _)| text.clone())
    }

    /// Starts fetching `entries`, for `then` to be done once they are there; unless some are being
    /// fetched.
    fn start_fetching(&mut self, entries: Vec<Entry>, then: Then) {
        if self.fetching.is_none() {
            self.fetching = Some((Fetching::start(entries), then));
        }
    }

    /// Does with the files at `paths` what they were chosen or fetched for.
    fn follow_on(&mut self, then: Then, paths: &[PathBuf]) -> Result<(), String> {
        match then {
            Then::Open => self.open(paths, false),
            Then::Beside => self.open(paths, true),
            Then::Session(path) => self.open(&[path], false),
            Then::These(paths, beside) => self.open(&paths, beside),
            Then::Save | Then::SaveScript => {
                let path = paths.first().cloned().ok_or("no file was chosen")?;
                match then {
                    Then::Save => self.save_in(session::named(path)?),
                    _ => self.save_script(&session::named_as(path, script::EXTENSION)?),
                }
            }
        }
    }

    /// Opens the entries once they are fetched; says why, if they are not.
    fn follow_fetching(&mut self) {
        let Some((done, then)) = self.fetching.take_if(|(f, _)| f.is_done()) else {
            return;
        };
        let opened = done.finish();
        let opened = opened.and_then(|paths| self.follow_on(then, &paths));
        let opened = opened.map(|()| Said::Nothing);
        self.end(opened.map_err(|e| format!("not fetched: {e}")));
    }

    /// Starts a picture of what is shown, at twice the window's size, unless one is being drawn;
    /// `cut_out`, with nothing behind it.
    fn start_picture(&mut self, world: &World, cut_out: bool) -> Result<(), String> {
        let [wide, high] = widgets::window(world);
        let scale = widgets::scale(world);
        let size = match self.page.paper {
            Some(paper) => paper.pixels(),
            None => still::picture_size((wide * scale, high * scale)),
        };
        let sheet = Sheet {
            size,
            paper: self.page.paper,
            transparent: cut_out,
            interface: false,
            text: settings::USUAL,
        };
        let out = still::free_path(&self.folder, &self.models.names(), "png");
        self.draw_picture(out, sheet, page::USUAL / high.max(1.0))
    }

    /// Opens the file dialog, unless it is open, for `then` to be done with the files chosen.
    fn start_choosing(&mut self, then: Then) {
        if self.choosing.is_none() {
            let beside = matches!(then, Then::Beside);
            self.choosing = Some((Choosing::start(&self.folder, beside), then));
        }
    }

    /// Opens the files chosen once the dialog closes, or saves in the one; says why, if it cannot.
    fn follow_choosing(&mut self) {
        let Some((done, then)) = self.choosing.take_if(|(c, _)| c.is_done()) else {
            return;
        };
        if let Some(Err(e)) = done.finish().map(|paths| self.follow_on(then, &paths)) {
            self.notice = Some((format!("open: {e}"), NOTICE_SECONDS));
        }
    }

    /// Takes in a finished picture, and lets the HUD's word on the last one lapse.
    fn follow_picture(&mut self, dt: f32) {
        if let Some((_, left)) = &mut self.notice {
            *left -= dt;
            if *left <= 0.0 {
                self.notice = None;
            }
        }
        if !self.picture.as_ref().is_some_and(Picture::is_done) {
            return;
        }
        let Some(picture) = self.picture.take() else {
            return;
        };
        let drawn = picture.finish();
        if drawn.is_err() {
            (self.record).let_go(|done| matches!(done, Command::Picture { .. }));
        }
        let drawn = drawn.map(|path| Said::Note(format!("picture: {}", path.display())));
        self.end(drawn.map_err(|e| format!("picture: not drawn: {e}")));
    }

    /// Whether what is on the screen is not yet what the view asks for: a surface, or a map's, is
    /// being made.
    pub fn is_behind(&self) -> bool {
        self.is_stale() || self.mapped.is_behind()
    }

    /// Whether the atoms on the screen, and what is drawn of them, are not yet what it asks for.
    pub fn is_stale(&self) -> bool {
        let is_there = |p: &Placed| p.frame == self.frame && p.light == self.finish.light;
        self.stale || !self.placed.as_ref().is_some_and(is_there)
    }

    /// Waits for the surface being made, if one is: the next frame shows it. For where no one
    /// watches meanwhile, and how many frames pass must not hang on how long it takes.
    pub fn wait_for_surface(&self) {
        self.skins.wait();
        self.mapped.wait();
    }

    /// What the view asks to be drawn.
    fn wanted(&self) -> Placed {
        Placed {
            plan: self.plan.clone(),
            frame: self.frame,
            centre: self.centre,
            light: self.finish.light,
        }
    }

    /// The light what is on the screen was drawn for: what is asked for now, but for the moments that
    /// takes to be drawn.
    pub fn light_drawn(&self) -> Light {
        let placed = self.placed.as_ref();
        placed.map_or(self.finish.light, |placed| placed.light)
    }

    /// What is on the screen: as drawn, its frame one the trajectory has, should it have been read
    /// again with fewer since; and its plan one of this trajectory's, should its atoms be others.
    fn on_screen(&self) -> Placed {
        let mut drawn = self.placed.clone().unwrap_or(self.wanted());
        drawn.frame = drawn.frame.min(self.trajectory.frames.count() - 1);
        if drawn.plan.hidden.len() != self.trajectory.elements.len() {
            drawn.plan = self.plan.clone();
        }
        drawn
    }

    /// Finds the contacts drawn of what is `on` the screen.
    fn find_contacts(&mut self, on: &Placed) {
        self.contacts.clear();
        if !on.plan.has_contacts() {
            return;
        }
        let trajectory = &self.trajectory;
        let chemistry = self
            .chemistry
            .get_or_insert_with(|| Chemistry::of(trajectory, &self.polymer, &self.bonds));
        let now = trajectory.frames.at(on.frame);
        self.contacts = on.plan.contacts(chemistry, now.exact());
    }

    /// Atom `atom`'s ball where it is on the screen; none where that frame does not have it.
    pub fn ball(&self, atom: u32) -> Option<Ball> {
        let on = self.on_screen();
        let ball = on.plan.ball(&self.trajectory, on.frame, on.centre, atom);
        ball.centre.iter().all(|v| v.is_finite()).then_some(ball)
    }

    /// What is drawn as `placed` says as balls and sticks, and the atoms that lets be picked.
    fn shapes(&self, placed: &Placed) -> gizmol_core::style::Shapes {
        let (t, polymer) = (&self.trajectory, &self.polymer);
        placed
            .plan
            .shapes(t, &self.bonds, polymer, placed.frame, placed.centre)
    }

    /// The molecular surfaces of this frame, about what is drawn at the origin, and whether each is
    /// seen through. None while one is being made, which this begins.
    fn surfaces_drawn(&mut self) -> Option<Vec<(Skin, bool)>> {
        let plan = &self.plan;
        let potential = self.mapped.painted();
        let by = |colouring| {
            potential
                .clone()
                .filter(|_| colouring == Colouring::Potential)
        };
        let wanted = plan.surfaces.iter().map(|skin| Wanted {
            of: Of {
                loaded: self.loaded,
                frame: self.frame,
                round: skin.round.clone(),
            },
            paint: Paint {
                colouring: plan.look(skin.part).1,
                potential: by(plan.look(skin.part).1),
                shown: skin.shown.clone(),
                shaded: self.finish.light == Light::Soft,
                centre: self.centre,
            },
        });
        let wanted: Vec<Wanted> = wanted.collect();
        if wanted.is_empty() {
            return Some(Vec::new());
        }
        let (t, polymer) = (&self.trajectory, &self.polymer);
        let skins = self.skins.get(
            &wanted,
            |of| surface::spheres(t, &of.round, of.frame),
            |paint| paint.colouring.atoms(t, polymer),
            draw::spacing_for(t.elements.len()),
        )?;
        let see_through = |part: usize| plan.look(part).0 == Style::SeeThrough;
        let parts = plan.surfaces.iter().map(|skin| see_through(skin.part));
        Some(skins.into_iter().zip(parts).collect())
    }

    /// Whether a file is shown, not the molecule built in.
    pub fn shows_a_file(&self) -> bool {
        self.models.are_files()
    }

    /// Whether it draws proteins, DNA and RNA as ribbons.
    pub fn has_ribbons(&self) -> bool {
        self.plan.ribbons.iter().any(Option::is_some)
    }

    /// The cartoon's ribbons and tubes of this frame, about what is drawn at the origin; notes their
    /// helices and strands, which the HUD names.
    fn ribbons_drawn(&mut self) -> TriMesh {
        let (t, polymer) = (&self.trajectory, &self.polymer);
        self.structure = secondary::assign(t, polymer, self.frame);
        // A nucleotide counted twice: its stretch of tube, and its rung, which is at most as
        // many triangles again.
        let monomers = polymer.residue_count() + 2 * polymer.nucleotide_count();
        let drawn: Vec<bool> = self.plan.ribbons.iter().map(Option::is_some).collect();
        cartoon::ribbons(
            t,
            polymer,
            &self.structure,
            &drawn,
            self.frame,
            self.centre,
            draw::resolution_for(monomers),
        )
    }

    /// What is in the way of the light all round it: what is drawn, but for a surface that is seen
    /// through. One that is not stands there as its atoms.
    fn sky(&self, shapes: &Shapes, ribbons: &TriMesh) -> Sky {
        let mut balls = shapes.balls.clone();
        balls.extend(shapes.sticks.iter().flat_map(Stick::beads));
        let skins = self.plan.surfaces.iter();
        let solid = skins.filter(|skin| self.plan.look(skin.part).0 != Style::SeeThrough);
        for skin in solid {
            let shown = |atom: u32| skin.shown.as_ref().is_none_or(|s| s[atom as usize]);
            let spheres = surface::spheres(&self.trajectory, &skin.round, self.frame);
            let spheres = spheres.into_iter().filter(|sphere| shown(sphere.atom));
            balls.extend(spheres.map(|sphere| sphere.about(self.centre)));
        }
        Sky::over(&balls, ribbons)
    }

    /// Takes in how far the frame shown reaches: of a run read as it is played, what the camera holds
    /// was found in the first.
    fn reach_out(&mut self) {
        let now = self.trajectory.frames.at(self.frame);
        let (middle, reach) = &mut self.extent;
        let cell = now.cell.filter(|_| self.boxed);
        let corners = cell.map_or(Vec::new(), |cell| cell.outline().concat());
        let points = now.positions.iter().chain(&corners);
        let farthest = points.map(|p| distance(*p, *middle)).fold(0.0, f64::max);
        *reach = reach.max(farthest as f32);
    }

    /// The text in the corner.
    pub fn hud(&self) -> Entity {
        self.hud
    }

    fn play(&mut self, dt: f32) {
        if !self.playing {
            return;
        }
        // Where each frame's surface takes longer to make than the frame lasts, the frames that
        // pass meanwhile are left out: played at its pace, and none drawn half.
        let steps = self.pace.pass(dt, !self.is_behind());
        let frames = &self.trajectory.frames;
        self.frame = (self.frame + steps) % frames.count();
        frames.ahead((self.frame + self.pace.next()) % frames.count());
    }
}

/// Builds the scene for what `sources` name, one at least. One that cannot be read is an error; once
/// read, it is watched, and a later version that cannot be read leaves the last one shown.
pub fn setup(
    world: &mut World,
    font: FontId,
    sources: impl IntoIterator<Item = Source>,
) -> Result<(), String> {
    setup_on(world, font, Models::read(sources)?);
    make_ready(world);
    Ok(())
}

/// The same with `models`, and nothing drawn yet: the first frame draws it, or [`make_ready`], as it is
/// asked for by then.
pub fn setup_on(world: &mut World, font: FontId, models: Models) {
    let folder = folder_of(models.each()[0].path());
    let camera = world.spawn_bundle(CameraBundle {
        primary: true,
        ..Default::default()
    });
    // Not the engine's sun: a molecule is read better without cast shadows, which darken the atoms
    // behind others without saying anything about where they are (the engine's ambient occlusion
    // does that). A `Generic` light casts none, so the shadow passes are not drawn at all.
    let lamp = world.spawn_bundle((
        Transform::new(Vec3::ZERO),
        GlobalTransform::default(),
        DirectionalLight::new(Vec3::ONE, Light::default().lamp(), LightRole::Generic),
    ));
    let hud = world.spawn_bundle((Text::pinned(
        "",
        font,
        hud::LETTERS,
        TextAnchor::TopLeft,
        Vec2::ZERO,
    ),));
    let mut view = View {
        models,
        history: History::default(),
        document: 0,
        documents: 0,
        saved: BTreeMap::new(),
        last: None,
        trajectory: Arc::new(Trajectory::single("", Vec::new(), Vec::new())),
        unknown: Vec::new(),
        bonds: Vec::new(),
        contacts: Vec::new(),
        chemistry: None,
        is_of_several: false,
        polymer: Polymer::default(),
        structure: Vec::new(),
        skins: Skins::default(),
        surfaces: Vec::new(),
        scene: Scene::default(),
        plan: Arc::new(Plan::default()),
        selected: Selected::default(),
        dotted: (0, 0),
        drawn: 0,
        background: Background::default(),
        finish: Finish::default(),
        page: Page::default(),
        depths: (0.0, 1.0),
        boxed: false,
        plotted: None,
        legend: Vec::new(),
        key: Vec::new(),
        is_beyond: false,
        keyed: None,
        drawing: Drawing::new(world),
        picks: Picks::default(),
        loaded: 0,
        room: Room::of(widgets::window(world), 0.0, None, None, 1.0, [0.0; 2]),
        on_panel: false,
        marks: Marks::new(world, font),
        notes: Notes::new(world, font),
        mapped: Mapped::default(),
        noted: (0, false, Background::default()),
        outline: Outline::new(world),
        inked_for: None,
        letters: 1.0,
        frame: 0,
        playing: false,
        pace: Pace::default(),
        orbit: Orbit::framing(0.0),
        camera,
        centre: [0.0; 3],
        framed: ([0.0; 3], 0.0),
        extent: ([0.0; 3], 0.0),
        stale: true,
        placed: None,
        lamp,
        hud,
        text: true,
        folder,
        picture: None,
        film: None,
        stops: Arc::default(),
        stop: None,
        trip: None,
        record: Record::default(),
        opened: BTreeMap::new(),
        log: Log::default(),
        script: Script::default(),
        ended: None,
        table: None,
        choosing: None,
        fetching: None,
        notice: None,
        moved: 0.0,
        grip: None,
        last_click: None,
    };
    view.read();
    view.scene = Scene::of_all(Style::default_for(&view.polymer), Colouring::default());
    view.replan();
    view.frame_drawn();
    view.orbit = Orbit::framing(view.framed.1);
    view.note_opened();
    world.insert_resource(view);
}

/// Makes the menus and the panels about what is drawn, for [`update`] to keep up with it.
pub fn setup_panels(world: &mut World, font: FontId) {
    sequence::setup(world, font);
    plots::setup(world, font);
    timeline::setup(world, font);
    prompt::setup(world, font);
    parts::setup(world, font);
    menu::setup(world, font);
    page::setup(world);
}

/// Has what the window of `world` shows be kept for the next time, from now on.
pub fn keep_last(world: &mut World) {
    let folder = dirs::config_dir().map(|folder| folder.join("gizmol"));
    if let Some(mut view) = world.get_resource_mut::<View>() {
        view.last = folder.map(|folder| Last::begin(&folder));
    }
}

/// One frame: a reloaded file, the keys, the mouse, the playback, then the drawing.
pub fn update(world: &mut World, _state: &mut SimpleSceneState, dt: f32, input: &Input) {
    let Some(mut view) = world.remove_resource::<View>() else {
        return;
    };
    if view.models.poll(dt) {
        view.read_again();
    }
    if view.mapped.poll(dt) {
        view.frame_drawn();
    }

    settings::fit(world);
    let cursor = input.mouse_position();
    // The same among the panels.
    let scale = widgets::scale(world);
    let at = (cursor.0 / scale, cursor.1 / scale);
    let on_menu = menu::covers(world, at);
    if !menu::is_typing(world) && !prompt::is_typing(world) && !menu::is_open(world) {
        view.steer(world, input, dt);
    }
    follow_menu(world, &mut view, input, on_menu);
    prompt::update(world, &mut view, input);
    view.follow_picture(dt);
    view.follow_film();
    view.follow_choosing();
    view.follow_fetching();
    view.play(dt);
    view.travel(dt);
    view.follow_table();
    view.follow_script(world);
    view.keep_last(dt);
    // A gesture begun on the menus or the sequence panel is theirs: it neither moves the camera nor
    // picks.
    let over_panel = on_menu
        || parts::covers(world, at)
        || prompt::covers(world, at)
        || plots::covers(world, at)
        || timeline::covers(world, at)
        || sequence::covers(world, at);
    let buttons = [mouse::LEFT, mouse::RIGHT, mouse::MIDDLE];
    if buttons.map(|b| input.is_mouse_button_just_pressed(b)) != [false; 3] {
        view.moved = 0.0;
        view.on_panel = over_panel;
    }
    // The right or the middle button moves the view, and so does the left with Shift, for a
    // touchpad; the left alone turns it.
    let [left, right, middle] = buttons.map(|b| input.is_mouse_button_pressed(b) && !view.on_panel);
    let shift = shifting(input);
    if left || right || middle {
        // (how far the mouse went, whatever the screen's density)
        let (dx, dy) = input.mouse_delta();
        view.moved += dx.abs() + dy.abs();
        // Whoever takes hold of it has it.
        view.trip = None;
        if right || middle || shift {
            let from = view.grip.replace(cursor).unwrap_or(cursor);
            view.slide(world, from, cursor);
        } else {
            view.grip = None;
            view.orbit.drag(dx, dy);
        }
    } else {
        view.grip = None;
    }
    // A press let go about where it began is a click: it picks the atom under the cursor, or,
    // on nothing, lets the picked ones go; two quick ones turn the camera about the atom.
    if let Some(last) = &mut view.last_click {
        last.ago += dt;
    }
    let released = input.is_mouse_button_just_released(mouse::LEFT);
    if released && !view.on_panel && view.moved < CLICK_TRAVEL {
        match pointed(world, &view) {
            Some(atom) if commanding(input) => view.gather(atom),
            atom => view.click(atom),
        }
    }
    let notches = input.mouse_scroll();
    if notches != 0.0 && !over_panel && !(commanding(input) && view.turn_level(notches)) {
        view.orbit.zoom(notches);
        view.trip = None;
    }
    view.follow_selection();
    let pointer = sequence::Pointer {
        pressed: input
            .is_mouse_button_just_pressed(mouse::LEFT)
            .then(|| sequence::covers(world, at)),
        held: input.is_mouse_button_pressed(mouse::LEFT),
        adding: commanding(input),
    };
    sequence::update(world, &mut view, pointer);
    let pointer = widgets::Pointer {
        at,
        pressed: input.is_mouse_button_just_pressed(mouse::LEFT) && !on_menu,
        held: input.is_mouse_button_pressed(mouse::LEFT),
        adding: commanding(input),
    };
    parts::update(world, &mut view, pointer);
    plots::update(world, &mut view, pointer);
    timeline::update(world, &mut view, pointer);
    view.history.follow(view.state());

    refresh(world, &mut view);
    key::update(world, &view);
    page::update(world, &view.room, &view.page, view.background);
    world.insert_resource(view);
    sync_transforms(world);
}

/// The symbols of the elements of `t`'s atoms that the table has no radius or colour of.
fn unknown_in(t: &Trajectory) -> Vec<&'static str> {
    let atoms = t.elements.iter().enumerate();
    let unknown = atoms.filter(|&(i, element)| !element.has_data() && !t.is_massless(i));
    let mut unknown: Vec<&str> = unknown.map(|(_, element)| element.symbol()).collect();
    unknown.sort_unstable();
    unknown.dedup();
    unknown
}

/// The sphere `(centre, radius)`, or where it does not hold all of `points`, one that does.
fn with_points((centre, radius): ([f64; 3], f64), points: &[[f64; 3]]) -> ([f64; 3], f64) {
    let farthest = |from: [f64; 3]| {
        let apart = points.iter().map(|p| distance(*p, from));
        apart.fold(0.0, f64::max)
    };
    if farthest(centre) <= radius {
        return (centre, radius);
    }
    let sum = points
        .iter()
        .fold([0.0; 3], |sum, p| [0, 1, 2].map(|k| sum[k] + p[k]));
    let middle = sum.map(|v| v / points.len() as f64);
    let reach = farthest(middle).max(distance(middle, centre) + radius);
    (middle, reach)
}

/// Whether Shift is held.
fn shifting(input: &Input) -> bool {
    let keys = [KeyCode::ShiftLeft, KeyCode::ShiftRight];
    keys.iter().any(|&k| input.is_key_pressed(k as u32))
}

/// Whether Ctrl is held, or the Mac's Command: a click then adds to what is selected, and a key
/// does what it does with them.
fn commanding(input: &Input) -> bool {
    let keys = [
        KeyCode::ControlLeft,
        KeyCode::ControlRight,
        KeyCode::SuperLeft,
        KeyCode::SuperRight,
    ];
    keys.iter().any(|&k| input.is_key_pressed(k as u32))
}

/// Which of the panels are shown, for their menu to mark.
#[derive(Clone, Copy)]
struct Panels {
    sequence: bool,
    parts: bool,
    corner: bool,
}

impl Panels {
    fn of(world: &World) -> Panels {
        Panels {
            sequence: sequence::is_shown(world),
            parts: parts::is_shown(world),
            corner: !settings::is_brief(world),
        }
    }
}

/// The keys and the menus: what they ask for done.
fn follow_menu(world: &mut World, view: &mut View, input: &Input, on_menu: bool) {
    // While an identifier or a selection is typed, its letters are not keys.
    let typing = menu::is_typing(world) || prompt::is_typing(world);
    let open = menu::is_open(world);
    if open && !on_menu && input.is_mouse_button_just_pressed(mouse::LEFT) {
        menu::close(world);
    }
    let held = Held::now(commanding(input), shifting(input));
    let steered = match typing {
        true => menu::Key::Free,
        false => menu::steer(world, input),
    };
    let is_free = !typing && matches!(steered, menu::Key::Free);
    if let menu::Key::Does(action) = steered {
        view.perform(world, action);
    }
    let turns = |key: KeyCode| controls::TURNING.iter().any(|(turning, _)| *turning == key);
    for binding in BINDINGS.iter().filter(|_| is_free) {
        if !input.is_key_just_pressed(binding.key as u32) || !binding.is_with(held) {
            continue;
        }
        // (with Shift, an arrow has turned the camera)
        if shifting(input) && turns(binding.key) {
            continue;
        }
        // A menu is closed by any key, and by Escape alone nothing more.
        menu::close(world);
        if !(open && binding.key == KeyCode::Escape) {
            view.perform(world, binding.action);
        }
    }
    let panels = Panels::of(world);
    let several = view.trajectory.frames.count() > 1;
    let has_map = !view.mapped.shown().is_empty();
    let is_for = |action: Action| match action {
        action if action.needs_frames() => several,
        action if action.needs_a_map() => has_map,
        _ => true,
    };
    view.follow_selection();
    let selected = view.selected().map_or("", |found| found.of.text());
    match menu::update(world, is_for, selected, |a| view.is_on(a, panels)) {
        Some(Asked::Do(action)) => view.perform(world, action),
        Some(Asked::Fetch { entries, beside }) => {
            let then = if beside { Then::Beside } else { Then::Open };
            view.start_fetching(entries, then);
        }
        Some(Asked::Paper(text)) => match text.as_str() {
            "" => view.page.paper = None,
            text => match Paper::read(text) {
                Ok(paper) => view.page.paper = Some(paper),
                Err(error) => {
                    view.notice = Some((error, NOTICE_SECONDS));
                    menu::type_paper(world, text.into());
                }
            },
        },
        Some(Asked::Select(text)) => {
            if let Err(error) = view.select(&text) {
                view.notice = Some((error, NOTICE_SECONDS));
                menu::type_selection(world, Some(text));
            }
        }
        Some(Asked::Unknown(typed)) => {
            let text = format!(
                "{typed}: not an identifier; one is like 4HHB (the PDB) or P69905 (UniProt)"
            );
            view.notice = Some((text, NOTICE_SECONDS));
        }
        None => {}
    }
}

/// Draws what the view asks for before the next frame, waiting for a surface if it has to be made
/// first: for a picture, which no one watches being drawn.
pub fn make_ready(world: &mut World) {
    let Some(mut view) = world.remove_resource::<View>() else {
        return;
    };
    refresh(world, &mut view);
    while view.is_behind() {
        view.wait_for_surface();
        refresh(world, &mut view);
    }
    world.insert_resource(view);
    sync_transforms(world);
}

/// Brings the drawing, the camera and the text up to the view.
fn refresh(world: &mut World, view: &mut View) {
    view.follow_selection();
    view.follow_potential();
    if view.is_stale() {
        redraw(world, view);
    }
    view.show_maps(world);
    view.arrange(world);
    aim(world, view);
    let picked: Vec<Option<Ball>> = view.picks.atoms().iter().map(|&a| view.ball(a)).collect();
    let ink = view.background.ink();
    view.marks
        .show(world, &picked, view.orbit.rotation() * Vec3::X, ink);
    let background = view.inked_for.unwrap_or(view.background);
    let noted = (view.drawn, view.boxed, background);
    if view.noted != noted {
        view.noted = noted;
        let on = view.on_screen();
        view.find_contacts(&on);
        let measures = view.scene.measures.iter().map(|m| m.on);
        let (system, at) = ((&*view.trajectory, &*on.plan), (on.frame, on.centre));
        let lines = (measures, &view.contacts[..]);
        view.notes
            .take_in(world, system, lines, at, background.ink());
        let cell = view.trajectory.frames.at(on.frame).cell;
        let cell = cell.filter(|_| view.boxed);
        view.outline
            .show(world, cell.as_ref(), on.centre, background.ink());
    }
    view.notes.show(world, background.ink(), view.room.scale);
    let dotted = (view.selected.version(), view.drawn);
    if view.dotted != dotted {
        view.dotted = dotted;
        let plan = view.on_screen().plan;
        let found = view.selected.found();
        let dots = found.map(|f| selected::dots(f, &plan, &view.polymer, |atom| view.ball(atom)));
        view.marks.show_selected(world, &dots.unwrap_or_default());
    }
    let text = if view.text {
        hud::text(world, view, settings::is_brief(world))
    } else {
        String::new()
    };
    hud::show(world, view.hud, text, ink);
}

/// Draws what the view asks for in place of what is on the screen. A surface not made yet leaves
/// that as it is, all of it, until it is.
fn redraw(world: &mut World, view: &mut View) {
    let Some(surfaces) = view.surfaces_drawn() else {
        return;
    };
    let wanted = view.wanted();
    let shapes = view.shapes(&wanted);
    let (t, plan) = (&view.trajectory, &view.plan);
    let colours = plan.atom_colours(t, &view.polymer);
    let legends = plan.drawing().into_iter().map(|part| plan.look(part).1);
    let is_beyond = surfaces.iter().any(|(skin, _)| skin.is_beyond);
    view.is_beyond = is_beyond;
    let legends = legends.filter_map(|c| match c {
        Colouring::Potential => Some(view.potential_said(is_beyond)),
        c => c.legend(t),
    });
    let mut legend: Vec<String> = legends.collect();
    legend.sort();
    legend.dedup();
    view.legend = legend;
    view.structure.clear();
    let ribbons = match view.has_ribbons() {
        true => view.ribbons_drawn(),
        false => TriMesh::default(),
    };
    let sky = (wanted.light == Light::Soft).then(|| view.sky(&shapes, &ribbons));
    view.drawing.set_light(world, wanted.light);
    view.drawing.show(world, &shapes, &colours, sky.as_ref());
    let of_residues = match ribbons.is_empty() {
        true => Vec::new(),
        false => {
            let (t, polymer) = (&view.trajectory, &view.polymer);
            view.plan.residue_colours(t, polymer, &view.structure)
        }
    };
    view.drawing
        .show_ribbons(world, &ribbons, &of_residues, sky.as_ref());
    view.make_key();
    view.drawing.show_surfaces(world, &surfaces);
    view.reach_out();
    let meshes = surfaces.into_iter().map(|(skin, see)| (skin.mesh, see));
    view.surfaces = meshes.collect();
    (view.stale, view.placed) = (false, Some(wanted));
    view.drawn += 1;
}

/// The atom under the cursor, as drawn: the first ball the ray from the camera through it meets,
/// or, in a cartoon, the alpha carbon its ribbon passes through there; on a surface, the atom
/// whose surface it is there — on a see-through one, if there is nothing inside it there.
fn pointed(world: &World, view: &View) -> Option<u32> {
    let ray = gizmo::pointer::cursor_ray(world)?;
    let (origin, direction) = (ray.origin.to_array(), ray.direction.to_array());
    let ball = pick::first_hit(view.shapes(&view.on_screen()).pickable(), origin, direction);
    let nearest = |see_through: bool| {
        let surfaces = view.surfaces.iter().filter(|s| s.1 == see_through);
        let hits = surfaces.filter_map(|(mesh, _)| mesh.first_hit(origin, direction));
        hits.min_by(|a, b| a.distance.total_cmp(&b.distance))
    };
    let solid = match (ball, nearest(false)) {
        (Some(ball), Some(skin)) if skin.distance < ball.distance => Some(skin),
        (ball, skin) => ball.or(skin),
    };
    solid.or_else(|| nearest(true)).map(|hit| hit.atom)
}

/// Puts the camera on its orbit, and the light just above and beside it: what faces the viewer
/// is lit, however the system is turned.
fn aim(world: &mut World, view: &mut View) {
    let rotation = view.orbit.rotation();
    // About the point the view is centred on, wherever that is in the drawing on the screen.
    let drawn = view.on_screen().centre;
    let about = Vec3::from([0, 1, 2].map(|k| (view.centre[k] - drawn[k]) as f32));
    {
        let mut transforms = world.query_mut::<&mut Transform>();
        if let Some(mut t) = transforms.get_mut(view.camera) {
            t.position = about + view.orbit.eye_for(view.room.place);
            t.rotation = rotation;
        }
        if let Some(mut t) = transforms.get_mut(view.lamp) {
            t.rotation = rotation * Quat::from_rotation_y(0.35) * Quat::from_rotation_x(-0.45);
        }
        let mut lights = world.query_mut::<&mut DirectionalLight>();
        if let Some(mut light) = lights.get_mut(view.lamp) {
            light.intensity = view.light_drawn().lamp();
        }
    }
    // The near plane just before what is held — a site, else everything — so a site deep in a
    // protein is seen through the ribbons in front of it, as PyMOL's and Mol*'s clipping does;
    // for everything nothing is in front, and depth is finer for it. The far plane behind it
    // all, however far the camera is drawn back, and wherever the view was moved.
    let forward = rotation * Vec3::NEG_Z;
    let depth = |point: [f64; 3]| {
        let from_centre = Vec3::from([0, 1, 2].map(|k| (point[k] - view.centre[k]) as f32));
        view.orbit.away(view.room.place) + from_centre.dot(forward)
    };
    let (held, reach) = view
        .plan
        .site
        .as_ref()
        .map_or(view.extent, |s| (s.centre, s.radius as f32));
    let near = (depth(held) - reach - CLIP_MARGIN).max(NEAREST);
    let far = depth(view.extent.0) + view.extent.1 + CLIP_MARGIN;
    let depths = (near + CLIP_MARGIN, depth(held) + reach);
    if let Some(mut camera) = world.query_mut::<&mut Camera>().get_mut(view.camera) {
        camera.near = near;
        camera.far = far.max(near + 1.0);
        camera.exposure = EXPOSURE;
        camera.clear_color = Some(view.background.clear());
    }
    view.depths = depths;
    let [wide, high] = window_pixels(world);
    let half = HALF_FOV.tan();
    let seen = Seen {
        eye: about + view.orbit.eye_for(view.room.place),
        forward,
        corner: (half * (1.0 + (wide / high).powi(2)).sqrt()).atan(),
        pixels: high / (2.0 * half),
    };
    // (what no one watches being drawn has no text)
    view.drawing.follow(world, seen, !view.text);
}

/// The window's width and height, pixels; a usual one's, where there is none yet.
fn window_pixels(world: &World) -> [f32; 2] {
    let window = world.get_resource::<WindowInfo>();
    window.map_or([1280.0, 800.0], |w| [w.width, w.height].map(|s| s.max(1.0)))
}
