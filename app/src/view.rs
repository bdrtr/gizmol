//! The viewer's state and its frame: a trajectory drawn in a style, played frame by frame, and
//! read again whenever its file changes — so a running simulation can be watched as it writes.
//!
//! Each frame [`update`] takes in what changed (a reloaded file, keys, the mouse), then
//! [`refresh`](drawn::refresh) brings the drawing up to date when the atoms, bonds, style or frame
//! changed. A click picks the atom under the cursor; the picked atoms are marked ([`Marks`]) and
//! measured in the HUD; a double click turns the camera about the atom, and a drag of the right
//! button moves the view. What is drawn is a list ([`Scene`]): with something selected
//! ([`Selected`]), as the residues of the atoms picked are, a style or a colouring is for it alone,
//! over the rest's. N narrows the drawing to the residues around it and turns the camera about
//! them; H hides it. P draws what is shown into a picture ([`still::Picture`]) while the window
//! goes on; O opens another file ([`Choosing`], [`View::open`]), and F fetches an entry of an
//! archive ([`Fetching`]). What keys do, the menus do too ([`menu`]). What it has of maps is in
//! [`maps`].
//!
//! The methods of [`View`] are in modules of what they are about: [`sessions`] (undo, sessions,
//! what is kept for the next time), [`system`] (the trajectory shown), [`files`], [`selection`],
//! [`lists`] (the panels' rows), [`actions`] (keys and menus), [`pose`] (how it shows it),
//! [`drawn`], [`eye`] (the camera), [`pointer`](mod@pointer) (the mouse), [`commands`],
//! [`errands`], [`documents`], [`tour`] and [`maps`].

mod actions;
mod clusters;
mod commands;
mod displaced;
mod documents;
mod drawn;
mod errands;
mod eye;
mod files;
mod fit;
mod lists;
mod maps;
mod modes;
mod pointer;
mod pose;
mod rooms;
mod selection;
mod sessions;
mod sharing;
mod system;
mod touching;
mod tour;
mod trust;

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
use gizmol_core::contacts::{Chemistry, Contact, Joining, Shares, Which};
use gizmol_core::contour::Asked as AskedOfMap;
use gizmol_core::crystal::Around;
use gizmol_core::density;
use gizmol_core::ensemble::Ensemble;
use gizmol_core::key::{self as colour_key, Entry as KeyEntry};
use gizmol_core::mesh::TriMesh;
use gizmol_core::model::distance;
use gizmol_core::morph;
use gizmol_core::notes::{Measured, Naming};
use gizmol_core::paper::Paper;
use gizmol_core::pick::{self, Picks};
use gizmol_core::polymer::Polymer;
use gizmol_core::scene::{Part, Plan, Role, Scene};
use gizmol_core::secondary::{self, Secondary};
use gizmol_core::select::{self, SelectError, Selection};
use gizmol_core::site;
use gizmol_core::sky::Sky;
use gizmol_core::solid;
use gizmol_core::style::{Ball, Shapes, Stick, Style};
use gizmol_core::superpose::By;
use gizmol_core::values::Given;
use gizmol_core::whole::Unmade;
use gizmol_core::writing::{self, Format};
use gizmol_core::{bonds, surface, Trajectory};

use crate::background::{Background, EXPOSURE};
use crate::bends::{self, Angles};
use crate::command::Command;
use crate::controls::{self, Action, Choice, Held, BINDINGS};
use crate::draw::{self, Drawing};
use crate::fetch::{Entry, Fetching};
use crate::film::Film;
use crate::finish::{Finish, Light};
use crate::history::{History, State, Way};
use crate::hud;
use crate::key;
use crate::last::Last;
use crate::marks::Marks;
use crate::measuring::{Counted, Course};
use crate::menu::{self, Asked};
use crate::modelling;
use crate::models::{folder_of, Files, Model, Models, Onto, Source};
use crate::notes::Notes;
use crate::open::Choosing;
use crate::orbit::{Orbit, Place};
use crate::outline::Outline;
use crate::pace::Playback;
use crate::page::{self, Page, Room};
use crate::parts;
use crate::plots;
use crate::prompt::{self, Log};
use crate::record::{self, Record};
use crate::script::{self, Outcome, Said, Script};
use crate::selected::{self, Found, Selected};
use crate::sequence;
use crate::session::{self, Session};
use crate::settings;
use crate::skin::{Of, Paint, Skin, Skins, Wanted};
use crate::still::{self, Picture, Sheet};
use crate::tabling::{Grouping, Tabling};
use crate::timeline;
use crate::tour::{Stop, Trip};
use crate::widgets;
use crate::writing::{Dense, Morphed, Shown, Writing};

pub use clusters::Clustered;
use displaced::Displacing;
use documents::Documents;
use drawn::Placed;
pub use drawn::{make_ready, ready};
use errands::{Errands, Then};
pub use eye::Eye;
use fit::Fitting;
pub use maps::Mapped;
pub use modes::{Arrows, Swayed, STEPS};
use pointer::Gesture;
use pose::KeyedFor;
pub use pose::{First, Look, Pose};
use sharing::Sharing;
pub use touching::Touching;
pub use trust::Trust;

/// Why nothing was done that is done to what is selected.
const NOTHING_SELECTED: &str = "nothing is selected yet: click an atom, or say it in words with W";

/// How long the HUD says where a picture went, seconds.
const NOTICE_SECONDS: f32 = 8.0;

/// What is said where something needs several frames.
const NO_RUN: &str = "there is one frame here, and no run";
/// The most frames drawn at once where it is not said which.
const AT_ONCE: usize = 50;

/// How many frames on either side there may be in the mean a frame is drawn as: none, for each as it
/// is.
const BESIDE: [usize; 7] = [0, 1, 2, 3, 5, 10, 15];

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

/// The scene, kept as a resource.
pub struct View {
    /// The structures shown, and where they are from.
    models: Models,
    /// The steps made, for undo and redo.
    history: History,
    /// Which of the things opened one in place of another this is, the files their sessions are in,
    /// and where the camera was when the files of each were opened.
    documents: Documents,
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
    /// The base pairs drawn.
    pairs: Vec<gizmol_core::base_pairs::Pair>,
    /// The polyhedra drawn.
    polyhedra: Vec<gizmol_core::polyhedra::Polyhedron>,
    /// The validation report read from a file of one's own, where one was: it is asked in place of the
    /// entry's.
    validated: Option<PathBuf>,
    /// What contacts are found by, once any are drawn.
    chemistry: Option<Arc<Chemistry>>,
    /// In how much of the run each of them is there.
    shares: Sharing,
    /// The pockets drawn.
    rooms: rooms::Rooms,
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
    /// Whether the box of the frame shown is drawn, if it has one.
    pub boxed: bool,
    /// What the plots are of and the frame its distances are measured in, while they are shown.
    pub plotted: Option<(Selection, usize)>,
    /// How far a prediction trusts where its parts lie to one another, while that is shown.
    pub trust: Option<Trust>,
    /// Which angles of its residues are plotted, if they are; never with that.
    pub bends: Option<Angles>,
    /// What the contact map is of, if it is shown; never with those.
    pub touching: Option<Touching>,
    /// The residues it is of, as they were found last.
    contact_rows: touching::Rows,
    /// What the clusters of the run are by, if they are shown; never with those.
    pub clustered: Option<Clustered>,
    /// Whether the interfaces between the chains are shown.
    pub interfaces: bool,
    /// Which of the run's motions are shown, if they are.
    pub moved: Option<Swayed>,
    /// The motion that is drawn on the molecule as arrows, if one is.
    arrows: Option<Arrows>,
    /// What the helices and strands of the run are shown of, if they are, its distances measured in a frame.
    pub folded: Option<(Selection, usize)>,
    /// How well what is shown fits the density it is shown with, where something is coloured by that.
    fitting: Fitting,
    /// How far its residues lie from their like in the first structure, where something is coloured by that.
    displacing: Displacing,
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
    /// How many times a trajectory has been loaded: what the sequence panel watches to read its
    /// chains again.
    pub loaded: u64,
    /// Where in the window the picture is, over the panels along its foot: the molecule is in the
    /// middle of that.
    pub room: Room,
    /// Their halos and numbers.
    pub marks: Marks,
    /// The names and the values written on the molecule.
    pub notes: Notes,
    /// The maps, and what draws them.
    mapped: Mapped,
    /// What they were made for: the drawing's count, whether the box was drawn, the background their ink
    /// is for, and of how many frames the contacts' shares were.
    noted: (u64, bool, Background, Option<usize>),
    /// The box's lines.
    pub outline: Outline,
    /// That background, if not the one there is.
    pub inked_for: Option<Background>,
    /// How many times as large as in a window they are written: larger in a picture for print.
    pub letters: f32,
    /// The frame shown, whether the frames advance by themselves, and how fast.
    pub playback: Playback,
    /// Where it is seen from: the camera, what it turns about and what the whole view frames.
    pub eye: Eye,
    /// Whether the drawing must be made again: new atoms, bonds or style.
    stale: bool,
    /// What the drawing shows; none before the first.
    placed: Option<Placed>,
    hud: Entity,
    /// Whether the text is shown: not in an image (`--image`).
    pub text: bool,
    /// Where pictures are written: the first file's folder, else the current one.
    folder: PathBuf,
    /// What it waits for, made on threads of their own: the file dialog, entries fetched, a picture,
    /// a film, a table.
    errands: Errands,
    /// The views kept, and which was last gone to or kept.
    stops: Arc<Vec<Stop>>,
    stop: Option<usize>,
    /// The way being gone from one to another.
    trip: Option<Trip>,
    /// What was drawn into files and saved, for a script to do it again.
    record: Record,
    /// What was typed into the command line, and what came of that.
    pub log: Log,
    /// The commands to be done, and how what one of them began ended.
    pub script: Script,
    /// What the HUD says of the last picture, or of a file refused, and for how many seconds more.
    notice: Option<(String, f32)>,
    /// What the mouse's buttons are doing over the molecule.
    gesture: Gesture,
}

impl View {
    /// The structures shown.
    pub fn models(&self) -> &Models {
        &self.models
    }

    /// Goes to frame `k`, and stays there.
    pub fn go_to(&mut self, k: usize) {
        self.playback.show(k, &self.trajectory.frames);
        self.playback.set_playing(false);
        self.trip = None;
    }

    /// The frame shown, from 0.
    pub fn frame(&self) -> usize {
        self.playback.frame()
    }

    /// The folder pictures and tables are written to.
    pub fn folder(&self) -> &Path {
        &self.folder
    }

    /// Says `what` in the HUD, for a while.
    pub fn say(&mut self, what: String) {
        self.notice = Some((what, NOTICE_SECONDS));
    }

    /// What the HUD says of the file dialog, the entry being fetched or the picture being drawn,
    /// or of the last of them, for a while.
    pub fn notice(&self) -> Option<String> {
        if let Some(doing) = self.errands.doing() {
            return Some(doing);
        }
        if let (Some(film), None) = (self.errands.film(), &self.notice) {
            return Some(film.said());
        }
        self.notice.as_ref().map(|(text, _)| text.clone())
    }

    /// Lets the HUD's word on the last thing done lapse, `dt` seconds on.
    fn lapse_notice(&mut self, dt: f32) {
        if let Some((_, left)) = &mut self.notice {
            *left -= dt;
            if *left <= 0.0 {
                self.notice = None;
            }
        }
    }

    /// The text in the corner.
    pub fn hud(&self) -> Entity {
        self.hud
    }

    fn play(&mut self, dt: f32) {
        // Where each frame's surface takes longer to make than the frame lasts, the frames that
        // pass meanwhile are left out.
        let drawn = !self.is_behind();
        self.playback.advance(dt, drawn, &self.trajectory.frames);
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
    let eye = Eye::new(world);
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
        documents: Documents::default(),
        last: None,
        trajectory: Arc::new(Trajectory::single("", Vec::new(), Vec::new())),
        unknown: Vec::new(),
        bonds: Vec::new(),
        contacts: Vec::new(),
        pairs: Vec::new(),
        polyhedra: Vec::new(),
        validated: None,
        chemistry: None,
        shares: Sharing::default(),
        rooms: rooms::Rooms::default(),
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
        boxed: false,
        plotted: None,
        trust: None,
        bends: None,
        touching: None,
        contact_rows: None,
        clustered: None,
        interfaces: false,
        moved: None,
        arrows: None,
        folded: None,
        fitting: Fitting::default(),
        displacing: Displacing::default(),
        legend: Vec::new(),
        key: Vec::new(),
        is_beyond: false,
        keyed: None,
        drawing: Drawing::new(world),
        loaded: 0,
        room: Room::of(widgets::window(world), 0.0, None, None, 1.0, [0.0; 2]),
        marks: Marks::new(world, font),
        notes: Notes::new(world, font),
        mapped: Mapped::default(),
        noted: (0, false, Background::default(), None),
        outline: Outline::new(world),
        inked_for: None,
        letters: 1.0,
        playback: Playback::default(),
        eye,
        stale: true,
        placed: None,
        hud,
        text: true,
        folder,
        errands: Errands::default(),
        stops: Arc::default(),
        stop: None,
        trip: None,
        record: Record::default(),
        log: Log::default(),
        script: Script::default(),
        notice: None,
        gesture: Gesture::default(),
    };
    view.read();
    view.scene = Scene::of_all(Style::default_for(&view.polymer), Colouring::default());
    view.replan();
    view.frame_drawn();
    view.eye.orbit = Orbit::framing(view.eye.framed.1);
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
    crate::trust::setup(world, font);
    bends::setup(world, font);
    crate::touching::setup(world, font);
    crate::clusters::setup(world, font);
    crate::folds::setup(world, font);
    crate::motions::setup(world, font);
    crate::interfaces::setup(world, font);
    menu::setup(world, font);
    page::setup(world);
}

/// Has what the window of `world` shows be kept for the next time, from now on.
pub fn keep_last(world: &mut World) {
    let folder = crate::host::settings_folder();
    if let Some(mut view) = world.get_resource_mut::<View>() {
        view.last = folder.map(|folder| Last::begin(&folder));
    }
}

/// In a browser: has what is dropped on the page shown, and fetches the entries the page's address
/// asks for (`?open=4hhb`) to be shown in place of the molecule built in.
#[cfg(target_arch = "wasm32")]
pub fn in_browser(world: &mut World) {
    crate::host::browser::take_drops();
    let asked = crate::host::browser::asked_to_open();
    let entries: Vec<Entry> = asked.iter().filter_map(|id| Entry::parse(id)).collect();
    if let Some(mut view) = world
        .get_resource_mut::<View>()
        .filter(|_| !entries.is_empty())
    {
        view.errands.fetch(entries, Then::Open);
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
    actions::follow_menu(world, &mut view, input, on_menu);
    prompt::update(world, &mut view, input);
    view.lapse_notice(dt);
    view.follow_picture();
    view.follow_film();
    view.follow_choosing();
    view.follow_dropped();
    view.follow_fetching();
    view.play(dt);
    view.travel(dt);
    view.follow_table();
    view.follow_writing();
    view.follow_script(world);
    view.keep_last(dt);
    // A gesture begun on the menus or the sequence panel is theirs: it neither moves the camera nor
    // picks.
    let over_panel = on_menu
        || parts::covers(world, at)
        || prompt::covers(world, at)
        || plots::covers(world, at)
        || crate::trust::covers(world, at)
        || bends::covers(world, at)
        || crate::touching::covers(world, at)
        || crate::clusters::covers(world, at)
        || crate::folds::covers(world, at)
        || crate::motions::covers(world, at)
        || crate::interfaces::covers(world, at)
        || timeline::covers(world, at)
        || sequence::covers(world, at);
    pointer::follow(world, &mut view, input, dt, over_panel);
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
    view.follow_trust();
    crate::trust::update(world, &mut view, pointer);
    bends::update(world, &mut view, pointer);
    view.follow_touching();
    crate::touching::update(world, &mut view, pointer);
    crate::clusters::update(world, &mut view, pointer);
    crate::folds::update(world, &mut view, pointer);
    crate::motions::update(world, &mut view, pointer);
    crate::interfaces::update(world, &mut view, pointer);
    timeline::update(world, &mut view, pointer);
    view.history.follow(view.state());

    drawn::refresh(world, &mut view);
    key::update(world, &view);
    page::update(world, &view.room, &view.page, view.background);
    world.insert_resource(view);
    sync_transforms(world);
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

/// The window's width and height, pixels; a usual one's, where there is none yet.
fn window_pixels(world: &World) -> [f32; 2] {
    let window = world.get_resource::<WindowInfo>();
    window.map_or([1280.0, 800.0], |w| [w.width, w.height].map(|s| s.max(1.0)))
}
