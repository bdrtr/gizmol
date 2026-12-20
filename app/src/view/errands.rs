//! What the view waits for while the window goes on, each made on a thread of its own: the file
//! dialog, entries being fetched, a picture, a film, a table, a file for other programs. One of each at a time;
//! what each is for, and how the last a command began ended, for a script's next line to begin.

use gizmol_core::model::Archived;

use super::*;
use crate::fetch::{described, megabytes, Sizing};

/// More bytes than this are fetched only once someone has seen how many they are: half a minute's, of a
/// slow network.
const LARGE: u64 = 30_000_000;

/// What is done with files once they are chosen or fetched.
pub(super) enum Then {
    /// They are shown in place of what is.
    Open,
    /// They are shown beside it.
    Beside,
    /// The session at this path, which names them, is shown.
    Session(PathBuf),
    /// These files, some of which they are, are shown, beside what is or in its place.
    These(Vec<PathBuf>, bool),
    /// The table in the one has the values that are coloured by.
    Values,
    /// The predicted aligned error in the one is shown.
    Trust,
    /// What UniProt says in them is taken in.
    Known,
    /// The domains in them are.
    Domains,
    /// The validation report in the one is.
    Validation,
    /// What is shown is saved in the one.
    Save,
    /// The script that makes it is.
    SaveScript,
    /// These atoms are written in it.
    Write(Selection),
    /// What is drawn is, as a 3D model.
    Export,
}

/// What the view waits for.
#[derive(Default)]
pub(super) struct Errands {
    /// The file dialog, if it is open, and what is to be done with what is chosen.
    choosing: Option<(Choosing, Then)>,
    /// The entries being fetched, if some are, and the same of them.
    fetching: Option<(Fetching, Then)>,
    /// The entries whose size is being asked, if some are, and the same of them.
    sizing: Option<(Sizing, Then)>,
    /// Those that are large, and how many bytes: fetched if they are asked for once more.
    offered: Option<(Vec<Entry>, u64)>,
    /// The picture being drawn, if one is.
    picture: Option<Picture>,
    /// The film being drawn, if one is.
    film: Option<Film>,
    /// The table being made, if one is.
    table: Option<Tabling>,
    /// The file for other programs being written, if one is.
    writing: Option<Writing>,
    /// Where it is written, if it is to be shown then, and whether beside what is.
    opening: Option<(PathBuf, bool)>,
    /// How the last that a command began ended, until it is asked.
    ended: Option<Outcome>,
}

impl Errands {
    /// Whether a script's next line waits: for entries to be fetched, or a picture, a film, a
    /// table or a file for other programs to be made. Not for the file dialog, which a script never opens.
    pub(super) fn is_busy(&self) -> bool {
        self.fetching.is_some()
            || self.picture.is_some()
            || self.film.is_some()
            || self.table.is_some()
            || self.writing.is_some()
    }

    /// What the HUD says of the file dialog, the entries being fetched or the picture being drawn.
    pub(super) fn doing(&self) -> Option<String> {
        if let Some((_, then)) = &self.choosing {
            return Some(match then {
                Then::Values => "values: choosing a table…".into(),
                Then::Trust => "predicted aligned error: choosing a file…".into(),
                Then::Save | Then::SaveScript | Then::Write(_) | Then::Export => {
                    "save: choosing a file…".into()
                }
                _ => "open: choosing files…".into(),
            });
        }
        if let Some((fetching, _)) = &self.fetching {
            return Some(format!("fetching {}…", fetching.describe()));
        }
        if let Some((sizing, _)) = &self.sizing {
            return Some(format!(
                "asking how large {} is…",
                described(&sizing.entries)
            ));
        }
        if let Some((entries, size)) = &self.offered {
            let (what, size) = (described(entries), megabytes(*size));
            return Some(format!(
                "{what}: {size} · ask for it again to fetch it, Esc not to"
            ));
        }
        let picture = self.picture.as_ref().map(|_| "picture: drawing…".into());
        picture.or_else(|| self.writing.as_ref().and_then(Writing::doing))
    }

    /// Opens the file dialog `dialog` makes, for `then` to be done with what is chosen; not while
    /// one is open.
    pub(super) fn choose(&mut self, dialog: impl FnOnce() -> Choosing, then: Then) {
        if self.choosing.is_none() {
            self.choosing = Some((dialog(), then));
        }
    }

    /// Whether entries are being fetched.
    pub(super) fn is_fetching(&self) -> bool {
        self.fetching.is_some()
    }

    /// Starts fetching `entries`, for `then` to be done once they are there; not while others are.
    pub(super) fn fetch(&mut self, entries: Vec<Entry>, then: Then) {
        if self.fetching.is_none() {
            (self.sizing, self.offered) = (None, None);
            self.fetching = Some((Fetching::start(entries), then));
        }
    }

    /// Fetches `entries` as [`fetch`](Self::fetch) does, but for maps, which may be large: how large is
    /// asked first, and one that is has to be asked for twice.
    pub(super) fn ask_for(&mut self, entries: Vec<Entry>, then: Then) {
        let is_offered = self.offered.as_ref().is_some_and(|(o, _)| *o == entries);
        if is_offered || !entries.iter().any(Entry::is_map) {
            self.fetch(entries, then);
        } else if self.fetching.is_none() && self.sizing.is_none() {
            (self.sizing, self.offered) = (Some((Sizing::start(entries), then)), None);
        }
    }

    /// Takes back the offer of what is large.
    pub(super) fn withdraw(&mut self) {
        self.offered = None;
    }

    /// Takes in how large what was asked for is: fetches it, unless it `is_large`. Or says why it is not
    /// to be had.
    fn weigh(&mut self) -> Result<(), String> {
        let Some((sizing, then)) = self.sizing.take_if(|(sizing, _)| sizing.is_done()) else {
            return Ok(());
        };
        let entries = sizing.entries.clone();
        match sizing.finish()? {
            size if size > LARGE => self.offered = Some((entries, size)),
            _ => self.fetch(entries, then),
        }
        Ok(())
    }

    /// Whether a picture is being drawn.
    pub(super) fn is_drawing(&self) -> bool {
        self.picture.is_some()
    }

    /// Draws `picture`, which no other is being.
    pub(super) fn draw(&mut self, picture: Picture) {
        debug_assert!(self.picture.is_none());
        self.picture = Some(picture);
    }

    /// The film being drawn, if one is.
    pub(super) fn film(&self) -> Option<&Film> {
        self.film.as_ref()
    }

    /// Draws `film`, which no other is being.
    pub(super) fn film_it(&mut self, film: Film) {
        debug_assert!(self.film.is_none());
        self.film = Some(film);
    }

    /// Makes `table`.
    pub(super) fn make(&mut self, table: Tabling) {
        self.table = Some(table);
    }

    /// Whether a file for other programs is being written.
    pub(super) fn is_writing(&self) -> bool {
        self.writing.is_some()
    }

    /// Has what is being written into `out` shown once it is there, `beside` what is or in its place.
    pub(super) fn open_written(&mut self, out: PathBuf, beside: bool) {
        self.opening = Some((out, beside));
    }

    /// Writes `writing`, which no other is being.
    pub(super) fn write(&mut self, writing: Writing) {
        debug_assert!(self.writing.is_none());
        self.writing = Some(writing);
    }

    /// A new command begins: how the last ended is no answer to it.
    pub(super) fn begin(&mut self) {
        self.ended = None;
    }
}

/// The maps of the structure that is the `entry` fetched, or that its file says it is: what cryo-EM
/// reconstructed, or an X-ray structure's density and the differences to it.
fn maps_of(entry: Option<Entry>, stated: Option<&Archived>) -> Result<Vec<Entry>, String> {
    let stated_entry = stated.and_then(|archived| Entry::parse(&archived.id));
    if let Some(Entry::AlphaFold(_)) = entry.as_ref().or(stated_entry.as_ref()) {
        return Err("it is a prediction: no map was measured of it".into());
    }
    let volumes = stated.map_or(&[][..], |archived| &archived.maps[..]);
    match volumes {
        [] => {}
        [one] => {
            let found = Entry::parse(one).filter(Entry::is_map);
            return Ok(vec![found.ok_or_else(|| format!("no map is called {one}"))?]);
        }
        several => {
            return Err(format!(
                "its file names several maps: fetch its own by identifier, of {}",
                several.join(", ")
            ))
        }
    }
    match entry.or(stated_entry) {
        Some(Entry::Pdb(id)) => Ok(vec![Entry::Density(id.clone()), Entry::Differences(id)]),
        _ => Err("its file does not say which entry of the PDB it is".into()),
    }
}

impl View {
    /// Whether something asked for is not done yet: files to be fetched, a picture or a film to be
    /// drawn, the way to a view kept.
    pub fn is_busy(&self) -> bool {
        self.errands.is_busy() || self.trip.is_some()
    }

    /// How what it was busy with ended, once.
    pub fn take_end(&mut self) -> Option<Outcome> {
        self.errands.ended.take()
    }

    /// Takes in how something it was busy with ended, and says it.
    pub(super) fn end(&mut self, ended: Outcome) {
        if let Ok(Said::Note(said)) | Err(said) = &ended {
            self.say(said.clone());
        }
        self.errands.ended = Some(ended);
    }

    /// Opens the file dialog, unless it is open, for `then` to be done with the files chosen.
    pub(super) fn start_choosing(&mut self, then: Then) {
        let beside = matches!(then, Then::Beside);
        let folder = &self.folder;
        self.errands
            .choose(|| Choosing::start(folder, beside), then);
    }

    /// Opens the file dialog for a table of values, to colour by them.
    pub(super) fn choose_values(&mut self) {
        let folder = &self.folder;
        self.errands
            .choose(|| Choosing::of_values(folder), Then::Values);
    }

    /// Does with the files at `paths` what they were chosen or fetched for.
    fn follow_on(&mut self, then: Then, paths: &[PathBuf]) -> Result<(), String> {
        match then {
            Then::Open => self.open(paths, false),
            Then::Beside => self.open(paths, true),
            Then::Session(path) => self.open(&[path], false),
            Then::These(paths, beside) => self.open(&paths, beside),
            Then::Values => {
                let file = paths.first().cloned().ok_or("no file was chosen")?;
                self.give_values(Some(Given {
                    file,
                    column: None,
                    ends: None,
                }))
            }
            Then::Trust => self.show_trust(paths.first().ok_or("no file was chosen")?),
            Then::Validation => {
                let said = self.take_validation()?;
                self.say(said);
                Ok(())
            }
            Then::Domains => {
                let said = self.take_domains()?;
                self.say(said);
                Ok(())
            }
            Then::Known => {
                let said = self.take_known()?;
                self.say(said.lines().next().unwrap_or_default().to_string());
                Ok(())
            }
            Then::Save | Then::SaveScript => {
                let path = paths.first().cloned().ok_or("no file was chosen")?;
                match then {
                    Then::Save => self.save_in(session::named(path)?),
                    _ => self.save_script(&session::named_as(path, script::EXTENSION)?),
                }
            }
            Then::Write(of) => {
                let path = paths.first().cloned().ok_or("no file was chosen")?;
                let out = match Format::of(&path) {
                    Some(_) => path,
                    None => session::named_as(path, Format::Mmcif.extensions()[0])?,
                };
                self.write(&of, out)
            }
            Then::Export => {
                let path = paths.first().cloned().ok_or("no file was chosen")?;
                self.export(match solid::Format::of(&path) {
                    Some(_) => path,
                    None => session::named_as(path, solid::Format::Glb.extension())?,
                })
            }
        }
    }

    /// Opens the files chosen once the dialog closes, or saves in the one; says why, if it cannot.
    pub(super) fn follow_choosing(&mut self) {
        let chosen = self.errands.choosing.take_if(|(c, _)| c.is_done());
        let Some((done, then)) = chosen else {
            return;
        };
        if let Some(Err(e)) = done.finish().map(|paths| self.follow_on(then, &paths)) {
            self.notice = Some((format!("open: {e}"), NOTICE_SECONDS));
        }
    }

    /// Shows the files dropped on the page, in a browser, in place of what is; says why, if it cannot.
    pub(super) fn follow_dropped(&mut self) {
        #[cfg(target_arch = "wasm32")]
        if let Some(Err(e)) =
            crate::host::browser::arrived().map(|paths| self.follow_on(Then::Open, &paths))
        {
            self.notice = Some((format!("open: {e}"), NOTICE_SECONDS));
        }
    }

    /// Fetches the maps of the structure that is selected in the list or, with none, of the first, and lays
    /// them on it. What is large has `to_be_asked_for` twice.
    pub(super) fn fetch_maps(&mut self, to_be_asked_for: bool) -> Result<(), String> {
        let model = &self.models.each()[self.chosen_structure().unwrap_or(0)];
        let entry = model.path().and_then(crate::fetch::entry_at);
        let maps = maps_of(entry, model.file().archived.as_ref());
        let maps = maps.map_err(|why| format!("{}: {why}", model.called))?;
        let is_shown = |map: &Entry| {
            let path = crate::fetch::path_of(map);
            let mut shown = self.mapped.shown().iter();
            shown.any(|shown| shown.which.file == path)
        };
        let maps: Vec<Entry> = maps.into_iter().filter(|map| !is_shown(map)).collect();
        if maps.is_empty() {
            return Err(format!("{}: its map is shown", model.called));
        }
        match to_be_asked_for {
            true => self.errands.ask_for(maps, Then::Beside),
            false if self.errands.is_fetching() => {
                return Err("other entries are being fetched: one command at a time".into());
            }
            false => self.errands.fetch(maps, Then::Beside),
        }
        Ok(())
    }

    /// Opens the entries once they are fetched; says why, if they are not.
    pub(super) fn follow_fetching(&mut self) {
        if let Err(why) = self.errands.weigh() {
            self.say(format!("not fetched: {why}"));
        }
        let fetched = self.errands.fetching.take_if(|(f, _)| f.is_done());
        let Some((done, then)) = fetched else {
            return;
        };
        let opened = done.finish();
        let opened = opened.and_then(|paths| self.follow_on(then, &paths));
        let opened = opened.map(|()| Said::Nothing);
        self.end(opened.map_err(|e| format!("not fetched: {e}")));
    }

    /// Takes in a finished picture.
    pub(super) fn follow_picture(&mut self) {
        let Some(picture) = self.errands.picture.take_if(|p| p.is_done()) else {
            return;
        };
        let drawn = picture.finish();
        if drawn.is_err() {
            (self.record).let_go(|done| matches!(done, Command::Picture { .. }));
        }
        let drawn = drawn.map(|path| Said::Note(format!("picture: {}", path.display())));
        self.end(drawn.map_err(|e| format!("picture: not drawn: {e}")));
    }

    /// Takes in a film that is done.
    pub(super) fn follow_film(&mut self) {
        let Some(film) = self.errands.film.take_if(|film| film.is_done()) else {
            return;
        };
        let drawn = film.finish();
        if drawn.is_err() {
            (self.record).let_go(|done| matches!(done, Command::Film { .. }));
        }
        let drawn = drawn.map(|path| Said::Note(format!("film: {}", path.display())));
        self.end(drawn.map_err(|e| format!("film: not drawn: {e}")));
    }

    /// Takes in a table that is made.
    pub(super) fn follow_table(&mut self) {
        if let Some(table) = self.errands.table.take_if(|table| table.is_done()) {
            self.end(table.finish());
        }
    }

    /// Takes in a file for other programs that is written.
    pub(super) fn follow_writing(&mut self) {
        let Some(writing) = self.errands.writing.take_if(|writing| writing.is_done()) else {
            return;
        };
        let written = writing.finish();
        if written.is_err() {
            let is_one = |done: &Command| {
                matches!(
                    done,
                    Command::Write(..)
                        | Command::Model(_)
                        | Command::Morph(..)
                        | Command::Density(..)
                        | Command::PocketDensity(..)
                        | Command::Mode(..)
                )
            };
            self.record.let_go(is_one);
        }
        let opening = self.errands.opening.take();
        let opening = opening.filter(|_| written.is_ok());
        let opened = opening.map_or(Ok(()), |(path, beside)| self.open(&[path], beside));
        self.end(opened.and(written));
    }

    /// Starts a picture of what is shown, at twice the window's size, unless one is being drawn;
    /// `cut_out`, with nothing behind it.
    pub(super) fn start_picture(&mut self, world: &World, cut_out: bool) -> Result<(), String> {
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
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_entry_s_maps_are_those_its_file_names_or_its_density() {
        let ids = |entry: Option<&str>, id: &str, volumes: &[&str]| {
            let stated = Archived {
                id: id.into(),
                maps: volumes.iter().map(|v| v.to_string()).collect(),
            };
            let maps = maps_of(entry.and_then(Entry::parse), Some(&stated));
            maps.map(|maps| maps.iter().map(Entry::id).collect::<Vec<_>>())
        };
        let both = vec!["1IEP-density".to_string(), "1IEP-differences".into()];
        assert_eq!(ids(Some("1iep"), "1IEP", &[]), Ok(both.clone()));
        assert_eq!(ids(None, "1iep", &[]), Ok(both), "a file of one's own");
        let volume = ids(Some("7a4m"), "7A4M", &["EMD-11638"]);
        assert_eq!(volume, Ok(vec!["EMD-11638".into()]));
        for (entry, id, volumes, says) in [
            (Some("P69905"), "AF-P69905-F1", &[][..], "a prediction"),
            (None, "model", &[], "does not say which entry"),
            (None, "7A4M", &["EMD-1", "EMD-2"], "several maps"),
            (None, "7A4M", &["elsewhere"], "no map is called elsewhere"),
        ] {
            let why = ids(entry, id, volumes).expect_err(id);
            assert!(why.contains(says), "{why}");
        }
        assert!(maps_of(None, None).is_err());
    }

    #[test]
    fn what_is_large_is_asked_for_twice() {
        let map = || vec![Entry::Volume("11638".into())];
        let mut errands = Errands::default();
        let answered = |errands: &mut Errands, size: Result<u64, String>| {
            errands.sizing = Some((Sizing::of(map(), size), Then::Beside));
            while !errands.sizing.as_ref().is_some_and(|(s, _)| s.is_done()) {
                std::thread::yield_now();
            }
            errands.weigh()
        };
        let none = answered(&mut errands, Err("there is none".into()));
        assert_eq!(none, Err("there is none".into()));
        assert!(errands.doing().is_none());
        assert_eq!(answered(&mut errands, Ok(62_233_797)), Ok(()));
        assert!(!errands.is_fetching());
        let said = errands.doing().expect("it says so");
        assert!(
            said.starts_with("EMD-11638 from the EMDB: 62 MB · ask for it again"),
            "{said}"
        );
        errands.withdraw();
        assert!(errands.doing().is_none() && !errands.is_busy());
    }
}
