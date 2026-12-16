//! What the view waits for while the window goes on, each made on a thread of its own: the file
//! dialog, entries being fetched, a picture, a film, a table, a file of atoms. One of each at a time;
//! what each is for, and how the last a command began ended, for a script's next line to begin.

use super::*;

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
    /// What is shown is saved in the one.
    Save,
    /// The script that makes it is.
    SaveScript,
    /// These atoms are written in it.
    Write(Selection),
}

/// What the view waits for.
#[derive(Default)]
pub(super) struct Errands {
    /// The file dialog, if it is open, and what is to be done with what is chosen.
    choosing: Option<(Choosing, Then)>,
    /// The entries being fetched, if some are, and the same of them.
    fetching: Option<(Fetching, Then)>,
    /// The picture being drawn, if one is.
    picture: Option<Picture>,
    /// The film being drawn, if one is.
    film: Option<Film>,
    /// The table being made, if one is.
    table: Option<Tabling>,
    /// The file of atoms being written, if one is.
    writing: Option<Writing>,
    /// How the last that a command began ended, until it is asked.
    ended: Option<Outcome>,
}

impl Errands {
    /// Whether a script's next line waits: for entries to be fetched, or a picture, a film, a
    /// table or a file of atoms to be made. Not for the file dialog, which a script never opens.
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
                Then::Save | Then::SaveScript | Then::Write(_) => "save: choosing a file…".into(),
                _ => "open: choosing files…".into(),
            });
        }
        if let Some((fetching, _)) = &self.fetching {
            return Some(format!("fetching {}…", fetching.describe()));
        }
        self.picture.as_ref().map(|_| "picture: drawing…".into())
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
            self.fetching = Some((Fetching::start(entries), then));
        }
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

    /// Whether a file of atoms is being written.
    pub(super) fn is_writing(&self) -> bool {
        self.writing.is_some()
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

    /// Opens the entries once they are fetched; says why, if they are not.
    pub(super) fn follow_fetching(&mut self) {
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

    /// Takes in a file of atoms that is written.
    pub(super) fn follow_writing(&mut self) {
        let Some(writing) = self.errands.writing.take_if(|writing| writing.is_done()) else {
            return;
        };
        let written = writing.finish();
        if written.is_err() {
            (self.record).let_go(|done| matches!(done, Command::Write(..)));
        }
        self.end(written);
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
