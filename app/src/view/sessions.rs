//! What is shown as a whole, kept and given back: the state undo and redo go between, the session
//! a file keeps, what is kept for the next time, and saving.

use super::*;

impl View {
    /// What is shown, to be shown again.
    pub fn state(&self) -> State {
        State {
            arranged: self.models.arranged(),
            pose: self.pose(),
            chosen: self.selected.chosen(),
            stops: self.stops.clone(),
            document: self.documents.shown(),
        }
    }

    /// What is shown, to be saved.
    pub fn session(&self) -> Session {
        let picked = self.picks().atoms().iter();
        let picked = picked.map(|&a| select::of_atom(&self.trajectory, &self.polymer, a));
        Session {
            picked: picked.collect(),
            state: self.state(),
        }
    }

    /// Shows what `session`, read from `path`, was saved of. An error says what of that its files
    /// no longer have ([`amiss`](Self::amiss)), or why one cannot be read; then nothing changes.
    pub(super) fn show_session(&mut self, session: &Session, path: &Path) -> Result<(), String> {
        self.restore(&session.state, true)?;
        for of in &session.picked {
            let atoms = of.atoms(&self.trajectory, &self.polymer, 0);
            let atom = atoms.ok().and_then(|atoms| atoms.iter().position(|&a| a));
            self.selected.pick(atom.map(|a| a as u32));
        }
        self.new_document();
        // (one that was kept by itself is in no file of someone's)
        if !self.last.as_ref().is_some_and(|last| last.is_before(path)) {
            self.documents.save_in(path.into());
        }
        Ok(())
    }

    /// Keeps what is shown for the next time, once that is due. If it cannot be, that is said once.
    pub(super) fn keep_last(&mut self, dt: f32) {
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
    pub(super) fn new_document(&mut self) {
        self.documents.begin();
    }

    /// Saves what is shown in its session's file; or, if it has none or `anew`, in one to be chosen.
    pub(super) fn save(&mut self, anew: bool) -> Result<(), String> {
        if !self.models.are_files() {
            return Err(
                "a session names files, and this molecule is in none: open one first".into(),
            );
        }
        match self.saved_in().filter(|_| !anew) {
            Some(path) => self.save_in(path.into())?,
            None => {
                let (folder, name) = (&self.folder, &self.models.each()[0].called);
                self.errands
                    .choose(|| Choosing::to_save(folder, name), Then::Save);
            }
        }
        Ok(())
    }

    /// Saves the script that does what was done and shows what is shown, in a file to be chosen.
    pub(super) fn save_as_script(&mut self) {
        let (folder, name) = (&self.folder, &self.models.each()[0].called);
        let dialog = || Choosing::to_save_script(folder, name);
        self.errands.choose(dialog, Then::SaveScript);
    }

    /// The file its session is in, if it was saved in one or opened from it.
    pub fn saved_in(&self) -> Option<&Path> {
        self.documents.saved_in()
    }

    /// Saves what is shown in the session at `path`, and from then on there.
    pub fn save_in(&mut self, path: PathBuf) -> Result<(), String> {
        let saved = self.session().save(&path);
        saved.map_err(|e| format!("not saved: {e}"))?;
        self.say(format!("saved: {}", path.display()));
        self.note_done(Command::Save(path.clone()));
        self.documents.save_in(path);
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
            self.playback.set_playing(false);
            self.selected.forget_click();
            self.read();
        }
        self.documents.go_to(state.document);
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
            self.playback
                .show(state.pose.frame, self.trajectory.frames.count());
            (self.eye.orbit, self.eye.centre) = (state.pose.orbit, state.pose.centre);
        }
        let atoms = self.trajectory.elements.len();
        self.selected.choose(&state.chosen, atoms);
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
}
