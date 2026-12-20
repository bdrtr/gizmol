//! Files opened, in place of what is shown or beside it, with the runs and maps that go with
//! them; and a structure shown no more.

use super::*;

impl View {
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
            self.errands.fetch(missing, Then::Session(path.into()));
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
        self.playback.rewind();
        self.plotted = self.plotted.take().map(|_| (Selection::all(), 0));
        self.clustered = None;
        self.folded = None;
        self.moved = None;
        self.set_arrows(None);
        self.let_go();
        (self.stops, self.stop, self.trip) = (Arc::default(), None, None);
        let colouring = self.scene.look().1;
        self.scene = Scene::default();
        self.read();
        self.new_document();
        self.scene = Scene::of_all(Style::default_for(&self.polymer), colouring);
        self.replan();
        self.frame_drawn();
        self.eye.orbit = Orbit::framing(self.eye.framed.1);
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
            self.playback.rewind();
        }
        self.read();
        self.hold_all();
        self.notice = Some((name, NOTICE_SECONDS));
        Ok(())
    }

    /// Shows `models` beside what is shown, in the style and colours of everything; what was drawn
    /// another way stays so, and is not said of the new ones.
    fn show_beside(&mut self, models: Vec<Model>) {
        if let [alone] = self.models.each() {
            let name = alone.called.clone();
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
        self.selected.forget_click();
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
}
