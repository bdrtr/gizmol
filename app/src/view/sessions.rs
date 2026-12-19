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

    /// Writes the atoms selected, or all, in a file to be chosen.
    pub(super) fn write_chosen(&mut self) {
        let found = self.selected();
        let (of, count) = match found {
            Some(found) => {
                let marked = found.set.atoms.iter().filter(|&&is| is);
                (self.said_now(found), marked.count())
            }
            None => (Selection::all(), self.trajectory.elements.len()),
        };
        // Not the name of the file it was read from, which has more than this does.
        let what = if found.is_some() { "selected" } else { "shown" };
        let name = format!("{}-{what}", self.models.each()[0].called);
        let usual = match count <= writing::MOST_IN_PDB {
            true => Format::Pdb,
            false => Format::Mmcif,
        };
        let folder = &self.folder;
        let dialog = || Choosing::to_write(folder, &name, usual);
        self.errands.choose(dialog, Then::Write(of));
    }

    /// What says the atoms of `found` in the frame shown: what found them, unless it goes by distances
    /// and these are others now; then their residues.
    fn said_now(&self, found: &Found) -> Selection {
        let is_it = |of: &Selection| {
            let now = of.atoms(&self.trajectory, &self.polymer, self.frame());
            now.is_ok_and(|now| now == found.set.atoms)
        };
        if is_it(&found.of) {
            return found.of.clone();
        }
        let atoms = (0..).zip(&found.set.atoms).filter(|(_, &is)| is);
        let atoms: Vec<u32> = atoms.map(|(atom, _)| atom).collect();
        let residues = select::of_residues(&self.trajectory, &atoms);
        let residues = residues.and_then(|text| Selection::parse(&text).ok());
        residues.filter(is_it).unwrap_or_else(|| found.of.clone())
    }

    /// Starts writing the atoms of `of`, where the frame shown has them, into `out`, whose name says as
    /// what. Not over a file that is shown: that may have more than is written, and is all there is of it.
    pub(super) fn write(&mut self, of: &Selection, out: PathBuf) -> Result<(), String> {
        let format = self.can_be_written(&out)?;
        let shown = Shown {
            marked: self.find(of)?.set.atoms,
            trajectory: self.trajectory.clone(),
            polymer: self.polymer.clone(),
            bonds: self.bonds.clone(),
            frame: self.frame(),
        };
        self.errands
            .write(Writing::start(shown, out.clone(), format));
        self.note_done(Command::Write(of.clone(), out));
        Ok(())
    }

    /// Starts writing the way from each structure shown to the next into `out`, whose name says as what.
    pub(super) fn morph(&mut self, out: PathBuf, steps: usize) -> Result<(), String> {
        let format = self.can_be_written(&out)?;
        if self.trajectory.structures.len() < 2 {
            return Err("a morph is from one structure to another: add one (D)".into());
        }
        // (of what has no chains, the atoms go by their order)
        let likes = self.likes().unwrap_or_default();
        let morphed = Morphed {
            trajectory: self.trajectory.clone(),
            polymer: self.polymer.clone(),
            bonds: self.bonds.clone(),
            likes,
            frame: self.frame(),
            steps,
        };
        self.errands
            .write(Writing::start_morph(morphed, out.clone(), format));
        self.note_done(Command::Morph(out, steps));
        Ok(())
    }

    /// The same beside where pictures go, and shows it once it is written, in place of what is.
    pub(super) fn show_morph(&mut self) -> Result<(), String> {
        let names = self.models.each().iter().map(|model| &*model.called);
        let names = names.collect::<Vec<_>>().join("-to-");
        let out = still::free_path(&self.folder, &names, Format::Mmcif.extensions()[0]);
        self.morph(out.clone(), morph::USUAL)?;
        self.errands.open_written(out, false);
        Ok(())
    }

    /// Starts counting where the atoms of `of` are through the run, as its frames are drawn, in cells `cell` Å
    /// wide, and writing that into `out`, a map; or, of `rooms`, where the pockets between them are.
    pub(super) fn write_density(
        &mut self,
        of: &Selection,
        out: PathBuf,
        cell: f64,
        rooms: bool,
    ) -> Result<(), String> {
        if !crate::writing::is_map(&out) {
            return Err("give a .dx to write".into());
        }
        if self.errands.is_writing() {
            return Err("a file is being written: one at a time".into());
        }
        if self.trajectory.frames.count() < 2 || self.is_of_several {
            return Err(self.no_run().into());
        }
        let marked = self.find(of)?.set.atoms;
        let (atoms, is_water) = match rooms {
            true => (
                gizmol_core::pockets::atoms_of(&self.trajectory, &marked),
                false,
            ),
            false => density::counted(&self.trajectory, &marked),
        };
        if atoms.is_empty() {
            return Err(format!("{}: none of it is an atom", of.text()));
        }
        let laid = self.models.each().iter().find_map(|model| {
            let (onto, _, by) = model.laid_over()?;
            Some(format!("frames laid over frame {} by {by}", onto.frame + 1))
        });
        let about = vec![
            format!("written by gizmol {}", env!("CARGO_PKG_VERSION")),
            match rooms {
                true => format!("pockets between {} of {}", of.text(), self.models.names()),
                false => format!("{} of {}", of.text(), self.models.names()),
            },
            laid.clone().unwrap_or("frames as they move".into()),
        ];
        // Where the molecule tumbles, or is cut at the box, nothing stays by it.
        let is_cut = self.models.are_whole() == Some(false);
        let but = match (laid.is_some(), is_cut) {
            (false, _) => Some("the frames are as they move: laid over one another (G), it has what stays by the molecule"),
            (true, true) => Some("the molecules are cut at the box: whole (J), it has what stays by them"),
            (true, false) => None,
        };
        let dense = Dense {
            run: self.trajectory.clone(),
            atoms,
            is_water,
            rooms,
            cell,
            about,
            but: but.map(String::from),
        };
        self.errands
            .write(Writing::start_density(dense, out.clone()));
        self.note_done(match rooms {
            true => Command::PocketDensity(of.clone(), out, cell),
            false => Command::Density(of.clone(), out, cell),
        });
        Ok(())
    }

    /// The same of the pockets between what is selected or, with nothing, between the proteins, DNA and RNA,
    /// or all; and shows it once it is written, on what is shown.
    pub(super) fn show_pocket_density(&mut self) -> Result<(), String> {
        let selected = self.selected.found().cloned();
        let of = match &selected {
            Some(found) => self.said_now(found),
            None => {
                let chains = Selection::parse("protein or nucleic").ok();
                let chains = chains.filter(|of| self.find(of).is_ok());
                chains.unwrap_or_else(Selection::all)
            }
        };
        let name = format!("{}-pockets", self.models.each()[0].called);
        let out = still::free_path(&self.folder, &name, "dx");
        self.write_density(&of, out.clone(), density::USUAL, true)?;
        self.errands.open_written(out, true);
        Ok(())
    }

    /// The same of what is selected or, with nothing, of water, beside where pictures go; and shows it once
    /// it is written, on what is shown.
    pub(super) fn show_density(&mut self) -> Result<(), String> {
        let selected = self.selected.found().cloned();
        let of = match &selected {
            Some(found) => self.said_now(found),
            None => {
                let water = Selection::parse("water").map_err(|e| e.to_string())?;
                let is_any = self.find(&water).is_ok();
                let none = "nothing is selected, and there is no water: select what is counted, as ions or a ligand";
                is_any.then_some(water).ok_or(none)?
            }
        };
        let name = format!("{}-density", self.models.each()[0].called);
        let out = still::free_path(&self.folder, &name, "dx");
        self.write_density(&of, out.clone(), density::USUAL, false)?;
        self.errands.open_written(out, true);
        Ok(())
    }

    /// What the name of `out` says atoms are to be written as; or why they cannot be in that file now.
    fn can_be_written(&self, out: &Path) -> Result<Format, String> {
        let format = Format::of(out).ok_or("give a .pdb or a .cif to write")?;
        if self.errands.is_writing() {
            return Err("a file is being written: one at a time".into());
        }
        if self.models.each().iter().any(|model| model.is_of(out)) {
            let out = out.display();
            return Err(format!("{out}: it is shown here, and is not written over"));
        }
        Ok(format)
    }

    /// Writes what is drawn as a 3D model, in a file to be chosen.
    pub(super) fn choose_export(&mut self) {
        let (folder, name) = (&self.folder, &self.models.each()[0].called);
        let dialog = || Choosing::to_export(folder, name);
        self.errands.choose(dialog, Then::Export);
    }

    /// Starts writing what is drawn into `out`, a 3D model, whose name says as what.
    pub(super) fn export(&mut self, out: PathBuf) -> Result<(), String> {
        let format = solid::Format::of(&out).ok_or("give a .glb or an .stl to write")?;
        if self.errands.is_writing() {
            return Err("a file is being written: one at a time".into());
        }
        self.have_fit();
        self.follow_displacement();
        let hides = self.are_seen_through().into_iter().map(draw::opacity);
        let drawn = modelling::Drawn {
            skins: self.surfaces_wanted().into_iter().zip(hides).collect(),
            maps: self.maps_drawn(),
            trajectory: self.trajectory.clone(),
            polymer: self.polymer.clone(),
            bonds: self.bonds.clone(),
            plan: self.plan.clone(),
            frame: self.frame(),
            centre: self.eye.centre,
        };
        self.errands
            .write(Writing::start_model(drawn, out.clone(), format));
        self.note_done(Command::Model(out));
        Ok(())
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
                .show(state.pose.frame, &self.trajectory.frames);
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
