//! The system shown, one trajectory of every structure: taken in, and read again when a file
//! changes; its assemblies and conformations; laid over the first, whole or in its box; its frames
//! fit and smoothed.

use super::*;

/// The symbols of the elements of `t`'s atoms that the table has no radius or colour of.
fn unknown_in(t: &Trajectory) -> Vec<&'static str> {
    let atoms = t.elements.iter().enumerate();
    let is_atom = |i: usize| !t.is_massless(i) && t.bead(i).is_none();
    let unknown = atoms.filter(|&(i, element)| !element.has_data() && is_atom(i));
    let mut unknown: Vec<&str> = unknown.map(|(_, element)| element.symbol()).collect();
    unknown.sort_unstable();
    unknown.dedup();
    unknown
}

impl View {
    /// Takes in what the structures shown are now, as one system.
    pub(super) fn read(&mut self) {
        let system = self.models.system();
        self.load(system);
    }

    /// The same once a file was read again. The picks stay if the atoms are the same, as a running
    /// simulation's are, so its measurements are followed; other atoms let them go.
    pub(super) fn read_again(&mut self) {
        let system = self.models.system();
        if system.elements != self.trajectory.elements {
            self.let_go();
        }
        // At the last frame, stay at the last: a simulation appending frames is followed.
        let following = self.frame() + 1 == self.trajectory.frames.count();
        self.load(system);
        if following {
            let last = self.trajectory.frames.count() - 1;
            self.playback.show(last, &self.trajectory.frames);
        }
        self.history.take_in(self.state());
    }

    /// Which structure's assemblies A goes through: the one of what is selected, else the first
    /// that has several.
    pub fn assembled(&self) -> usize {
        let found = self.selected.found();
        let atom = found.and_then(|found| found.set.atoms.iter().position(|&a| a));
        let of = |atom| self.models.model_of(self.trajectory.structure_of(atom));
        let selected = atom.map(of);
        let models = self.models.each();
        let has_several = || models.iter().position(|m| m.next_assembly().is_ok());
        selected.or_else(has_several).unwrap_or(0)
    }

    /// Shows the next of the assemblies a file states, and after the last the atoms as it lists them,
    /// from the same side ([`assembled`](Self::assembled) says of which).
    pub(super) fn next_assembly(&mut self) -> Result<(), String> {
        let k = self.assembled();
        let which = self.models.each()[k].next_assembly()?;
        self.show_assembly(k..k + 1, which);
        Ok(())
    }

    /// Shows assembly `which` of the structures in places `of`, or their atoms as their files list them.
    pub(super) fn show_assembly(&mut self, of: std::ops::Range<usize>, which: Option<usize>) {
        of.for_each(|k| self.models.get_mut(k).show_assembly(which));
        self.let_go();
        self.read();
        self.hold_all();
    }

    /// Shows the molecules that the crystal has within 5 Å of what is selected or, with nothing, of
    /// everything; or shows them no more.
    pub(super) fn toggle_neighbours(&mut self) -> Result<(), String> {
        let around = (!self.models.have_neighbours()).then(|| Around {
            within: site::REACH,
            of: self.said_or_all().0,
        });
        self.show_neighbours(around)
    }

    /// Shows what the crystals have beside the structures where `around` says, or with none nothing: the
    /// camera stays where it is.
    pub(super) fn show_neighbours(&mut self, around: Option<Around>) -> Result<(), String> {
        if self.models.around() == around.as_ref() {
            return Ok(());
        }
        self.models.show_neighbours(around)?;
        self.surfaces.clear();
        // (the middle of all that is drawn is elsewhere now: the molecule would slip out of sight)
        let centre = self.eye.centre;
        self.read();
        self.eye.centre = centre;
        Ok(())
    }

    /// Shows `system`, whose atoms are where those shown are, without a move of the camera: a centre found
    /// anew is of what is drawn by now, with some of it hidden another than before.
    pub(super) fn load_in_place(&mut self, system: Arc<Trajectory>) {
        let seen = (self.eye.centre, self.eye.framed);
        self.load(system);
        (self.eye.centre, self.eye.framed) = seen;
    }

    /// The entry whose validation report is asked for: the first structure shown that is an entry of the
    /// PDB's.
    fn entry_validated(&self) -> Result<Entry, String> {
        let mut entries = self.models.each().iter().filter_map(|model| {
            let id = model
                .file()
                .archived
                .as_ref()
                .map(|archived| archived.id.clone());
            match id.as_deref().and_then(Entry::parse) {
                Some(Entry::Pdb(id)) => Some(id),
                _ => None,
            }
        });
        let id = entries.next().ok_or(
            "no file here says which entry of the Protein Data Bank it is: its report is asked for by \
             that, or read from a file, `validation FILE.xml`",
        )?;
        Ok(Entry::Validation(id))
    }

    /// Where the validation report is, and where its table goes: a file of one's own with the table where
    /// tables are written, or the entry's with the table beside it, where entries are kept.
    fn report_at(&self) -> Result<(PathBuf, PathBuf), String> {
        if let Some(file) = &self.validated {
            let name = file.file_name().unwrap_or_default().to_string_lossy();
            let name = name.split('.').next().unwrap_or_default();
            return Ok((
                file.clone(),
                self.folder.join(format!("{name}.validation.csv")),
            ));
        }
        let entry = self.entry_validated()?;
        let table = match &entry {
            Entry::Validation(id) => format!("{}.validation.csv", id.to_ascii_lowercase()),
            _ => return Err("there is no report".into()),
        };
        Ok((
            crate::fetch::path_of(&entry),
            crate::fetch::folder().join(table),
        ))
    }

    /// Takes in the wwPDB's validation report: one's own file's, or the entry's, which is fetched first
    /// where it is not kept, and then nothing is said yet. Else what it says.
    pub(super) fn ask_validation(&mut self) -> Result<String, String> {
        if self.validated.is_none() {
            let entry = self.entry_validated()?;
            if !crate::host::is_there(&crate::fetch::path_of(&entry)) {
                if self.errands.is_fetching() {
                    return Err("other entries are being fetched: one at a time".into());
                }
                self.errands.fetch(vec![entry], Then::Validation);
                return Ok(String::new());
            }
        }
        self.take_validation()
    }

    /// The validation report that is here.
    pub(super) fn report(&self) -> Result<gizmol_core::validation::Report, String> {
        let (file, _) = self.report_at()?;
        let none = |_| "the validation report is not here yet: `validation` fetches it".to_string();
        let bytes = gizmol_core::files::read(&file).map_err(none)?;
        gizmol_core::validation::Report::read(&bytes)
    }

    /// Writes the table of the report that is here, and says what the report says and where the table is.
    pub(super) fn take_validation(&mut self) -> Result<String, String> {
        let (_, table) = self.report_at()?;
        let report = self.report()?;
        gizmol_core::files::give(&table, report.table(|_| true).into_bytes());
        #[cfg(not(target_arch = "wasm32"))]
        std::fs::write(&table, report.table(|_| true))
            .map_err(|e| format!("{}: {e}", table.display()))?;
        Ok(format!(
            "{} · its table: {}",
            report.said(),
            table.display()
        ))
    }

    /// Colours the residues by a column of the report's table: its fit, its clashes, in how many ways it is
    /// an outlier.
    pub(super) fn colour_by_validation(&mut self, column: &str) -> Result<(), String> {
        let numbers = gizmol_core::validation::Report::NUMBERS;
        let Some(column) = numbers
            .iter()
            .find(|name| name.eq_ignore_ascii_case(column))
        else {
            return Err(format!(
                "the report has no number `{column}`: {}",
                numbers.join(", ")
            ));
        };
        let (_, table) = self.report_at()?;
        self.take_validation()?;
        // (a fit is an outlier from 2 on: the same colours in every entry say so)
        let ends = (*column == "RSRZ").then_some([-4.0, 4.0]);
        self.give_values(Some(Given {
            file: table,
            column: Some(column.to_string()),
            ends,
        }))
    }

    /// Takes in the domains of the entries of the PDB's that are shown, which are kept where entries are;
    /// fetches them first where they are not, and then says nothing yet. Else what they are.
    pub(super) fn ask_domains(&mut self) -> Result<String, String> {
        let entries = self.entries_shown()?;
        let is_kept = |entry: &Entry| crate::host::is_there(&crate::fetch::path_of(entry));
        let missing: Vec<Entry> = entries.into_iter().filter(|e| !is_kept(e)).collect();
        if missing.is_empty() {
            return self.take_domains();
        }
        if self.errands.is_fetching() {
            return Err("other entries are being fetched: one at a time".into());
        }
        self.errands.fetch(missing, Then::Domains);
        Ok(String::new())
    }

    /// The domains of the entries of the PDB's that the structures shown are, by what their files say they
    /// are.
    fn entries_shown(&self) -> Result<Vec<Entry>, String> {
        if self.trajectory.proteins.is_empty() {
            return Err("none of its chains is named as a protein of UniProt's".into());
        }
        let mut entries = Vec::new();
        for model in self.models.each() {
            let id = model
                .file()
                .archived
                .as_ref()
                .map(|archived| archived.id.clone());
            let entry = id.as_deref().and_then(Entry::parse);
            if let Some(Entry::Pdb(id)) = entry {
                let entry = Entry::Domains(id);
                if !entries.contains(&entry) {
                    entries.push(entry);
                }
            }
        }
        match entries.is_empty() {
            true => Err(
                "no file here says which entry of the Protein Data Bank it is: \
                         its domains are asked for by that"
                    .into(),
            ),
            false => Ok(entries),
        }
    }

    /// Takes in what is kept of the domains of the entries shown, and says them.
    pub(super) fn take_domains(&mut self) -> Result<String, String> {
        let mut domains = Vec::new();
        for entry in self.entries_shown()? {
            let kept = crate::fetch::path_of(&entry);
            let text = gizmol_core::files::read_to_string(&kept);
            let text = text.map_err(|e| format!("{}: {e}", entry.describe()))?;
            domains.extend(gizmol_core::domains::stated(
                &text,
                &self.trajectory.proteins,
            )?);
        }
        self.know_domains(domains)
    }

    /// Has the `domains` of some proteins on the structures shown, and says them.
    pub(super) fn know_domains(
        &mut self,
        domains: Vec<gizmol_core::domains::Domain>,
    ) -> Result<String, String> {
        if domains.is_empty() {
            return Err("Pfam and CATH have no domains for the proteins here".into());
        }
        self.models.know_domains(domains);
        let system = self.models.system();
        self.load_in_place(system);
        gizmol_core::domains::said(&self.trajectory)
    }

    /// Takes in what UniProt says of the proteins shown, which is kept where entries are; fetches it first
    /// where it is not, and then says nothing yet. Else what it says, a line a protein.
    pub(super) fn ask_known(&mut self) -> Result<String, String> {
        let entries = self.proteins_shown()?;
        let is_kept = |entry: &Entry| crate::host::is_there(&crate::fetch::path_of(entry));
        let missing: Vec<Entry> = entries.into_iter().filter(|e| !is_kept(e)).collect();
        if missing.is_empty() {
            return self.take_known();
        }
        if self.errands.is_fetching() {
            return Err("other entries are being fetched: one at a time".into());
        }
        self.errands.fetch(missing, Then::Known);
        Ok(String::new())
    }

    /// UniProt's entries of the proteins that the chains shown are of; an isoform has none of its own.
    fn proteins_shown(&self) -> Result<Vec<Entry>, String> {
        let mut proteins: Vec<String> = Vec::new();
        for stretch in &self.trajectory.proteins {
            let protein = stretch.protein.to_string();
            if !protein.contains('-') && !proteins.contains(&protein) {
                proteins.push(protein);
            }
        }
        match proteins.is_empty() {
            true => Err("none of its chains is named as a protein of UniProt's".into()),
            false => Ok(proteins.into_iter().map(Entry::Protein).collect()),
        }
    }

    /// Takes in what is kept of UniProt's entries of the proteins shown, and says it; or why one is not
    /// what it should be.
    pub(super) fn take_known(&mut self) -> Result<String, String> {
        let mut known = Vec::new();
        for entry in self.proteins_shown()? {
            let kept = crate::fetch::path_of(&entry);
            let text = gizmol_core::files::read_to_string(&kept);
            let text = text.map_err(|e| format!("{}: {e}", entry.describe()))?;
            known.push(Arc::new(gizmol_core::features::read(&text)?));
        }
        self.know(known)
    }

    /// Has what UniProt says of some proteins, `known`, on the structures shown, and says it.
    pub(super) fn know(
        &mut self,
        known: Vec<Arc<gizmol_core::features::Known>>,
    ) -> Result<String, String> {
        self.models.know(known);
        let system = self.models.system();
        self.load_in_place(system);
        gizmol_core::features::said(&self.trajectory)
    }

    /// Gives the residues the values of the table `from` and colours what is selected, or everything, by
    /// them; or with none takes them away.
    pub(super) fn give_values(&mut self, from: Option<Given>) -> Result<(), String> {
        let with = self.models.give_values(from.as_ref(), &self.trajectory)?;
        self.load_in_place(with.into());
        if from.is_none() {
            return Ok(());
        }
        self.restyle((self.look().0, Colouring::Values));
        let of = self.trajectory.values.as_ref().map(|values| &values.of);
        let (with, without) = self.trajectory.valued(&self.polymer);
        let residues = if with == 1 {
            "residue has"
        } else {
            "residues have"
        };
        let without = match without {
            0 => String::new(),
            1 => ", 1 has none".into(),
            count => format!(", {count} have none"),
        };
        let of = of.map_or("", String::as_str);
        self.say(format!("{of}: {with} {residues} a value{without}"));
        Ok(())
    }

    /// Why there is no run to play, to plot or to count in.
    pub(super) fn no_run(&self) -> &'static str {
        match self.models.has_ensemble() {
            true => "the run's frames are drawn at once: Ctrl+G has them one at a time again",
            false => NO_RUN,
        }
    }

    /// Draws the frames of a run at once, all of them or, of many, fifty evenly apart; or one at a time.
    pub(super) fn toggle_ensemble(&mut self) -> Result<(), String> {
        let which = match self.models.has_ensemble() {
            true => None,
            false => Some(Ensemble::of(self.models.longest(), AT_ONCE)),
        };
        self.show_ensemble(which)
    }

    /// Draws the frames `which` of every run at once, or with none one at a time: the camera stays where
    /// it is, and what is selected, an atom of a frame it may be, is let go.
    pub(super) fn show_ensemble(&mut self, which: Option<Ensemble>) -> Result<(), String> {
        if self.models.ensemble() == which.as_ref() {
            return Ok(());
        }
        if let Some(why) = self.models.no_run().filter(|_| which.is_some()) {
            return Err(format!("not at once: {why}"));
        }
        let shown = self.models.show_ensemble(which);
        shown.map_err(|why| format!("not at once: {why}"))?;
        self.select_nothing();
        self.selected.forget_picks();
        self.surfaces.clear();
        let centre = self.eye.centre;
        self.read();
        self.eye.centre = centre;
        Ok(())
    }

    /// Shows every conformation of the residues that have several, or the first of each: what is
    /// drawn another way stays so, and the camera where it is.
    pub(super) fn toggle_conformations(&mut self) -> Result<(), String> {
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
        self.selected.forget_picks();
        self.surfaces.clear();
        self.read();
        shown
    }

    /// Lays the structures over the first, by what is selected or, with nothing, by their chains; or back
    /// where their files have them.
    pub(super) fn toggle_superposed(&mut self) -> Result<(), String> {
        let several = self.models.each().len() > 1;
        if several && self.models.superposed().is_some() {
            return self.superpose(None);
        }
        let selected = self.selected.found().map(|found| found.of.clone());
        let is_by_selected = selected.is_some();
        let by = selected.map_or(By::Chains, By::Selected);
        self.superpose(Some(by))
            .map_err(|why| match is_by_selected {
                true => format!("{why} · with nothing selected, M goes by whole chains"),
                false => why,
            })
    }

    /// Lays the structures over the first by this, or back where their files have them.
    pub(super) fn superpose(&mut self, by: Option<By>) -> Result<(), String> {
        if self.models.superposed() == by.as_ref() {
            return Ok(());
        }
        if by.is_some() && self.models.each().len() < 2 {
            return Err(
                "one structure is shown: add another with D, to lay it over this one".into(),
            );
        }
        let was_any = self.models.is_any_laid();
        let laid = self.models.superpose(by);
        laid.map_err(|why| format!("not laid over the first: {why}"))?;
        // (what was to be laid may have been closed since: then nothing moves, nor does the camera)
        if was_any || self.models.is_any_laid() {
            self.read();
            self.hold_all();
        }
        Ok(())
    }

    /// Draws the box, with the camera far enough to hold it, or takes it away.
    pub(super) fn toggle_box(&mut self) -> Result<(), String> {
        if !self.boxed && self.trajectory.frames.at(self.frame()).cell.is_none() {
            return Err("the file states no box, nor a unit cell".into());
        }
        self.boxed = !self.boxed;
        if self.boxed {
            self.hold_all();
        }
        Ok(())
    }

    /// Has the molecules of every simulation shown whole, or as their files have them.
    pub(super) fn toggle_whole(&mut self) -> Result<(), String> {
        let are_whole = self.models.are_whole().ok_or(Unmade::NoBox.to_string())?;
        self.models.show_whole(!are_whole);
        self.surfaces.clear();
        self.read();
        self.hold_all();
        Ok(())
    }

    /// Lays every frame over the one shown, by what is selected or, with nothing, by everything that
    /// stands for a protein, DNA or RNA; or leaves them as they move.
    pub(super) fn toggle_fit(&mut self) -> Result<(), String> {
        let by = (!self.models.are_fitted()).then(|| self.said_or_all().0);
        self.fit(by)
    }

    /// Lays every frame over the one shown `by` this, or leaves them as they move.
    pub(super) fn fit(&mut self, by: Option<Selection>) -> Result<(), String> {
        let frame = self.frame();
        let onto = by.map(|by| Onto { frame, by });
        let laid = self.models.lay_frames(onto.as_ref());
        laid.map_err(|why| format!("not laid over one another: {why}"))?;
        self.surfaces.clear();
        self.read();
        Ok(())
    }

    /// Draws each frame as the mean of it and of `beside` on either side.
    pub(super) fn smooth(&mut self, beside: usize) -> Result<(), String> {
        if let Some(why) = self.models.no_run().filter(|_| beside > 0) {
            return Err(format!("not smoothed: {why}"));
        }
        self.models.smooth(beside);
        self.surfaces.clear();
        self.read();
        Ok(())
    }

    /// Lets go of all that was of the atoms shown: they are about to be others.
    pub(super) fn let_go(&mut self) {
        self.select_nothing();
        self.selected.forget_click();
        self.scene.let_go(Role::Site);
        self.scene.let_go(Role::Hidden);
        // A surface still on the screen is of atoms that are gone: nothing to click.
        self.surfaces.clear();
        self.eye.centre = self.eye.framed.0;
    }

    /// Takes `trajectory` in: its bonds and bounds, and the drawing made again. The frame is
    /// kept if the new trajectory has it.
    fn load(&mut self, trajectory: Arc<Trajectory>) {
        // Atoms picked are numbers, which are of others where not the same ones come first: a run opened
        // over an assembly is of the atoms the file lists.
        if !trajectory.elements.starts_with(&self.trajectory.elements) {
            self.selected.forget_picks();
        }
        self.bonds = bonds::of(&trajectory);
        self.is_of_several = trajectory.is_of_several();
        self.polymer = Polymer::of(&trajectory);
        self.chemistry = None;
        self.playback.show(self.frame(), &trajectory.frames);
        self.unknown = unknown_in(&trajectory);
        self.trajectory = trajectory;
        // The helices and strands drawn last were the other atoms'.
        self.structure.clear();
        self.loaded += 1;
        self.replan();
        self.frame_drawn();
    }
}
