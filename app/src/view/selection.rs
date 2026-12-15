//! What is selected, and what the keys and menus of styles and colours, names and contacts do to
//! it; with nothing selected, they act on everything.

use super::*;

impl View {
    /// Takes in a scene changed, or other atoms: which of its parts draws what of them, and the
    /// drawing made again.
    pub(super) fn replan(&mut self) {
        self.plan = Arc::new(self.scene.plan(&self.trajectory, &self.polymer));
        self.stale = true;
    }

    /// Takes in other atoms picked, something else said, or drawn another way: what is selected.
    pub fn follow_selection(&mut self) {
        let (system, plan) = ((&*self.trajectory, &self.polymer), &self.plan);
        let frame = self.playback.frame();
        self.selected.update(system, plan, frame, &self.scene);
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
        let found = Found::new(of, &self.trajectory, &self.polymer, self.frame())?;
        self.selected.say_only(Some((found.of, found.frame)));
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
        let frame = before.map_or(self.frame(), |found| found.frame);
        let selected = before.map(|found| (&found.of, found.set.atoms.as_slice()));
        let changed = select::changed(&self.trajectory, selected, atoms, add);
        self.selected.say_only(changed.map(|of| (of, frame)));
    }

    /// Lets go of what is selected and of the atoms picked.
    pub(super) fn select_nothing(&mut self) {
        self.selected.say_only(None);
    }

    /// The atoms picked, to be described and measured.
    pub fn picks(&self) -> &Picks {
        self.selected.picks()
    }

    /// Picks `atom` or lets it go, or with none lets them all go, as a click does, but never a
    /// double one.
    pub fn pick(&mut self, atom: Option<u32>) {
        self.selected.pick(atom);
    }

    /// Selects one of the menu's choices.
    pub(super) fn choose(&mut self, choice: Choice) -> Result<(), String> {
        let selected = self.selected.found().map(|found| &found.of);
        self.select(&choice.text(selected).ok_or(NOTHING_SELECTED)?)
    }

    /// What is selected and the frame its distances are measured in; with nothing, everything.
    pub fn said_or_all(&self) -> (Selection, usize) {
        let found = self.selected.found();
        found.map_or((Selection::all(), self.frame()), |f| {
            (f.of.clone(), f.frame)
        })
    }

    /// Draws what is selected as `look`, or, with nothing, everything.
    pub(super) fn restyle(&mut self, look: (Style, Colouring)) {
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
    pub(super) fn name(&mut self) -> Result<(), String> {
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
    pub(super) fn ligands(&self) -> Option<Selection> {
        let ligands = Selection::parse("ligand").expect("a word of the language");
        let found = ligands.atoms(&self.trajectory, &self.polymer, self.frame());
        let has_both = found.is_ok_and(|of| of.contains(&true) && of.contains(&false));
        has_both.then_some(ligands)
    }

    /// Draws the polar contacts of what is selected, then all of them, then none. With nothing selected,
    /// takes away those drawn of anything, or draws the ligands'; everything's where there is none.
    pub(super) fn join(&mut self) {
        let (of, frame) = match self.selected.found() {
            Some(found) => (found.of.clone(), found.frame),
            None => {
                let of = self.ligands().unwrap_or_else(Selection::all);
                if self.scene.contacts(&of).is_none() && self.scene.join_nothing() {
                    return;
                }
                (of, self.frame())
            }
        };
        let next = match self.scene.contacts(&of) {
            None => Some((Which::Polar, false)),
            Some((Which::Polar, percent)) => Some((Which::All, percent)),
            Some((Which::All, _)) => None,
        };
        self.scene.join(of, next, frame);
        self.selected.move_part(|_| None);
    }

    /// Writes beside the contacts drawn in how much of the run each is there, or no more; with none drawn,
    /// draws the polar ones first.
    pub(super) fn share(&mut self) -> Result<(), String> {
        if self.trajectory.frames.count() < 2 {
            return Err(self.no_run().into());
        }
        if !self.scene.share() {
            self.join();
            self.scene.share();
        }
        Ok(())
    }
}
