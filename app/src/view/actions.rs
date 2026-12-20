//! What the keys and the menus ask for, done: an [`Action`] that needs the view alone, or the
//! window too; and which of them are so now, for their menus to mark.

use super::*;

/// Which of the panels are shown, for their menu to mark.
#[derive(Clone, Copy)]
pub(super) struct Panels {
    sequence: bool,
    parts: bool,
    corner: bool,
}

impl Panels {
    pub(super) fn of(world: &World) -> Panels {
        Panels {
            sequence: sequence::is_shown(world),
            parts: parts::is_shown(world),
            corner: !settings::is_brief(world),
        }
    }
}

/// The keys and the menus: what they ask for done.
pub(super) fn follow_menu(world: &mut World, view: &mut View, input: &Input, on_menu: bool) {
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
    // (the menu of a run's frames is where they are drawn at once, and one at a time again)
    let several = view.trajectory.frames.count() > 1 || view.models.has_ensemble();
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
            view.errands.ask_for(entries, then);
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
        // (as it was, for a field left empty)
        Some(Asked::Colour(text)) if text.is_empty() => {}
        Some(Asked::Colour(text)) => match Colouring::read(&text) {
            Ok(colouring) => view.perform(world, Action::Colour(colouring)),
            Err(error) => {
                view.notice = Some((error, NOTICE_SECONDS));
                menu::type_colour(world, text);
            }
        },
        Some(Asked::Select(text)) => {
            if let Err(error) = view.select(&text) {
                view.notice = Some((error, NOTICE_SECONDS));
                menu::type_selection(world, Some(text));
            }
        }
        Some(Asked::Unknown(typed)) => {
            let text = format!(
                "{typed}: not an identifier; one is like 4HHB (the PDB), P69905 (UniProt) or EMD-11638"
            );
            view.notice = Some((text, NOTICE_SECONDS));
        }
        None => {}
    }
}

impl View {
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
        let count = self.trajectory.frames.count();
        // (what has them at once has them one at a time again)
        let goes_back = action == Action::Ensemble && self.models.has_ensemble();
        if action.needs_frames() && count == 1 && !goes_back {
            return Err(self.no_run().into());
        }
        let frame = self.frame();
        match action {
            Action::TogglePlay => {
                // (from view to view, it is that which stops)
                let playing = self.playback.is_playing();
                self.playback.set_playing(!playing && self.trip.is_none());
                self.trip = None;
            }
            Action::Next => self.playback.show(frame + 1, &self.trajectory.frames),
            Action::Previous => self
                .playback
                .show(frame.saturating_sub(1), &self.trajectory.frames),
            Action::First => self.playback.show(0, &self.trajectory.frames),
            Action::Last => self.playback.show(count - 1, &self.trajectory.frames),
            Action::ResetView => {
                if self.plan.site.is_some() {
                    self.scene.let_go(Role::Site);
                    self.selected.move_part(|_| None);
                    self.replan();
                }
                self.frame_drawn();
                self.eye.frame_all();
            }
            // What is selected hidden too, of atoms picked their whole chains, and let go; with
            // nothing, all that is hidden shown again.
            Action::Hide => {
                let chains = select::of_chains(&self.trajectory, self.picks().atoms());
                let chains = chains.and_then(|text| Selection::parse(&text).ok());
                let found = self.selected.found();
                match (chains, found) {
                    (Some(chains), _) => self.scene.hide(chains, self.frame()),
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
                    self.scene.narrow(site::around(&ligands), self.frame());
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
            Action::Share => {
                self.share()?;
                self.replan();
            }
            Action::Pockets => {
                self.toggle_pockets();
                self.replan();
            }
            Action::BasePairs => {
                self.toggle_pairs()?;
                self.replan();
            }
            Action::Polyhedra => {
                self.toggle_polyhedra()?;
                self.replan();
            }
            Action::Validation => {
                let said = self.ask_validation()?;
                if !said.is_empty() {
                    self.say(said);
                }
            }
            Action::Domains => {
                let said = self.ask_domains()?;
                if !said.is_empty() {
                    self.say(said);
                }
            }
            Action::Features => {
                let said = self.ask_known()?;
                if let Some(first) = said.lines().next() {
                    self.say(first.to_string());
                }
            }
            Action::Keep => {
                let picked = self.picks().atoms();
                let measured = Measured::new(&self.trajectory, &self.polymer, picked);
                let nothing = "pick two to four atoms first: K keeps what is measured there";
                self.scene.measures.push(measured.ok_or(nothing)?);
                self.select_nothing();
                self.replan();
            }
            Action::Style(style) => self.restyle((style, self.look().1)),
            Action::ClearPicks => {
                self.trip = None;
                self.errands.withdraw();
                self.select_nothing();
            }
            Action::Select(choice) => self.choose(choice)?,
            Action::Centre => {
                let found = self.selected.found();
                let found = found.map(|found| (found.set.centre, found.set.radius as f32));
                self.eye.turn_about(found.unwrap_or(self.eye.framed));
            }
            Action::Colour(colouring) => self.restyle((self.look().0, colouring)),
            Action::NextColouring => {
                let (style, colouring) = self.look();
                self.restyle((style, colouring.next(|c| self.suits(c))));
            }
            Action::NextAssembly => self.next_assembly()?,
            Action::Neighbours => self.toggle_neighbours()?,
            Action::Conformations => self.toggle_conformations()?,
            Action::Superpose => self.toggle_superposed()?,
            Action::Box => self.toggle_box()?,
            Action::Whole => self.toggle_whole()?,
            Action::Fit => self.toggle_fit()?,
            Action::Ensemble => self.toggle_ensemble()?,
            Action::Faster => self.playback.pace.change(true),
            Action::Slower => self.playback.pace.change(false),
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
            Action::Ramachandran => self.toggle_angles(Angles::Backbones)?,
            Action::Rotamers => self.toggle_angles(Angles::SideChains)?,
            Action::ContactMap => self.toggle_touching()?,
            Action::Interfaces => self.show_interfaces(!self.interfaces)?,
            Action::Clusters => self.toggle_clusters()?,
            Action::Secondary => self.toggle_folds()?,
            Action::Pca => self.toggle_motions()?,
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
            | Action::Write
            | Action::Export
            | Action::Morph
            | Action::Density
            | Action::PocketDensity
            | Action::Picture
            | Action::CutOut
            | Action::Film(_)
            | Action::Paper
            | Action::OwnColour
            | Action::Values
            | Action::Open
            | Action::Add
            | Action::Fetch
            | Action::FetchBeside
            | Action::FetchMaps
            | Action::Trust
            | Action::Command
            | Action::Words
            | Action::Parts
            | Action::Sequence
            | Action::Corner
            | Action::Text(_) => {}
        }
        if action.goes_to_a_frame() {
            self.playback.set_playing(false);
        }
        if action.goes_to_a_frame() || action.moves_the_view() {
            self.trip = None;
        }
        Ok(())
    }

    /// A click on `atom`, or on nothing: picks the atom or lets it go, or lets them all go
    /// ([`Picks::click`]). The second of a double click on an atom turns the camera about it
    /// instead, and leaves picked what was before the first.
    pub fn click(&mut self, atom: Option<u32>) {
        if let Some(atom) = self.selected.click(atom) {
            let now = self.trajectory.frames.at(self.on_screen().frame);
            self.eye.centre = now.positions[atom as usize];
        }
    }

    /// Plots how each amino acid is bent, by these `angles` of it, in place of what is in that corner; or no
    /// more, if it is.
    fn toggle_angles(&mut self, angles: Angles) -> Result<(), String> {
        if self.bends == Some(angles) {
            self.bends = None;
            return Ok(());
        }
        let is_whole = |b: &gizmol_core::polymer::Backbone| !b.residues[0].is_bead();
        if !self.polymer.backbones.iter().any(is_whole) {
            return Err("there is no protein here, with its backbone".into());
        }
        self.clear_corner();
        self.bends = Some(angles);
        Ok(())
    }

    /// Selects the residue of `atom` alone, and turns the camera about it.
    pub fn visit(&mut self, atom: u32) {
        self.select_with(None, &[atom]);
        let now = self.trajectory.frames.at(self.on_screen().frame);
        self.eye.centre = now.positions[atom as usize];
    }

    /// Does `action`, or says why not.
    fn perform(&mut self, world: &mut World, action: Action) {
        if let Err(why) = self.attempt_in(world, action) {
            self.say(why);
        }
    }

    /// Does `action`, or not, and why.
    pub(super) fn attempt_in(&mut self, world: &mut World, action: Action) -> Result<(), String> {
        match action {
            Action::Save => self.save(false)?,
            Action::SaveAs => self.save(true)?,
            Action::Resume => self.resume()?,
            Action::SaveScript => self.save_as_script(),
            Action::Write => self.write_chosen(),
            Action::Export => self.choose_export(),
            Action::Morph => self.show_morph()?,
            Action::Density => self.show_density()?,
            Action::PocketDensity => self.show_pocket_density()?,
            Action::Picture => self.start_picture(world, false)?,
            Action::CutOut => self.start_picture(world, true)?,
            Action::Film(what) => self.start_film(world, what)?,
            Action::Open => self.start_choosing(Then::Open),
            Action::Add => self.start_choosing(Then::Beside),
            Action::Values => self.choose_values(),
            Action::Fetch => menu::type_identifier(world, false),
            Action::FetchBeside => menu::type_identifier(world, true),
            Action::FetchMaps => self.fetch_maps(true)?,
            Action::Trust => self.toggle_trust(menu::is_there(world))?,
            Action::Command => prompt::open(world),
            Action::Words => menu::type_selection(world, None),
            Action::Paper => {
                let now = self.page.paper.map(|paper| paper.to_string());
                menu::type_paper(world, now.unwrap_or_default());
            }
            Action::OwnColour => {
                let now = match self.look().1 {
                    Colouring::Own(colour) => colour.to_string(),
                    _ => String::new(),
                };
                menu::type_colour(world, now);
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
    pub(super) fn is_on(&self, action: Action, panels: Panels) -> bool {
        match action {
            Action::Style(style) => self.look().0 == style,
            Action::Colour(colouring) => self.look().1 == colouring,
            Action::OwnColour => matches!(self.look().1, Colouring::Own(_)),
            Action::Background(background) => self.background == background,
            Action::Light(light) => self.finish.light == light,
            Action::Outlines => self.finish.outlined,
            Action::Fade => self.finish.faded,
            Action::Paper => self.page.paper.is_some(),
            Action::Key => self.page.keyed,
            Action::Site => self.plan.site.is_some(),
            Action::Conformations => self.models.has_every_conformation() == Some(true),
            Action::Neighbours => self.models.have_neighbours(),
            Action::Superpose => self.models.superposed().is_some(),
            Action::Box => self.boxed,
            Action::Whole => self.models.are_whole() == Some(true),
            Action::Fit => self.models.are_fitted(),
            Action::Ensemble => self.models.has_ensemble(),
            Action::Share => self.scene.is_shared(),
            Action::Plots => self.plotted.is_some(),
            Action::Trust => self.trust.is_some(),
            Action::Ramachandran => self.bends == Some(Angles::Backbones),
            Action::Rotamers => self.bends == Some(Angles::SideChains),
            Action::ContactMap => self.touching.is_some(),
            Action::Interfaces => self.interfaces,
            Action::Clusters => self.clustered.is_some(),
            Action::Secondary => self.folded.is_some(),
            Action::Pca => self.moved.is_some(),
            Action::Sequence => panels.sequence,
            Action::Parts => panels.parts,
            Action::Corner => panels.corner,
            Action::TogglePlay => self.playback.is_playing(),
            action if action.needs_a_map() => self.is_map_drawn(action),
            _ => false,
        }
    }
}
