//! Doing what a [`Command`] says, for a script and for what is typed in the window. What keys and
//! menus do is [`View::attempt_in`]'s; here is what else there is to say.

use gizmol_core::area::Open;
use gizmol_core::contour::{Asked, Contour};
use gizmol_core::map::Map;
use gizmol_core::measure::Measure;

use crate::command::{self, Change, Command, Kind, Name, Size};
use crate::film::{self, Film};
use crate::measuring::{Alike, Moved, Of};
use crate::models::file_name;
use crate::orbit;
use crate::pace::Pace;
use crate::page;
use crate::prompt;
use crate::record::{self, Moment, Own, Record};
use crate::script;
use crate::tabling::{Bare, Source, Table};

use super::*;
use actions::Panels;

impl View {
    /// Does `command`; or does not, and says why. What it has to say otherwise is a line, or several, or
    /// nothing. Where it goes on after that, as a picture's drawing does, it [is busy](Self::is_busy),
    /// and then says [how that ended](Self::take_end).
    pub fn run(&mut self, world: &mut World, command: &Command) -> Outcome {
        // What was said before is no answer to this.
        let before = self.notice.take();
        self.errands.begin();
        let done = self.run_it(world, command);
        let said = std::mem::replace(&mut self.notice, before);
        let note = said.map_or(Said::Nothing, |(said, _)| Said::Note(said));
        done.map(|answer| {
            if answer.is_empty() {
                note
            } else {
                Said::Answer(answer)
            }
        })
    }

    /// What goes on by itself, where there is no window to draw: files that come, drawings that end,
    /// ways that are gone at once.
    pub fn go_on(&mut self) {
        self.follow_picture();
        self.follow_film();
        self.follow_fetching();
        self.follow_table();
        self.follow_writing();
        self.travel(f32::MAX);
        self.take_step();
    }

    /// Has the scripts at `paths` done.
    pub(super) fn add_scripts(&mut self, paths: &[PathBuf]) {
        let runs = paths.iter().cloned().map(Command::Run);
        runs.for_each(|run| self.script.add(run.to_string()));
    }

    /// Goes on with the script in a window, for as long as the next frame can wait.
    pub(super) fn follow_script(&mut self, world: &mut World) {
        let mut script = std::mem::take(&mut self.script);
        let begun = gizmo::core::time::Instant::now();
        while begun.elapsed().as_millis() < 8 {
            let Some(outcome) = script.go_on(self, world) else {
                break;
            };
            self.log.take_in(&outcome);
            if prompt::is_shown(world) {
                continue;
            }
            if let Ok(Said::Note(said) | Said::Answer(said)) | Err(said) = outcome {
                self.say(said);
            }
        }
        // (what it did may have had others added)
        script.append(std::mem::take(&mut self.script));
        self.script = script;
    }

    /// Takes in what is shown now, for what was done last to be a step that can be undone.
    pub fn take_step(&mut self) {
        self.follow_selection();
        self.history.follow(self.state());
    }

    fn run_it(&mut self, world: &mut World, command: &Command) -> Result<String, String> {
        self.follow_selection();
        match command {
            Command::Do(action) => {
                let to_choose = *action == Action::Save && self.saved_in().is_none();
                if !menu::is_there(world) && (action.needs_a_window() || to_choose) {
                    return Err(format!("{command}: there is no window here to ask in"));
                }
                match action {
                    // (asked for in so many words, whatever its size)
                    Action::FetchMaps => self.fetch_maps(false)?,
                    action => self.attempt_in(world, *action)?,
                }
            }
            Command::Turn(action, on) => {
                let panels = Panels::of(world);
                if self.is_on(*action, panels) != *on {
                    self.attempt_in(world, *action)?;
                }
            }
            Command::Open { names, beside } => self.open_named(names, *beside)?,
            Command::Close(name) => self.close(self.structure_called(name)?)?,
            Command::Call(name, new) => self.call(self.structure_called(name)?, new)?,
            Command::Save(path) if script::is_one(path) => self.save_script(path)?,
            Command::Save(path) => self.save_in(session::named(path.clone())?)?,
            Command::Run(path) => {
                return Err(format!("{}: a script is run by another", path.display()))
            }
            Command::Assembly(which, of) => {
                let of = match of {
                    Some(name) => {
                        let k = self.structure_called(name)?;
                        k..k + 1
                    }
                    None => 0..self.models.each().len(),
                };
                for model in &self.models.each()[of.clone()] {
                    let stated = model.file().assemblies.len();
                    if let Some(k) = which.filter(|&k| k > 0 && k >= stated) {
                        let (name, k) = (&model.name, k + 1);
                        return Err(format!("{name}: no assembly {k}: it states {stated}"));
                    }
                }
                self.show_assembly(of, *which);
            }
            Command::Neighbours(around) => self.show_neighbours(around.clone())?,
            Command::Superpose(by) => self.superpose(by.clone())?,
            Command::Values(from) => self.give_values(from.clone())?,
            Command::Ensemble(which) => self.show_ensemble(which.clone())?,
            Command::Fit(by) => self.fit(by.clone())?,
            Command::Smooth(beside) => self.smooth(*beside)?,
            Command::Pace(speed) => self.playback.pace.set(*speed),
            Command::Select(of) => self.select(of.text())?,
            Command::Draw(of, style, colouring) => {
                self.find(of)?;
                let colouring = colouring.unwrap_or(self.scene.look().1);
                if colouring == Colouring::Potential && !self.is_coloured_by_potential() {
                    self.mapped.give_way();
                }
                let look = (*style, colouring);
                self.change_scene(|scene, frame| scene.draw(of.clone(), look, frame));
            }
            Command::Have(of, role) => {
                self.find(of)?;
                self.change_scene(|scene, frame| match *role {
                    Role::Drawn(style, colouring) => {
                        scene.draw(of.clone(), (style, colouring), frame)
                    }
                    Role::Hidden => scene.hide(of.clone(), frame),
                    Role::Site => scene.narrow(of.clone(), frame),
                    Role::Named(naming) => scene.write(of.clone(), Some(naming), frame),
                    Role::Joined(which, percent) => {
                        scene.join(of.clone(), Some((which, percent)), frame)
                    }
                    Role::Pockets => scene.hollow(of.clone(), frame),
                    Role::Paired => scene.pair(of.clone(), frame),
                    Role::Polyhedra => scene.enclose(of.clone(), frame),
                    Role::Vibration(which) => scene.vibrate(Some(which), frame),
                });
                if *role == Role::Site {
                    self.turn_about_site();
                }
            }
            Command::HaveNone(kind) => {
                let was_site = self.plan.site.is_some();
                self.change_scene(|scene, _| match kind {
                    Kind::Hidden => scene.let_go(Role::Hidden),
                    Kind::Around => scene.let_go(Role::Site),
                    Kind::Named => _ = scene.write_nothing(),
                    Kind::Joined => _ = scene.join_nothing(),
                    Kind::Pockets => _ = scene.hollow_nothing(),
                    Kind::Paired => _ = scene.pair_nothing(),
                    Kind::Polyhedra => _ = scene.enclose_nothing(),
                    Kind::Vibration => scene.vibrate(None, 0),
                    Kind::Measured => scene.measures.clear(),
                });
                if was_site && *kind == Kind::Around {
                    self.turn_about_site();
                }
            }
            Command::Clear => {
                let was_site = self.plan.site.is_some();
                let usual = Style::default_for(&self.polymer);
                self.select_nothing();
                self.change_scene(|scene, _| *scene = Scene::of_all(usual, Colouring::default()));
                if was_site {
                    self.turn_about_site();
                }
            }
            Command::Defaults => {
                self.select_nothing();
                (self.background, self.finish) = (Background::default(), Finish::default());
                (self.page, self.boxed) = (Page::default(), false);
                self.playback.set_playing(false);
                self.playback.pace = Pace::default();
                self.record = Record::default();
                self.run_it(world, &Command::Clear)?;
            }
            Command::Part(k, change) => self.change_part(*k, change)?,
            Command::Measure(measured) => {
                let atoms = measured.atoms(&self.trajectory, &self.polymer)?;
                self.scene.measures.push(measured.clone());
                self.replan();
                return Ok(self.measured(&atoms));
            }
            Command::Measurement(k, change) => {
                let count = self.scene.measures.len();
                in_list(*k, count, "measurement")?;
                match change {
                    Change::On(on) => self.scene.measures[*k].on = *on,
                    _ => _ = self.scene.measures.remove(*k),
                }
                self.replan();
            }
            Command::Level(map, asked) => {
                let frame = self.frame();
                self.change_map(*map, |_, contour| ask(contour, asked, frame))?;
            }
            Command::BothSides(map, both) => {
                self.change_map(*map, |_, contour| contour.both = *both)?;
            }
            Command::Near(map, of) => {
                of.iter().try_for_each(|of| self.find(of).map(drop))?;
                let near = of.clone().map(|of| (of, self.frame()));
                self.change_map(*map, |_, contour| contour.near = near)?;
            }
            Command::Scale(map, scale) => {
                let map = map.or(self.mapped.potential());
                self.change_map(map, |_, contour| contour.scale = *scale)?;
            }
            Command::Map(k, change) => {
                in_list(*k, self.mapped.shown().len(), "map")?;
                match change {
                    Change::On(on) => self.change_map(Some(*k), |_, c| c.on = *on)?,
                    _ => self.remove_map(*k),
                }
            }
            Command::Size(paper) => self.set_page(Page {
                paper: *paper,
                ..self.page
            }),
            Command::Frame(k) => {
                let count = self.trajectory.frames.count();
                in_list(*k, count, "frame")?;
                self.go_to(*k);
            }
            Command::Camera(orbit, centre) => {
                (self.eye.orbit, self.eye.centre, self.trip) = (*orbit, *centre, None);
            }
            Command::Orbit(about, up) => {
                self.eye.orbit.turn(about.to_radians(), up.to_radians());
                self.trip = None;
            }
            Command::Zoom(times) => {
                let away = self.eye.orbit.distance / times;
                self.eye.orbit.distance = away.clamp(orbit::NEAREST, orbit::FARTHEST);
                self.trip = None;
            }
            Command::Centre(of) => {
                let found = self.find(of)?;
                self.eye
                    .turn_about((found.set.centre, found.set.radius as f32));
                self.trip = None;
            }
            Command::Keep(name) => self.keep_as(name)?,
            Command::View(name) => {
                let k = self.stop_called(name)?;
                self.go_to_stop(k);
            }
            Command::Kept(name, change) => {
                let k = self.stop_called(name)?;
                self.change_stop(k, change)?;
            }
            Command::Trust(None) => self.trust = None,
            Command::Trust(Some(path)) => self.show_trust_of(path)?,
            Command::Clusters(by) => self.show_clusters(by.as_ref())?,
            Command::Secondary(of) => self.show_folds(of.as_ref())?,
            Command::Pca(by) => self.show_motions(by.as_ref().map(|(by, mode)| (by, *mode)))?,
            Command::Mode(mode, of, out, steps) => self.swing(*mode, of, out.clone(), *steps)?,
            Command::Plot(of) => {
                if self.trajectory.frames.count() < 2 {
                    return Err(self.no_run().into());
                }
                self.plotted = Some((self.find(of)?.of, self.frame()));
            }
            Command::Picture {
                out,
                size,
                letters,
                transparent,
            } => {
                let sheet = self.sheet(*size, *transparent);
                self.draw_picture(out.clone(), sheet, letters.unwrap_or(1.0))?;
            }
            Command::Film {
                out,
                of,
                seconds,
                size,
                letters,
            } => {
                let paper = self.page.paper;
                let sheet = match size {
                    Some(Size::Pixels(wide, high)) => film::sheet(Some((*wide, *high)), None),
                    Some(Size::Print(paper)) => film::sheet(None, Some(*paper)),
                    None => film::sheet(None, paper),
                };
                let of = of.unwrap_or(self.usual_film());
                let letters = letters.unwrap_or(1.0);
                self.draw_film(out.clone(), (of, *seconds), sheet, letters)?;
            }
            Command::Table(table, out) => {
                let source = self.source_of(table)?;
                self.errands.make(Tabling::start(source, out.clone()));
                if out.is_some() {
                    self.note_done(command.clone());
                }
            }
            Command::Write(of, out) => self.write(of, out.clone())?,
            Command::Model(out) => self.export(out.clone())?,
            Command::Morph(out, steps) => self.morph(out.clone(), *steps)?,
            Command::Density(of, out, cell) => self.write_density(of, out.clone(), *cell, false)?,
            Command::PocketDensity(of, out, cell) => {
                self.write_density(of, out.clone(), *cell, true)?
            }
            Command::Interface(first, second) => {
                let sides = [first, second].map(|of| self.find(of).map(|found| found.set.atoms));
                let [first, second] = sides;
                let (t, frame) = (self.trajectory.clone(), self.frame());
                let found = gizmol_core::interface::Interface::of(&t, &first?, &second?, frame)?;
                if let Some(residues) = found.selected(&t) {
                    self.select(&residues)?;
                }
                let chemistry = self.chemistry();
                let crossing = found.crossing(&chemistry, t.frames.at(frame).exact());
                let held = gizmol_core::interface::counted(&crossing);
                let said = found.said(&t);
                return Ok(match held.is_empty() {
                    true => format!("interface: {said}"),
                    false => format!("interface: {said} · across it {held}"),
                });
            }
            Command::Area(of) => {
                let (_, open) = self.open_of(of)?;
                let area = open.whole(&self.trajectory, self.frame());
                return Ok(format!("{area:.1} Å²"));
            }
            Command::Validation(command::Report::By(column)) => {
                self.colour_by_validation(column)?
            }
            Command::Validation(command::Report::In(file)) => {
                gizmol_core::validation::Report::read(
                    &gizmol_core::files::read(file)
                        .map_err(|e| format!("{}: {e}", file.display()))?,
                )
                .map_err(|why| format!("{}: {why}", file.display()))?;
                self.validated = Some(file.clone());
                return self.take_validation();
            }
            Command::Vibrations => return self.vibrations_said(),
            Command::Vibration(which, None) => self.show_vibration(Some(*which))?,
            Command::Vibration(which, Some(out)) => self.swing_vibration(*which, out)?,
            Command::Cells(counts, out) => {
                // (what is beside the cell already is not of it)
                let mut of = vec![true; self.trajectory.elements.len()];
                for beside in &self.trajectory.neighbours {
                    of[beside.atoms.start as usize..beside.atoms.end as usize].fill(false);
                }
                let larger = self
                    .trajectory
                    .cells_beside(*counts, &of, self.frame(), 2_000_000)?;
                let text = gizmol_core::formats::vasp::write(&larger)?;
                crate::host::write(out, text.as_bytes())?;
                #[cfg(target_arch = "wasm32")]
                gizmol_core::files::give(out.clone(), text.into_bytes());
                self.open(std::slice::from_ref(out), false)?;
            }
            Command::Domains(file) => {
                let text = gizmol_core::files::read_to_string(file);
                let text = text.map_err(|e| format!("{}: {e}", file.display()))?;
                let domains = gizmol_core::domains::stated(&text, &self.trajectory.proteins);
                let domains = domains.map_err(|why| format!("{}: {why}", file.display()))?;
                return self.know_domains(domains);
            }
            Command::Known(file) => {
                let text = gizmol_core::files::read_to_string(file);
                let text = text.map_err(|e| format!("{}: {e}", file.display()))?;
                let known = gizmol_core::features::read(&text);
                let known = known.map_err(|why| format!("{}: {why}", file.display()))?;
                return self.know(vec![Arc::new(known)]);
            }
            Command::Proteins(of) => {
                let atoms = self.find(of)?.set.atoms;
                let found = gizmol_core::proteins::of(&self.trajectory, &atoms);
                return Ok(gizmol_core::proteins::said(&self.trajectory, &found));
            }
            Command::List => return Ok(self.listed()),
            Command::Help(word) => return command::help(word.as_deref()),
        }
        Ok(String::new())
    }

    /// What `of` is of what is shown, in this frame; or why it is nothing.
    pub(super) fn find(&self, of: &Selection) -> Result<Found, String> {
        Found::new(of.clone(), &self.trajectory, &self.polymer, self.frame())
    }

    /// Changes the scene, its parts found in the frame given.
    fn change_scene(&mut self, change: impl FnOnce(&mut Scene, usize)) {
        let frame = self.frame();
        change(&mut self.scene, frame);
        self.selected.move_part(|_| None);
        self.replan();
    }

    /// Which of the structures is called `name`.
    fn structure_called(&self, name: &str) -> Result<usize, String> {
        let each = self.models.each();
        let is_it = |m: &Model| m.called.eq_ignore_ascii_case(name);
        each.iter().position(is_it).ok_or_else(|| {
            let called = each.iter().map(|m| m.called.as_str());
            let called = called.collect::<Vec<_>>().join(", ");
            format!("no structure {name}: there is {called}")
        })
    }

    /// Opens what `names` says: files that are there, and entries of archives, which are fetched first
    /// where they are not kept.
    fn open_named(&mut self, names: &[String], beside: bool) -> Result<(), String> {
        let (mut paths, mut missing) = (Vec::new(), Vec::new());
        for name in names {
            let path = PathBuf::from(name);
            let entry = Entry::parse(name).filter(|_| !crate::host::is_there(&path));
            let Some(entry) = entry else {
                paths.push(path);
                continue;
            };
            let kept = crate::fetch::path_of(&entry);
            if !crate::host::is_there(&kept) {
                missing.push(entry);
            }
            paths.push(kept);
        }
        if missing.is_empty() {
            return self.open(&paths, beside);
        }
        if self.errands.is_fetching() {
            return Err("other entries are being fetched: one command at a time".into());
        }
        self.errands.fetch(missing, Then::These(paths, beside));
        Ok(())
    }

    fn change_part(&mut self, k: usize, change: &Change) -> Result<(), String> {
        let count = self.scene.parts.len();
        in_list(k, count, "part")?;
        match change {
            Change::On(on) => self.scene.parts[k].on = *on,
            Change::As(role) => self.scene.parts[k].role = *role,
            Change::Up if k > 0 => self.swap_parts(k - 1),
            Change::Down if k + 1 < count => self.swap_parts(k),
            Change::Remove => self.remove_part(k),
            _ => return Err(format!("part {} has none on that side", k + 1)),
        }
        self.replan();
        Ok(())
    }

    /// Changes map `k`, or the one the keys are for.
    fn change_map(
        &mut self,
        k: Option<usize>,
        change: impl FnOnce(&Map, &mut Contour),
    ) -> Result<(), String> {
        let k = k.or(self.mapped.meant()).ok_or(maps::NO_MAP)?;
        in_list(k, self.mapped.shown().len(), "map")?;
        self.mapped.change(k, change);
        Ok(())
    }

    /// Which of the views kept `name` is.
    fn stop_called(&self, name: &Name) -> Result<usize, String> {
        let stops = self.stops();
        match name {
            Name::Number(k) => in_list(*k, stops.len(), "view kept").map(|()| *k),
            Name::Called(name) => {
                let k = stops.iter().position(|stop| stop.called == *name);
                k.ok_or_else(|| format!("no view is kept as {name}"))
            }
        }
    }

    /// What a picture is drawn on: of the size asked for, else of the one it has in print, else as is
    /// usual.
    fn sheet(&self, size: Option<Size>, transparent: bool) -> Sheet {
        match size {
            Some(Size::Pixels(wide, high)) => Sheet::of(Some((wide, high)), None, transparent),
            Some(Size::Print(paper)) => Sheet::of(None, Some(paper), transparent),
            None => Sheet::of(None, self.page.paper, transparent),
        }
    }

    /// Starts a picture on `sheet` into `out`, its `letters` so many times as large as they are on one of
    /// its height ([`page::USUAL`]).
    pub(super) fn draw_picture(
        &mut self,
        out: PathBuf,
        sheet: Sheet,
        letters: f32,
    ) -> Result<(), String> {
        if self.errands.is_drawing() {
            return Err("a picture is being drawn: one at a time".into());
        }
        let scale = sheet.size.1 as f32 / page::USUAL * letters;
        let picture = Picture::start(self, out.clone(), sheet, scale);
        self.errands.draw(picture);
        self.note_done(Command::Picture {
            out,
            size: self.size_said(&sheet, &self.sheet(None, sheet.transparent)),
            letters: self.letters_said(&sheet, letters),
            transparent: sheet.transparent,
        });
        Ok(())
    }

    /// The same for a film of `what`, as long as it says or as it is.
    pub(super) fn draw_film(
        &mut self,
        out: PathBuf,
        (of, seconds): (film::Of, Option<f32>),
        sheet: Sheet,
        letters: f32,
    ) -> Result<(), String> {
        if self.errands.film().is_some() {
            return Err("a film is being drawn: one at a time".into());
        }
        let tour = self.tour(of, seconds)?;
        // (how long one of a run is hangs on the pace)
        let seconds = match of {
            film::Of::Run => Some(tour.seconds()),
            film::Of::Turn | film::Of::Views => seconds,
        };
        let scale = sheet.size.1 as f32 / page::USUAL * letters;
        let film = Film::start(self, out.clone(), tour, sheet, scale);
        self.errands.film_it(film);
        self.note_done(Command::Film {
            out,
            of: Some(of),
            seconds,
            size: self.size_said(&sheet, &film::sheet(None, self.page.paper)),
            letters: self.letters_said(&sheet, letters),
        });
        Ok(())
    }

    /// `sheet`'s size, where it is not the `usual` one's.
    fn size_said(&self, sheet: &Sheet, usual: &Sheet) -> Option<Size> {
        if (sheet.size, sheet.paper) == (usual.size, usual.paper) {
            return None;
        }
        Some(match sheet.paper {
            Some(paper) => Size::Print(paper),
            None => Size::Pixels(sheet.size.0, sheet.size.1),
        })
    }

    /// Takes in that `command` was done, for a script to do it again. What is in no file cannot be shown
    /// again.
    pub(super) fn note_done(&mut self, command: Command) {
        if self.models.are_files() {
            let moment = self.moment();
            self.record.add(moment, command);
        }
    }

    /// Takes in where the camera is as the files shown are opened.
    pub(super) fn note_opened(&mut self) {
        let files = record::files_of(&self.state());
        let camera = (self.eye.orbit, self.eye.centre);
        // (with a box drawn it is as far as holds that)
        if !self.boxed {
            self.documents.note_opened(files, camera);
        }
    }

    /// What is shown, and what a script has to know of it.
    pub fn moment(&mut self) -> Moment {
        let mut state = self.state();
        self.keep_seen(&mut state.pose);
        // (by what none of them has any more, none is laid)
        let count = state.arranged.each.len();
        let is_laid = |by: &By| *by == By::Chains || self.models.not_laid() + 1 < count;
        let superposed = &mut state.arranged.superposed;
        *superposed = superposed.take().filter(|by| count > 1 && is_laid(by));
        state.arranged.around = state
            .arranged
            .around
            .filter(|_| self.models.have_neighbours());
        let ensemble = &mut state.arranged.ensemble;
        *ensemble = ensemble.take().filter(|_| self.models.has_ensemble());
        let values = &mut state.arranged.values;
        *values = values.take().filter(|_| self.trajectory.values.is_some());
        let own: Vec<Own> = self.models.each().iter().map(Model::own).collect();
        for (shown, own) in state.arranged.each.iter_mut().zip(&own) {
            shown.whole |= !own.has_box;
            if !own.has_run {
                (shown.onto, shown.beside) = (None, 0);
            }
        }
        for stop in Arc::make_mut(&mut state.stops) {
            self.keep_seen(&mut stop.pose);
            // (a film of them has one size)
            stop.pose.page.paper = None;
        }
        let files = record::files_of(&state);
        let of_views = state.stops.iter().flat_map(|stop| &stop.pose.maps);
        let mut all = files.clone();
        for map in of_views {
            if !all.contains(&map.which.file) {
                all.push(map.which.file.clone());
            }
        }
        let maps = self.mapped.as_opened(&crate::maps::among(&all, true));
        let opened = self.documents.opened_with(&files);
        let [(centre, radius), _] = self.bounds();
        Moment {
            own,
            usual: Style::default_for(&self.polymer),
            maps,
            opened,
            // (which map is chosen in the window says how far one by itself reaches)
            framed: (self.chosen_map().is_none()).then(|| (Orbit::framing(radius), centre)),
            state,
        }
    }

    /// Takes out of `pose` what is of nothing there is here, and so not seen: no command can say it.
    fn keep_seen(&self, pose: &mut Pose) {
        let plan = match pose.scene == self.scene {
            true => self.plan.clone(),
            false => Arc::new(pose.scene.plan(&self.trajectory, &self.polymer)),
        };
        let some = |found: &Result<Vec<bool>, SelectError>| {
            let atoms = found.as_ref();
            atoms.is_ok_and(|atoms| atoms.contains(&true))
        };
        let mut found = plan.found.iter().map(some);
        pose.scene.parts.retain(|_| found.next() == Some(true));
        let mut found = plan.measures.iter().map(Result::is_ok);
        pose.scene.measures.retain(|_| found.next() == Some(true));
        let last = self.trajectory.frames.count() - 1;
        pose.frame = pose.frame.min(last);
        let near = pose.maps.iter_mut().map(|map| &mut map.contour);
        for contour in near {
            let Some((of, frame)) = &mut contour.near else {
                continue;
            };
            *frame = (*frame).min(last);
            if !some(&of.atoms(&self.trajectory, &self.polymer, *frame)) {
                // (near nothing there is nothing of it)
                (contour.near, contour.on) = (None, false);
            }
        }
        (pose.scene.parts.iter_mut()).for_each(|part| part.frame = part.frame.min(last));
        pose.boxed &= self.trajectory.frames.at(pose.frame).cell.is_some();
        *pose = record::plain(pose.clone());
    }

    /// Writes the script that does what was done into the file at `path`.
    pub(super) fn save_script(&mut self, path: &Path) -> Result<(), String> {
        if !self.models.are_files() {
            return Err(
                "a script names files, and this molecule is in none: open one first".into(),
            );
        }
        let moment = self.moment();
        let (commands, missing) = self.record.script(&moment);
        let saved = script::save(path, &commands, &missing);
        saved.map_err(|e| format!("not saved: {e}"))?;
        let mut said = format!("saved: {}", path.display());
        if !missing.is_empty() {
            said += &format!(" · it cannot say {}", missing.join(", nor "));
        }
        self.say(said);
        Ok(())
    }

    /// How large its letters are, where something is written on it and they are not as is usual.
    fn letters_said(&self, sheet: &Sheet, letters: f32) -> Option<f32> {
        let is_named = |part: &Part| matches!(part.role, Role::Named(_));
        let is_written = self.page.keyed
            || !self.scene.measures.is_empty()
            || self.scene.parts.iter().any(is_named);
        let is_usual = sheet.paper.is_some() || (letters - 1.0).abs() < 1e-3;
        (is_written && !is_usual).then_some(letters)
    }

    /// How much of what is drawn or kept is said by words that mean nothing here.
    fn unfound(&self) -> usize {
        let kept = self.stops.iter().map(|stop| &stop.pose);
        let of_kept = kept.clone().map(|pose| {
            let plan = pose.scene.plan(&self.trajectory, &self.polymer);
            let parts = plan.found.iter().filter(|found| found.is_err()).count();
            parts + plan.measures.iter().filter(|m| m.is_err()).count()
        });
        let parts = self.plan.found.iter().filter(|found| found.is_err());
        let measures = self.plan.measures.iter().filter(|m| m.is_err());
        let maps = kept.flat_map(|pose| &pose.maps).chain(self.mapped.shown());
        let near = maps.filter_map(|map| map.contour.near.as_ref());
        let near = near.filter(|(of, frame)| {
            let found = of.atoms(&self.trajectory, &self.polymer, *frame);
            found.is_err()
        });
        let drawn = parts.count() + measures.count() + near.count();
        of_kept.sum::<usize>() + drawn + self.models.unfitted()
    }

    /// Calls structure `k` something else, if nothing that is drawn or kept names it.
    fn call(&mut self, k: usize, new: &str) -> Result<(), String> {
        let each = self.models.each();
        if each.iter().any(|m| m.called.eq_ignore_ascii_case(new)) {
            return Err(format!("{new}: one is called so"));
        }
        let old = each[k].called.clone();
        let before = self.unfound();
        let named = |view: &mut View, name: &str| {
            view.models.get_mut(k).call(name.into());
            let system = view.models.system();
            view.load_in_place(system);
        };
        named(self, new);
        if self.unfound() > before {
            named(self, &old);
            return Err(format!(
                "{old}: something drawn or kept is said by that name"
            ));
        }
        Ok(())
    }

    /// What is between `atoms` in this frame.
    fn measured(&self, atoms: &[u32]) -> String {
        let frame = self.trajectory.frames.at(self.frame());
        let places: Vec<[f64; 3]> = atoms.iter().map(|&a| frame.exact()[a as usize]).collect();
        let measure = Measure::of(&places);
        measure.map_or("nothing here".into(), |measure| measure.value())
    }

    /// What `table` is of, in what is shown.
    fn source_of(&mut self, table: &Table) -> Result<Source, String> {
        let run = |of: &Selection| {
            let what = (self.find(of)?.of, self.frame());
            let k = self.run_with_some_of(&what).ok_or(self.no_run())?;
            let model = &self.models.each()[k];
            Ok::<_, String>((Of::new(model, what), model.moving().clone()))
        };
        Ok(match table {
            Table::Rmsd(of) => Source::Rmsd(run(of)?.0),
            Table::Rmsf(of) => {
                let (of, run) = run(of)?;
                Source::Rmsf(of, run)
            }
            Table::Followed(of) => {
                let atoms = of.atoms(&self.trajectory, &self.polymer)?;
                Source::Followed(self.trajectory.clone(), atoms)
            }
            Table::Atoms(of) => {
                let atoms = self.find(of)?.set.atoms;
                Source::Atoms(self.trajectory.clone(), atoms, self.frame())
            }
            Table::Clusters(by) => Source::Clusters(Alike(run(&by.of)?.0), by.within),
            Table::Backbone(of) => {
                let atoms = self.find(of)?.set.atoms;
                let polymer = Arc::new(self.polymer.clone());
                Source::Backbone(self.trajectory.clone(), polymer, atoms, self.frame())
            }
            Table::SideChains(of) => {
                let atoms = self.find(of)?.set.atoms;
                Source::SideChains(self.trajectory.clone(), atoms, self.frame())
            }
            Table::Touching(of) => {
                let (rows, atoms) = (self.contact_rows()?, self.find(of)?.set.atoms);
                Source::Touching(self.trajectory.clone(), rows, atoms, self.frame())
            }
            Table::QScores(of) => {
                let (map, atoms) = (self.density()?, self.find(of)?.set.atoms);
                Source::QScores(self.trajectory.clone(), map, atoms, self.frame())
            }
            Table::Displacements(of) => {
                let (likes, atoms) = (self.likes()?, self.find(of)?.set.atoms);
                Source::Displacements(self.trajectory.clone(), likes, atoms, self.frame())
            }
            Table::Areas(of) => {
                let (atoms, open) = self.open_of(of)?;
                Source::Areas(self.trajectory.clone(), atoms, open, self.frame())
            }
            Table::Modes(of) => Source::Modes(Moved(run(of)?.0), false),
            Table::ModesFollowed(of) => Source::Modes(Moved(run(of)?.0), true),
            Table::Folds(of) => {
                let atoms = self.find(of)?.set.atoms;
                let amino = self.polymer.backbones.iter().flat_map(|b| &b.residues);
                if !amino.clone().any(|residue| atoms[residue.ca as usize]) {
                    return Err(format!("{}: there is no amino acid in it", of.text()));
                }
                let polymer = Arc::new(self.polymer.clone());
                Source::Folds(self.trajectory.clone(), polymer, atoms)
            }
            Table::Gyration(of) => {
                let atoms = self.find(of)?.set.atoms;
                let weighed = gizmol_core::gyration::weighed(&self.trajectory, &atoms);
                if weighed.is_empty() {
                    return Err(format!("{}: none of it has a mass", of.text()));
                }
                Source::Gyration(self.trajectory.clone(), weighed)
            }
            Table::Interface(first, second) => {
                let sides = [first, second].map(|of| self.find(of).map(|found| found.set.atoms));
                let [first, second] = sides;
                Source::Interface(self.trajectory.clone(), [first?, second?], self.frame())
            }
            Table::Domains(of) => {
                let atoms = self.find(of)?.set.atoms;
                gizmol_core::domains::said(&self.trajectory)?;
                Source::Domains(self.trajectory.clone(), atoms)
            }
            Table::Vibrations => {
                self.vibrations_said()?;
                Source::Vibrations(self.trajectory.clone())
            }
            Table::Polyhedra => {
                // (those of what is asked for, whether they were drawn yet or not)
                let Some(marked) = self.plan.enclosed() else {
                    return Err("no polyhedra are drawn: polyhedra SELECTION draws them".into());
                };
                let (t, frame) = (self.trajectory.clone(), self.frame());
                let found = gizmol_core::polyhedra::of(&t, &self.bonds, marked, frame);
                Source::Polyhedra(t, found, frame)
            }
            Table::Validation(of) => {
                let atoms = self.find(of)?.set.atoms;
                Source::Validation(Arc::new(self.report()?), self.trajectory.clone(), atoms)
            }
            Table::Variants(of) => {
                let atoms = self.find(of)?.set.atoms;
                gizmol_core::features::said(&self.trajectory)?;
                Source::Variants(self.trajectory.clone(), atoms)
            }
            Table::Features(of) => {
                let atoms = self.find(of)?.set.atoms;
                // (why not, if it cannot be)
                gizmol_core::features::said(&self.trajectory)?;
                Source::Features(self.trajectory.clone(), atoms)
            }
            Table::Proteins(of) => {
                let atoms = self.find(of)?.set.atoms;
                if !self.trajectory.names_proteins() {
                    return Err(gizmol_core::proteins::said(&self.trajectory, &[]));
                }
                Source::Proteins(self.trajectory.clone(), atoms)
            }
            Table::BasePairs(of) => {
                let atoms = self.find(of)?.set.atoms;
                if self.polymer.nucleic.is_empty() {
                    return Err("there is no DNA or RNA here".into());
                }
                let polymer = Arc::new(self.polymer.clone());
                Source::BasePairs(self.trajectory.clone(), polymer, atoms, self.frame())
            }
            Table::Interfaces(of) => {
                let atoms = self.find(of)?.set.atoms;
                let polymer = Arc::new(self.polymer.clone());
                let chemistry = self.chemistry();
                Source::Interfaces(
                    self.trajectory.clone(),
                    polymer,
                    chemistry,
                    atoms,
                    self.frame(),
                )
            }
            Table::Crossing(first, second) => {
                let sides = [first, second].map(|of| self.find(of).map(|found| found.set.atoms));
                let [first, second] = sides;
                let sides = [first?, second?];
                Source::Crossing(
                    self.trajectory.clone(),
                    self.chemistry(),
                    sides,
                    self.frame(),
                )
            }
            Table::Pockets(of) => {
                let atoms = self.find(of)?.set.atoms;
                Source::Pockets(self.trajectory.clone(), atoms, self.frame())
            }
            Table::Contacts(of) => {
                if self.trajectory.frames.count() < 2 {
                    return Err(self.no_run().into());
                }
                let atoms = self.find(of)?.set.atoms;
                let count = atoms.len();
                let is_massless = |atom| self.trajectory.is_massless(atom);
                let joining = Joining {
                    of: vec![(atoms, Which::All)],
                    hidden: (0..count).map(is_massless).collect(),
                };
                Source::Contacts(self.counted(joining))
            }
            Table::AreaFollowed(of) => {
                Source::AreaFollowed(self.trajectory.clone(), self.open_of(of)?.1)
            }
        })
    }

    /// The atoms an area is of, and what of them water can touch.
    fn open_of(&self, Bare { of, beside }: &Bare) -> Result<(Vec<bool>, Open), String> {
        let atoms = self.find(of)?.set.atoms;
        let beside = beside.as_ref().map(|beside| self.find(beside));
        let beside = beside.transpose()?.map(|beside| beside.set.atoms);
        let open = Open::new(&self.trajectory, &atoms, beside.as_deref());
        Ok((atoms, open))
    }

    /// The first run that has some of `what`, or the only one there is.
    pub fn run_with_some_of(&self, (what, frame): &(Selection, usize)) -> Option<usize> {
        let each = self.models.each();
        let runs = || (0..each.len()).filter(|&k| each[k].has_run());
        let has_some = |&k: &usize| {
            let of = |atom: usize| self.models.model_of(self.trajectory.structure_of(atom)) == k;
            let atoms = what.atoms(&self.trajectory, &self.polymer, *frame);
            atoms.is_ok_and(|atoms| (0..atoms.len()).any(|atom| atoms[atom] && of(atom)))
        };
        match runs().count() {
            1 => runs().next(),
            _ => runs().find(has_some).or(runs().next()),
        }
    }

    /// What there is, as the commands name it.
    fn listed(&self) -> String {
        let mut lines = Vec::new();
        for model in self.models.each() {
            let atoms = model.file().elements.len();
            lines.push(format!(
                "structure {}: {}, {atoms} atoms",
                model.called, model.name
            ));
        }
        let count = self.trajectory.frames.count();
        lines.push(format!("frame {} of {count}", self.frame() + 1));
        let on = |on: bool| if on { "" } else { " (off)" };
        for (k, part) in self.scene.parts.iter().enumerate() {
            let (of, role) = (part.of.text(), part.role.text());
            lines.push(format!("part {}: {of} as {role}{}", k + 1, on(part.on)));
        }
        for (k, shown) in self.mapped.shown().iter().enumerate() {
            let name = file_name(&shown.which.file);
            let level = self.mapped.map(shown);
            let level = level.map_or(String::new(), |map| shown.contour.written(map));
            let (shape, on) = (shown.contour.shape.name(), on(shown.contour.on));
            lines.push(format!("map {}: {name} at {level} as {shape}{on}", k + 1));
        }
        for (k, measured) in self.scene.measures.iter().enumerate() {
            let between = measured.between.iter().map(Selection::text);
            let between = between.collect::<Vec<_>>().join(" to ");
            let atoms = measured.atoms(&self.trajectory, &self.polymer);
            let value = atoms.map_or_else(|why| why, |atoms| self.measured(&atoms));
            let on = on(measured.on);
            lines.push(format!("measurement {}: {between}: {value}{on}", k + 1));
        }
        for (k, stop) in self.stops().iter().enumerate() {
            let (called, way, stay) = (&stop.called, stop.way, stop.stay);
            lines.push(format!(
                "view {}: {called}, way {way} s, stay {stay} s",
                k + 1
            ));
        }
        lines.join("\n")
    }
}

/// Whether there is a thing `k`, from 0, of `count`; or an error that says how many there are.
fn in_list(k: usize, count: usize, what: &str) -> Result<(), String> {
    match count {
        _ if k < count => Ok(()),
        0 => Err(format!("there is no {what}")),
        1 => Err(format!("no {what} {}: there is one", k + 1)),
        count => Err(format!("no {what} {}: there are {count}", k + 1)),
    }
}

/// Has `contour` be as `asked`, found in `frame`; what that does not say stays.
fn ask(contour: &mut Contour, asked: &Asked, frame: usize) {
    contour.level = asked.level.unwrap_or(contour.level);
    contour.both |= asked.both;
    contour.shape = asked.shape.unwrap_or(contour.shape);
    if let Some(of) = &asked.near {
        contour.near = Some((of.clone(), frame));
    }
}
