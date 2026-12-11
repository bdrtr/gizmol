//! Doing what a [`Command`] says, for a script and for what is typed in the window. What keys and
//! menus do is [`View::attempt_in`]'s; here is what else there is to say.

use gizmol_core::contour::{Asked, Contour};
use gizmol_core::map::Map;
use gizmol_core::measure::Measure;

use crate::command::{self, Change, Command, Kind, Name, Size};
use crate::film::{self, Film};
use crate::measuring::Of;
use crate::models::file_name;
use crate::orbit;
use crate::page;
use crate::tabling::{Source, Table};

use super::*;

impl View {
    /// Does `command`; or does not, and says why. What it has to say otherwise is a line, or several, or
    /// nothing. Where it goes on after that, as a picture's drawing does, it [is busy](Self::is_busy),
    /// and then says [how that ended](Self::take_end).
    pub fn run(&mut self, world: &mut World, command: &Command) -> Outcome {
        // What was said before is no answer to this.
        let before = self.notice.take();
        self.ended = None;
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

    /// Whether something asked for is not done yet: files to be fetched, a picture or a film to be
    /// drawn, the way to a view kept.
    pub fn is_busy(&self) -> bool {
        self.fetching.is_some()
            || self.picture.is_some()
            || self.film.is_some()
            || self.table.is_some()
            || self.trip.is_some()
    }

    /// How what it was busy with ended, once.
    pub fn take_end(&mut self) -> Option<Outcome> {
        self.ended.take()
    }

    /// Takes in how something it was busy with ended, and says it.
    pub(super) fn end(&mut self, ended: Outcome) {
        if let Ok(Said::Note(said)) | Err(said) = &ended {
            self.say(said.clone());
        }
        self.ended = Some(ended);
    }

    /// Takes in a table that is made.
    pub(super) fn follow_table(&mut self) {
        if let Some(table) = self.table.take_if(|table| table.is_done()) {
            self.end(table.finish());
        }
    }

    /// What goes on by itself, where there is no window to draw: files that come, drawings that end,
    /// ways that are gone at once.
    pub fn go_on(&mut self) {
        self.follow_picture(0.0);
        self.follow_film();
        self.follow_fetching();
        self.follow_table();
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
        let begun = std::time::Instant::now();
        while begun.elapsed().as_millis() < 8 {
            let Some(outcome) = script.go_on(self, world) else {
                break;
            };
            if let Ok(Said::Note(said) | Said::Answer(said)) | Err(said) = outcome {
                self.say(said);
            }
        }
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
                self.attempt_in(world, *action)?;
            }
            Command::Turn(action, on) => {
                let panels = Panels::of(world);
                if self.is_on(*action, panels) != *on {
                    self.attempt_in(world, *action)?;
                }
            }
            Command::Open { names, beside } => self.open_named(names, *beside)?,
            Command::Close(name) => self.close(self.structure_called(name)?)?,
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
            Command::Fit(by) => self.fit(by.clone())?,
            Command::Smooth(beside) => self.smooth(*beside)?,
            Command::Pace(speed) => self.pace.set(*speed),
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
                    Role::Joined(which) => scene.join(of.clone(), Some(which), frame),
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
                let frame = self.frame;
                self.change_map(*map, |_, contour| ask(contour, asked, frame))?;
            }
            Command::BothSides(map, both) => {
                self.change_map(*map, |_, contour| contour.both = *both)?;
            }
            Command::Near(map, of) => {
                of.iter().try_for_each(|of| self.find(of).map(drop))?;
                let near = of.clone().map(|of| (of, self.frame));
                self.change_map(*map, |_, contour| contour.near = near)?;
            }
            Command::Scale(map, scale) => {
                let map = map.or(self.mapped.potential());
                self.change_map(map, |_, contour| contour.scale = Some(*scale))?;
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
                (self.orbit, self.centre, self.trip) = (*orbit, *centre, None);
            }
            Command::Orbit(about, up) => {
                self.orbit.turn(about.to_radians(), up.to_radians());
                self.trip = None;
            }
            Command::Zoom(times) => {
                let away = self.orbit.distance / times;
                self.orbit.distance = away.clamp(orbit::NEAREST, orbit::FARTHEST);
                self.trip = None;
            }
            Command::Centre(of) => {
                let found = self.find(of)?;
                self.turn_about((found.set.centre, found.set.radius as f32));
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
            Command::Plot(of) => {
                if self.trajectory.frames.count() < 2 {
                    return Err(NO_RUN.into());
                }
                self.plotted = Some((self.find(of)?.of, self.frame));
            }
            Command::Picture {
                out,
                size,
                transparent,
            } => {
                let sheet = self.sheet(*size, *transparent);
                self.draw_picture(out.clone(), sheet, sheet.size.1 as f32 / page::USUAL)?;
            }
            Command::Film {
                out,
                of,
                seconds,
                size,
            } => {
                let Sheet { size, paper, .. } = self.sheet(*size, false);
                let sheet = film::sheet(paper.is_none().then_some(size), paper);
                let tour = self.tour(of.unwrap_or(self.usual_film()), *seconds)?;
                self.draw_film(out.clone(), tour, sheet, sheet.size.1 as f32 / page::USUAL)?;
            }
            Command::Table(table, out) => {
                let source = self.source_of(table)?;
                self.table = Some(Tabling::start(source, out.clone()));
            }
            Command::List => return Ok(self.listed()),
            Command::Help(word) => return command::help(word.as_deref()),
        }
        Ok(String::new())
    }

    /// What `of` is of what is shown, in this frame; or why it is nothing.
    fn find(&self, of: &Selection) -> Result<Found, String> {
        Found::new(of.clone(), &self.trajectory, &self.polymer, self.frame)
    }

    /// Changes the scene, its parts found in the frame given.
    fn change_scene(&mut self, change: impl FnOnce(&mut Scene, usize)) {
        change(&mut self.scene, self.frame);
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
            let entry = Entry::parse(name).filter(|_| !path.exists());
            let Some(entry) = entry else {
                paths.push(path);
                continue;
            };
            let kept = crate::fetch::path_of(&entry);
            if !kept.exists() {
                missing.push(entry);
            }
            paths.push(kept);
        }
        if missing.is_empty() {
            return self.open(&paths, beside);
        }
        if self.fetching.is_some() {
            return Err("other entries are being fetched: one command at a time".into());
        }
        self.start_fetching(missing, Then::These(paths, beside));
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

    /// Starts a picture on `sheet` into `out`, what is written on it `scale` times as large.
    pub(super) fn draw_picture(
        &mut self,
        out: PathBuf,
        sheet: Sheet,
        scale: f32,
    ) -> Result<(), String> {
        if self.picture.is_some() {
            return Err("a picture is being drawn: one at a time".into());
        }
        self.picture = Some(Picture::start(self, out, sheet, scale));
        Ok(())
    }

    /// The same for a film along `tour`.
    pub(super) fn draw_film(
        &mut self,
        out: PathBuf,
        tour: crate::tour::Tour,
        sheet: Sheet,
        scale: f32,
    ) -> Result<(), String> {
        if self.film.is_some() {
            return Err("a film is being drawn: one at a time".into());
        }
        self.film = Some(Film::start(self, out, tour, sheet, scale));
        Ok(())
    }

    /// What is between `atoms` in this frame.
    fn measured(&self, atoms: &[u32]) -> String {
        let frame = self.trajectory.frames.at(self.frame);
        let places: Vec<[f64; 3]> = atoms.iter().map(|&a| frame.exact()[a as usize]).collect();
        let measure = Measure::of(&places);
        measure.map_or("nothing here".into(), |measure| measure.value())
    }

    /// What `table` is of, in what is shown.
    fn source_of(&self, table: &Table) -> Result<Source, String> {
        let run = |of: &Selection| {
            let what = (self.find(of)?.of, self.frame);
            let k = self.run_with_some_of(&what).ok_or(NO_RUN)?;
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
                Source::Atoms(self.trajectory.clone(), atoms, self.frame)
            }
        })
    }

    /// The first run that has some of `what`, or the only one there is.
    pub fn run_with_some_of(&self, (what, frame): &(Selection, usize)) -> Option<usize> {
        let each = self.models.each();
        let runs = || (0..each.len()).filter(|&k| each[k].has_run());
        let has_some = |&k: &usize| {
            let of = |atom: usize| self.trajectory.structure_of(atom) == k;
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
        lines.push(format!("frame {} of {count}", self.frame + 1));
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
