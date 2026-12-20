//! The script of what was done: what led to each file drawn or saved, and to what is shown now. It is made
//! from what was shown at those moments, and not from what keys were pressed, so what the mouse did is in
//! it, and what was tried and left is not.
//!
//! [`Replay`] has what a script shows so far, and says what is to be done for it to show a [`Moment`].
//! Everything it says is absolute, whatever there was before it. It knows what each command does by doing
//! the same to what it has; where that does not come to what is wanted, it says what is missing.

use std::path::PathBuf;

use gizmol_core::colour::Colouring;
use gizmol_core::conformations::Conformations;
use gizmol_core::contacts::Which;
use gizmol_core::contour::{Asked, Contour};
use gizmol_core::notes::Naming;
use gizmol_core::scene::{Part, Role, Scene};
use gizmol_core::select::Selection;
use gizmol_core::style::Style;
use gizmol_core::superpose::By;
use gizmol_core::together::free_name;

use crate::command::{Change, Command, Kind, Name};
use crate::controls::Action;
use crate::finish::Finish;
use crate::history::State;
use crate::maps;
use crate::models::{Arranged, Files, Onto, Origin, Shown};
use crate::orbit::Orbit;
use crate::page::Page;
use crate::tour::Stop;
use crate::video::RATE;
use crate::view::Pose;

/// Where the camera is: from where, and about what.
pub type Camera = (Orbit, [f64; 3]);

/// What a script has to know of a structure.
#[derive(Clone, Debug)]
pub struct Own {
    /// What it is called where no other has that name.
    pub name: String,
    /// Whether it is a simulation's, in a box its molecules can be whole across.
    pub has_box: bool,
    /// Whether it has a run.
    pub has_run: bool,
    /// Whether some of its residues have several conformations to show.
    pub has_several: bool,
}

/// What was shown at a moment, and what a script has to know of it.
#[derive(Clone)]
pub struct Moment {
    /// What was shown.
    pub state: State,
    /// What its structures are.
    pub own: Vec<Own>,
    /// The style everything has when they are opened.
    pub usual: Style,
    /// Every map of its files and of its views', and how each is drawn when those are opened.
    pub maps: Vec<maps::Shown>,
    /// Where the camera is then, if that is known.
    pub opened: Option<Camera>,
    /// Where `reset` puts it, if that is known.
    pub framed: Option<Camera>,
}

/// The files of what `state` shows, in an order in which, opened together, they are that again: each
/// structure with its run after it, and the maps in theirs. A Gaussian cube is a structure and a map.
pub fn files_of(state: &State) -> Vec<PathBuf> {
    let files = state
        .arranged
        .each
        .iter()
        .filter_map(|shown| match &shown.from {
            Origin::File(files) => Some(files),
            Origin::Memory(_) => None,
        });
    let mut structures = files.peekable();
    let mut paths: Vec<PathBuf> = Vec::new();
    let mut add = |files: &Files| {
        paths.push(files.structure.clone());
        paths.extend(files.run.iter().cloned());
    };
    let mut maps: Vec<&PathBuf> = state.pose.maps.iter().map(|map| &map.which.file).collect();
    maps.dedup();
    let mut alone = Vec::new();
    for map in maps {
        let is_one = |files: &&Files| files.structure == *map;
        match structures.clone().any(|files| is_one(&files)) {
            true => {
                while structures
                    .next_if(|files| !is_one(files))
                    .map(&mut add)
                    .is_some()
                {}
            }
            false => alone.push(map.clone()),
        }
    }
    structures.for_each(add);
    paths.extend(alone);
    paths
}

/// What was done that stays, such as a picture drawn, and what was shown then.
#[derive(Default)]
pub struct Record(Vec<(Moment, Command)>);

impl Record {
    /// Takes in that `command` was done, with what `moment` has shown.
    pub fn add(&mut self, moment: Moment, command: Command) {
        self.0.push((moment, command));
    }

    /// Takes in that the last that `is_it` was not done after all.
    pub fn let_go(&mut self, is_it: impl Fn(&Command) -> bool) {
        if let Some(k) = self.0.iter().rposition(|(_, command)| is_it(command)) {
            self.0.remove(k);
        }
    }

    /// The commands that do all that again and then show what is shown `now`; and what they cannot.
    pub fn script(&self, now: &Moment) -> (Vec<Command>, Vec<String>) {
        let mut replay = Replay::default();
        replay.say(Command::Defaults);
        for (moment, command) in &self.0 {
            replay.show(moment);
            replay.say(command.clone());
        }
        replay.show(now);
        (replay.said, replay.missing)
    }
}

/// What a script shows so far, and the script.
#[derive(Clone)]
struct Replay {
    arranged: Arranged,
    /// The maps shown, and whether it is known which are on.
    maps: Vec<maps::Shown>,
    is_known_on: bool,
    scene: Scene,
    background: crate::background::Background,
    finish: Finish,
    page: Page,
    boxed: bool,
    frame: usize,
    /// None where what was done last put it somewhere only the atoms say.
    camera: Option<Camera>,
    stops: Vec<Stop>,
    said: Vec<Command>,
    missing: Vec<String>,
}

impl Default for Replay {
    /// What gizmol shows as it starts, but for the molecule it has then.
    fn default() -> Replay {
        Replay {
            arranged: Arranged::default(),
            maps: Vec::new(),
            is_known_on: true,
            scene: Scene::default(),
            background: Default::default(),
            finish: Finish::default(),
            page: Page::default(),
            boxed: false,
            frame: 0,
            camera: None,
            stops: Vec::new(),
            said: Vec::new(),
            missing: Vec::new(),
        }
    }
}

impl Replay {
    fn say(&mut self, command: Command) {
        self.said.push(command);
    }

    fn miss(&mut self, what: &str) {
        if !self.missing.iter().any(|missing| missing == what) {
            self.missing.push(what.into());
        }
    }

    /// Says what it takes to show `moment`.
    fn show(&mut self, moment: &Moment) {
        self.arrange(moment);
        self.keep_views(moment);
        self.pose(&moment.state.pose, moment);
    }

    /// The structures: opened together unless they are there, and each then as it is shown.
    fn arrange(&mut self, moment: &Moment) {
        let wanted = &moment.state.arranged;
        let both = self.arranged.each.iter().zip(&wanted.each);
        let are_there = self.arranged.each.len() == wanted.each.len()
            && both.clone().all(|(is, to)| files_are(is, to))
            && (both.clone().all(|(is, to)| is.called == to.called) || !self.names_structures());
        let kept = moment.state.stops.iter().map(|stop| &stop.pose);
        let mut poses = kept.chain([&moment.state.pose]);
        if !are_there || poses.any(|pose| self.new_maps(&pose.maps).is_none()) {
            self.open(moment);
        }
        self.call(wanted);
        // Each assembly by itself, unless all have the same.
        let which: Vec<Option<usize>> = wanted.each.iter().map(|to| to.assembly).collect();
        let is: Vec<Option<usize>> = self.arranged.each.iter().map(|is| is.assembly).collect();
        if is != which {
            match which.iter().all(|one| *one == which[0]) {
                true => self.say(Command::Assembly(which[0], None)),
                false => {
                    for (k, to) in wanted
                        .each
                        .iter()
                        .enumerate()
                        .filter(|(k, _)| is[*k] != which[*k])
                    {
                        self.say(Command::Assembly(which[k], Some(to.called.clone())));
                    }
                }
            }
            let each = self.arranged.each.iter_mut().zip(which);
            each.for_each(|(is, which)| is.assembly = which);
            self.scene.let_go(Role::Site);
            self.scene.let_go(Role::Hidden);
            self.camera = None;
        }
        self.turn_all(
            moment,
            Action::Conformations,
            |own| own.has_several,
            |shown| conformations(shown) == Conformations::All,
            "that some structures show every conformation, and others do not",
        );
        if self.arranged.around != wanted.around {
            self.say(Command::Neighbours(wanted.around.clone()));
            self.camera = None;
        }
        self.turn_all(
            moment,
            Action::Whole,
            |own| own.has_box,
            |shown| shown.whole,
            "that some simulations' molecules are whole, and others' are not",
        );
        let runs = |of: &Arranged| -> Vec<(Option<Onto>, usize)> {
            let each = of
                .each
                .iter()
                .zip(&moment.own)
                .filter(|(_, own)| own.has_run);
            let each = each.map(|(shown, _)| (shown.onto.clone(), shown.beside));
            each.collect()
        };
        let (is, to) = (runs(&self.arranged), runs(wanted));
        // (a frame is the one the others are laid over where they are seen one at a time)
        if is != to && self.arranged.ensemble.take().is_some() {
            self.say(Command::Ensemble(None));
            (self.frame, self.camera) = (0, None);
        }
        if let Some((onto, beside)) = to.first() {
            if is.iter().any(|(is, _)| is != onto) {
                if let Some(onto) = onto {
                    self.go_to(onto.frame);
                }
                self.say(Command::Fit(onto.clone().map(|onto| onto.by)));
                self.camera = None;
            }
            if is.iter().any(|(_, is)| is != beside) {
                self.say(Command::Smooth(*beside));
                self.camera = None;
            }
            if to.iter().any(|run| *run != to[0]) {
                self.miss("that some runs are laid over a frame or smoothed, and others are not");
            }
        }
        if self.arranged.superposed != wanted.superposed {
            self.say(Command::Superpose(wanted.superposed.clone()));
            self.camera = None;
        }
        if self.arranged.ensemble != wanted.ensemble {
            self.say(Command::Ensemble(wanted.ensemble.clone()));
            (self.frame, self.camera) = (0, None);
        }
        if self.arranged.values != wanted.values {
            self.say(Command::Values(wanted.values.clone()));
            // (with them everything is coloured by them)
            if wanted.values.is_some() {
                let style = self.scene.look().0;
                self.scene.draw_all((style, Colouring::Values));
            }
        }
        self.arranged = wanted.clone();
    }

    /// What the one command for `action` does to all the structures that have what it is for: whether it
    /// `is` so of them. Where they are `unlike` one another, that is missing.
    fn turn_all(
        &mut self,
        moment: &Moment,
        action: Action,
        has: fn(&Own) -> bool,
        is: fn(&Shown) -> bool,
        unlike: &str,
    ) {
        let all = |of: &Arranged| {
            let each = of.each.iter().zip(&moment.own).filter(|(_, own)| has(own));
            let each: Vec<bool> = each.map(|(shown, _)| is(shown)).collect();
            each.first()
                .map(|first| (*first, each.iter().all(|one| one == first)))
        };
        let Some((to, are_alike)) = all(&moment.state.arranged) else {
            return;
        };
        if !are_alike {
            self.miss(unlike);
        }
        if all(&self.arranged) != Some((to, true)) {
            self.say(Command::Turn(action, to));
            self.camera = None;
        }
    }

    /// The files of the maps `wanted` that are not there, or not in their order; none where they cannot
    /// be added, as one that has atoms too would add those.
    fn new_maps(&self, wanted: &[maps::Shown]) -> Option<Vec<PathBuf>> {
        let mut files: Vec<&PathBuf> = wanted.iter().map(|map| &map.which.file).collect();
        files.dedup();
        // Those that are there stay, as far as they are in that order.
        let mut left = &self.maps[..];
        let stay = files.iter().take_while(|file| {
            let Some(at) = left.iter().position(|map| map.which.file == ***file) else {
                return false;
            };
            left = &left[at..];
            let mut of_it = wanted.iter().filter(|map| map.which.file == ***file);
            of_it.all(|map| left.iter().any(|is| is.which == map.which))
        });
        let new: Vec<PathBuf> = files[stay.count()..].iter().copied().cloned().collect();
        let has_atoms = !new.is_empty() && !maps::among(&new, false).others.is_empty();
        (!has_atoms).then_some(new)
    }

    /// Adds the maps `wanted` that are not there, if that can be.
    fn add_maps(&mut self, wanted: &[maps::Shown], moment: &Moment) {
        let new = self.new_maps(wanted).unwrap_or_default();
        if new.is_empty() {
            return;
        }
        self.maps.retain(|map| !new.contains(&map.which.file));
        for file in &new {
            let of_it = moment.maps.iter().filter(|map| map.which.file == *file);
            self.maps.extend(of_it.cloned());
        }
        let names = new.iter().map(|path| path.to_string_lossy().into());
        self.say(Command::Open {
            names: names.collect(),
            beside: true,
        });
        self.camera = None;
    }

    /// Opens all that `moment` has, in place of what there is.
    fn open(&mut self, moment: &Moment) {
        let each = &moment.state.arranged.each;
        let paths = files_of(&moment.state);
        let opened = maps::among(&paths, true);
        let is_it = |(files, shown): (&Files, &Shown)| match &shown.from {
            Origin::File(of) => (&of.structure, &of.run) == (&files.structure, &files.run),
            Origin::Memory(_) => false,
        };
        let files = Files::among(&opened.others).unwrap_or_default();
        if files.len() != each.len() || !files.iter().zip(each).all(is_it) {
            self.miss("which of the files' atoms and maps are shown");
        }
        let names = paths.iter().map(|path| path.to_string_lossy().into());
        self.say(Command::Open {
            names: names.collect(),
            beside: false,
        });
        self.arranged = Arranged {
            each: Vec::new(),
            superposed: None,
            around: None,
            ensemble: None,
            values: None,
        };
        for (shown, own) in each.iter().zip(&moment.own) {
            let called = free_name(&own.name, |name| self.is_taken(name));
            let mut shown = shown.clone();
            (shown.called, shown.assembly, shown.whole) = (called, Some(0), true);
            (shown.beside, shown.onto) = (0, None);
            if let Origin::File(files) = &mut shown.from {
                files.conformations = Conformations::First;
            }
            self.arranged.each.push(shown);
        }
        let mut maps = moment.maps.clone();
        maps.retain(|map| paths.contains(&map.which.file));
        (self.maps, self.is_known_on) = (maps, true);
        self.scene = Scene::of_all(moment.usual, self.scene.look().1);
        (self.frame, self.stops) = (0, Vec::new());
        // (with a box the camera is as far as holds that)
        self.camera = moment.opened.filter(|_| !self.boxed);
    }

    /// Calls the structures what they are `wanted` to be called.
    fn call(&mut self, wanted: &Arranged) {
        let to = |k: usize| &wanted.each[k].called;
        let others = |replay: &Replay| -> Vec<usize> {
            let each = replay.arranged.each.iter().enumerate();
            let others = each.filter(|(k, is)| is.called != *to(*k));
            others.map(|(k, _)| k).collect()
        };
        loop {
            let others = others(self);
            let Some(first) = others.first() else {
                return;
            };
            // One whose name is free; where each has another's, one is called something else before.
            let free = others.iter().find(|&&k| !self.is_taken(to(k)));
            let spare = || {
                let is_wanted = |name: &str| wanted.each.iter().any(|w| w.called == name);
                free_name("another", |name| self.is_taken(name) || is_wanted(name))
            };
            let (k, name) = free.map_or_else(|| (*first, spare()), |&k| (k, to(k).clone()));
            let called = std::mem::replace(&mut self.arranged.each[k].called, name.clone());
            self.say(Command::Call(called, name));
        }
    }

    /// Whether something drawn or kept is said by a structure's name, which that has to keep then.
    fn names_structures(&self) -> bool {
        let names_one = |of: &Selection| of.text().contains("structure ");
        let is_said = |scene: &Scene, maps: &[maps::Shown]| {
            let parts = scene.parts.iter().map(|part| &part.of);
            let measured = scene.measures.iter().flat_map(|m| &m.between);
            let near = maps.iter().filter_map(|map| map.contour.near.as_ref());
            let mut all = parts.chain(measured).chain(near.map(|(of, _)| of));
            all.any(names_one)
        };
        let mut kept = self.stops.iter().map(|stop| &stop.pose);
        let mut fitted = self.arranged.each.iter().filter_map(|is| is.onto.as_ref());
        let superposed = self.arranged.superposed.as_ref();
        superposed.is_some_and(|by| matches!(by, By::Selected(of) if names_one(of)))
            || fitted.any(|onto| names_one(&onto.by))
            || is_said(&self.scene, &self.maps)
            || kept.any(|pose| is_said(&pose.scene, &pose.maps))
    }

    fn is_taken(&self, name: &str) -> bool {
        let mut each = self.arranged.each.iter();
        each.any(|shown| shown.called.eq_ignore_ascii_case(name))
    }

    /// The views kept: those there are, as far as they are the same, and others after them.
    fn keep_views(&mut self, moment: &Moment) {
        let wanted = &moment.state.stops;
        let both = self.stops.iter().zip(wanted.iter());
        let same = both.take_while(|(is, to)| is.pose == to.pose).count();
        for k in (same..self.stops.len()).rev() {
            self.say(Command::Kept(Name::Number(k), Change::Remove));
            self.stops.remove(k);
        }
        for (k, to) in wanted.iter().enumerate() {
            if k >= self.stops.len() {
                let mut pose = to.pose.clone();
                pose.page.paper = self.page.paper;
                self.pose(&pose, moment);
                // (a name another has yet is given once that has its own)
                let names: Vec<&String> = wanted.iter().map(|stop| &stop.called).collect();
                let free = |name: &String| !self.stops.iter().any(|is| is.called == *name);
                let spare = (1..).map(|k| format!("view {k}"));
                let mut spare = spare.filter(|name| !names.contains(&name) && free(name));
                let name = match free(&to.called) {
                    true => to.called.clone(),
                    false => spare.next().expect("a number, of them all"),
                };
                self.say(Command::Keep(name.clone()));
                let before = self.stops.last().map(|before| before.pose.frame);
                let mut kept = Stop::new(to.pose.clone(), name, before, RATE as f32);
                if before.is_some_and(|before| before != to.pose.frame) {
                    // (how long that is hangs on the pace)
                    kept.way = f32::NAN;
                }
                self.stops.push(kept);
            }
            let (way, stay) = (self.stops[k].way, self.stops[k].stay);
            let name = Name::Number(k);
            if way != to.way {
                self.say(Command::Kept(name.clone(), Change::Way(to.way)));
            }
            if stay != to.stay {
                self.say(Command::Kept(name, Change::Stay(to.stay)));
            }
            (self.stops[k].way, self.stops[k].stay) = (to.way, to.stay);
        }
        self.name_views(wanted);
    }

    /// Calls the views kept what they are called in `wanted`, which has as many.
    fn name_views(&mut self, wanted: &[Stop]) {
        // The first whose name is free; where each has another's, one is called something else before.
        while let Some(first) =
            (0..wanted.len()).find(|&k| self.stops[k].called != wanted[k].called)
        {
            let is_free = |name: &str| !self.stops.iter().any(|stop| stop.called == name);
            let mut others = first..wanted.len();
            let free = others
                .find(|&k| self.stops[k].called != wanted[k].called && is_free(&wanted[k].called));
            let (k, name) = match free {
                Some(k) => (k, wanted[k].called.clone()),
                None => {
                    let mut spare = (1..).map(|k| format!("view {k}"));
                    let is_spare = |name: &String| {
                        is_free(name) && !wanted.iter().any(|stop| stop.called == *name)
                    };
                    (first, spare.find(is_spare).expect("a number, of them all"))
                }
            };
            self.say(Command::Kept(Name::Number(k), Change::Called(name.clone())));
            self.stops[k].called = name;
        }
    }

    /// How it is drawn, and from where it is seen, of what `moment` has.
    fn pose(&mut self, pose: &Pose, moment: &Moment) {
        if self.boxed != pose.boxed {
            self.say(Command::Turn(Action::Box, pose.boxed));
            (self.boxed, self.camera) = (pose.boxed, None);
        }
        self.add_maps(&pose.maps, moment);
        self.draw(&pose.scene, moment.usual);
        self.contours(&pose.maps);
        if self.background != pose.background {
            self.say(Command::Do(Action::Background(pose.background)));
            self.background = pose.background;
        }
        if self.finish.light != pose.finish.light {
            self.say(Command::Do(Action::Light(pose.finish.light)));
        }
        if self.page.paper != pose.page.paper {
            self.say(Command::Size(pose.page.paper));
        }
        for (action, is, to) in [
            (Action::Outlines, self.finish.outlined, pose.finish.outlined),
            (Action::Fade, self.finish.faded, pose.finish.faded),
            (Action::Key, self.page.keyed, pose.page.keyed),
        ] {
            if is != to {
                self.say(Command::Turn(action, to));
            }
        }
        (self.finish, self.page) = (pose.finish, pose.page);
        self.go_to(pose.frame);
        let camera = (pose.orbit, pose.centre);
        if self.camera != Some(camera) {
            let is_whole = pose.scene.of_role(Role::Site).next().is_none();
            // (`reset` is where the moment itself is framed, and not a view kept in it)
            let is_framed = is_whole && moment.framed == Some(camera) && *pose == moment.state.pose;
            self.say(match is_framed {
                true => Command::Do(Action::ResetView),
                false => Command::Camera(camera.0, camera.1),
            });
            self.camera = Some(camera);
        }
    }

    fn go_to(&mut self, frame: usize) {
        if self.frame != frame {
            self.say(Command::Frame(frame));
            self.frame = frame;
        }
    }

    /// What is drawn: what there is of it changed into that, or all of it begun again, whichever is said
    /// in fewer lines.
    fn draw(&mut self, wanted: &Scene, usual: Style) {
        if self.scene == *wanted {
            return;
        }
        let said = std::mem::take(&mut self.said);
        let (mut changed, mut again) = (self.clone(), self.clone());
        changed.change(wanted);
        if again.scene.of_role(Role::Site).next().is_some() {
            again.camera = None;
        }
        again.say(Command::Clear);
        again.scene = Scene::of_all(usual, Colouring::default());
        again.change(wanted);
        let is_there = |replay: &Replay| replay.scene == *wanted;
        let best = match (is_there(&changed), is_there(&again)) {
            (true, true) if again.said.len() < changed.said.len() => again,
            (true, _) => changed,
            (false, true) => again,
            (false, false) => {
                again.scene = wanted.clone();
                again.miss("some of the list of what is drawn");
                again
            }
        };
        *self = best;
        self.said.splice(..0, said);
    }

    /// Changes what is drawn into `wanted`, part by part.
    fn change(&mut self, wanted: &Scene) {
        // What is no more in it, and what its atoms are for now.
        for k in (0..self.scene.parts.len()).rev() {
            let part = self.scene.parts[k].clone();
            if how_often(&part, &self.scene.parts[..k]) < how_often(&part, &wanted.parts) {
                continue;
            }
            let other = wanted.parts.iter().find(|to| {
                (&to.of, to.frame) == (&part.of, part.frame)
                    && are_alike(to.role, part.role)
                    && how_often(to, &self.scene.parts) < how_often(to, &wanted.parts)
            });
            match other.map(|to| to.role) {
                Some(Role::Drawn(style, colouring)) if is_ground(&part) => {
                    self.draw_all(style, colouring);
                }
                Some(role) => {
                    self.say(Command::Part(k, Change::As(role)));
                    self.scene.parts[k].role = role;
                }
                None => {
                    self.say(Command::Part(k, Change::Remove));
                    self.scene.parts.remove(k);
                    self.camera = self.camera.filter(|_| part.role != Role::Site);
                }
            }
        }
        // What is new, and each then in its place.
        for (k, part) in wanted.parts.iter().enumerate() {
            if how_often(part, &self.scene.parts) < how_often(part, &wanted.parts[..=k]) {
                self.add(part);
            }
        }
        for (k, to) in wanted.parts.iter().enumerate() {
            let after = self.scene.parts.iter().skip(k);
            let Some(at) = after.clone().position(|is| is_same(is, to)) else {
                return;
            };
            for k in (k + 1..=k + at).rev() {
                self.say(Command::Part(k, Change::Up));
                self.scene.parts.swap(k - 1, k);
            }
            if self.scene.parts[k].on != to.on {
                self.say(Command::Part(k, Change::On(to.on)));
                self.scene.parts[k].on = to.on;
            }
        }
        self.measure(wanted);
    }

    /// Draws everything so.
    fn draw_all(&mut self, style: Style, colouring: Colouring) {
        let is = self.scene.look();
        if is.0 != style {
            self.say(Command::Do(Action::Style(style)));
        }
        if is.1 != colouring {
            self.colour_by(colouring);
            self.say(Command::Do(Action::Colour(colouring)));
        }
        self.scene.draw_all((style, colouring));
    }

    /// Adds `part` to what is drawn. Where that would take away another that is for the same, it is added
    /// as something else and made that then.
    fn add(&mut self, part: &Part) {
        let takes_away = |role: Role| {
            let mut parts = self
                .scene
                .parts
                .iter()
                .filter(|is| are_alike(is.role, role));
            parts.any(|is| is.of == part.of || role == Role::Site)
        };
        if takes_away(part.role) {
            let others = [
                Role::Hidden,
                Role::Named(Naming::Residues),
                Role::Joined(Which::All, false),
            ];
            let Some(role) = others.into_iter().find(|role| !takes_away(*role)) else {
                return;
            };
            self.add(&Part {
                role,
                ..part.clone()
            });
            let k = self.scene.parts.len() - 1;
            self.say(Command::Part(k, Change::As(part.role)));
            self.scene.parts[k].role = part.role;
            self.camera = self.camera.filter(|_| part.role != Role::Site);
            return;
        }
        if is_of_a_frame(&part.of) {
            self.go_to(part.frame);
        }
        let (of, frame) = (part.of.clone(), part.frame);
        let command = match part.role {
            Role::Drawn(style, colouring) => {
                self.colour_by(colouring);
                let is_usual = colouring == self.scene.look().1;
                Command::Draw(of.clone(), style, (!is_usual).then_some(colouring))
            }
            role => Command::Have(of.clone(), role),
        };
        self.say(command);
        match part.role {
            Role::Drawn(style, colouring) => self.scene.draw(of, (style, colouring), frame),
            Role::Hidden => self.scene.hide(of, frame),
            Role::Named(naming) => self.scene.write(of, Some(naming), frame),
            Role::Joined(which, percent) => self.scene.join(of, Some((which, percent)), frame),
            Role::Pockets => self.scene.hollow(of, frame),
            Role::Paired => self.scene.pair(of, frame),
            Role::Polyhedra => self.scene.enclose(of, frame),
            Role::Vibration(which) => self.scene.vibrate(Some(which), frame),
            Role::Site => {
                self.scene.narrow(of, frame);
                self.camera = None;
            }
        }
    }

    /// Takes in that something is about to be coloured so: a potential's own surface gives way.
    fn colour_by(&mut self, colouring: Colouring) {
        let is_so = |part: &Part| {
            part.look()
                .is_some_and(|look| look.1 == Colouring::Potential)
        };
        if colouring == Colouring::Potential && !self.scene.parts.iter().any(is_so) {
            self.is_known_on = false;
        }
    }

    fn measure(&mut self, wanted: &Scene) {
        let is_same = wanted.measures.len() >= self.scene.measures.len()
            && self
                .scene
                .measures
                .iter()
                .zip(&wanted.measures)
                .all(|(is, to)| is.between == to.between);
        if !is_same {
            self.say(Command::HaveNone(Kind::Measured));
            self.scene.measures.clear();
        }
        for measured in &wanted.measures[self.scene.measures.len()..] {
            let mut measured = measured.clone();
            measured.on = true;
            self.say(Command::Measure(measured.clone()));
            self.scene.measures.push(measured);
        }
        for (k, to) in wanted.measures.iter().enumerate() {
            if self.scene.measures[k].on != to.on {
                self.say(Command::Measurement(k, Change::On(to.on)));
                self.scene.measures[k].on = to.on;
            }
        }
    }

    /// The maps: those gone taken away, and the others drawn as they are to be.
    fn contours(&mut self, wanted: &[maps::Shown]) {
        let gone = |(_, map): &(usize, &maps::Shown)| !wanted.iter().any(|w| w.which == map.which);
        let gone: Vec<usize> = self
            .maps
            .iter()
            .enumerate()
            .filter(gone)
            .map(|(k, _)| k)
            .collect();
        for k in gone.into_iter().rev() {
            self.say(Command::Map(k, Change::Remove));
            self.maps.remove(k);
        }
        if !self
            .maps
            .iter()
            .map(|map| &map.which)
            .eq(wanted.iter().map(|map| &map.which))
        {
            self.miss("some of the maps");
            (self.maps, self.is_known_on) = (wanted.to_vec(), true);
            return;
        }
        let several = wanted.len() > 1;
        for (k, map) in wanted.iter().enumerate() {
            let (is, to) = (self.maps[k].contour.clone(), &map.contour);
            let of = several.then_some(k);
            self.contour(of, &is, to);
            if is.on != to.on || !self.is_known_on {
                self.say(Command::Map(k, Change::On(to.on)));
            }
        }
        (self.maps, self.is_known_on) = (wanted.to_vec(), true);
    }

    /// How a map is drawn, but for whether it is.
    fn contour(&mut self, of: Option<usize>, is: &Contour, to: &Contour) {
        if (is.level, is.shape) != (to.level, to.shape) || to.both && !is.both {
            let shape = (is.shape != to.shape).then_some(to.shape);
            let asked = Asked {
                level: Some(to.level),
                both: to.both,
                shape,
                near: None,
            };
            self.say(Command::Level(of, asked));
        }
        if is.both && !to.both {
            self.say(Command::BothSides(of, false));
        }
        if is.near != to.near {
            let near = to.near.as_ref().map(|(near, frame)| {
                if is_of_a_frame(near) {
                    self.go_to(*frame);
                }
                near.clone()
            });
            self.say(Command::Near(of, near));
        }
        if is.scale != to.scale {
            self.say(Command::Scale(of, to.scale));
        }
    }
}

/// Whether `part` is how everything is drawn, under the others.
fn is_ground(part: &Part) -> bool {
    part.of.is_all() && part.look().is_some()
}

/// Whether the two are the same, be they on or not.
fn is_same(a: &Part, b: &Part) -> bool {
    (&a.of, a.role, a.frame) == (&b.of, b.role, b.frame)
}

/// How many of `parts` are the same as `part`.
fn how_often(part: &Part, parts: &[Part]) -> usize {
    parts.iter().filter(|is| is_same(is, part)).count()
}

/// Whether two parts with these roles are for the same: both drawn, or both with names written.
fn are_alike(a: Role, b: Role) -> bool {
    std::mem::discriminant(&a) == std::mem::discriminant(&b)
}

/// Whether `a` and `b` are from the same files.
fn files_are(a: &Shown, b: &Shown) -> bool {
    match (&a.from, &b.from) {
        (Origin::File(a), Origin::File(b)) => (&a.structure, &a.run) == (&b.structure, &b.run),
        _ => false,
    }
}

fn conformations(shown: &Shown) -> Conformations {
    match &shown.from {
        Origin::File(files) => files.conformations,
        Origin::Memory(_) => Conformations::First,
    }
}

/// Whether which atoms `of` is may be others in another frame.
fn is_of_a_frame(of: &Selection) -> bool {
    of.text().to_ascii_lowercase().contains("within")
}

/// `pose` with no frame said where none is of any account: of what is the same atoms in every one.
pub fn plain(mut pose: Pose) -> Pose {
    let parts = pose.scene.parts.iter_mut();
    let near = pose
        .maps
        .iter_mut()
        .filter_map(|map| map.contour.near.as_mut());
    let of_parts = parts.map(|part| (&part.of, &mut part.frame));
    for (of, frame) in of_parts.chain(near.map(|(of, frame)| (&*of, frame))) {
        *frame *= usize::from(is_of_a_frame(of));
    }
    pose
}
