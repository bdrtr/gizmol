//! How it shows what it shows: the look the command line asks for first, the pose a picture or a
//! session keeps, the page a picture is on, and the key to the colours.

use super::*;

/// How a system is first shown, where the command line says: which of its assemblies, a style in
/// place of the one chosen for it, a colouring and a background.
#[derive(Clone, Debug, PartialEq)]
pub struct Look {
    /// The assembly, from 0; none for the atoms as the file lists them.
    pub assembly: Option<usize>,
    /// What of their crystals is shown beside them, if anything is.
    pub around: Option<Around>,
    /// Where the values that residues are coloured by are from, if there are any.
    pub values: Option<Given>,
    /// Which conformations are read of the residues that have several.
    pub conformations: Conformations,
    /// What the structures are laid over the first by, if they are.
    pub superpose: Option<By>,
    /// Whether the box is drawn.
    pub boxed: bool,
    /// Whether a simulation's molecules are whole, and not as its box breaks them.
    pub whole: bool,
    /// What every frame of a run is laid over the first by, if they are.
    pub fit: Option<Selection>,
    /// Which frames of each run are drawn at once, if any are.
    pub ensemble: Option<Ensemble>,
    /// How many frames on either side are in the mean each is drawn as.
    pub beside: usize,
    /// What the plots are of, if they are shown.
    pub plot: Option<Selection>,
    /// The file with a prediction's predicted aligned error, or the protein of AlphaFold's database that it
    /// is fetched for, if that is shown.
    pub trust: Option<PathBuf>,
    /// Which angles of its residues are plotted, if they are.
    pub bends: Option<Angles>,
    /// Whether the contact map is shown.
    pub touching: bool,
    /// Whether the interfaces between the chains are shown.
    pub interfaces: bool,
    /// What the clusters of the run are by, if they are shown.
    pub clusters: Option<Grouping>,
    /// What the helices and strands of the run are of, if they are shown.
    pub secondary: Option<Selection>,
    /// What the motions the run mostly makes are by, if they are shown.
    pub motions: Option<(Selection, Option<usize>)>,
    /// The style, if not the default for what is shown ([`Style::default_for`]).
    pub style: Option<Style>,
    /// The colouring.
    pub colouring: Colouring,
    /// What of it is drawn another way, or not at all.
    pub parts: Vec<Part>,
    /// What is measured on it.
    pub measures: Vec<Measured>,
    /// How the maps opened with it are drawn, in their order; those past the last, as is usual.
    pub maps: Vec<AskedOfMap>,
    /// How far a surface's colours by a potential go, if not as usual.
    pub scale: Option<f64>,
    /// What is selected.
    pub selected: Option<Selection>,
    /// What is behind it, if not the usual.
    pub background: Option<Background>,
    /// What light it is seen in, if not the usual.
    pub light: Option<Light>,
    /// Whether there are lines round what stands in front of something else.
    pub outlined: bool,
    /// Whether what is far fades.
    pub faded: bool,
    /// A picture's size in print, if it is to have one.
    pub paper: Option<Paper>,
    /// Whether the key to the colours is there.
    pub keyed: bool,
    /// How large what is written in the window is, per cent of what is usual, if not as it was last.
    pub text: Option<u32>,
    /// The scripts to be done once all this is shown.
    pub run: Vec<PathBuf>,
}

impl Look {
    /// It with nothing said but what is behind the molecule, how its drawing is finished, the page
    /// that is on, and the scripts.
    pub fn of_finish_alone(&self) -> Look {
        Look {
            background: self.background,
            light: self.light,
            outlined: self.outlined,
            faded: self.faded,
            paper: self.paper,
            keyed: self.keyed,
            run: self.run.clone(),
            ..Look::default()
        }
    }
}

impl Default for Look {
    /// The first assembly: what the authors say the molecule is, where they say it.
    fn default() -> Look {
        Look {
            assembly: Some(0),
            around: None,
            values: None,
            conformations: Conformations::First,
            superpose: None,
            boxed: false,
            whole: true,
            fit: None,
            ensemble: None,
            beside: 0,
            plot: None,
            trust: None,
            bends: None,
            touching: false,
            interfaces: false,
            clusters: None,
            secondary: None,
            motions: None,
            style: None,
            colouring: Colouring::default(),
            parts: Vec::new(),
            measures: Vec::new(),
            maps: Vec::new(),
            scale: None,
            selected: None,
            background: None,
            light: None,
            outlined: false,
            faded: false,
            paper: None,
            keyed: false,
            text: None,
            run: Vec::new(),
        }
    }
}

/// How the view first shows what it shows.
pub enum First {
    /// As the command line says, with these maps.
    Look(Box<Look>, Mapped),
    /// As a session does, from its file; then these scripts are done.
    Session(Box<Session>, PathBuf, Vec<PathBuf>),
}

impl First {
    /// The size in print that its pictures have, if it gives one.
    pub fn paper(&self) -> Option<Paper> {
        match self {
            First::Look(look, _) => look.paper,
            First::Session(session, ..) => session.state.pose.page.paper,
        }
    }
}

/// How the view shows what it shows, as a picture keeps it: what is drawn and how, the frame, where
/// the camera is and what it turns about.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Pose {
    /// What is drawn, and how.
    pub scene: Scene,
    /// What is behind it.
    pub background: Background,
    /// Its light, its lines, and whether what is far fades.
    pub finish: Finish,
    /// A picture's size in print, and whether the key to the colours is there.
    pub page: Page,
    /// Whether the box is drawn.
    pub boxed: bool,
    /// Which maps are, and how.
    pub maps: Vec<crate::maps::Shown>,
    /// The frame.
    pub frame: usize,
    /// The camera.
    pub orbit: Orbit,
    /// The point drawn at the origin, which the camera turns about.
    pub centre: [f64; 3],
}

/// What a key was made of. Another trajectory comes with another plan.
pub(super) struct KeyedFor {
    plan: Arc<Plan>,
    structure: Vec<Vec<Secondary>>,
    potential: Option<colour_key::Potential>,
    /// How many times what gizmol works out for its colours had changed.
    worked_out: u64,
}

impl View {
    /// Shows it as `first` says, from the next frame. An error says what it asks for that its files
    /// do not have; the rest is shown.
    pub fn begin(&mut self, first: First) -> Result<(), String> {
        match first {
            First::Look(look, maps) => {
                self.mapped = maps;
                self.add_scripts(&look.run);
                self.show(*look)
            }
            First::Session(session, path, scripts) => {
                self.show_session(&session, &path)?;
                self.add_scripts(&scripts);
                self.amiss(Vec::new())
            }
        }
    }

    /// Shows it as `look` says, from the next frame. An error says which of its parts are of
    /// nothing the file has; the rest is shown.
    pub fn show(&mut self, look: Look) -> Result<(), String> {
        let others = |m: &Model| (m.assembly, m.whole) != (look.assembly, look.whole);
        if self.models.each().iter().any(others) {
            for k in 0..self.models.each().len() {
                let model = self.models.get_mut(k);
                model.whole = look.whole;
                model.show_assembly(look.assembly);
            }
            self.let_go();
            self.read();
        }
        let style = look.style.unwrap_or(self.scene.look().0);
        self.scene = Scene::of_all(style, look.colouring);
        self.scene.parts.extend(look.parts);
        self.scene.measures = look.measures;
        self.mapped.set_scale(look.scale);
        if self.is_coloured_by_potential() {
            let k = self.mapped.potential();
            let level = k.and_then(|k| look.maps.get(k)?.level);
            if level.is_none() {
                self.mapped.give_way();
            }
        }
        self.background = look.background.unwrap_or_default();
        self.finish = Finish {
            light: look.light.unwrap_or_default(),
            outlined: look.outlined,
            faded: look.faded,
        };
        self.page = Page {
            paper: look.paper,
            keyed: look.keyed,
        };
        self.boxed = look.boxed;
        let mut amiss = Vec::new();
        if look.superpose.is_some() {
            amiss.extend(self.superpose(look.superpose).err());
        }
        if look.around.is_some() {
            amiss.extend(self.show_neighbours(look.around).err());
        }
        if let Some(by) = look.fit {
            let onto = Onto { frame: 0, by };
            match self.models.lay_frames(Some(&onto)) {
                Ok(()) => self.read(),
                Err(why) => amiss.push(format!("not laid over one another: {why}")),
            }
        }
        if look.beside != self.models.beside() {
            amiss.extend(self.smooth(look.beside).err());
        }
        if look.ensemble.is_some() {
            amiss.extend(self.show_ensemble(look.ensemble).err());
        }
        if look.values.is_some() {
            let drawn = self.scene.clone();
            amiss.extend(self.give_values(look.values).err());
            // (what is drawn was asked for too, and all in its place)
            self.scene = drawn;
        }
        self.plotted = look.plot.map(|of| (of, 0));
        self.replan();
        self.bends = look.bends;
        if look.touching {
            amiss.extend(self.toggle_touching().err());
        }
        if look.interfaces {
            amiss.extend(self.show_interfaces(true).err());
        }
        if let Some(by) = &look.clusters {
            amiss.extend(self.show_clusters(Some(by)).err());
        }
        if let Some(of) = &look.secondary {
            amiss.extend(self.show_folds(Some(of)).err());
        }
        if let Some((by, mode)) = &look.motions {
            amiss.extend(self.show_motions(Some((by, *mode))).err());
        }
        if let Some(path) = &look.trust {
            amiss.extend(self.show_trust_of(path).err());
        }
        match self.plan.site.is_some() {
            true => self.turn_about_site(),
            false => self.hold_all(),
        }
        let selected = look.selected.map(|of| self.select(of.text()));
        amiss.extend(selected.and_then(Result::err));
        if self.is_coloured_by_potential() && self.mapped.potential().is_none() {
            amiss.push(maps::NO_POTENTIAL.into());
        }
        if self.is_coloured_by(Colouring::QScore) {
            amiss.extend(self.density().err());
        }
        if self.is_coloured_by(Colouring::Displacement) {
            amiss.extend(self.likes().err());
        }
        self.amiss(amiss)
    }

    /// An error where parts of the scene or measurements are of nothing there is, a line for each,
    /// and after them `more`.
    fn amiss(&self, more: Vec<String>) -> Result<(), String> {
        let parts = self.scene.parts.iter().zip(&self.plan.found);
        let amiss = parts.filter_map(|(part, found)| {
            let error = found.as_ref().err()?;
            Some(format!("{}: {error}", part.of.text()))
        });
        let measures = self.plan.measures.iter().filter_map(|m| m.clone().err());
        let amiss: Vec<String> = amiss.chain(measures).chain(more).collect();
        match amiss.is_empty() {
            true => Ok(()),
            false => Err(amiss.join("\n")),
        }
    }

    /// Finds where in the window the picture is, and in that the drawing: over the panels along the
    /// foot, and clear of the key.
    pub(super) fn arrange(&mut self, world: &World) {
        let panels = [
            timeline::height,
            sequence::height,
            plots::height,
            prompt::height,
        ];
        let under: f32 = panels.iter().map(|height| height(world)).sum();
        self.room = Room::of(
            widgets::window(world),
            under,
            page::menu_height(world),
            self.page.paper,
            self.letters,
            key::size(self),
        );
    }

    /// Has the picture on `page`, and the key to the colours if that has it.
    pub(super) fn set_page(&mut self, page: Page) {
        self.page = page;
        // What is about to be drawn otherwise has its key made then.
        if !self.is_stale() {
            self.make_key();
        }
    }

    /// Makes the key to the colours of what is drawn, if it is shown.
    pub(super) fn make_key(&mut self) {
        if !self.page.keyed {
            (self.key, self.keyed) = (Vec::new(), None);
            return;
        }
        let potential = self.potential_keyed(self.is_beyond);
        let is_same = |of: &KeyedFor| {
            Arc::ptr_eq(&of.plan, &self.plan)
                && of.structure == self.structure
                && of.potential == potential
                && of.worked_out == self.worked_out()
        };
        if self.keyed.as_ref().is_some_and(is_same) {
            return;
        }
        let (plan, t, polymer) = (&self.plan, &self.trajectory, &self.polymer);
        self.key = colour_key::of(plan, t, polymer, &self.structure, potential);
        self.keyed = Some(KeyedFor {
            plan: self.plan.clone(),
            structure: self.structure.clone(),
            potential,
            worked_out: self.worked_out(),
        });
    }

    /// How it shows what it shows now.
    pub fn pose(&self) -> Pose {
        Pose {
            scene: self.scene.clone(),
            background: self.background,
            finish: self.finish,
            page: self.page,
            boxed: self.boxed,
            maps: self.mapped.shown().to_vec(),
            frame: self.frame(),
            orbit: self.eye.orbit,
            centre: self.eye.centre,
        }
    }

    /// Shows what it shows as `pose` says, from the next frame; the frame if the trajectory has
    /// it, else the last. Its maps are read already ([`take_maps`](Self::take_maps)).
    pub fn set_pose(&mut self, pose: Pose) {
        self.scene = pose.scene;
        self.background = pose.background;
        self.finish = pose.finish;
        self.page = pose.page;
        self.boxed = pose.boxed;
        self.mapped.restore(&pose.maps);
        self.playback.show(pose.frame, &self.trajectory.frames);
        self.eye.orbit = pose.orbit;
        self.eye.centre = pose.centre;
        self.replan();
    }

    /// What a picture of it is drawn from: the atoms with the first frame, which bonds and chains
    /// are found from, the frame shown and those the scene's selections are found in (not the rest
    /// of a long trajectory); and how they are shown.
    pub fn snapshot(&self) -> (Source, Pose) {
        let mut pose = self.pose();
        let last = self.trajectory.frames.count() - 1;
        let near = pose.maps.iter().filter_map(|m| m.contour.near.as_ref());
        let found_in = pose.scene.parts.iter().map(|part| part.frame);
        let found_in = found_in.chain(near.map(|(_, frame)| *frame));
        let found_in = found_in
            .chain([0, self.frame()])
            .map(|frame| frame.min(last));
        let mut kept: Vec<usize> = found_in.collect();
        kept.sort_unstable();
        kept.dedup();
        let place = |frame: usize| kept.partition_point(|&k| k < frame.min(last));
        for part in &mut pose.scene.parts {
            part.frame = place(part.frame);
        }
        let near = pose.maps.iter_mut().filter_map(|m| m.contour.near.as_mut());
        near.for_each(|(_, frame)| *frame = place(*frame));
        pose.frame = place(self.frame());
        let copy = self.trajectory.with_frames(&kept);
        (Source::Memory(self.models.names(), Box::new(copy)), pose)
    }

    /// The same for a film: with every frame.
    pub fn whole(&self) -> (Source, Pose) {
        let copy = Box::new((*self.trajectory).clone());
        (Source::Memory(self.models.names(), copy), self.pose())
    }
}
