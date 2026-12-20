//! What is drawn: what the view asks for, and what is on the screen, which is behind it while a
//! surface is made; the balls, sticks, ribbons, surfaces and sky of a frame; and the drawing made
//! again.

use super::*;

/// What the drawing on the screen shows: what the view asks for, but for the moments a surface is
/// being made, when the last drawing stays ([`View::is_behind`]). The camera, the picked atoms'
/// marks and a click go by this, so all on the screen is of one frame and one scene.
#[derive(Clone, Debug)]
pub(super) struct Placed {
    pub(super) plan: Arc<Plan>,
    pub(super) frame: usize,
    /// What is drawn at the origin.
    pub(super) centre: [f64; 3],
    /// The light its colours are for.
    pub(super) light: Light,
}

/// Draws what the view asks for before the next frame, waiting for a surface if it has to be made
/// first: for a picture, which no one watches being drawn. A browser cannot wait: there what is made
/// is begun, and [`ready`] awaits it.
pub fn make_ready(world: &mut World) {
    let Some(mut view) = world.remove_resource::<View>() else {
        return;
    };
    refresh(world, &mut view);
    while view.is_behind() && cfg!(not(target_arch = "wasm32")) {
        view.wait_for_surface();
        refresh(world, &mut view);
    }
    while view.shares.is_counting() && cfg!(not(target_arch = "wasm32")) {
        std::thread::sleep(std::time::Duration::from_millis(1));
        refresh(world, &mut view);
    }
    world.insert_resource(view);
    sync_transforms(world);
}

/// The same, awaiting a surface: in a browser, as it is made beside the page.
pub async fn ready(world: &mut World) {
    let Some(mut view) = world.remove_resource::<View>() else {
        return;
    };
    refresh(world, &mut view);
    while view.is_behind() || view.shares.is_counting() {
        crate::host::pause(std::time::Duration::from_millis(1)).await;
        refresh(world, &mut view);
    }
    world.insert_resource(view);
    sync_transforms(world);
}

/// Brings the drawing, the camera and the text up to the view.
pub(super) fn refresh(world: &mut World, view: &mut View) {
    view.follow_selection();
    view.follow_potential();
    view.follow_fit();
    view.follow_displacement();
    // (while those are worked out again, what is on the screen stays)
    if view.is_stale() && !view.fitting.is_at_work() {
        redraw(world, view);
    }
    view.follow_shares();
    view.show_maps(world);
    view.arrange(world);
    eye::aim(world, view);
    let picked: Vec<Option<Ball>> = view.picks().atoms().iter().map(|&a| view.ball(a)).collect();
    let ink = view.background.ink();
    view.marks
        .show(world, &picked, view.eye.orbit.rotation() * Vec3::X, ink);
    let background = view.inked_for.unwrap_or(view.background);
    let shares = view.shares.found().map(|shares| shares.frames());
    let noted = (view.drawn, view.boxed, background, shares);
    if view.noted != noted {
        view.noted = noted;
        let on = view.on_screen();
        view.find_contacts(&on);
        view.find_pairs(&on);
        let measures = view.scene.measures.iter().map(|m| m.on);
        let (system, at) = ((&*view.trajectory, &*on.plan), (on.frame, on.centre));
        let lines = (measures, &view.contacts[..], view.shares.found());
        view.notes
            .take_in(world, system, lines, at, background.ink());
        let cell = view.trajectory.frames.at(on.frame).cell;
        let cell = cell.filter(|_| view.boxed);
        view.outline
            .show(world, cell.as_ref(), on.centre, background.ink());
    }
    view.notes.show(world, background.ink(), view.room.scale);
    let dotted = (view.selected.version(), view.drawn);
    if view.dotted != dotted {
        view.dotted = dotted;
        let plan = view.on_screen().plan;
        let found = view.selected.found();
        let dots = found.map(|f| selected::dots(f, &plan, &view.polymer, |atom| view.ball(atom)));
        view.marks.show_selected(world, &dots.unwrap_or_default());
    }
    let text = if view.text {
        let full = hud::text(world, view, settings::is_brief(world));
        // In a low window a panel reaches up to it: then no more than was asked for.
        match hud::fits(world, &full) {
            true => full,
            false => hud::text(world, view, true),
        }
    } else {
        String::new()
    };
    hud::show(world, view.hud, text, ink);
}

/// Draws what the view asks for in place of what is on the screen. A surface not made yet leaves
/// that as it is, all of it, until it is.
fn redraw(world: &mut World, view: &mut View) {
    let Some(surfaces) = view.surfaces_drawn() else {
        return;
    };
    let wanted = view.wanted();
    let shapes = view.shapes(&wanted);
    let displacement = view
        .is_coloured_by(Colouring::Displacement)
        .then(|| view.displacement_said());
    let (t, plan) = (&view.trajectory, &view.plan);
    let colours = plan.atom_colours(t, &view.polymer);
    let legends = plan.drawing().into_iter().map(|part| plan.look(part).1);
    let is_beyond = surfaces.iter().any(|(skin, _)| skin.is_beyond);
    view.is_beyond = is_beyond;
    let legends = legends.filter_map(|c| match c {
        Colouring::Potential => Some(view.potential_said(is_beyond)),
        Colouring::Values => view.models.without_values().or_else(|| c.legend(t)),
        Colouring::QScore => Some(view.fit_said()),
        Colouring::Displacement => displacement.clone(),
        c => c.legend(t),
    });
    let mut legend: Vec<String> = legends.collect();
    legend.sort();
    legend.dedup();
    view.legend = legend;
    view.structure.clear();
    let ribbons = match view.has_ribbons() || view.has_symbols() {
        true => view.cartoon_drawn(),
        false => TriMesh::default(),
    };
    let sky = (wanted.light == Light::Soft).then(|| view.sky(&shapes, &ribbons));
    view.drawing.set_light(world, wanted.light);
    view.drawing.show(world, &shapes, &colours, sky.as_ref());
    let rooms = view.rooms_drawn(&wanted);
    view.drawing.show_rooms(world, &rooms);
    let arrows = view.arrows_drawn(&wanted);
    view.drawing
        .show_arrows(world, &arrows, super::modes::ARROWS);
    view.find_polyhedra(&wanted);
    let (solids, of_solids) = view.polyhedra_drawn(&wanted);
    view.drawing.show_polyhedra(world, &solids, &of_solids);
    let of_residues = match ribbons.is_empty() {
        true => Vec::new(),
        false => {
            let (t, polymer) = (&view.trajectory, &view.polymer);
            view.plan.cartoon_colours(t, polymer, &view.structure)
        }
    };
    view.drawing
        .show_ribbons(world, &ribbons, &of_residues, sky.as_ref());
    view.make_key();
    view.drawing.show_surfaces(world, &surfaces);
    view.reach_out();
    let meshes = surfaces.into_iter().map(|(skin, see)| (skin.mesh, see));
    view.surfaces = meshes.collect();
    (view.stale, view.placed) = (false, Some(wanted));
    view.drawn += 1;
}

impl View {
    /// Whether what is on the screen is not yet what the view asks for: a surface, or a map's, is
    /// being made.
    pub fn is_behind(&self) -> bool {
        self.is_stale() || self.mapped.is_behind() || self.fitting.is_at_work()
    }

    /// Whether the atoms on the screen, and what is drawn of them, are not yet what it asks for.
    pub fn is_stale(&self) -> bool {
        let is_there = |p: &Placed| p.frame == self.frame() && p.light == self.finish.light;
        self.stale || !self.placed.as_ref().is_some_and(is_there)
    }

    /// Waits for the surface being made, if one is: the next frame shows it. For where no one
    /// watches meanwhile, and how many frames pass must not hang on how long it takes.
    pub fn wait_for_surface(&self) {
        self.fitting.wait();
        self.skins.wait();
        self.mapped.wait();
    }

    /// What the view asks to be drawn.
    fn wanted(&self) -> Placed {
        Placed {
            plan: self.plan.clone(),
            frame: self.frame(),
            centre: self.eye.centre,
            light: self.finish.light,
        }
    }

    /// The light what is on the screen was drawn for: what is asked for now, but for the moments that
    /// takes to be drawn.
    pub fn light_drawn(&self) -> Light {
        let placed = self.placed.as_ref();
        placed.map_or(self.finish.light, |placed| placed.light)
    }

    /// What is on the screen: as drawn, its frame one the trajectory has, should it have been read
    /// again with fewer since; and its plan one of this trajectory's, should its atoms be others.
    pub(super) fn on_screen(&self) -> Placed {
        let mut drawn = self.placed.clone().unwrap_or(self.wanted());
        drawn.frame = drawn.frame.min(self.trajectory.frames.count() - 1);
        if drawn.plan.hidden.len() != self.trajectory.elements.len() {
            drawn.plan = self.plan.clone();
        }
        drawn
    }

    /// Finds the contacts drawn of what is `on` the screen.
    fn find_contacts(&mut self, on: &Placed) {
        self.contacts.clear();
        if !on.plan.has_contacts() {
            return;
        }
        let chemistry = self.chemistry();
        let now = self.trajectory.frames.at(on.frame);
        self.contacts = on.plan.joining().contacts(&chemistry, now.exact());
    }

    /// Finds the base pairs drawn of what is `on` the screen, and the hydrogen bonds that hold them, which
    /// are drawn with the contacts.
    fn find_pairs(&mut self, on: &Placed) {
        self.pairs.clear();
        let Some(marked) = on.plan.paired() else {
            return;
        };
        let chemistry = self.chemistry();
        let (t, polymer) = (&self.trajectory, &self.polymer);
        let now = t.frames.at(on.frame);
        let pairs = gizmol_core::base_pairs::of(t, polymer, now.exact());
        let is_wanted = |pair: &gizmol_core::base_pairs::Pair| {
            pair.traces.iter().any(|&atom| marked[atom as usize])
        };
        let bonds = gizmol_core::base_pairs::joining(t, polymer, &pairs, marked);
        self.contacts
            .extend(bonds.contacts(&chemistry, now.exact()));
        self.pairs = pairs.into_iter().filter(is_wanted).collect();
    }

    /// Finds the polyhedra about the atoms asked for of what is `on` the screen.
    fn find_polyhedra(&mut self, on: &Placed) {
        self.polyhedra.clear();
        if let Some(marked) = on.plan.enclosed() {
            let found = gizmol_core::polyhedra::of(&self.trajectory, &self.bonds, marked, on.frame);
            self.polyhedra = found;
        }
    }

    /// The polyhedra drawn, as a mesh about what `placed` has at the origin, and the colour of each: its
    /// middle atom's element's.
    fn polyhedra_drawn(&self, placed: &Placed) -> (TriMesh, Vec<[f32; 3]>) {
        let now = self.trajectory.frames.at(placed.frame);
        let count = now.positions.len() as u32;
        let is_there = |solid: &gizmol_core::polyhedra::Polyhedron| {
            solid.centre < count && solid.corners.iter().all(|&corner| corner < count)
        };
        if !self.polyhedra.iter().all(is_there) {
            return (TriMesh::default(), Vec::new());
        }
        let mesh = gizmol_core::polyhedra::mesh(&self.polyhedra, &now.positions, placed.centre);
        let colour = |solid: &gizmol_core::polyhedra::Polyhedron| {
            self.trajectory.particle(solid.centre as usize).color()
        };
        (mesh, self.polyhedra.iter().map(colour).collect())
    }

    /// The polyhedra drawn.
    pub fn polyhedra(&self) -> &[gizmol_core::polyhedra::Polyhedron] {
        &self.polyhedra
    }

    /// What the HUD says of the polyhedra drawn.
    pub fn polyhedra_said(&self) -> Option<String> {
        let of = self.scene.enclosed()?;
        let of = match of.is_all() {
            true => "all".into(),
            false => crate::hud::for_a_line(of.text()),
        };
        Some(format!(
            "polyhedra about {of}: {}",
            gizmol_core::polyhedra::said(&self.polyhedra)
        ))
    }

    /// Draws polyhedra about what is selected or, with nothing, about the metals; or no more, where those
    /// are drawn.
    pub(super) fn toggle_polyhedra(&mut self) -> Result<(), String> {
        let (of, frame) = match self.selected.found() {
            Some(found) => (found.of.clone(), found.frame),
            None => {
                if self.scene.enclose_nothing() {
                    return Ok(());
                }
                let metals = Selection::parse("metal").map_err(|e| e.to_string())?;
                (metals, self.frame())
            }
        };
        match self.scene.enclosed() == Some(&of) {
            true => _ = self.scene.enclose_nothing(),
            false => self.scene.enclose(of, frame),
        }
        self.selected.move_part(|_| None);
        Ok(())
    }

    /// What the HUD says of the base pairs drawn.
    pub fn pairs_said(&self) -> Option<String> {
        let of = self.scene.paired()?;
        let of = match of.is_all() {
            true => "all".into(),
            false => crate::hud::for_a_line(of.text()),
        };
        Some(format!(
            "base pairs of {of}: {}",
            gizmol_core::base_pairs::said(&self.pairs)
        ))
    }

    /// The base pairs drawn.
    pub fn pairs(&self) -> &[gizmol_core::base_pairs::Pair] {
        &self.pairs
    }

    /// Draws the base pairs of what is selected or, with nothing, of all the DNA and RNA; or no more, where
    /// those are drawn.
    pub(super) fn toggle_pairs(&mut self) -> Result<(), String> {
        let (of, frame) = match self.selected.found() {
            Some(found) => (found.of.clone(), found.frame),
            None => {
                if self.scene.pair_nothing() {
                    return Ok(());
                }
                if self.polymer.nucleic.is_empty() {
                    return Err("there is no DNA or RNA here".into());
                }
                let nucleic = Selection::parse("nucleic").map_err(|e| e.to_string())?;
                (nucleic, self.frame())
            }
        };
        match self.scene.paired() == Some(&of) {
            true => _ = self.scene.pair_nothing(),
            false => self.scene.pair(of, frame),
        }
        self.selected.move_part(|_| None);
        Ok(())
    }

    /// Atom `atom`'s ball where it is on the screen; none where that frame does not have it.
    pub fn ball(&self, atom: u32) -> Option<Ball> {
        let on = self.on_screen();
        let (t, polymer) = (&self.trajectory, &self.polymer);
        let ball = on.plan.ball(t, polymer, on.frame, on.centre, atom);
        ball.centre.iter().all(|v| v.is_finite()).then_some(ball)
    }

    /// What is drawn as `placed` says as balls and sticks, and the atoms that lets be picked.
    pub(super) fn shapes(&self, placed: &Placed) -> gizmol_core::style::Shapes {
        let (t, polymer) = (&self.trajectory, &self.polymer);
        placed
            .plan
            .shapes(t, &self.bonds, polymer, placed.frame, placed.centre)
    }

    /// The molecular surfaces of this frame, about what is drawn at the origin, and whether each is
    /// seen through. None while one is being made, which this begins.
    fn surfaces_drawn(&mut self) -> Option<Vec<(Skin, bool)>> {
        let wanted = self.surfaces_wanted();
        if wanted.is_empty() {
            return Some(Vec::new());
        }
        let (t, polymer) = (&self.trajectory, &self.polymer);
        let skins = self.skins.get(
            &wanted,
            |of| surface::spheres(t, &of.round, of.frame),
            |paint| paint.colouring.surface(t, polymer),
            draw::spacing_for(t.elements.len()),
        )?;
        Some(skins.into_iter().zip(self.are_seen_through()).collect())
    }

    /// Whether each of the surfaces asked for is seen through.
    pub(super) fn are_seen_through(&self) -> Vec<bool> {
        let skins = self.plan.surfaces.iter();
        let see_through = skins.map(|skin| self.plan.look(skin.part).0 == Style::SeeThrough);
        see_through.collect()
    }

    /// The molecular surfaces asked for, in the plan's order.
    pub(super) fn surfaces_wanted(&self) -> Vec<Wanted> {
        let plan = &self.plan;
        let potential = self.mapped.painted();
        let by = |colouring| {
            potential
                .clone()
                .filter(|_| colouring == Colouring::Potential)
        };
        let worked_out = |colouring| match colouring {
            Colouring::QScore | Colouring::Displacement => self.worked_out(),
            _ => 0,
        };
        let wanted = plan.surfaces.iter().map(|skin| Wanted {
            of: Of {
                loaded: self.loaded,
                frame: self.frame(),
                round: skin.round.clone(),
            },
            paint: Paint {
                colouring: plan.look(skin.part).1,
                potential: by(plan.look(skin.part).1),
                worked_out: worked_out(plan.look(skin.part).1),
                shown: skin.shown.clone(),
                shaded: self.finish.light == Light::Soft,
                centre: self.eye.centre,
            },
        });
        wanted.collect()
    }

    /// Whether a file is shown, not the molecule built in.
    pub fn shows_a_file(&self) -> bool {
        self.models.are_files()
    }

    /// Whether it draws proteins, DNA and RNA as ribbons.
    pub fn has_ribbons(&self) -> bool {
        self.plan.ribbons.iter().any(Option::is_some)
    }

    /// Whether it draws sugars as their symbols.
    pub fn has_symbols(&self) -> bool {
        self.plan.symbols.iter().any(Option::is_some)
    }

    /// The cartoon's ribbons, tubes and symbols of this frame, about what is drawn at the origin; notes its
    /// helices and strands, which the HUD names.
    fn cartoon_drawn(&mut self) -> TriMesh {
        let (t, polymer) = (&self.trajectory, &self.polymer);
        self.structure = secondary::assign(t, polymer, self.frame());
        self.plan.cartoon(
            t,
            polymer,
            &self.structure,
            self.frame(),
            self.eye.centre,
            draw::resolution_for(polymer.ribbon_size()),
        )
    }

    /// What is in the way of the light all round it: what is drawn, but for a surface that is seen
    /// through. One that is not stands there as its atoms.
    fn sky(&self, shapes: &Shapes, ribbons: &TriMesh) -> Sky {
        let mut balls = shapes.balls.clone();
        balls.extend(shapes.sticks.iter().flat_map(Stick::beads));
        let skins = self.plan.surfaces.iter();
        let solid = skins.filter(|skin| self.plan.look(skin.part).0 != Style::SeeThrough);
        for skin in solid {
            let shown = |atom: u32| skin.shown.as_ref().is_none_or(|s| s[atom as usize]);
            let spheres = surface::spheres(&self.trajectory, &skin.round, self.frame());
            let spheres = spheres.into_iter().filter(|sphere| shown(sphere.atom));
            balls.extend(spheres.map(|sphere| sphere.about(self.eye.centre)));
        }
        Sky::over(&balls, ribbons)
    }
}
