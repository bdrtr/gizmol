//! What a view has of maps: which are shown and how, and what the menus and the list do to them.

use std::sync::Arc;

use gizmo::prelude::*;
use gizmol_core::colour::Colouring;
use gizmol_core::contour::{Contour, Dial};
use gizmol_core::key::{self, Entry};
use gizmol_core::map::{self, Map};
use gizmol_core::select::Selection;

use super::View;
use crate::contours::{Contours, Wanted};
use crate::controls::Action;
use crate::maps::{Maps, Opened, Shown};
use crate::skin::Potential;

/// How thick a map's lines are, of how far the camera is: a pixel and a third in a window of 800.
const THIN: f32 = 0.0019;
/// How many times as far the camera goes before they are made thicker.
const COARSER: f32 = 1.2;

/// What is said where a surface is to be coloured by a potential and there is none.
pub(super) const NO_MAP: &str = "no map is shown: open one with O, such as a CCP4 file or a cube";

pub(super) const NO_POTENTIAL: &str =
    "potential: none is shown to colour by: open its map, such as the .dx that APBS writes";

/// What a view has of maps.
#[derive(Default)]
pub struct Mapped {
    files: Maps,
    /// How each is drawn, in the list's order.
    pub(super) shown: Vec<Shown>,
    /// The one chosen in the list, which the keys and the menu are for.
    chosen: Option<usize>,
    contours: Contours,
    near: Near,
    /// What is left of a wheel's turn that was no whole step of a level.
    turned: f32,
    /// What the surfaces on the screen were last asked to be coloured by.
    painted: Option<Potential>,
}

/// The atoms each map is shown near, and what that was found for.
#[derive(Default)]
struct Near {
    /// The drawing, by how many were before it, and what each map is to be near.
    of: (u64, Vec<Option<(Selection, usize)>>),
    points: Vec<Option<Arc<Vec<[f64; 3]>>>>,
}

impl Mapped {
    /// Those read already, `shown` so.
    pub fn of(files: Maps, shown: Vec<Shown>) -> Mapped {
        Mapped {
            files,
            shown,
            ..Mapped::default()
        }
    }

    /// The same to be drawn elsewhere, from what is in memory.
    pub fn still(&self) -> Mapped {
        Mapped::of(self.files.still(), self.shown.clone())
    }

    /// How each is drawn, in the list's order.
    pub fn shown(&self) -> &[Shown] {
        &self.shown
    }

    /// The map `shown` is of; none where its file, read again, has it no more.
    pub fn map(&self, shown: &Shown) -> Option<&Arc<Map>> {
        self.files.get(&shown.which)
    }

    /// What draws map `k`, over zero or `under` it, for the self-test: its surface and its lines.
    pub fn nodes(&self, k: usize, under: bool) -> Option<[Entity; 2]> {
        self.contours.nodes(&self.shown.get(k)?.which, under)
    }

    /// Whether what is on the screen of them is not yet what is asked for.
    pub(super) fn is_behind(&self) -> bool {
        self.contours.is_behind()
    }

    /// Returns once what is being made of them is done.
    pub(super) fn wait(&self) {
        self.contours.wait();
    }

    /// Reads again the files that changed; whether one did.
    pub(super) fn poll(&mut self, dt: f32) -> bool {
        self.files.poll(dt)
    }

    /// Reads the maps `opened`, not to be refused once something else has changed.
    pub(super) fn read(&mut self, opened: &Opened) -> Result<(), String> {
        let mut paths = opened.maps.iter();
        paths.try_for_each(|path| self.files.read(path).map(|_| ()))
    }

    /// Reads those of `shown` that are not there; or says why one cannot be.
    pub(super) fn files_of(&mut self, shown: &[Shown]) -> Result<(), String> {
        self.files.read_all(shown)
    }

    /// Has them shown as `shown` says, their files read ([`files_of`](Self::files_of)).
    pub(super) fn restore(&mut self, shown: &[Shown]) {
        self.shown = shown.to_vec();
        self.files.keep(&self.shown);
    }

    /// Shows those `opened`, after the others.
    pub(super) fn open(&mut self, opened: &Opened) -> Result<(), String> {
        let opened = self.files.open(opened, &[])?;
        let is_new = |new: &Shown| !opened.iter().any(|o| o.which == new.which);
        self.shown.retain(is_new);
        self.shown.extend(opened);
        self.files.keep(&self.shown);
        Ok(())
    }

    /// How those of the files `opened` would be shown.
    pub(super) fn as_opened(&mut self, opened: &Opened) -> Vec<Shown> {
        self.files.open(opened, &[]).unwrap_or_default()
    }

    /// Shows none.
    pub(super) fn clear(&mut self) {
        (self.shown, self.chosen) = (Vec::new(), None);
    }

    /// The one the keys and the menu are for: the one chosen, else the first that is shown.
    pub(super) fn meant(&self) -> Option<usize> {
        let chosen = self.chosen.filter(|&k| k < self.shown.len());
        let on = || self.shown.iter().position(|s| s.contour.on);
        chosen.or_else(on).or((!self.shown.is_empty()).then_some(0))
    }

    /// Which of them colours surfaces: the first that is a potential.
    pub(super) fn potential(&self) -> Option<usize> {
        let is_one = |s: &Shown| self.map(s).is_some_and(|map| map.kind.is_potential());
        self.shown.iter().position(is_one)
    }

    /// The density that a model is to fit: the first that was measured, but for a difference map, which
    /// has what the model does not account for.
    pub(super) fn density(&self) -> Option<&Arc<Map>> {
        let measured = self.shown.iter().filter(|s| !s.contour.both);
        let mut maps = measured.filter_map(|s| self.map(s));
        maps.find(|map| map.kind.is_measured())
    }

    /// The potential, and how far its colours go.
    pub(super) fn painted(&self) -> Option<Potential> {
        let shown = &self.shown[self.potential()?];
        let map = self.map(shown)?;
        Some(Potential {
            map: map.clone(),
            ends: shown.contour.scale(map)?,
        })
    }

    /// Takes the potential's own surface out of the way of those it colours.
    pub(super) fn give_way(&mut self) {
        if let Some(k) = self.potential() {
            self.shown[k].contour.on = false;
        }
    }

    /// Has the colours go as far as `scale`, if that is said.
    pub(super) fn set_scale(&mut self, scale: Option<f64>) {
        if let (Some(k), Some(_)) = (self.potential(), scale) {
            self.shown[k].contour.scale = scale;
        }
    }

    /// The corners of those that are somewhere, Å: of a crystal's, which is everywhere, the unit
    /// cell's where there are `no_atoms` for it to be near.
    pub(super) fn corners(&self, no_atoms: bool) -> Vec<[f64; 3]> {
        let maps = self.shown.iter().filter_map(|s| self.map(s));
        let placed = maps.filter(|map| no_atoms || !map.repeats());
        placed.flat_map(|map| map.corners()).collect()
    }

    /// The middle and the radius of what is shown of the first, Å.
    pub(super) fn bounds(&self) -> Option<([f64; 3], f64)> {
        let shown = self.shown.get(self.meant()?)?;
        self.map(shown)?.bounds(shown.contour.level)
    }

    /// Does `change` to how map `k` is drawn.
    pub(super) fn change(&mut self, k: usize, change: impl FnOnce(&Map, &mut Contour)) {
        let Some(shown) = self.shown.get(k) else {
            return;
        };
        let Some(map) = self.files.get(&shown.which) else {
            return;
        };
        change(map, &mut self.shown[k].contour);
    }
}

impl View {
    /// The maps shown.
    pub fn maps(&self) -> &Mapped {
        &self.mapped
    }

    /// Has `maps` in place of those shown.
    pub fn take_maps(&mut self, maps: Mapped) {
        self.mapped = maps;
    }

    /// Makes map `k` the one the keys and the menu are for: a click on its row of the list. A second
    /// lets it go.
    pub fn choose_map(&mut self, k: usize) {
        let chosen = &mut self.mapped.chosen;
        *chosen = (*chosen != Some(k)).then_some(k);
    }

    /// Which map is chosen, if one is.
    pub fn chosen_map(&self) -> Option<usize> {
        self.mapped.chosen
    }

    /// Turns map `k` off, or on again.
    pub fn toggle_map(&mut self, k: usize) {
        self.mapped.change(k, |_, contour| contour.on = !contour.on);
    }

    /// Shows map `k` no more.
    pub fn remove_map(&mut self, k: usize) {
        self.mapped.shown.remove(k);
        self.mapped.chosen = None;
        self.mapped.files.keep(&self.mapped.shown);
    }

    /// What of map `k` there is to set: its level and, of the potential that colours a surface, how
    /// far the colours go — that alone if it is not shown itself. The first is what the keys set.
    pub fn dials(&self, k: usize) -> Vec<Dial> {
        let colours = self.mapped.potential() == Some(k) && self.is_coloured_by_potential();
        let is_on = self.mapped.shown.get(k).is_some_and(|s| s.contour.on);
        match (is_on, colours) {
            (true, true) => vec![Dial::Level, Dial::Scale],
            (false, true) => vec![Dial::Scale],
            _ => vec![Dial::Level],
        }
    }

    /// Sets `dial` of map `k` to what is `along` what it can be, from 0 to 1.
    pub fn set_dial(&mut self, k: usize, dial: Dial, along: f64) {
        self.mapped
            .change(k, |map, contour| contour.set_along(map, dial, along));
    }

    /// Whether some part is to be coloured by `this`.
    pub(super) fn is_coloured_by(&self, this: Colouring) -> bool {
        let mut looks = self.scene.parts.iter().filter_map(|part| part.look());
        looks.any(|(_, colouring)| colouring == this)
    }

    /// Whether some part is to be coloured by a potential.
    pub(super) fn is_coloured_by_potential(&self) -> bool {
        self.is_coloured_by(Colouring::Potential)
    }

    /// Whether `colouring` says something of what is shown.
    pub(super) fn suits(&self, colouring: Colouring) -> bool {
        match colouring {
            Colouring::Potential => {
                self.look().0.has_surface() && self.mapped.potential().is_some()
            }
            Colouring::QScore => {
                self.mapped.density().is_some() && !self.trajectory.elements.is_empty()
            }
            Colouring::Displacement => self.trajectory.structures.len() > 1,
            _ => colouring.suits(&self.trajectory),
        }
    }

    /// Has the drawing made again if the potential that colours it is another, or its colours go
    /// further.
    pub(super) fn follow_potential(&mut self) {
        let painted = match self.is_coloured_by_potential() {
            true => self.mapped.painted(),
            false => None,
        };
        if self.mapped.painted != painted {
            self.mapped.painted = painted;
            self.stale = true;
        }
    }

    /// The potential that colours surfaces, for the key; whether some of one `is_beyond` its map.
    pub(super) fn potential_keyed(&self, is_beyond: bool) -> Option<key::Potential> {
        let shown = &self.mapped.shown[self.mapped.potential()?];
        let map = self.mapped.map(shown)?;
        let map::Kind::Potential(unit) = map.kind else {
            return None;
        };
        Some(key::Potential {
            unit,
            ends: shown.contour.scale(map)?,
            is_beyond,
        })
    }

    /// What the colours of the maps drawn mean, for the key.
    pub fn maps_keyed(&self) -> Vec<Entry> {
        let shown = self.mapped.shown.iter().filter(|s| s.contour.on);
        let lines = shown.filter_map(|shown| {
            let (contour, map) = (&shown.contour, self.mapped.map(shown)?);
            let levels = contour.levels_written(map).into_iter();
            let levels = levels.zip(contour.colours(map.kind));
            let name = contour.name(map.kind);
            Some(
                levels
                    .map(move |(level, colour)| Entry::Colour(colour, format!("{name}, {level}"))),
            )
        });
        lines.flatten().collect()
    }

    /// What the colours by a potential say, and whether some of a surface `is_beyond` its map.
    pub(super) fn potential_said(&self, is_beyond: bool) -> String {
        let said = self.mapped.potential().and_then(|k| {
            let shown = &self.mapped.shown[k];
            let map = self.mapped.map(shown)?;
            Some((map.name.as_str(), shown.contour.scale_written(map)?))
        });
        let Some((name, scale)) = said else {
            return NO_POTENTIAL.into();
        };
        if self.plan.surfaces.is_empty() {
            return "potential: it colours surfaces alone (5)".into();
        }
        let beyond = if is_beyond {
            " · dark grey where the map does not reach"
        } else {
            ""
        };
        format!(
            "potential 1.4 Å off the surface ({name}): red under zero, blue over it, to {scale}{beyond}"
        )
    }

    /// Raises the level the wheel is for by `notches` of it. Whether there is one.
    pub(super) fn turn_level(&mut self, notches: f32) -> bool {
        let Some(k) = self.mapped.meant() else {
            return false;
        };
        self.mapped.turned += notches;
        let steps = self.mapped.turned.trunc();
        self.mapped.turned -= steps;
        let dial = self.dials(k)[0];
        self.mapped
            .change(k, |map, contour| contour.raise(map, dial, steps as i32));
        true
    }

    /// Does `action` to the map it is for; with none, says so.
    pub(super) fn act_on_map(&mut self, action: Action) -> Result<(), String> {
        let k = self.mapped.meant().ok_or(NO_MAP)?;
        let selected = self.selected.found().map(|f| (f.of.clone(), f.frame));
        let dial = self.dials(k)[0];
        self.mapped.change(k, |map, contour| match action {
            Action::Higher => contour.raise(map, dial, 1),
            Action::Lower => contour.raise(map, dial, -1),
            Action::Shape(shape) => contour.shape = shape,
            Action::NextShape => contour.shape = contour.shape.next(),
            Action::BothSides => contour.both = !contour.both,
            Action::Near => contour.near = selected,
            _ => {}
        });
        Ok(())
    }

    /// Whether `action` is how the map it is for is drawn now.
    pub(super) fn is_map_drawn(&self, action: Action) -> bool {
        let shown = self.mapped.meant().map(|k| &self.mapped.shown[k].contour);
        shown.is_some_and(|contour| match action {
            Action::Shape(shape) => contour.shape == shape,
            Action::BothSides => contour.both,
            Action::Near => contour.near.is_some(),
            _ => false,
        })
    }

    /// Draws the maps about what is on the screen.
    pub(super) fn show_maps(&mut self, world: &mut World) {
        let wanted = self.maps_wanted();
        let away = self.eye.orbit.away(self.room.place);
        let steps = (away.ln() / COARSER.ln()).round();
        let thick = THIN * COARSER.powf(steps);
        let on = self.on_screen();
        let contours = &mut self.mapped.contours;
        contours.show(world, &wanted, on.light, on.centre, thick);
    }

    /// What is asked for of the maps, on or not.
    pub(super) fn maps_wanted(&mut self) -> Vec<Wanted> {
        self.find_near();
        let mapped = &self.mapped;
        let mut wanted = Vec::new();
        for (shown, near) in mapped.shown.iter().zip(&mapped.near.points) {
            let Some(map) = mapped.map(shown) else {
                continue;
            };
            let contour = &shown.contour;
            let reach = Contour::reach(map.kind);
            let [over, under] = contour.colours(map.kind);
            let sides = [(false, 1.0, over), (true, -1.0, under)];
            for (side, sign, colour) in sides.into_iter().filter(|s| !s.0 || contour.both) {
                wanted.push(Wanted {
                    which: (shown.which.clone(), side),
                    map: map.clone(),
                    level: sign * contour.level,
                    near: near.clone().map(|points| (points, reach)),
                    shape: contour.shape,
                    colour,
                    on: contour.on,
                });
            }
        }
        wanted
    }

    /// Those on, each with a name: what it is of, and which side of zero.
    pub(super) fn maps_drawn(&mut self) -> Vec<(Wanted, String)> {
        let wanted = self.maps_wanted().into_iter().filter(|want| want.on);
        let name = |want: &Wanted| {
            let shown = self.mapped.shown.iter().find(|s| s.which == want.which.0);
            let name = shown.map_or("map", |shown| shown.contour.name(want.map.kind));
            match want.which.1 {
                true => format!("{name}, under zero"),
                false => name.to_string(),
            }
        };
        wanted.map(|want| (want.clone(), name(&want))).collect()
    }

    /// Finds the atoms each map is shown near, if what is drawn or asked for changed.
    fn find_near(&mut self) {
        let asked = self.mapped.shown.iter().map(|s| s.contour.near.clone());
        let of = (self.drawn, asked.collect::<Vec<_>>());
        if self.mapped.near.of == of && self.mapped.near.points.len() == of.1.len() {
            return;
        }
        let on = self.on_screen();
        let now = self.trajectory.frames.at(on.frame);
        let points = |atoms: &[bool]| {
            let taken = now.positions.iter().zip(atoms).filter(|(_, &a)| a);
            Some(Arc::new(taken.map(|(p, _)| *p).collect::<Vec<_>>()))
        };
        let mut drawn = None;
        let found = self.mapped.shown.iter().map(|shown| {
            if let Some((of, frame)) = &shown.contour.near {
                let atoms = of.atoms(&self.trajectory, &self.polymer, *frame);
                return points(&atoms.unwrap_or_default());
            }
            // Of a crystal's, which is everywhere, what is drawn says where; so does a site, where a
            // whole molecule's density would be in the way of the part looked at.
            let map = self.mapped.map(shown)?;
            let is_of_drawn = map.repeats() || map.kind.is_measured() && on.plan.site.is_some();
            if !is_of_drawn || self.trajectory.elements.is_empty() {
                return None;
            }
            drawn
                .get_or_insert_with(|| match &on.plan.site {
                    Some(site) => points(&site.atoms),
                    None => points(&on.plan.drawn(&self.polymer)),
                })
                .clone()
        });
        let points = found.collect();
        self.mapped.near = Near { of, points };
    }

    /// What the HUD says of the maps, a line for each that is on.
    pub fn maps_said(&self) -> Vec<String> {
        let shown = self.mapped.shown.iter().filter(|s| s.contour.on);
        let lines = shown.filter_map(|shown| {
            let (contour, map) = (&shown.contour, self.mapped.map(shown)?);
            let [over, under] = contour.colour_names(map.kind);
            let colours = match contour.both {
                true => format!("{over}, and {under} under zero"),
                false => over.to_string(),
            };
            let [least, most] = map.range();
            let reached = contour.level < most || contour.both && -contour.level > least;
            let every = match self.mapped.contours.every(&shown.which) {
                _ if !reached => " · nothing of it is so high",
                1 => "",
                2 => " · of every second point, there are so many",
                _ => " · of a few of its points, there are so many",
            };
            let near = contour.near.as_ref().map(|(of, _)| {
                let reach = Contour::reach(map.kind);
                format!(
                    " · within {reach} Å of {}",
                    crate::hud::for_a_line(of.text())
                )
            });
            Some(format!(
                "{}: {} at {}, {colours}{}{every}",
                map.name,
                contour.name(map.kind),
                contour.written(map),
                near.unwrap_or_default()
            ))
        });
        let refused = self.mapped.files.errors();
        let refused =
            refused.map(|e| format!("a map was refused; showing what was last read:\n{e}"));
        lines.chain(refused).collect()
    }
}
