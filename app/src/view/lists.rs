//! The rows of the panels' lists: the scene's parts, the measurements, the structures. A click on
//! one selects what it is of; a part or a measurement can be turned off, moved and taken out.

use super::*;

impl View {
    /// The part of the scene selected, if its row of the list was clicked.
    pub fn chosen_part(&self) -> Option<usize> {
        self.selected.part()
    }

    /// Selects what part `k` of the scene is of, for styles and colours to be that part's: a click
    /// on its row of the list. A second lets it go.
    pub fn choose_part(&mut self, k: usize) {
        if self.selected.part() == Some(k) {
            return self.select_nothing();
        }
        let part = &self.scene.parts[k];
        let said = (!part.of.is_all()).then(|| (part.of.clone(), part.frame));
        self.selected.say_part(k, said);
    }

    /// Turns part `k` of the scene off, or on again.
    pub fn toggle_part(&mut self, k: usize) {
        let part = &mut self.scene.parts[k];
        part.on = !part.on;
        self.replan();
    }

    /// Has part `k` of the scene and the one after it trade places.
    pub fn swap_parts(&mut self, k: usize) {
        self.scene.parts.swap(k, k + 1);
        self.selected.move_part(|part| match part {
            part if part == k => Some(k + 1),
            part if part == k + 1 => Some(k),
            part => Some(part),
        });
        self.replan();
    }

    /// Takes part `k` out of the scene.
    pub fn remove_part(&mut self, k: usize) {
        self.scene.parts.remove(k);
        self.selected.move_part(|part| match part {
            part if part == k => None,
            part => Some(part - usize::from(part > k)),
        });
        self.replan();
    }

    /// Selects the atoms measurement `k` is between: a click on its row of the list. A second lets
    /// them go.
    pub fn choose_measure(&mut self, k: usize) {
        if self.chosen_measure() == Some(k) {
            return self.select_nothing();
        }
        let of = self.scene.measures[k].of();
        self.selected.say_only(Some((of, 0)));
    }

    /// Which measurement's atoms are what is selected.
    pub fn chosen_measure(&self) -> Option<usize> {
        let (said, _) = self.selected.said()?;
        self.scene.measures.iter().position(|m| m.of() == *said)
    }

    /// Turns measurement `k` off, or on again.
    pub fn toggle_measure(&mut self, k: usize) {
        let measure = &mut self.scene.measures[k];
        measure.on = !measure.on;
        self.replan();
    }

    /// Measures `k` no more.
    pub fn remove_measure(&mut self, k: usize) {
        self.scene.measures.remove(k);
        self.replan();
    }

    /// Selects the structure in place `k`: a click on its row of the list. A second lets it go.
    pub fn choose_structure(&mut self, k: usize) {
        let of = Selection::all().in_structure(&self.models.each()[k].called);
        if self.chosen_structure() == Some(k) {
            return self.select_nothing();
        }
        self.selected.say_only(Some((of, 0)));
    }

    /// Which structure, of several, is what is selected.
    pub fn chosen_structure(&self) -> Option<usize> {
        let (said, _) = self.selected.said()?;
        let named = |m: &Model| Selection::all().in_structure(&m.called) == *said;
        let k = self.models.each().iter().position(named)?;
        (self.models.each().len() > 1).then_some(k)
    }
}
