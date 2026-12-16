//! Which residues touch which, for the contact map ([`crate::touching`] shows it) and its table.

use gizmol_core::contact_map::{rows_of, rows_of_two, ContactMap, Row};

use super::*;

/// What the contact map is of: of two structures or more, which is held against the first, if that was
/// chosen in the list. If it is the first that was, the map is of it alone.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Touching {
    chosen: Option<String>,
}

/// The residues a map is of, by what they were found for: the count of loads, and the structure held against
/// the first, or the first itself.
pub(super) type Rows = Option<((u64, usize), Arc<Vec<Row>>)>;

impl View {
    /// Shows the contact map, in place of what is in that corner; or no more, if it is.
    pub(super) fn toggle_touching(&mut self) -> Result<(), String> {
        if self.touching.take().is_some() {
            return Ok(());
        }
        let touching = Touching {
            chosen: self.chosen_called(),
        };
        self.rows(&touching)?;
        self.clear_corner();
        self.touching = Some(touching);
        Ok(())
    }

    /// Has the map be of the structure that is chosen in the list, if one is; shows it no more where what
    /// is shown has none.
    pub(super) fn follow_touching(&mut self) {
        let Some(mut touching) = self.touching.take() else {
            return;
        };
        if let Some(chosen) = self.chosen_called() {
            touching.chosen = Some(chosen);
        }
        let is_there = |name: &String| self.models.each().iter().any(|m| m.called == *name);
        touching.chosen = touching.chosen.filter(is_there);
        if self.rows(&touching).is_ok() {
            self.touching = Some(touching);
        }
    }

    /// The residues of the map, if it is shown, and how many times something was loaded before they were.
    pub fn rows_shown(&mut self) -> Option<Arc<Vec<Row>>> {
        let touching = self.touching.clone()?;
        self.rows(&touching).ok()
    }

    /// The map of what is chosen, in the frame shown; or why there is none.
    pub(super) fn contact_rows(&mut self) -> Result<Arc<Vec<Row>>, String> {
        let shown = self.touching.clone();
        let chosen = || Touching {
            chosen: self.chosen_called(),
        };
        let of = shown.unwrap_or_else(chosen);
        self.rows(&of)
    }

    /// The map of `rows` in the frame shown.
    pub fn contact_map(&self, rows: Arc<Vec<Row>>) -> ContactMap {
        let now = self.trajectory.frames.at(self.frame());
        ContactMap::new(&self.trajectory, rows, now.exact())
    }

    fn chosen_called(&self) -> Option<String> {
        let chosen = self.chosen_structure()?;
        Some(self.models.each()[chosen].called.clone())
    }

    /// The residues that the map of `touching` is of.
    fn rows(&mut self, touching: &Touching) -> Result<Arc<Vec<Row>>, String> {
        let is_bead = |b: &gizmol_core::polymer::Backbone| b.residues[0].is_bead();
        if self.polymer.is_empty() {
            return Err("there is no protein, DNA or RNA here, whose residues could touch".into());
        }
        if self.polymer.backbones.iter().any(is_bead) {
            return Err("which residues touch is told by their atoms, and these are beads".into());
        }
        let mut models = self.models.each().iter();
        let chosen = touching.chosen.as_ref();
        let chosen = chosen.and_then(|name| models.position(|m| m.called == *name));
        let chosen = chosen.map(|k| {
            let start = self.models.start_of(k) as usize;
            self.trajectory.structure_of(start)
        });
        let other = match chosen {
            Some(k) => k,
            None if self.trajectory.structures.len() < 2 => 0,
            // The first of the others that is like it.
            None => self.likes().map_or(0, |likes| {
                let structure = |atom: u32| self.trajectory.structure_of(atom as usize);
                let others = likes.iter().map(|like| structure(like.traces[0]));
                others.min().unwrap_or(0)
            }),
        };
        let of = (self.loaded, other);
        if let Some((_, rows)) = self.contact_rows.as_ref().filter(|(was, _)| *was == of) {
            return Ok(rows.clone());
        }
        let rows = match other {
            0 => rows_of(&self.trajectory, &self.polymer, 0),
            other => {
                let likes = self.likes()?;
                rows_of_two(&self.trajectory, &likes, other)
            }
        };
        if rows.is_empty() {
            let name = |k: usize| self.trajectory.structures.get(k).map(|s| s.name.as_str());
            return Err(match (other, name(0), name(other)) {
                (1.., Some(first), Some(other)) => {
                    format!("contact map: no chain of {other} is like one of {first}")
                }
                (_, Some(first), _) => format!("contact map: {first} has no residues"),
                _ => "contact map: there are no residues".into(),
            });
        }
        let rows = Arc::new(rows);
        self.contact_rows = Some((of, rows.clone()));
        Ok(rows)
    }
}
