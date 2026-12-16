//! How far each residue lies from its like in the first of several structures, for whoever colours by it:
//! measured again when the atoms or the frame are others.

use gizmol_core::displaced::{self, Like};

use super::*;

/// What is said where there is nothing to be displaced from.
pub(super) const ALONE: &str = "displacement: it is from another structure: add one (D)";

/// The displacements that residues are coloured by, which [`Trajectory::displaced`] has.
#[derive(Default)]
pub(super) struct Displacing {
    /// Which residues are like which, and of what atoms that is, by how many times some were loaded before.
    likes: Option<(u64, Arc<Vec<Like>>)>,
    /// What they are of, loaded so and in this frame; none until they are asked for.
    of: Option<(u64, usize)>,
    /// How many times others came in their place.
    count: u64,
}

impl Displacing {
    /// How many times there were others.
    pub(super) fn count(&self) -> u64 {
        self.count
    }
}

impl View {
    /// The residues shown that have one like them in the first structure, each with that one; or why there
    /// are none.
    pub(super) fn likes(&mut self) -> Result<Arc<Vec<Like>>, String> {
        if self.trajectory.structures.len() < 2 {
            return Err(ALONE.into());
        }
        let (loaded, t, polymer) = (self.loaded, &self.trajectory, &self.polymer);
        let found = self.displacing.likes.take_if(|found| found.0 == loaded);
        let find = || (loaded, Arc::new(displaced::likes(t, polymer)));
        let (_, likes) = self.displacing.likes.insert(found.unwrap_or_else(find));
        match likes.is_empty() {
            true => {
                let first = &self.trajectory.structures[0].name;
                Err(format!("displacement: no chain is like one of {first}"))
            }
            false => Ok(likes.clone()),
        }
    }

    /// Has the displacements that something is coloured by be those of what is shown.
    pub(super) fn follow_displacement(&mut self) {
        let now = (self.loaded, self.frame());
        if !self.is_coloured_by(Colouring::Displacement) || self.displacing.of == Some(now) {
            return;
        }
        let likes = self.likes().ok();
        let values = likes.map(|likes| displaced::as_values(&self.trajectory, &likes, now.1));
        Arc::make_mut(&mut self.trajectory).displaced = values.map(Arc::new);
        self.displacing.of = Some(now);
        self.displacing.count += 1;
        self.stale = true;
    }

    /// What the colours by displacement say.
    pub(super) fn displacement_said(&mut self) -> String {
        if let Err(why) = self.likes() {
            return why;
        }
        let said = Colouring::Displacement.legend(&self.trajectory);
        let said = said.unwrap_or_default();
        let first = &self.trajectory.structures[0].name;
        let is_laid = self.models.each().len() < 2 || self.models.is_any_laid();
        let how = if is_laid {
            ""
        } else {
            ", as their files have them: M lays them over it"
        };
        format!("{said} (from {first}{how})")
    }
}
