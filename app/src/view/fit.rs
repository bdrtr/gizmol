//! How well what is shown fits the density it is shown with: its Q-scores, worked out on a thread of their
//! own for whoever colours by them, again when the atoms, the frame or the map are others.

use gizmol_core::map::Map;
use gizmol_core::map_fit;
use gizmol_core::values::Values;

use crate::host::Pending;

use super::*;

/// What is said where there is no density to fit.
pub(super) const NO_DENSITY: &str =
    "Q-score: no density is shown to fit: open its map (O), or fetch it, such as EMD-11638";

/// The Q-scores that residues are coloured by, which [`Trajectory::fit`] has.
#[derive(Default)]
pub(super) struct Fitting {
    /// What they are of; none until they are asked for, and where there is no map.
    of: Option<Fitted>,
    /// The mean of the atoms', for what is said of them.
    mean: f32,
    /// How many times others came in their place: what is drawn in their colours is drawn again.
    count: u64,
    /// Those being worked out.
    making: Option<(Fitted, Pending<Vec<f32>>)>,
}

/// Atoms, and the map they are to fit into.
#[derive(Clone)]
struct Fitted {
    /// The atoms, by how many times some were loaded before.
    loaded: u64,
    frame: usize,
    map: Arc<Map>,
}

impl PartialEq for Fitted {
    fn eq(&self, other: &Fitted) -> bool {
        (self.loaded, self.frame) == (other.loaded, other.frame)
            && Arc::ptr_eq(&self.map, &other.map)
    }
}

impl Fitting {
    /// How many times there were others.
    pub(super) fn count(&self) -> u64 {
        self.count
    }

    /// Whether some are being worked out.
    pub(super) fn is_at_work(&self) -> bool {
        self.making.is_some()
    }

    /// Returns once none are.
    pub(super) fn wait(&self) {
        let is_at_work = || {
            self.making
                .as_ref()
                .is_some_and(|(_, work)| !work.is_done())
        };
        while is_at_work() {
            std::thread::sleep(std::time::Duration::from_millis(1));
        }
    }
}

impl View {
    /// How many times what residues are coloured by and gizmol works out itself, their Q-scores and
    /// displacements, changed: what has those colours and is not drawn with them goes by it.
    pub fn worked_out(&self) -> u64 {
        self.fitting.count() + self.displacing.count()
    }

    /// What the Q-scores are to be of, if something is coloured by them and there is a density.
    fn fit_wanted(&self) -> Option<Fitted> {
        let map = self.mapped.density()?.clone();
        let is_wanted = self.is_coloured_by(Colouring::QScore);
        is_wanted.then(|| Fitted {
            loaded: self.loaded,
            frame: self.frame(),
            map,
        })
    }

    /// Has the Q-scores that something is coloured by be those of what is shown: begins on them, and takes
    /// them in when they are there.
    pub(super) fn follow_fit(&mut self) {
        if !self.is_coloured_by(Colouring::QScore) {
            return;
        }
        let wanted = self.fit_wanted();
        let is_done = |(_, work): &mut (Fitted, Pending<Vec<f32>>)| work.is_done();
        if let Some((of, work)) = self.fitting.making.take_if(is_done) {
            let q = work.finish().unwrap_or_default();
            if wanted.as_ref() == Some(&of) && q.len() == self.trajectory.elements.len() {
                let fit = map_fit::as_values(&self.trajectory, &q);
                self.take_fit(Some(of), Some(fit), map_fit::mean(&q));
            }
        }
        if wanted.is_none() && self.fitting.of.is_some() {
            self.take_fit(None, None, f32::NAN);
        }
        // (one at a time: another frame, or atoms, may come before these are done)
        if self.fitting.of != wanted && !self.fitting.is_at_work() {
            let Some(of) = wanted else { return };
            let (t, map, frame) = (self.trajectory.clone(), of.map.clone(), of.frame);
            let all = vec![true; t.elements.len()];
            let work = Pending::work(move || map_fit::of_atoms(&t, &map, frame, &all));
            self.fitting.making = Some((of, work));
        }
    }

    /// Has residues coloured by `fit`, which is `of` this and has this `mean`.
    fn take_fit(&mut self, of: Option<Fitted>, fit: Option<Values>, mean: f32) {
        Arc::make_mut(&mut self.trajectory).fit = fit.map(Arc::new);
        (self.fitting.of, self.fitting.mean) = (of, mean);
        self.fitting.count += 1;
        self.stale = true;
    }

    /// The same, at once: for what is written without being drawn first.
    pub(super) fn have_fit(&mut self) {
        self.follow_fit();
        while self.fitting.is_at_work() {
            self.fitting.wait();
            self.follow_fit();
        }
    }

    /// What the colours by Q-scores say.
    pub(super) fn fit_said(&self) -> String {
        let (Some(of), Some(said)) = (&self.fitting.of, Colouring::QScore.legend(&self.trajectory))
        else {
            return NO_DENSITY.into();
        };
        let name = &of.map.name;
        match self.fitting.mean.is_nan() {
            true => format!("Q-score: no atom is in {name}"),
            false => format!("{said} ({name}; {:.2} of all)", self.fitting.mean),
        }
    }

    /// The density that what is shown is to fit; or that there is none.
    pub(super) fn density(&self) -> Result<Arc<Map>, String> {
        self.mapped.density().cloned().ok_or(NO_DENSITY.into())
    }
}
