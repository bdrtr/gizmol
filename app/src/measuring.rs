//! The measuring of a run for its plots ([`crate::plots`]), on a thread of its own: the window goes
//! on meanwhile, and what is measured so far is there to be drawn. The run is gone over coarsely
//! first ([`coarse_to_fine`]), so its course is seen long before all of it is read.

use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex, PoisonError};
use std::thread::JoinHandle;
use std::time::{Duration, Instant};

use gizmol_core::motion::{coarse_to_fine, Fit, Measuring, Representatives};
use gizmol_core::polymer::Polymer;
use gizmol_core::select::Selection;
use gizmol_core::{tables, Trajectory};

use crate::models::{stand_for, Model, Onto};

/// How long is measured between one look at whether it is still wanted and the next, and between one
/// state of it to draw and the next.
const A_WHILE: Duration = Duration::from_millis(40);
const NEWS: Duration = Duration::from_millis(120);

/// The share of the machine's threads that measures, and while the run is played: the rest is for what
/// is drawn. A laptop whose processor slows down once much of it is busy measures no faster on more.
pub const SHARE: f64 = 0.25;
const SHARE_PLAYED: f64 = 0.125;

/// What is measured, and how.
#[derive(Clone)]
pub struct Of {
    /// The run, as its frames move.
    run: Arc<Trajectory>,
    /// How its frames are laid over one another, and by what, in words; none where that is for the
    /// measuring alone.
    onto: Option<(Onto, Fit, String)>,
    /// What of it is measured, and the frame its distances are measured in.
    what: (Selection, usize),
}

impl PartialEq for Of {
    /// Whether it is the very same run, measured the same way.
    fn eq(&self, other: &Of) -> bool {
        let by = |of: &Of| of.onto.as_ref().map(|(onto, ..)| onto.clone());
        Arc::ptr_eq(&self.run, &other.run) && by(self) == by(other) && self.what == other.what
    }
}

impl Of {
    /// `what` of the run of `model`, over the frame its frames are laid over; if they are not, over
    /// the first.
    pub fn new(model: &Model, what: (Selection, usize)) -> Of {
        let onto = model.laid_over();
        Of {
            run: model.moving().clone(),
            onto: onto.map(|(onto, fit, by)| (onto.clone(), fit.clone(), by)),
            what,
        }
    }

    /// Whether it is of the same atoms as `other`, though their run may have gone on.
    pub fn is_of_the_atoms_of(&self, other: &Of) -> bool {
        self.what == other.what && self.run.elements == other.run.elements
    }
}

/// What is measured of a run.
#[derive(Clone)]
pub struct Motion {
    /// The atoms measured, by their place in their own structure.
    pub atoms: Representatives,
    /// The frame the others are laid over, from 0.
    pub over: usize,
    /// What lays them over it, in words, if that is not the atoms measured.
    pub by: Option<String>,
    /// Each frame's RMSD, Å; not a number where it is not measured.
    pub rmsd: Vec<f64>,
    /// When each frame measured is, ps, where its file says.
    pub times: Vec<Option<f64>>,
    /// Each atom's RMSF, Å.
    pub rmsf: Vec<f64>,
    /// How many of the frames were gone through.
    pub through: usize,
}

impl Motion {
    /// Whether every frame was gone through.
    pub fn is_done(&self) -> bool {
        self.through == self.rmsd.len()
    }

    /// Each frame's RMSD, as a table.
    pub fn rmsd_table(&self) -> String {
        tables::over_frames("RMSD (Å)", &self.rmsd, &self.times)
    }

    /// Each residue's RMSF, as a table; `run` is what was measured.
    pub fn rmsf_table(&self, run: &Trajectory) -> String {
        tables::rmsf(&self.rmsf, &self.atoms.atoms, run)
    }
}

/// `of` measured, all of it, while this waits.
pub fn whole(of: &Of) -> Result<Motion, String> {
    let last = Mutex::new(Err("there is no run".into()));
    let never = AtomicBool::new(false);
    measure(of, [&never, &never], &|news| {
        *last.lock().unwrap_or_else(PoisonError::into_inner) = news;
    })?;
    last.into_inner().unwrap_or_else(PoisonError::into_inner)
}

/// The last there is of it, or why there is nothing; none before the first frames are measured.
type Latest = Option<Result<Arc<Motion>, String>>;

/// A run being measured, until it is dropped.
pub struct Course {
    /// What is measured.
    pub of: Of,
    latest: Arc<Mutex<Latest>>,
    given_up: Arc<AtomicBool>,
    played: Arc<AtomicBool>,
    thread: JoinHandle<()>,
}

impl Course {
    /// Starts the measuring of `of`.
    pub fn start(of: Of) -> Course {
        let latest = Arc::new(Mutex::new(None));
        let given_up = Arc::new(AtomicBool::new(false));
        let played = Arc::new(AtomicBool::new(false));
        let (says, stop, what) = (latest.clone(), given_up.clone(), of.clone());
        let is_played = played.clone();
        let say = move |news: Result<Motion, String>| {
            let mut latest = says.lock().unwrap_or_else(PoisonError::into_inner);
            *latest = Some(news.map(Arc::new));
        };
        let thread = std::thread::spawn(move || {
            if let Err(why) = measure(&what, [&stop, &is_played], &say) {
                say(Err(why));
            }
        });
        Course {
            of,
            latest,
            given_up,
            played,
            thread,
        }
    }

    /// Has it leave more of the machine to what is drawn, while the run is `played`.
    pub fn make_room(&self, played: bool) {
        self.played.store(played, Ordering::Relaxed);
    }

    /// The last there is of it.
    pub fn latest(&self) -> Latest {
        let latest = self.latest.lock().unwrap_or_else(PoisonError::into_inner);
        latest.clone()
    }

    /// Whether it is over, all measured or not.
    pub fn is_over(&self) -> bool {
        self.thread.is_finished()
    }
}

impl Drop for Course {
    fn drop(&mut self) {
        self.given_up.store(true, Ordering::Relaxed);
    }
}

/// Measures `of`, saying now and then how far it is, until it is done or to `stop`, with room made for
/// the run while it is `played`; or says why it cannot.
fn measure(
    of: &Of,
    [stop, played]: [&AtomicBool; 2],
    say: &impl Fn(Result<Motion, String>),
) -> Result<(), String> {
    let (run, (what, frame)) = (&*of.run, &of.what);
    let last = run.frames.count() - 1;
    let atoms = stand_for(what, run, &Polymer::of(run), (*frame).min(last))?;
    let (fit, over, by) = match &of.onto {
        Some((onto, fit, by)) => {
            let by = (onto.by != *what).then(|| by.clone());
            (fit.clone(), onto.frame.min(last), by)
        }
        None => (Fit::new(run, &atoms.atoms, 0)?, 0, None),
    };
    let mut measuring = Measuring::new(run, fit, &atoms.atoms, over)?;
    let order = coarse_to_fine(last + 1);
    let (mut through, mut few) = (0, 16);
    let mut told = None::<Instant>;
    while through < order.len() && !stop.load(Ordering::Relaxed) {
        let began = Instant::now();
        let next = &order[through..order.len().min(through + few)];
        let share = match played.load(Ordering::Relaxed) {
            true => SHARE_PLAYED,
            false => SHARE,
        };
        measuring.measure(next, share);
        through += next.len();
        // As many at once as take a while: of a small system that is thousands.
        match began.elapsed() {
            took if took < A_WHILE / 2 => few *= 2,
            took if took > A_WHILE * 2 => few = (few / 2).max(1),
            _ => {}
        }
        if through == order.len() || told.is_none_or(|at| at.elapsed() > NEWS) {
            told = Some(Instant::now());
            say(Ok(Motion {
                atoms: atoms.clone(),
                over,
                by: by.clone(),
                rmsd: measuring.rmsd().to_vec(),
                times: measuring.times().to_vec(),
                rmsf: measuring.rmsf(),
                through,
            }));
        }
    }
    Ok(())
}
