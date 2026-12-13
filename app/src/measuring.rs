//! The measuring of a run for its plots ([`crate::plots`]), on a thread of its own: the window goes
//! on meanwhile, and what is measured so far is there to be drawn. The run is gone over coarsely
//! first ([`coarse_to_fine`]), so its course is seen long before all of it is read.
//!
//! In a browser it is measured a few frames at a time between the page's frames; of a run the page's
//! worker reads, those frames are asked for first, and measured once they are there.

use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex, PoisonError};
use std::time::Duration;

use gizmo::core::time::Instant;

use gizmol_core::motion::{coarse_to_fine, Fit, Measuring, Representatives};
use gizmol_core::polymer::Polymer;
use gizmol_core::select::Selection;
use gizmol_core::{tables, Trajectory};

use crate::host::Pending;
use crate::models::{stand_for, Model, Onto};

/// How long is measured between one look at whether it is still wanted and the next, and between one
/// state of it to draw and the next.
const A_WHILE: Duration = Duration::from_millis(40);
const NEWS: Duration = Duration::from_millis(120);

/// How many bytes of positions are asked for at once, of a run read elsewhere (a page's worker).
const ASKED: usize = 16 << 20;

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

/// `of` measured, all of it.
pub async fn whole(of: &Of) -> Result<Motion, String> {
    let last = Mutex::new(Err("there is no run".into()));
    let never = AtomicBool::new(false);
    measure(of, [&never, &never], &|news| {
        *last.lock().unwrap_or_else(PoisonError::into_inner) = news;
    })
    .await?;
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
    work: Pending<()>,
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
        let work = Pending::awaiting(move || async move {
            if let Err(why) = measure(&what, [&stop, &is_played], &say).await {
                say(Err(why));
            }
        });
        Course {
            of,
            latest,
            given_up,
            played,
            work,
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
        self.work.is_done()
    }
}

impl Drop for Course {
    fn drop(&mut self) {
        self.given_up.store(true, Ordering::Relaxed);
    }
}

/// Measures `of`, saying now and then how far it is, until it is done or to `stop`, with room made for
/// the run while it is `played`; or says why it cannot.
async fn measure(
    of: &Of,
    [stop, played]: [&AtomicBool; 2],
    say: &impl Fn(Result<Motion, String>),
) -> Result<(), String> {
    let (run, (what, frame)) = (&*of.run, &of.what);
    let last = run.frames.count() - 1;
    let over = of
        .onto
        .as_ref()
        .map_or(0, |(onto, ..)| onto.frame.min(last));
    let at_once = (ASKED / (run.elements.len() * size_of::<[f64; 3]>()).max(1)).max(1);
    for k in [(*frame).min(last), over] {
        ready(run, &[k], 1, stop).await;
    }
    let atoms = stand_for(what, run, &Polymer::of(run), (*frame).min(last))?;
    let (fit, by) = match &of.onto {
        Some((onto, fit, by)) => (fit.clone(), (onto.by != *what).then(|| by.clone())),
        None => (Fit::new(run, &atoms.atoms, 0)?, None),
    };
    let mut measuring = Measuring::new(run, fit, &atoms.atoms, over)?;
    let order = coarse_to_fine(last + 1);
    let (mut through, mut few) = (0, 16);
    let mut told = None::<Instant>;
    while through < order.len() && !stop.load(Ordering::Relaxed) {
        let next = &order[through..order.len().min(through + few)];
        let next = &next[..ready(run, next, at_once, stop).await];
        let began = Instant::now();
        let share = match played.load(Ordering::Relaxed) {
            true => SHARE_PLAYED,
            false => SHARE,
        };
        measuring.measure(next, share);
        through += next.len();
        // As many at once as take a while: of a small system that is thousands. (Fewer than asked for
        // were there to be measured, of a run read elsewhere, which says nothing of how long more take.)
        match began.elapsed() {
            took if took < A_WHILE / 2 && next.len() == few => few = (2 * few).min(order.len()),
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
        // (in a browser, the page draws a frame meanwhile)
        crate::host::pause(Duration::ZERO).await;
    }
    Ok(())
}

/// How many of `next` can be measured now: those at the start of it that can be had
/// ([`Frames::is_ready`](gizmol_core::frames::Frames::is_ready)), which are all but of a run a page's
/// worker reads. Of that, the first `at_once` are asked for, and waited for, unless it is to `stop`.
async fn ready(run: &Trajectory, next: &[usize], at_once: usize, stop: &AtomicBool) -> usize {
    let wanted = next.len().min(at_once);
    loop {
        let there = next.iter().take_while(|&&k| run.frames.is_ready(k)).count();
        if there >= wanted || stop.load(Ordering::Relaxed) {
            return there;
        }
        next[there..wanted]
            .iter()
            .for_each(|&k| run.frames.ask_for(k));
        crate::host::pause(Duration::from_millis(4)).await;
    }
}
