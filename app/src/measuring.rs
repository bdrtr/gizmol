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

use gizmol_core::clusters::{Clusters, Comparing, Distances};
use gizmol_core::contacts::{Chemistry, Joining, Shares};
use gizmol_core::density::Counts;
use gizmol_core::modes::{Gathering, Modes};
use gizmol_core::motion::{coarse_to_fine, Fit, Measuring, Representatives};
use gizmol_core::polymer::Polymer;
use gizmol_core::secondary::{self, Secondary};
use gizmol_core::select::{self, Selection};
use gizmol_core::{gyration, tables, Trajectory};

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

    /// The run, as its frames move.
    pub fn run(&self) -> &Arc<Trajectory> {
        &self.run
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
    /// Each frame's radius of gyration, Å, of all the atoms of the residues measured, by their masses; not a
    /// number where it is not measured.
    pub gyration: Vec<f64>,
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

    /// Each frame's radius of gyration, as a table.
    pub fn gyration_table(&self) -> String {
        tables::over_frames(GYRATION, &self.gyration, &self.times)
    }

    /// Each residue's RMSF, as a table; `run` is what was measured.
    pub fn rmsf_table(&self, run: &Trajectory) -> String {
        tables::rmsf(&self.rmsf, &self.atoms.atoms, run)
    }
}

/// What can be measured of a run, a few frames at a time.
pub trait Measurable: Clone + Send + Sync + 'static {
    /// What is found so far, or at the end.
    type Found: Send + Sync + 'static;

    /// Measures it, saying now and then how far it is, until it is done or to `stop`, with room made
    /// for the run while it is `played`; or says why it cannot.
    fn measure(
        &self,
        stop_and_played: [&AtomicBool; 2],
        say: &impl Fn(Self::Found),
    ) -> impl std::future::Future<Output = Result<(), String>>;
}

/// The contacts of a run's frames, to be counted.
#[derive(Clone)]
pub struct Counted {
    pub run: Arc<Trajectory>,
    pub chemistry: Arc<Chemistry>,
    pub joining: Arc<Joining>,
}

impl PartialEq for Counted {
    /// Whether it is the very same run, and the same contacts.
    fn eq(&self, other: &Counted) -> bool {
        Arc::ptr_eq(&self.run, &other.run) && self.joining == other.joining
    }
}

impl Measurable for Counted {
    type Found = Shares;

    async fn measure(
        &self,
        stop_and_played: [&AtomicBool; 2],
        say: &impl Fn(Shares),
    ) -> Result<(), String> {
        let mut shares = Shares::new(&self.chemistry);
        go_over(&self.run, stop_and_played, |frames, share, is_news| {
            shares.count(&self.run, &self.chemistry, &self.joining, frames, share);
            if is_news() {
                say(shares.clone());
            }
        })
        .await;
        Ok(())
    }
}

/// Where `atoms` of `run` are through all of it, counted in cells `cell` Å wide ([`Counts`]), or where the
/// pockets between them have `rooms`; `say` is told now and then in how many frames they are counted so far.
pub async fn counted(
    run: &Trajectory,
    (atoms, rooms): (&[u32], bool),
    cell: f64,
    say: impl Fn(usize),
) -> Result<Counts, String> {
    let mut counts = Counts::new(cell)?;
    let never = AtomicBool::new(false);
    go_over(run, [&never, &never], |frames, share, is_news| {
        match rooms {
            true => counts.count_rooms(run, atoms, frames, share),
            false => counts.count(run, atoms, frames, share),
        }
        if is_news() {
            say(counts.frames());
        }
    })
    .await;
    Ok(counts)
}

/// `of` measured, all of it.
pub async fn whole<O: Measurable>(of: &O) -> Result<O::Found, String> {
    let last = Mutex::new(None);
    let never = AtomicBool::new(false);
    of.measure([&never, &never], &|news| {
        *last.lock().unwrap_or_else(PoisonError::into_inner) = Some(news);
    })
    .await?;
    let last = last.into_inner().unwrap_or_else(PoisonError::into_inner);
    last.ok_or("there is no run".into())
}

/// The last there is of it, or why there is nothing; none before the first frames are measured.
type Latest<Found> = Option<Result<Arc<Found>, String>>;

/// A run being measured, until it is dropped.
pub struct Course<O: Measurable> {
    /// What is measured.
    pub of: O,
    latest: Arc<Mutex<Latest<O::Found>>>,
    given_up: Arc<AtomicBool>,
    played: Arc<AtomicBool>,
    work: Pending<()>,
}

impl<O: Measurable> Course<O> {
    /// Starts the measuring of `of`.
    pub fn start(of: O) -> Course<O> {
        let latest = Arc::new(Mutex::new(None));
        let given_up = Arc::new(AtomicBool::new(false));
        let played = Arc::new(AtomicBool::new(false));
        let (says, stop, what) = (latest.clone(), given_up.clone(), of.clone());
        let is_played = played.clone();
        let say = move |news: Result<O::Found, String>| {
            let mut latest = says.lock().unwrap_or_else(PoisonError::into_inner);
            *latest = Some(news.map(Arc::new));
        };
        let work = Pending::awaiting(move || async move {
            let told = |news| say(Ok(news));
            if let Err(why) = what.measure([&stop, &is_played], &told).await {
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
    pub fn latest(&self) -> Latest<O::Found> {
        let latest = self.latest.lock().unwrap_or_else(PoisonError::into_inner);
        latest.clone()
    }

    /// Whether it is over, all measured or not.
    pub fn is_over(&self) -> bool {
        self.work.is_done()
    }
}

impl<O: Measurable> Drop for Course<O> {
    fn drop(&mut self) {
        self.given_up.store(true, Ordering::Relaxed);
    }
}

impl Measurable for Of {
    type Found = Motion;

    async fn measure(
        &self,
        [stop, played]: [&AtomicBool; 2],
        say: &impl Fn(Motion),
    ) -> Result<(), String> {
        let (run, (what, frame)) = (&*self.run, &self.what);
        let last = run.frames.count() - 1;
        let over = self
            .onto
            .as_ref()
            .map_or(0, |(onto, ..)| onto.frame.min(last));
        for k in [(*frame).min(last), over] {
            ready(run, &[k], 1, stop).await;
        }
        let atoms = stand_for(what, run, &Polymer::of(run), (*frame).min(last))?;
        let (fit, by) = match &self.onto {
            Some((onto, fit, by)) => (fit.clone(), (onto.by != *what).then(|| by.clone())),
            None => (Fit::new(run, &atoms.atoms, 0)?, None),
        };
        let mut measuring = Measuring::new(run, fit, &atoms.atoms, over)?;
        measuring.weigh(weighed_with(run, &atoms.atoms));
        let mut through = 0;
        go_over(run, [stop, played], |frames, share, is_news| {
            measuring.measure(frames, share);
            through += frames.len();
            if is_news() {
                say(Motion {
                    atoms: atoms.clone(),
                    over,
                    by: by.clone(),
                    rmsd: measuring.rmsd().to_vec(),
                    times: measuring.times().to_vec(),
                    rmsf: measuring.rmsf(),
                    gyration: measuring.gyration().to_vec(),
                    through,
                });
            }
        })
        .await;
        Ok(())
    }
}

/// The frames of a run, to be gone through for the motions it mostly makes.
#[derive(Clone, PartialEq)]
pub struct Moved(pub Of);

/// The motions a run mostly makes.
pub struct Motions {
    /// The atoms they are of, by their place in their own structure.
    pub atoms: Representatives,
    /// The frame the others are laid over, from 0.
    pub over: usize,
    /// How much of the going through is done, 1 being all.
    pub done: f64,
    /// They, once it is.
    pub modes: Option<Arc<Modes>>,
    /// How each frame was laid over that one.
    pub fit: Fit,
}

impl Measurable for Moved {
    type Found = Motions;

    async fn measure(
        &self,
        [stop, played]: [&AtomicBool; 2],
        say: &impl Fn(Motions),
    ) -> Result<(), String> {
        let (run, (what, frame)) = (&*self.0.run, &self.0.what);
        let last = run.frames.count() - 1;
        let over = self.0.onto.as_ref();
        let over = over.map_or(0, |(onto, ..)| onto.frame.min(last));
        for k in [(*frame).min(last), over] {
            ready(run, &[k], 1, stop).await;
        }
        let atoms = stand_for(what, run, &Polymer::of(run), (*frame).min(last))?;
        let fit = match &self.0.onto {
            Some((_, fit, _)) => fit.clone(),
            None => Fit::new(run, &atoms.atoms, 0)?,
        };
        let mut gathering = Gathering::new(run, fit.clone(), &atoms.atoms);
        let share = || match played.load(Ordering::Relaxed) {
            true => SHARE_PLAYED,
            false => SHARE,
        };
        let (chosen, at_once) = (gathering.chosen().to_vec(), at_once(run));
        let (mut taken, mut few) = (0, 16);
        while taken < chosen.len() {
            if stop.load(Ordering::Relaxed) {
                return Ok(());
            }
            let began = Instant::now();
            let next = &chosen[taken..chosen.len().min(taken + few)];
            let next = &next[..ready(run, next, at_once, stop).await];
            gathering.take(run, next, share());
            taken += next.len();
            few = next_few(few, next.len(), began.elapsed(), chosen.len());
            say(Motions {
                atoms: atoms.clone(),
                over,
                done: 0.9 * taken as f64 / chosen.len() as f64,
                modes: None,
                fit: fit.clone(),
            });
            // (in a browser, the page draws a frame meanwhile)
            crate::host::pause(Duration::ZERO).await;
        }
        let modes = gathering.done(share())?;
        say(Motions {
            atoms,
            over,
            done: 1.0,
            modes: Some(Arc::new(modes)),
            fit,
        });
        Ok(())
    }
}

/// The amino acids of a run whose helices and strands are found in every frame.
#[derive(Clone)]
pub struct Folded {
    pub run: Arc<Trajectory>,
    pub polymer: Arc<Polymer>,
    /// Whether each amino acid, as the polymer has them one after another, is one of them.
    pub wanted: Arc<Vec<bool>>,
}

impl PartialEq for Folded {
    /// Whether it is the very same run, and the same amino acids.
    fn eq(&self, other: &Folded) -> bool {
        Arc::ptr_eq(&self.run, &other.run) && self.wanted == other.wanted
    }
}

/// The helices and strands of a run's frames.
#[derive(Clone)]
pub struct Folds {
    /// The alpha carbon of each amino acid they are of.
    pub amino: Arc<Vec<u32>>,
    /// What each of those is in, in each frame; none of a frame not gone through, or not read.
    pub each: Vec<Option<Arc<Vec<Secondary>>>>,
    /// How many of the frames were gone through.
    pub through: usize,
}

impl Folds {
    /// In how much of the frames gone through an amino acid is in a helix, and in a strand, on average.
    pub fn shares(&self) -> [f64; 2] {
        let known = self.each.iter().flatten();
        let (mut helix, mut strand, mut all) = (0usize, 0usize, 0usize);
        for each in known {
            helix += each.iter().filter(|s| **s == Secondary::Helix).count();
            strand += each.iter().filter(|s| **s == Secondary::Sheet).count();
            all += each.len();
        }
        [helix, strand].map(|count| count as f64 / all.max(1) as f64)
    }

    /// A picture of them `pixels` wide and high, sRGB with an alpha: the frames along it, the amino acids down
    /// it, a place as much of a helix's and a strand's colour as what is there is those, else `neither`, and
    /// `unknown` where no frame is gone through.
    pub fn picture(&self, pixels: usize, neither: [u8; 3], unknown: [u8; 3]) -> Vec<u8> {
        let (frames, amino) = (self.each.len().max(1), self.amino.len().max(1));
        // How many of each there are in every pixel: helix, strand, all.
        let mut counts = vec![[0u32; 3]; pixels * pixels];
        let to = |k: usize, count: usize| (k * pixels / count).min(pixels - 1);
        let ends =
            |k: usize, count: usize| to(k, count)..=to(k + 1, count).max(to(k, count) + 1) - 1;
        for (frame, each) in self.each.iter().enumerate() {
            let Some(each) = each else {
                continue;
            };
            for (m, kind) in each.iter().enumerate() {
                for y in ends(m, amino) {
                    for x in ends(frame, frames) {
                        let count = &mut counts[(y * pixels + x).min(pixels * pixels - 1)];
                        count[0] += u32::from(*kind == Secondary::Helix);
                        count[1] += u32::from(*kind == Secondary::Sheet);
                        count[2] += 1;
                    }
                }
            }
        }
        let colours = [Secondary::Helix, Secondary::Sheet].map(|kind| kind.colour());
        let mut picture = Vec::with_capacity(pixels * pixels * 4);
        for [helix, strand, all] in counts {
            let colour = match all {
                0 => unknown,
                _ => std::array::from_fn(|c| {
                    let rest = all - helix - strand;
                    let sum = helix as f32 * colours[0][c] * 255.0
                        + strand as f32 * colours[1][c] * 255.0
                        + rest as f32 * f32::from(neither[c]);
                    (sum / all as f32).round() as u8
                }),
            };
            picture.extend(colour);
            picture.push(255);
        }
        picture
    }
}

impl Measurable for Folded {
    type Found = Folds;

    async fn measure(
        &self,
        stop_and_played: [&AtomicBool; 2],
        say: &impl Fn(Folds),
    ) -> Result<(), String> {
        let amino = self.polymer.backbones.iter().flat_map(|b| &b.residues);
        let wanted = self.wanted.iter().zip(amino).filter(|(is, _)| **is);
        let mut folds = Folds {
            amino: Arc::new(wanted.map(|(_, residue)| residue.ca).collect()),
            each: vec![None; self.run.frames.count()],
            through: 0,
        };
        go_over(&self.run, stop_and_played, |frames, share, is_news| {
            let found = secondary::followed_in(&self.run, &self.polymer, frames, share);
            for (&k, found) in frames.iter().zip(found) {
                let wanted = |(each, _): (Vec<Secondary>, _)| {
                    let wanted = each.iter().zip(&*self.wanted).filter(|(_, is)| **is);
                    Arc::new(wanted.map(|(kind, _)| *kind).collect())
                };
                folds.each[k] = found.map(wanted);
            }
            folds.through += frames.len();
            if is_news() {
                say(folds.clone());
            }
        })
        .await;
        Ok(())
    }
}

/// What a table of radii of gyration is headed.
pub const GYRATION: &str = "radius of gyration (Å)";

/// All the atoms of the residues that `atoms` of `run` are in, each with its mass: what the radius of
/// gyration is of where those stand for them.
fn weighed_with(run: &Trajectory, atoms: &[u32]) -> Vec<(u32, f64)> {
    let residues = select::of_residues(run, atoms);
    let residues = residues.and_then(|text| Selection::parse(&text).ok());
    let marked = residues.and_then(|of| of.atoms(run, &Polymer::of(run), 0).ok());
    marked.map_or(Vec::new(), |marked| gyration::weighed(run, &marked))
}

/// The frames of a run, to be compared, each with every other.
#[derive(Clone, PartialEq)]
pub struct Alike(pub Of);

/// How alike the frames of a run are.
pub struct Likeness {
    /// The atoms compared, by their place in their own structure.
    pub atoms: Representatives,
    /// How much of the comparing is done, 1 being all.
    pub done: f64,
    /// How far each two are apart, once it is.
    pub distances: Option<Arc<Distances>>,
    /// The distance that was found to cluster them within, Å.
    found: f64,
}

impl Likeness {
    /// The clusters within `within` Å, or the distance found; none before all is compared.
    pub fn clusters(&self, within: Option<f64>) -> Option<Clusters> {
        let distances = self.distances.as_ref()?;
        Some(distances.clusters(within.unwrap_or(self.found)))
    }
}

impl Measurable for Alike {
    type Found = Likeness;

    async fn measure(
        &self,
        [stop, played]: [&AtomicBool; 2],
        say: &impl Fn(Likeness),
    ) -> Result<(), String> {
        let (run, (what, frame)) = (&*self.0.run, &self.0.what);
        let frame = (*frame).min(run.frames.count() - 1);
        ready(run, &[frame], 1, stop).await;
        let atoms = stand_for(what, run, &Polymer::of(run), frame)?;
        let mut comparing = Comparing::new(run, &atoms.atoms)?;
        let share = || match played.load(Ordering::Relaxed) {
            true => SHARE_PLAYED,
            false => SHARE,
        };
        let (chosen, at_once) = (comparing.chosen().to_vec(), at_once(run));
        let (mut taken, mut few, mut done) = (0, 16, 0.0);
        // Taking them is told as the first half of it, comparing them as the other.
        while done < 1.0 {
            if stop.load(Ordering::Relaxed) {
                return Ok(());
            }
            let began = Instant::now();
            if taken < chosen.len() {
                let next = &chosen[taken..chosen.len().min(taken + few)];
                let next = &next[..ready(run, next, at_once, stop).await];
                comparing.take(next, share());
                taken += next.len();
                few = next_few(few, next.len(), began.elapsed(), chosen.len());
                done = 0.5 * taken as f64 / chosen.len() as f64;
            } else {
                let compared = comparing.compare(few, share());
                few = next_few(few, few, began.elapsed(), chosen.len());
                done = 0.5 + 0.5 * compared;
            }
            say(Likeness {
                atoms: atoms.clone(),
                done,
                distances: None,
                found: 0.0,
            });
            // (in a browser, the page draws a frame meanwhile)
            crate::host::pause(Duration::ZERO).await;
        }
        let distances = comparing.done();
        if distances.frames.is_empty() {
            return Err("none of its frames could be read".into());
        }
        say(Likeness {
            atoms,
            done: 1.0,
            found: distances.found(),
            distances: Some(Arc::new(distances)),
        });
        Ok(())
    }
}

/// Goes over the frames of `run`, coarsely first, until it is through or to `stop`, with room made for the
/// run while it is `played`: `measure` is given the next few, the share of the machine's threads that it
/// has, and what says, once they are measured, whether it is time to tell of them.
async fn go_over(
    run: &Trajectory,
    [stop, played]: [&AtomicBool; 2],
    mut measure: impl FnMut(&[usize], f64, &mut dyn FnMut() -> bool),
) {
    let at_once = at_once(run);
    let order = coarse_to_fine(run.frames.count());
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
        through += next.len();
        let is_last = through == order.len();
        measure(next, share, &mut || {
            let is_news = is_last || told.is_none_or(|at| at.elapsed() > NEWS);
            if is_news {
                told = Some(Instant::now());
            }
            is_news
        });
        few = next_few(few, next.len(), began.elapsed(), order.len());
        // (in a browser, the page draws a frame meanwhile)
        crate::host::pause(Duration::ZERO).await;
    }
}

/// What `measure` makes of each frame of `run`, in order: as many frames at a time as take a while
/// ([`next_few`]), between which a browser's page draws; of a run its worker reads, they are asked for
/// and awaited first.
pub async fn each_frame<T>(run: &Trajectory, measure: impl Fn(&[usize]) -> Vec<T>) -> Vec<T> {
    let (count, at_once, never) = (run.frames.count(), at_once(run), AtomicBool::new(false));
    let (mut made, mut few) = (Vec::with_capacity(count), 16);
    while made.len() < count {
        let next: Vec<usize> = (made.len()..count.min(made.len() + few)).collect();
        let next = &next[..ready(run, &next, at_once, &never).await];
        let began = Instant::now();
        made.extend(measure(next));
        few = next_few(few, next.len(), began.elapsed(), count);
        // (in a browser, the page draws a frame meanwhile)
        crate::host::pause(Duration::ZERO).await;
    }
    made
}

/// Frame `k` of `run`, there to be read: of a run a page's worker reads, once it is sent.
pub async fn have_frame(run: &Trajectory, k: usize) {
    ready(run, &[k], 1, &AtomicBool::new(false)).await;
}

/// How many are measured at once next, of the most there are: as many as take a while, `few` having
/// been asked for and `did` measured in `took`. Of a small system that is thousands. (Fewer than asked
/// for were there to be measured, of a run read elsewhere, which says nothing of how long more take.)
fn next_few(few: usize, did: usize, took: Duration, most: usize) -> usize {
    match took {
        took if took < A_WHILE / 2 && did == few => (2 * few).min(most).max(1),
        took if took > A_WHILE * 2 => (few / 2).max(1),
        _ => few,
    }
}

/// How many frames of `run` are asked for at once, of a run read elsewhere: [`ASKED`] bytes of them.
fn at_once(run: &Trajectory) -> usize {
    (ASKED / (run.elements.len() * size_of::<[f64; 3]>()).max(1)).max(1)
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

#[cfg(test)]
mod tests {
    use std::collections::HashSet;

    use gizmol_core::frames::{Frames, Source};
    use gizmol_core::motion::followed_in;
    use gizmol_core::{Element, Frame};

    use super::*;

    /// The frames of a run another program reads, as a page's worker does: the first, and each once
    /// it is asked for. Atom 0 is as far from atom 1 as its frame's number.
    struct Elsewhere(Arc<Mutex<HashSet<usize>>>);

    impl Source for Elsewhere {
        fn count(&self) -> usize {
            1000
        }

        fn read(&self, k: usize) -> Result<Frame, String> {
            match self.is_there(k) {
                true => Ok(Frame {
                    positions: vec![[k as f64, 0.0, 0.0], [0.0; 3]],
                    ..Frame::default()
                }),
                false => Err("not sent yet".into()),
            }
        }

        fn is_there(&self, k: usize) -> bool {
            k == 0 || self.0.lock().expect("sent").contains(&k)
        }

        fn ask_for(&self, k: usize) {
            self.0.lock().expect("sent").insert(k);
        }
    }

    #[test]
    fn each_frame_of_a_run_read_elsewhere_is_asked_for_and_measured_in_order() {
        let sent = Arc::new(Mutex::new(HashSet::new()));
        let mut run = Trajectory::single("", vec![Element::C; 2], vec![[0.0; 3]; 2]);
        run.frames = Frames::read(Box::new(Elsewhere(sent.clone()))).expect("the first");
        let measure = |frames: &[usize]| followed_in(&run, &[0, 1], frames, 1.0);
        let measured = pollster::block_on(each_frame(&run, measure));
        let distances: Vec<f64> = measured.into_iter().map(|(distance, _)| distance).collect();
        assert_eq!(distances, (0..1000).map(|k| k as f64).collect::<Vec<_>>());
        assert_eq!(
            sent.lock().expect("sent").len(),
            999,
            "all but the first asked for"
        );
    }
}
