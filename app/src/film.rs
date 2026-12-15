//! Films: a [`Tour`] drawn picture by picture without a window, into an MP4 file ([`Video`]).
//!
//! `--film` draws one of a file or a session ([`write()`]); the Picture menu in a window, one of what it
//! shows, on a thread of its own so that the window goes on ([`Film`]). In a browser it is drawn on
//! the window's GPU between the page's frames, and coded by a worker of the page's (`host::code`).
//!
//! Every picture is drawn when all in it is there, surfaces too: how long that takes is nothing to the
//! film, which shows each as long as the others.

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::Arc;
use std::time::Duration;

use gizmo::simple::GpuFrames;

use gizmol_core::paper::Paper;

use crate::host::Pending;
use crate::models::Models;
use crate::settings;
use crate::still::{self, Sheet};
use crate::tour::{Tour, Trip};
use crate::video::{fitting, Video, RATE};
use crate::view::{self, View};

/// A film's size where none was asked for, pixels.
const USUAL_SIZE: (u32, u32) = (1920, 1080);

/// Frames the engine draws before the first picture, and for each: it smooths edges over rounds of eight.
const SETTLE: u32 = 32;
const EACH: u32 = 8;

/// What a film is of.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Of {
    /// The molecule turned once.
    Turn,
    /// Every frame of a run.
    Run,
    /// The views kept, one after another.
    Views,
}

impl Of {
    /// Every one there is.
    pub const ALL: [Of; 3] = [Of::Turn, Of::Run, Of::Views];

    /// Its name, as `--film-of` has it.
    pub fn name(self) -> &'static str {
        match self {
            Of::Turn => "turn",
            Of::Run => "run",
            Of::Views => "views",
        }
    }
}

/// How far a film is, for who draws it and who waits for it.
#[derive(Default)]
struct Progress {
    drawn: AtomicUsize,
    of: AtomicUsize,
    stopped: AtomicBool,
}

/// What a film's pictures are drawn on: of `size` pixels if that was asked for, else as large as
/// `paper` says, or as is usual; and that [as a film can have it](fitting).
pub fn sheet(size: Option<(u32, u32)>, paper: Option<Paper>) -> Sheet {
    let paper = paper.filter(|_| size.is_none());
    Sheet {
        size: fitting(size.or(paper.map(|p| p.pixels())).unwrap_or(USUAL_SIZE)),
        paper,
        transparent: false,
        interface: false,
        text: settings::USUAL,
    }
}

/// Draws a film of `models`, shown as `first` says, on pictures like `sheet`, into `out`: of what `of`
/// says, or what there is, taking so many `seconds` or as long as it does.
#[cfg(not(target_arch = "wasm32"))]
pub fn write(
    models: Models,
    first: view::First,
    out: &Path,
    sheet: Sheet,
    (of, seconds): (Option<Of>, Option<f32>),
    mut tell: impl FnMut(usize, usize),
) -> Result<(), String> {
    let mut tour = None;
    let adjust = |view: &mut View| {
        view.begin(first)?;
        still::fit(view, &sheet);
        tour = Some(view.tour(of.unwrap_or(view.usual_film()), seconds)?);
        Ok(())
    };
    let run = still::stage(models, adjust, sheet)?;
    let tour = tour.expect("what could not be shown was an error");
    pollster::block_on(draw(run, tour, out, sheet, |drawn, count| {
        tell(drawn, count);
        true
    }))
}

/// Draws `tour` into `out`, on what `run` shows. Before each picture, and at the end, `goes_on` is told
/// how many are drawn and how many there are; where it says no, there is no film. Its pictures, and
/// its frames of a run a page's worker reads, are awaited.
async fn draw(
    mut run: GpuFrames,
    tour: Tour,
    out: &Path,
    sheet: Sheet,
    mut goes_on: impl FnMut(usize, usize) -> bool,
) -> Result<(), String> {
    let count = ((tour.seconds() * RATE as f32).round() as usize).max(1);
    let mut video = Video::begin(out, sheet.size)?;
    let mut trip = Trip::new(tour);
    for k in 0..count {
        if !goes_on(k, count) {
            return Err("it was stopped".into());
        }
        // In the middle of the time each is shown.
        let at = |k: usize| (k as f32 + 0.5) / RATE as f32;
        if let Some(mut view) = run.world.get_resource_mut::<View>() {
            let frames = view.trajectory.frames.clone();
            let (_, now) = trip.tour().at(at(k));
            while !frames.is_ready(now.frame) {
                frames.ask_for(now.frame);
                crate::host::pause(Duration::from_millis(2)).await;
            }
            view.go_along(&mut trip, at(k))?;
            let (_, next) = trip.tour().at(at(k + 1));
            view.trajectory.frames.ahead(next.frame);
        }
        view::ready(&mut run.world).await;
        for _ in 0..if k == 0 { SETTLE } else { EACH } {
            run.frame(1.0 / 60.0, view::update);
        }
        video.add(&run.read_back().await).await?;
    }
    still::done_with(run);
    video.finish().await?;
    goes_on(count, count);
    Ok(())
}

/// A film of what a window shows, being drawn on a thread of its own.
pub struct Film {
    drawing: Pending<Result<PathBuf, String>>,
    progress: Arc<Progress>,
}

impl Film {
    /// Starts drawing `tour` from what `view` shows now, on pictures like `sheet`, into `out`; what is
    /// written on them `scale` times as large.
    pub fn start(view: &mut View, out: PathBuf, tour: Tour, sheet: Sheet, scale: f32) -> Film {
        let (source, mut pose) = view.whole();
        pose.page.paper = sheet.paper;
        let maps = view.maps().still();
        let shares = view.shares();
        let progress = Arc::new(Progress::default());
        let told = progress.clone();
        let drawing = Pending::awaiting(move || async move {
            let adjust = |view: &mut View| {
                view.take_maps(maps);
                view.take_shares(shares);
                view.set_pose(pose);
                view.letters = scale;
                Ok(())
            };
            let run = still::stage(Models::read([source])?, adjust, sheet)?;
            let goes_on = |drawn, count| {
                told.drawn.store(drawn, Ordering::Relaxed);
                told.of.store(count, Ordering::Relaxed);
                !told.stopped.load(Ordering::Relaxed)
            };
            draw(run, tour, &out, sheet, goes_on).await.map(|()| out)
        });
        Film { drawing, progress }
    }

    /// How far it is, in words.
    pub fn said(&self) -> String {
        let [drawn, of] = [&self.progress.drawn, &self.progress.of];
        let [drawn, of] = [drawn, of].map(|n| n.load(Ordering::Relaxed));
        match of {
            0 => "film: beginning…".into(),
            of => format!("film: {} % of {of} pictures…", 100 * drawn / of),
        }
    }

    /// Has it end before it is whole: no file is left of it.
    pub fn stop(&self) {
        self.progress.stopped.store(true, Ordering::Relaxed);
    }

    /// Whether the drawing is done, or given up.
    pub fn is_done(&self) -> bool {
        self.drawing.is_done()
    }

    /// The file written, or why none was; waits for the drawing to be done.
    pub fn finish(self) -> Result<PathBuf, String> {
        let drawn = self.drawing.finish();
        drawn.unwrap_or_else(|_| Err("its drawing stopped".into()))
    }
}
