//! Pictures: a view drawn without a window into a PNG file — for figures, and for scripts that
//! make many.
//!
//! `--image` draws the viewer's first view ([`write()`]). P in a window draws what it shows now —
//! turned, zoomed, the frame, style and colouring as they are — at twice the window's size, on a
//! thread of its own so the window goes on ([`Picture`]), into the file's folder.
//!
//! Either way the scene is the window's, made by the same [`view::setup`], on the machine's GPU;
//! the text and the picked atoms' marks are left out. A few frames are drawn first, for what the
//! engine builds over frames (the meshes' upload, the ambient occlusion and anti-aliasing that
//! settle) to be done.

use std::path::{Path, PathBuf};
use std::thread::JoinHandle;

use gizmo::simple::GpuFrames;

use crate::view::{self, Source, View};

/// Frames drawn before the one written.
const SETTLE: u32 = 30;

/// The longest side a picture is drawn at, pixels: past it, a large window's picture is drawn
/// smaller, the same shape.
const LONGEST: f32 = 8192.0;

/// Draws `source` as the viewer first shows it, or as `look` asks, `size` pixels, without text,
/// and writes it to `out` as PNG.
pub fn write(source: Source, look: view::Look, out: &Path, size: (u32, u32)) -> Result<(), String> {
    let picture = draw(source, |view| view.show(look), size)?;
    save(&picture, out)
}

/// Draws `source`, `size` pixels, once `adjust` has set its view up.
fn draw(
    source: Source,
    adjust: impl FnOnce(&mut View),
    size: (u32, u32),
) -> Result<image::RgbaImage, String> {
    let mut failed = None;
    let mut run = GpuFrames::new(size.0, size.1, |scene, _state| {
        let font = crate::prepare(scene.renderer);
        match view::setup(scene.world, font, source) {
            Ok(()) => {
                if let Some(mut view) = scene.world.get_resource_mut::<View>() {
                    adjust(&mut view);
                    view.text = false;
                }
            }
            Err(e) => failed = Some(e),
        }
    })
    .map_err(|e| format!("cannot draw without a window: {e}"))?;
    if let Some(e) = failed {
        return Err(e);
    }
    // A surface is made on a thread of its own: until it is, the frames do not show it. Waited for
    // between frames, not through them: edges are smoothed over frames, a little differently in
    // each, so a picture is the same every time only after the same number of them.
    while run.world.get_resource::<View>().is_some_and(|v| {
        v.wait_for_surface();
        v.is_behind()
    }) {
        run.frame(1.0 / 60.0, view::update);
    }
    for _ in 0..SETTLE {
        run.frame(1.0 / 60.0, view::update);
    }
    image::RgbaImage::from_raw(size.0, size.1, run.capture())
        .ok_or_else(|| "the frame read back is not the size asked for".into())
}

fn save(picture: &image::RgbaImage, out: &Path) -> Result<(), String> {
    picture
        .save(out)
        .map_err(|e| format!("{}: {e}", out.display()))
}

/// A picture of a window's view, being drawn on a thread of its own.
pub struct Picture {
    drawing: JoinHandle<Result<PathBuf, String>>,
}

impl Picture {
    /// Starts drawing `view` as it is shown now, `size` pixels, into a new file in `folder`
    /// named after what is shown ([`free_path`]).
    pub fn start(view: &View, folder: &Path, size: (u32, u32)) -> Picture {
        let (source, pose) = view.snapshot();
        let out = free_path(folder, &view.name);
        let drawing = std::thread::spawn(move || {
            let drawn = draw(source, |view| view.set_pose(pose), size);
            drawn.and_then(|picture| save(&picture, &out)).map(|()| out)
        });
        Picture { drawing }
    }

    /// Whether the drawing is done, written or not.
    pub fn is_done(&self) -> bool {
        self.drawing.is_finished()
    }

    /// The file written, or why none was; waits for the drawing to be done.
    pub fn finish(self) -> Result<PathBuf, String> {
        self.drawing
            .join()
            .unwrap_or_else(|_| Err("its drawing stopped".into()))
    }
}

/// A picture's size for a window of `window` pixels: twice it, for print, unless that is longer
/// than [`LONGEST`] on a side.
pub fn picture_size(window: (f32, f32)) -> (u32, u32) {
    let (w, h) = (window.0.max(1.0), window.1.max(1.0));
    let scale = 2.0_f32.min(LONGEST / w.max(h));
    ((w * scale).round() as u32, (h * scale).round() as u32)
}

/// The first `NAME-1.png`, `NAME-2.png`… in `folder` not yet there, `NAME` what is shown without
/// its extensions or what follows a space (`1aon.cif.gz` → `1aon`, `benzene (built in)` →
/// `benzene`).
pub fn free_path(folder: &Path, shown: &str) -> PathBuf {
    let stem = shown.split(['.', ' ']).next().filter(|s| !s.is_empty());
    let stem = stem.unwrap_or("gizmol");
    (1..)
        .map(|k| folder.join(format!("{stem}-{k}.png")))
        .find(|path| !path.exists())
        .expect("a free name, short of every number")
}

#[cfg(test)]
mod tests {
    use super::*;
    use gizmol_core::style::Style;

    /// An oxygen far from the camera, seen from above and from below: the light goes with the
    /// camera, so it is as red from either. Needs a GPU, and passes without one, saying so.
    #[test]
    fn a_molecule_is_as_clear_from_below_as_from_above() {
        let oxygen = gizmol_core::formats::xyz::parse("1\n\nO 0 0 0\n").expect("one atom");
        let seen_from = |pitch: f32| {
            let source = Source::Memory("oxygen".into(), oxygen.clone());
            let adjust = |view: &mut View| {
                view.show(view::Look {
                    style: Some(Style::SpaceFilling),
                    colouring: Default::default(),
                });
                (view.orbit.pitch, view.orbit.distance) = (pitch, 60.0);
            };
            draw(source, adjust, (320, 240)).map(|picture| picture.get_pixel(160, 120).0)
        };
        let (above, below) = match (seen_from(1.0), seen_from(-1.0)) {
            (Ok(above), Ok(below)) => (above, below),
            (Err(e), _) | (_, Err(e)) => return eprintln!("skipped: {e}"),
        };
        assert!(above[0] > 2 * above[2], "an oxygen is red: {above:?}");
        for (a, b) in above.iter().zip(below) {
            assert!(a.abs_diff(b) < 12, "above {above:?}, below {below:?}");
        }
    }

    #[test]
    fn a_picture_is_twice_the_window_within_the_longest_side() {
        assert_eq!(picture_size((1280.0, 800.0)), (2560, 1600));
        assert_eq!(picture_size((5120.0, 2880.0)), (8192, 4608));
        assert_eq!(picture_size((0.0, 0.0)), (2, 2));
    }

    #[test]
    fn a_picture_takes_the_first_free_name() {
        let folder = std::env::temp_dir().join(format!("gizmol-names-{}", std::process::id()));
        std::fs::create_dir_all(&folder).expect("a temporary folder");
        assert_eq!(free_path(&folder, "1aon.cif.gz"), folder.join("1aon-1.png"));
        std::fs::write(folder.join("1aon-1.png"), "").expect("written");
        assert_eq!(free_path(&folder, "1aon.cif.gz"), folder.join("1aon-2.png"));
        assert_eq!(
            free_path(&folder, "benzene (built in)"),
            folder.join("benzene-1.png")
        );
        assert_eq!(free_path(&folder, ".hidden"), folder.join("gizmol-1.png"));
        std::fs::remove_dir_all(&folder).ok();
    }
}
