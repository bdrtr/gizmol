//! `--image`: the viewer's first frame drawn without a window, into a PNG file — for figures, and
//! for scripts that make many.
//!
//! The scene is the window's, made by the same [`view::setup`], on the machine's GPU; the text is
//! left out. A few frames are drawn first, for what the engine builds over frames (the meshes'
//! upload, the ambient occlusion and anti-aliasing that settle) to be done.

use std::path::Path;

use gizmo::simple::GpuFrames;

use crate::view::{self, View};

/// Frames drawn before the one written.
const SETTLE: u32 = 30;

/// Draws `source` as the viewer first shows it, or as `look` asks, `size` pixels, without text,
/// and writes it to `out` as PNG.
pub fn write(
    source: view::Source,
    look: view::Look,
    out: &Path,
    size: (u32, u32),
) -> Result<(), String> {
    let mut failed = None;
    let mut run = GpuFrames::new(size.0, size.1, |scene, _state| {
        let font = crate::load_font(scene.renderer);
        match view::setup(scene.world, font, source) {
            Ok(()) => {
                view::show_as(scene.world, look);
                if let Some(mut view) = scene.world.get_resource_mut::<View>() {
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
    for _ in 0..SETTLE {
        run.frame(1.0 / 60.0, view::update);
    }
    let picture = image::RgbaImage::from_raw(size.0, size.1, run.capture())
        .ok_or("the frame read back is not the size asked for")?;
    picture
        .save(out)
        .map_err(|e| format!("{}: {e}", out.display()))
}
