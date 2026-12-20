//! Pictures: a view drawn without a window into a PNG file — for figures, and for scripts that
//! make many.
//!
//! `--image` draws the viewer's first view ([`write()`]). P in a window draws what it shows now —
//! turned, zoomed, the frame, style and colouring as they are — at twice the window's size, on a
//! thread of its own so the window goes on ([`Picture`]), into the file's folder.
//!
//! Either can leave out what is behind the molecule: it is drawn on black and on white, and the
//! difference is how see-through each pixel is ([`cut_out`]).
//!
//! One with a size on paper ([`Paper`]) has the pixels that takes, and says so itself, so that a
//! program it is placed in has it as large.
//!
//! Either way the scene is the window's, made by the same [`view::setup`], on the machine's GPU;
//! the text and the picked atoms' marks are left out, unless a [`Sheet`] asks for the window's
//! interface too (`--interface`: the window as someone at it sees it, for a manual or to check). A few frames are drawn first, for what the
//! engine builds over frames (the meshes' upload, the ambient occlusion and anti-aliasing that
//! settle) to be done.

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Mutex, MutexGuard, PoisonError};

use gizmo::renderer::Renderer;
use gizmo::simple::{GpuFrames, SceneBuilder, SimpleSceneState};
use gizmol_core::paper::Paper;

use crate::background::{cut_out, Background};
use crate::host::Pending;
use crate::key;
use crate::models::Models;
use crate::page;
use crate::settings;
use crate::view::{self, View};

/// Frames drawn before the one written: whole rounds of the eight the anti-aliasing smooths edges
/// over, so that a picture on another background is of the same one of them.
const SETTLE: u32 = 32;

/// The longest side a picture is drawn at, pixels: past it, a large window's picture is drawn
/// smaller, the same shape.
const LONGEST: f32 = 8192.0;

/// A picture's size where none was asked for, pixels.
pub const USUAL_SIZE: (u32, u32) = (1600, 1000);

/// What a picture is drawn on.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sheet {
    /// Its width and height, pixels.
    pub size: (u32, u32),
    /// Its size in print, if it has one: of that many pixels.
    pub paper: Option<Paper>,
    /// Nothing behind the molecule, whatever the view's background.
    pub transparent: bool,
    /// With the window's text, menus and panels, as someone at it would see them.
    pub interface: bool,
    /// How large what is written in those is, per cent of what is usual.
    pub text: u32,
}

impl Sheet {
    /// A picture's, `size` pixels if that was asked for, and else as large as `paper` says.
    pub fn of(size: Option<(u32, u32)>, paper: Option<Paper>, transparent: bool) -> Sheet {
        let paper = paper.filter(|_| size.is_none());
        Sheet {
            size: size.or(paper.map(|p| p.pixels())).unwrap_or(USUAL_SIZE),
            paper,
            transparent,
            interface: false,
            text: settings::USUAL,
        }
    }

    /// A window's, with all that is in one, what is written in it `text` per cent of what is usual.
    pub fn of_window(size: Option<(u32, u32)>, text: Option<u32>) -> Sheet {
        Sheet {
            interface: true,
            text: text.unwrap_or(settings::USUAL),
            ..Sheet::of(size, None, false)
        }
    }
}

/// Draws `models` as `first` says, on `sheet`, and writes it to `out` as PNG.
#[cfg(not(target_arch = "wasm32"))]
pub fn write(models: Models, first: view::First, out: &Path, sheet: Sheet) -> Result<(), String> {
    let adjust = |view: &mut View| {
        let begun = view.begin(first);
        if !sheet.interface {
            fit(view, &sheet);
        }
        begun
    };
    let picture = pollster::block_on(draw(models, adjust, sheet))?;
    save(&picture, sheet.paper, out)
}

/// Has what is written in `view` as large on `sheet` as in a window, or as its size in print has it.
pub fn fit(view: &mut View, sheet: &Sheet) {
    view.letters = sheet.size.1 as f32 / page::USUAL;
    view.page.paper = sheet.paper;
}

/// What drew the last picture, for the next one, where [`keep`] asked for that.
static KEPT: Mutex<Option<Box<Renderer>>> = Mutex::new(None);
static IS_KEPT: AtomicBool = AtomicBool::new(false);

/// Has pictures and films drawn from now on by one renderer, one after another: readying another takes a
/// good part of a second, and on DirectX 12 most of a minute. For scripts and other programs, where no
/// window is open: it goes on holding the memory a picture takes.
pub fn keep() {
    IS_KEPT.store(true, Ordering::Relaxed);
}

/// What drew `run`, for the next picture, if it is to be kept.
pub fn done_with(run: GpuFrames) {
    if IS_KEPT.load(Ordering::Relaxed) {
        *kept() = Some(Box::new(run.into_renderer()));
    }
}

fn kept() -> MutexGuard<'static, Option<Box<Renderer>>> {
    KEPT.lock().unwrap_or_else(PoisonError::into_inner)
}

#[cfg(target_arch = "wasm32")]
thread_local! {
    /// The window's GPU, which a page's pictures are drawn on too: a page cannot wait for a GPU of its
    /// own, which the browser gives only once it has its turn.
    static WINDOWS: std::cell::RefCell<Option<(gizmo::wgpu::Device, gizmo::wgpu::Queue)>> =
        const { std::cell::RefCell::new(None) };
}

/// Has pictures drawn on the GPU `renderer` draws the window with, in a browser.
#[cfg(target_arch = "wasm32")]
pub fn share(renderer: &Renderer) {
    let gpu = (renderer.device.clone(), renderer.queue.clone());
    WINDOWS.with(|windows| *windows.borrow_mut() = Some(gpu));
}

/// A new renderer of `size` on the window's GPU, drawing every pixel: in a browser one starts with
/// a game's budget, which [`GpuFrames::on_renderer`] would make the picture's size.
#[cfg(target_arch = "wasm32")]
fn on_windows(size: (u32, u32)) -> Option<Renderer> {
    let (device, queue) = WINDOWS.with(|windows| windows.borrow().clone())?;
    let mut renderer = Renderer::new_headless_with_device(device, queue, size.0, size.1, None);
    renderer.set_render_budget(None);
    Some(renderer)
}

/// Readies what draws `models` on sheets like `sheet`, once `adjust` has set their view up.
pub fn stage(
    models: Models,
    adjust: impl FnOnce(&mut View) -> Result<(), String>,
    sheet: Sheet,
) -> Result<GpuFrames, String> {
    let size = sheet.size;
    let mut failed = None;
    // By the processor where there is no graphics card: slower, on a server or a cluster's node.
    let before = kept().take();
    let is_new = before.is_none();
    let setup = |scene: &mut SceneBuilder, _: &mut SimpleSceneState| {
        let font = crate::prepare(scene.renderer);
        if let Some(misgiving) = crate::misgiving(scene.renderer).filter(|_| is_new) {
            eprintln!("gizmol: {misgiving}");
        }
        settings::set(scene.world, sheet.text);
        view::setup_on(scene.world, font, models);
        if let Some(mut view) = scene.world.get_resource_mut::<View>() {
            failed = adjust(&mut view).err();
            view.text = sheet.interface;
            // Drawn on black and on white, it has to be written in the same ink on both: the one
            // for paper.
            view.inked_for = sheet.transparent.then_some(Background::White);
        }
        // Before the first frame: what was drawn before would stay in the smoothed edges.
        view::make_ready(scene.world);
        key::setup(scene.world, font);
        if sheet.interface {
            crate::square::ready(scene.world, scene.renderer);
            view::setup_panels(scene.world, font);
        }
    };
    #[cfg(target_arch = "wasm32")]
    let before = before.or_else(|| on_windows(size).map(Box::new));
    let run = match before {
        Some(renderer) => Ok(GpuFrames::on_renderer(*renderer, size.0, size.1, setup)),
        None => GpuFrames::on_any_adapter(size.0, size.1, setup),
    };
    let run = run.map_err(|_| {
        "cannot draw without a window: there is no Vulkan, Metal or DirectX 12 driver here (on \
         Linux, Mesa's draws without a graphics card: mesa-vulkan-drivers)"
    })?;
    if let Some(e) = failed {
        return Err(e);
    }
    let run = run.with_settings(crate::finish::set);
    Ok(run.add_plugin(gizmo::ui::UiPlugin))
}

/// Draws `models` on `sheet`, once `adjust` has set their view up. Its pixels are awaited (a
/// browser's GPU gives them only then); a computer's are there at once.
async fn draw(
    models: Models,
    adjust: impl FnOnce(&mut View) -> Result<(), String>,
    sheet: Sheet,
) -> Result<image::RgbaImage, String> {
    let mut run = stage(models, adjust, sheet)?;
    // (in a browser, what is made beside the page)
    view::ready(&mut run.world).await;
    let size = sheet.size;
    if sheet.interface {
        // The plots of a run are drawn once it is measured.
        run.frame(1.0 / 60.0, view::update);
        let is_measuring = |world: &gizmo::prelude::World| {
            crate::plots::is_measuring(world)
                || crate::clusters::is_measuring(world)
                || crate::folds::is_measuring(world)
                || crate::motions::is_measuring(world)
                || crate::interfaces::is_measuring(world)
        };
        while is_measuring(&run.world) {
            crate::host::pause(std::time::Duration::from_millis(5)).await;
            run.frame(1.0 / 60.0, view::update);
        }
    }
    let drawn_on = async |run: &mut GpuFrames, background: Option<Background>| {
        if let Some((background, mut view)) = background.zip(run.world.get_resource_mut::<View>()) {
            view.background = background;
        }
        for _ in 0..SETTLE {
            run.frame(1.0 / 60.0, view::update);
        }
        image::RgbaImage::from_raw(size.0, size.1, run.read_back().await)
            .ok_or_else(|| "the frame read back is not the size asked for".to_string())
    };
    let picture = if sheet.transparent {
        let black = drawn_on(&mut run, Some(Background::Black)).await?;
        let white = drawn_on(&mut run, Some(Background::White)).await?;
        cut_out(&black, &white)
    } else {
        drawn_on(&mut run, None).await?
    };
    done_with(run);
    Ok(picture)
}

/// Writes `picture` to `out` as PNG, with how large it is on `paper`.
fn save(picture: &image::RgbaImage, paper: Option<Paper>, out: &Path) -> Result<(), String> {
    let mut file = Vec::new();
    let mut write = || -> Result<(), png::EncodingError> {
        let mut encoder = png::Encoder::new(&mut file, picture.width(), picture.height());
        encoder.set_color(png::ColorType::Rgba);
        encoder.set_depth(png::BitDepth::Eight);
        let density = paper.map(|paper| paper.pixels_a_metre());
        encoder.set_pixel_dims(density.map(|density| png::PixelDimensions {
            xppu: density,
            yppu: density,
            unit: png::Unit::Meter,
        }));
        let mut writer = encoder.write_header()?;
        writer.write_image_data(picture.as_raw())?;
        writer.finish()
    };
    write().map_err(|e| format!("{}: {e}", out.display()))?;
    crate::host::write(out, &file)
}

/// A picture of a window's view, being drawn on a thread of its own.
pub struct Picture {
    drawing: Pending<Result<PathBuf, String>>,
}

impl Picture {
    /// Starts drawing `view` as it is shown now, on `sheet`, into `out`; what is written on it `scale`
    /// times as large.
    pub fn start(view: &mut View, out: PathBuf, sheet: Sheet, scale: f32) -> Picture {
        let (source, mut pose) = view.snapshot();
        pose.page.paper = sheet.paper;
        let maps = view.maps().still();
        let shares = view.shares();
        let drawing = Pending::awaiting(move || async move {
            let adjust = |view: &mut View| {
                view.take_maps(maps);
                view.take_shares(shares);
                view.set_pose(pose);
                view.letters = scale;
                Ok(())
            };
            let picture = draw(Models::read([source])?, adjust, sheet).await?;
            save(&picture, sheet.paper, &out).map(|()| out)
        });
        Picture { drawing }
    }

    /// Whether the drawing is done, written or not.
    pub fn is_done(&self) -> bool {
        self.drawing.is_done()
    }

    /// The file written, or why none was; waits for the drawing to be done.
    pub fn finish(self) -> Result<PathBuf, String> {
        self.drawing
            .finish()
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

/// The first `NAME-1.png`, `NAME-2.png`… in `folder` not yet there, or of another `kind` of file;
/// `NAME` what is shown without its extensions or what follows a space (`1aon.cif.gz` → `1aon`,
/// `benzene (built in)` → `benzene`).
pub fn free_path(folder: &Path, shown: &str, kind: &str) -> PathBuf {
    let stem = shown.split(['.', ' ']).next().filter(|s| !s.is_empty());
    let stem = stem.unwrap_or("gizmol");
    (1..)
        .map(|k| folder.join(format!("{stem}-{k}.{kind}")))
        .find(|path| !crate::host::is_there(path))
        .expect("a free name, short of every number")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::controls::Action;
    use crate::finish::Light;
    use crate::models::Source;
    use gizmo::core::profiler::FrameProfiler;
    use gizmo::core::World;
    use gizmol_core::colour::Colouring;
    use gizmol_core::notes::{Measured, Naming};
    use gizmol_core::scene::{Part, Role};
    use gizmol_core::select::Selection;
    use gizmol_core::style::Style;
    use std::time::{Duration, Instant};

    fn small(transparent: bool) -> Sheet {
        Sheet {
            size: (320, 240),
            paper: None,
            transparent,
            interface: false,
            text: settings::USUAL,
        }
    }

    /// [`draw`], but where Windows would draw without a graphics driver: wrong ([`crate::misgiving`]),
    /// and twice at once not at all.
    fn draw_rightly(
        source: Source,
        adjust: impl FnOnce(&mut View) -> Result<(), String>,
        sheet: Sheet,
    ) -> Result<image::RgbaImage, String> {
        if cfg!(windows) && crate::selftest::draws_by_processor() {
            return Err("there is no graphics driver here".into());
        }
        pollster::block_on(draw(Models::read([source])?, adjust, sheet))
    }

    /// An oxygen far from the camera, seen from above and from below: the light goes with the
    /// camera, so it is as red from either. Needs a GPU, and passes without one, saying so.
    #[test]
    fn a_molecule_is_as_clear_from_below_as_from_above() {
        let oxygen = gizmol_core::formats::xyz::parse("1\n\nO 0 0 0\n").expect("one atom");
        let seen_from = |pitch: f32| {
            let source = Source::Memory("oxygen".into(), Box::new(oxygen.clone()));
            let adjust = |view: &mut View| {
                view.show(view::Look {
                    style: Some(Style::SpaceFilling),
                    ..Default::default()
                })?;
                (view.eye.orbit.pitch, view.eye.orbit.distance) = (pitch, 60.0);
                Ok(())
            };
            let picture = draw_rightly(source, adjust, small(false));
            picture.map(|picture| picture.get_pixel(160, 120).0)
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

    /// An oxygen on white, on black and cut out. Needs a GPU, and passes without one, saying so.
    #[test]
    fn a_background_is_the_colour_it_says_and_a_cut_out_has_none() {
        let oxygen = gizmol_core::formats::xyz::parse("1\n\nO 0 0 0\n").expect("one atom");
        let drawn = |background, transparent| {
            let source = Source::Memory("oxygen".into(), Box::new(oxygen.clone()));
            let look = view::Look {
                style: Some(Style::SpaceFilling),
                background: Some(background),
                ..Default::default()
            };
            draw_rightly(source, |view| view.show(look), small(transparent))
        };
        let pictures = [
            drawn(Background::White, false),
            drawn(Background::Black, false),
            drawn(Background::Grey, true),
        ];
        let [white, black, cut] = match pictures {
            [Ok(white), Ok(black), Ok(cut)] => [white, black, cut],
            [Err(e), ..] | [_, Err(e), _] | [_, _, Err(e)] => return eprintln!("skipped: {e}"),
        };
        // Every corner, and the atom in the middle, its own red on each.
        for (x, y) in [(0, 0), (319, 0), (0, 239), (319, 239), (160, 2)] {
            assert_eq!(white.get_pixel(x, y).0, [255; 4], "white at {x}, {y}");
            assert_eq!(black.get_pixel(x, y).0, [0, 0, 0, 255], "black at {x}, {y}");
            assert_eq!(cut.get_pixel(x, y).0, [0; 4], "cut out at {x}, {y}");
        }
        let middle = [&white, &black, &cut].map(|p| p.get_pixel(160, 120).0);
        for [r, g, b, a] in middle {
            assert!(r > 200 && g < 100 && b < 100 && a == 255, "{middle:?}");
        }
        // Between the two, an edge: partly there.
        let edges = cut.pixels().filter(|p| (30..225).contains(&p.0[3])).count();
        assert!(edges > 50, "{edges} pixels of edge");
    }

    /// An oxygen before a carbon to its left, without light: each in its colour from edge to edge. With
    /// lines, black beside them and nothing else another; faded, the far one partly gone. Needs a GPU,
    /// and passes without one, saying so.
    #[test]
    fn a_flat_light_shows_the_colours_lines_run_round_and_what_is_far_fades() {
        let two = "2\n\nO 3 0 6\nC -3 0 -6\n";
        let two = gizmol_core::formats::xyz::parse(two).expect("two atoms");
        let drawn = |outlined, faded, transparent| {
            let source = Source::Memory("two".into(), Box::new(two.clone()));
            let look = view::Look {
                style: Some(Style::SpaceFilling),
                background: Some(Background::White),
                light: Some(Light::Flat),
                outlined,
                faded,
                ..Default::default()
            };
            let from_the_front = |view: &mut View| {
                view.show(look)?;
                (
                    view.eye.orbit.yaw,
                    view.eye.orbit.pitch,
                    view.eye.orbit.distance,
                ) = (0.0, 0.0, 40.0);
                Ok(())
            };
            // So large that a line is more than two pixels wide: a thinner one is as dark as the
            // smoothing leaves it where it happens to lie.
            let sheet = Sheet {
                size: (1600, 1200),
                ..small(transparent)
            };
            draw_rightly(source, from_the_front, sheet)
        };
        let pictures = [
            drawn(false, false, false),
            drawn(true, false, false),
            drawn(false, true, true),
        ];
        let [plain, lined, faded] = match pictures {
            [Ok(plain), Ok(lined), Ok(faded)] => [plain, lined, faded],
            [Err(e), ..] | [_, Err(e), _] | [_, _, Err(e)] => return eprintln!("skipped: {e}"),
        };
        let colours = ["O", "C"].map(|symbol| {
            let element = gizmol_core::Element::parse(symbol).expect("an element");
            element.color().map(|c| (c * 255.0).round() as u8)
        });
        // Each atom's pixels, along the row through both.
        let of = |picture: &image::RgbaImage, colour: [u8; 3]| {
            let near = |x: &u32| {
                let seen = picture.get_pixel(*x, 600).0;
                // (a step of what the engine keeps of a colour, where it is dark)
                (0..3).all(|k| seen[k].abs_diff(colour[k]) <= 8)
            };
            (0..1600).filter(near).collect::<Vec<u32>>()
        };
        for colour in colours {
            let (bare, inked) = (of(&plain, colour), of(&lined, colour));
            assert!(bare.len() > 60, "{colour:?}: {bare:?}");
            // (what the smoothing of its edge mixes in is another line's)
            assert!(inked.len() + 2 >= bare.len(), "{inked:?} of {bare:?}");
            let (left, right) = (bare[0], bare[bare.len() - 1]);
            for beside in [left - 8..left + 1, right..right + 9] {
                let darkest = |picture: &image::RgbaImage| {
                    let at = beside.clone().map(|x| picture.get_pixel(x, 600).0);
                    at.map(|p| f32::from(p[0])).fold(255.0, f32::min)
                };
                let (without, with) = (darkest(&plain), darkest(&lined));
                assert!(with < 0.7 * without, "{with} of {without}");
            }
        }
        let opacity = [colours[0], colours[1]].map(|colour| {
            let at = of(&plain, colour);
            faded.get_pixel(at[at.len() / 2], 600).0[3]
        });
        assert!(
            opacity[0] > 235 && (60..180).contains(&opacity[1]),
            "{opacity:?}"
        );
    }

    /// A picture of a size in print, with its key and nothing behind it: the key's swatches are the
    /// colours, its letters dark, and the file says how large it is. Needs a GPU, and passes without
    /// one, saying so.
    #[test]
    fn a_picture_has_its_size_in_print_and_its_key() {
        let paper = Paper::read("60x40mm").expect("a size");
        let oxygen = gizmol_core::formats::xyz::parse("1\n\nO 0 0 0\n").expect("one atom");
        let source = Source::Memory("oxygen".into(), Box::new(oxygen));
        let look = view::Look {
            style: Some(Style::SpaceFilling),
            paper: Some(paper),
            keyed: true,
            ..Default::default()
        };
        let sheet = Sheet::of(None, Some(paper), true);
        let picture = match draw_rightly(source, |view| view.show(look), sheet) {
            Ok(picture) => picture,
            Err(e) => return eprintln!("skipped: {e}"),
        };
        assert_eq!(picture.dimensions(), (709, 472));
        // The lower left corner, as wide as the key's margin and its one line are.
        let corner = || {
            let pixels = picture.enumerate_pixels();
            pixels.filter(|(x, y, _)| *x < 110 && *y > 400)
        };
        let count = |of: &dyn Fn([u8; 4]) -> bool| corner().filter(|(_, _, p)| of(p.0)).count();
        let red = count(&|p| p[0] > 250 && p[1] < 20 && p[2] < 20 && p[3] == 255);
        let dark = count(&|p| p[..3].iter().all(|&c| c < 60) && p[3] > 200);
        let clear = count(&|p| p[3] == 0);
        // (a swatch of 0.75 of letters 29 pixels high)
        assert!((380..560).contains(&red), "{red}");
        assert!(dark > 40, "{dark}");
        assert!(clear > 4500, "{clear}");

        let out = std::env::temp_dir().join(format!("gizmol-paper-{}.png", std::process::id()));
        save(&picture, sheet.paper, &out).expect("written");
        let file = std::io::BufReader::new(std::fs::File::open(&out).expect("it is there"));
        let reader = png::Decoder::new(file).read_info().expect("a PNG");
        let dims = reader.info().pixel_dims.expect("its size in print");
        assert_eq!((dims.xppu, dims.yppu), (11811, 11811));
        assert!(matches!(dims.unit, png::Unit::Meter));
        let read = image::open(&out).expect("it reads").to_rgba8();
        assert!(read == picture, "what is written is what was drawn");
        std::fs::remove_file(&out).ok();
    }

    /// A session's picture is the one its view would have drawn, to the last pixel. Needs a GPU, and
    /// passes without one, saying so.
    #[test]
    fn a_session_is_drawn_as_it_was() {
        let folder = std::env::temp_dir().join(format!("gizmol-drawn-{}", std::process::id()));
        std::fs::create_dir_all(&folder).expect("a temporary folder");
        let (file, path) = (folder.join("1crn.pdb"), folder.join("a.gizmol"));
        let crambin = include_str!("../../core/tests/data/1crn.pdb");
        std::fs::write(&file, crambin).expect("written");
        let residues = Selection::parse("3-10").expect("residues");
        let look = view::Look {
            parts: vec![
                Part::read("3-10 as licorice", Colouring::Chain).expect("a part"),
                Part::read("20-30 as see-through surface", Colouring::Chain).expect("a part"),
                Part::new(residues, Role::Named(Naming::Residues), 0),
            ],
            measures: vec![Measured::read("#1 to #300").expect("two atoms")],
            background: Some(Background::White),
            ..Default::default()
        };
        let first = |view: &mut View| {
            view.show(look)?;
            (view.eye.orbit.yaw, view.eye.orbit.pitch) = (0.7, -0.4);
            view.eye.orbit.distance *= 0.83;
            view.session().save(&path)
        };
        let first = draw_rightly(Source::File(file.into()), first, small(false));
        let again = |view: &mut View| view.open(std::slice::from_ref(&path), false);
        let other = gizmol_core::samples::benzene();
        let other = Source::Memory("benzene".into(), Box::new(other));
        let again = draw_rightly(other, again, small(false));
        std::fs::remove_dir_all(&folder).ok();
        match (first, again) {
            (Ok(first), Ok(again)) => assert!(first == again, "another picture"),
            (Err(e), _) | (_, Err(e)) => {
                assert!(e.contains("driver"), "{e}");
                eprintln!("skipped: {e}");
            }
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
        assert_eq!(
            free_path(&folder, "1aon.cif.gz", "png"),
            folder.join("1aon-1.png")
        );
        std::fs::write(folder.join("1aon-1.png"), "").expect("written");
        assert_eq!(
            free_path(&folder, "1aon.cif.gz", "png"),
            folder.join("1aon-2.png")
        );
        assert_eq!(
            free_path(&folder, "benzene (built in)", "mp4"),
            folder.join("benzene-1.mp4")
        );
        assert_eq!(
            free_path(&folder, ".hidden", "png"),
            folder.join("gizmol-1.png")
        );
        std::fs::remove_dir_all(&folder).ok();
    }

    /// How long a frame of something turned takes, in each style or those named, and each of the graphics
    /// card's passes in it. Run by hand, on a machine that does nothing else: `GIZMOL_TURNED=3j3q.cif
    /// GIZMOL_STYLES=cartoon,surface cargo test --release how_fast_it -- --ignored --nocapture`.
    #[test]
    #[ignore = "a measurement, of a file named in GIZMOL_TURNED"]
    fn how_fast_it_turns() {
        const FRAMES: u32 = 60;
        let named = PathBuf::from(std::env::var("GIZMOL_TURNED").expect("GIZMOL_TURNED: a file"));
        let styles = std::env::var("GIZMOL_STYLES").unwrap_or_default();
        let is_asked = |style: &Style| {
            styles.is_empty()
                || styles
                    .split(',')
                    .any(|name| Style::named(name) == Some(*style))
        };
        let begun = Instant::now();
        let models = Models::read([Source::File(named.into())]).expect("it is read");
        let mut run = GpuFrames::on_any_adapter(1920, 1080, |scene, _state| {
            let font = crate::prepare(scene.renderer);
            view::setup_on(scene.world, font, models);
            view::make_ready(scene.world);
            view::setup_panels(scene.world, font);
        })
        .expect("there is a graphics driver")
        .add_plugin(gizmo::ui::UiPlugin);
        run.frame(1.0 / 60.0, view::update);
        let _ = run.capture();
        println!("opened in {:.1?}", begun.elapsed());
        // Each style seen from where the first is, and turned as far: what a frame takes depends on
        // the side the structure is seen from, so a style run alone is timed as it is among the rest.
        let opened = run.world.get_resource::<View>().expect("the view").pose();
        for style in Style::ALL.into_iter().filter(is_asked) {
            let begun = Instant::now();
            let mut view = run.world.get_resource_mut::<View>().expect("the view");
            let mut pose = view.pose();
            (pose.orbit, pose.centre) = (opened.orbit, opened.centre);
            pose.scene = gizmol_core::scene::Scene::of_all(style, Colouring::Standard);
            view.set_pose(pose);
            drop(view);
            view::make_ready(&mut run.world);
            run.frame(1.0 / 60.0, view::update);
            let _ = run.capture();
            let took = begun.elapsed();
            // (the first ones lay the panels out, and make what is seen from near finer)
            for _ in 0..20 {
                run.frame(1.0 / 60.0, view::update);
            }
            // (and where the graphics card's time goes, pass by pass)
            run.world.insert_resource(FrameProfiler::new());
            let mut sums = [Duration::ZERO; 4];
            let whole = Instant::now();
            for _ in 0..FRAMES {
                let mut view = run.world.get_resource_mut::<View>().expect("the view");
                view.eye.orbit.turn(0.02, 0.0);
                drop(view);
                let t = run.frame(1.0 / 60.0, view::update);
                if let Some(mut profiler) = run.world.get_resource_mut::<FrameProfiler>() {
                    profiler.end_frame();
                }
                let parts = [t.game, t.prepare, t.record, t.gpu];
                (sums.iter_mut().zip(parts)).for_each(|(sum, took)| *sum += took);
            }
            let whole = whole.elapsed().as_secs_f64() * 1000.0 / f64::from(FRAMES);
            let [ours, prepared, recorded, gpu] =
                sums.map(|took| took.as_secs_f64() * 1000.0 / f64::from(FRAMES));
            println!(
                "{}: {ours:.1} and the engine's {prepared:.1} + {recorded:.1} ms, drawn in {gpu:.1}; \
                 {whole:.1} one after another; first in {took:.1?}",
                style.name()
            );
            println!("  {}", passes(&run.world, FRAMES));
        }
    }

    /// How long the graphics card's passes took a frame over the last `frames`, as the engine marks them
    /// (`gpu.prepass`, `gpu.gbuffer`, …): those of more than a twentieth of a millisecond.
    fn passes(world: &World, frames: u32) -> String {
        let Some(profiler) = world.get_resource::<FrameProfiler>() else {
            return String::new();
        };
        let mut names: Vec<&'static str> = (profiler.history().iter())
            .flat_map(|frame| frame.scopes.iter().map(|scope| scope.name))
            .filter(|name| name.starts_with("gpu."))
            .collect();
        names.sort_unstable();
        names.dedup();
        let took = |name: &'static str| (name, profiler.avg_scope_ms(name, frames as usize));
        let passes = names.into_iter().map(took).filter(|(_, ms)| *ms > 0.05);
        let passes: Vec<String> = passes.map(|(name, ms)| format!("{name} {ms:.1}")).collect();
        passes.join(", ")
    }

    /// How long a frame of a run takes to read, work out and draw, in each style. Run by hand:
    /// `GIZMOL_RUN="md.gro md.xtc" cargo test --release how_fast -- --ignored --nocapture`.
    #[test]
    #[ignore = "a measurement, of files named in GIZMOL_RUN"]
    fn how_fast_a_run_plays() {
        let named = std::env::var("GIZMOL_RUN").expect("GIZMOL_RUN names the files");
        let paths: Vec<PathBuf> = named.split(' ').map(PathBuf::from).collect();
        let files = crate::models::Files::among(&paths).expect("a structure before its run");
        let begun = Instant::now();
        let models = Models::read(files.into_iter().map(Source::File)).expect("they are read");
        println!("read in {:.2?}", begun.elapsed());
        let begun = Instant::now();
        let mut run = GpuFrames::on_any_adapter(1280, 800, |scene, _state| {
            let font = crate::prepare(scene.renderer);
            view::setup_on(scene.world, font, models);
            view::make_ready(scene.world);
            view::setup_panels(scene.world, font);
        })
        .expect("there is a graphics driver")
        .add_plugin(gizmo::ui::UiPlugin);
        run.frame(1.0 / 60.0, view::update);
        let _ = run.capture();
        println!("first drawn in {:.2?}", begun.elapsed());
        let styles = Style::ALL.into_iter().filter(|s| !s.has_surface());
        let styles = styles.map(|style| (style, false));
        for (style, plotted) in styles.chain([(Style::Cartoon, true)]) {
            let mut view = run.world.get_resource_mut::<View>().expect("the view");
            view.plotted = plotted.then(|| (Selection::all(), 0));
            let mut pose = view.pose();
            pose.scene = gizmol_core::scene::Scene::of_all(style, Colouring::Standard);
            pose.frame = 0;
            view.set_pose(pose);
            drop(view);
            run.frame(1.0 / 60.0, view::update);
            let _ = run.capture();
            // What the processor does of a frame and what the graphics card does, in milliseconds:
            // here in turn, in a window at once.
            let timed = |run: &mut GpuFrames, playing: bool| {
                const FRAMES: u32 = 90;
                let mut view = run.world.get_resource_mut::<View>().expect("the view");
                view.playback.set_playing(playing);
                drop(view);
                // (as long as a frame of the run is shown, so that each is another)
                let frames = (0..FRAMES).map(|_| run.frame(1.0 / 30.0, view::update));
                let (cpu, gpu) = frames.fold((Duration::ZERO, Duration::ZERO), |(cpu, gpu), t| {
                    (cpu + t.game + t.prepare + t.record, gpu + t.gpu)
                });
                [cpu, gpu].map(|took| took.as_secs_f64() * 1000.0 / f64::from(FRAMES))
            };
            let name = match plotted {
                false => style.name(),
                true => "cartoon with the plots",
            };
            if plotted {
                let [cpu, gpu] = timed(&mut run, true);
                println!("cartoon while it is measured, played: {cpu:.1} + {gpu:.1} ms");
                let begun = Instant::now();
                while crate::plots::is_measuring(&run.world) {
                    std::thread::sleep(Duration::from_millis(5));
                    run.frame(1.0 / 60.0, view::update);
                }
                println!("and measured {:.1?} later", begun.elapsed());
            }
            for (said, playing, light) in [
                ("standing still", false, Light::Standard),
                ("played in soft light", true, Light::Soft),
                ("played", true, Light::Standard),
            ] {
                let mut view = run.world.get_resource_mut::<View>().expect("the view");
                view.finish.light = light;
                drop(view);
                let [cpu, gpu] = timed(&mut run, playing);
                println!("{name}, {said}: {cpu:.1} + {gpu:.1} ms");
            }
            if !plotted {
                continue;
            }
            // As a cartoon still, over more and more frames, and at 30 and at 1000 of them a second.
            let act = |run: &mut GpuFrames, action: Action| {
                let mut view = run.world.get_resource_mut::<View>().expect("the view");
                view.act(action);
            };
            act(&mut run, Action::Plots);
            for fast in [false, true] {
                for _ in 0..6 {
                    let begun = Instant::now();
                    let next = if fast {
                        Action::LessSmooth
                    } else {
                        Action::Smoother
                    };
                    act(&mut run, next);
                    run.frame(1.0 / 60.0, view::update);
                    let took = begun.elapsed();
                    let view = run.world.get_resource::<View>().expect("the view");
                    let (over, pace) = (2 * view.models().beside() + 1, view.playback.pace.speed());
                    drop(view);
                    let [cpu, gpu] = timed(&mut run, true);
                    println!(
                        "over {over} frames at {pace} a second: {cpu:.1} + {gpu:.1} ms, begun in {took:.0?}"
                    );
                }
                (0..5).for_each(|_| act(&mut run, Action::Faster));
            }
        }
    }
}
