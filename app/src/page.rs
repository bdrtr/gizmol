//! The picture's page: its size on paper, and the key to its colours beside it. With a size given,
//! the window shows where the picture's edges will be ([`Room`]), and what is written and the lines
//! round things are as large in it as they will be in print.

use gizmo::prelude::*;
use gizmo::ui::Style as Layout;
use gizmol_core::paper::Paper;

use crate::background::Background;
use crate::menu;
use crate::notes::LETTERS;
use crate::orbit::Place;
use crate::widgets::{self, placed, plain};

/// A window's usual height, pixels. With no size on paper, a picture's lines and what is written on
/// it are as large as they would be if this were drawn as large as that.
pub const USUAL: f32 = 800.0;

/// How thick a line is in a window of that height, pixels.
const LINE: f32 = 1.5;

/// What is written on paper, and a line there: points. Journals ask for letters of 5 to 8, and for
/// lines of a quarter to one.
const POINTS: f64 = 7.0;
const LINE_POINTS: f64 = 0.5;

/// The most of the window's height that panels are taken to cover: in a low window the molecule is
/// partly behind them, and not too small to be seen.
const MOST_COVERED: f32 = 0.6;

/// The least a key leaves of the drawing's size.
const LEAST: f32 = 0.4;

/// How far the picture's edges are from the window's and the panels', pixels.
const MARGIN: f32 = 10.0;

/// What a picture is on.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Page {
    /// Its size in print; none, for the window's shape and twice its pixels.
    pub paper: Option<Paper>,
    /// Whether the key to its colours is beside it.
    pub keyed: bool,
}

/// Where in the window the picture is: all that no panel covers, or a frame of the paper's shape in
/// that. And where in it the drawing is, clear of the key.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Room {
    /// Its lower left corner from the window's, pixels.
    pub corner: [f32; 2],
    /// Its width and height, pixels.
    pub size: [f32; 2],
    /// The window's height.
    high: f32,
    /// Where the drawing is.
    pub place: Place,
    /// How many times as large what is written is as in a window with no size on paper.
    pub scale: f32,
    /// How thick the lines round things are, pixels.
    pub line: f32,
}

impl Room {
    /// Where it is in a `window` of this width and height, whose foot panels cover as high as
    /// `under`, and whose top is the `menu`'s, if there is one. With no `paper`, what is written is
    /// `scale` times as large as in a window. The `key` is so wide and high, in its letters.
    pub fn of(
        window: [f32; 2],
        under: f32,
        menu: Option<f32>,
        paper: Option<Paper>,
        scale: f32,
        key: [f32; 2],
    ) -> Room {
        let [wide, high] = window.map(|side| side.max(1.0));
        let foot = under.min(MOST_COVERED * high);
        let Some(paper) = paper else {
            let free = (high - foot - menu.unwrap_or(0.0)).max(high * (1.0 - MOST_COVERED) / 2.0);
            let (corner, size) = ([0.0, foot], [wide, free]);
            return Room {
                corner,
                size,
                high,
                place: place([wide, high], corner, size, key.map(|k| k * scale * LETTERS)),
                scale,
                line: LINE * high / USUAL,
            };
        };
        // (none in a picture, which is the paper)
        let (margin, top) = menu.map_or((0.0, 0.0), |menu| (MARGIN, menu + MARGIN));
        let foot = foot + margin;
        let shape = paper.shape() as f32;
        let tall = (high - foot - top)
            .min((wide - 2.0 * margin) / shape)
            .max(1.0);
        let size = [tall * shape, tall];
        let pixels = |points: f64| paper.share(points) as f32 * tall;
        let letters = pixels(POINTS);
        let corner = [
            (wide - size[0]) / 2.0,
            foot + (high - foot - top - tall).max(0.0) / 2.0,
        ];
        Room {
            corner,
            size,
            high,
            place: place([wide, high], corner, size, key.map(|k| k * letters)),
            scale: letters / LETTERS,
            line: pixels(LINE_POINTS),
        }
    }
}

/// Where the drawing is in a picture of this `size` from this `corner` of the `window`: a circle, as
/// large as fits in it clear of the `key` in its lower left corner, and as near its middle.
fn place(window: [f32; 2], corner: [f32; 2], size: [f32; 2], key: [f32; 2]) -> Place {
    let [wide, tall] = size;
    let whole = wide.min(tall) / 2.0;
    // What the key leaves beside it, and how far the circle's middle is over it.
    let beside = (wide - key[0]).max(1.0);
    let over = (tall / 2.0 - key[1]).max(0.0);
    let radius = match key[0] > 0.0 && whole > over {
        false => whole,
        // As far right as it goes, it meets the key's corner.
        true if beside > over => (beside * beside + over * over) / (2.0 * beside),
        true => over,
    };
    let radius = radius.clamp(LEAST * whole, whole);
    let clear = match key[0] > 0.0 && radius > over {
        true => key[0] + (radius * radius - over * over).sqrt(),
        false => 0.0,
    };
    let middle = [(wide / 2.0).max(clear).min(wide - radius), tall / 2.0];
    Place {
        at: [0, 1].map(|k| (corner[k] + middle[k] - window[k] / 2.0) / window[1]),
        tall: 2.0 * radius / window[1],
    }
}

/// The picture's edges in a window: a line along each.
struct Edges([Entity; 4]);

/// Makes the edges, not shown.
pub fn setup(world: &mut World) {
    let edges = [(); 4].map(|()| {
        let node = world.spawn_bundle(plain(placed(0.0, 0.0, 1.0, 1.0), [0.0; 4]));
        widgets::display(world, node, false);
        node
    });
    world.insert_resource(Edges(edges));
}

/// One frame: the edges round `room`, if the picture has a size on paper, seen on `background`.
pub fn update(world: &mut World, room: &Room, page: &Page, background: Background) {
    let Some(Edges(edges)) = world.get_resource::<Edges>().map(|e| Edges(e.0)) else {
        return;
    };
    let [left, below] = room.corner;
    let [wide, tall] = room.size;
    let top = room.high - below - tall;
    let lines = [
        [left - 1.0, top - 1.0, wide + 2.0, 1.0],
        [left - 1.0, top + tall, wide + 2.0, 1.0],
        [left - 1.0, top, 1.0, tall],
        [left + wide, top, 1.0, tall],
    ];
    let ink = background.ink();
    for (node, [x, y, w, h]) in edges.into_iter().zip(lines) {
        widgets::display(world, node, page.paper.is_some());
        widgets::fill(world, node, [ink.x, ink.y, ink.z, 0.55]);
        let wanted = placed(x, y, w, h);
        let mut layouts = world.query_mut::<&mut Layout>();
        if let Some(mut layout) = layouts.get_mut(node) {
            if (layout.inset, layout.width, layout.height)
                != (wanted.inset, wanted.width, wanted.height)
            {
                (layout.inset, layout.width, layout.height) =
                    (wanted.inset, wanted.width, wanted.height);
            }
        }
    }
}

/// The menus' height, where the window has them: not in a picture.
pub fn menu_height(world: &World) -> Option<f32> {
    menu::is_there(world).then(|| menu::height(world))
}

#[cfg(test)]
mod tests {
    use super::*;

    const NO_KEY: [f32; 2] = [0.0; 2];

    const COLUMN: Paper = Paper {
        size: [85.0, 60.0],
        dpi: 300.0,
    };

    #[test]
    fn the_frame_has_the_papers_shape_and_fits_between_the_menus_and_the_panels() {
        for window in [[1280.0, 800.0], [700.0, 900.0], [2560.0, 1400.0]] {
            for paper in [
                COLUMN,
                Paper {
                    size: [180.0, 50.0],
                    ..COLUMN
                },
                Paper {
                    size: [40.0, 120.0],
                    ..COLUMN
                },
            ] {
                for under in [0.0, 200.0] {
                    let room = Room::of(window, under, Some(30.0), Some(paper), 1.0, NO_KEY);
                    let ([x, y], [w, h]) = (room.corner, room.size);
                    assert!((w / h - paper.shape() as f32).abs() < 1e-3, "{room:?}");
                    assert!(x >= MARGIN - 0.01 && x + w <= window[0] - MARGIN + 0.01);
                    assert!(y >= under + MARGIN - 0.01, "{room:?}");
                    assert!(y + h <= window[1] - 30.0 - MARGIN + 0.01, "{room:?}");
                    // In its middle, and as large as that lets it be.
                    assert!((x + w / 2.0 - window[0] / 2.0).abs() < 0.01);
                    let free = [
                        window[0] - 2.0 * MARGIN,
                        window[1] - under - 30.0 - 2.0 * MARGIN,
                    ];
                    assert!((w - free[0]).abs().min((h - free[1]).abs()) < 0.01);
                    // The drawing is in the middle of it, as large as it lets that be.
                    let Place { at, tall } = room.place;
                    assert!((at[0] * window[1] + window[0] / 2.0 - x - w / 2.0).abs() < 0.01);
                    assert!((at[1] * window[1] + window[1] / 2.0 - y - h / 2.0).abs() < 0.01);
                    assert!((tall * window[1] - w.min(h)).abs() < 0.01);
                }
            }
        }
    }

    #[test]
    fn a_picture_is_the_paper_and_its_letters_are_seven_points() {
        for dpi in [300.0, 600.0] {
            let paper = Paper { dpi, ..COLUMN };
            let (w, h) = paper.pixels();
            let room = Room::of([w as f32, h as f32], 0.0, None, Some(paper), 1.0, NO_KEY);
            assert!((room.place.tall - 1.0).abs() < 2e-3, "{room:?}");
            let points = |pixels: f32| f64::from(pixels) / dpi * 72.0;
            assert!((points(room.scale * LETTERS) - 7.0).abs() < 0.02);
            assert!((points(room.line) - 0.5).abs() < 0.002);
        }
    }

    #[test]
    fn with_no_paper_it_is_what_no_panel_covers() {
        let room = Room::of([1280.0, 800.0], 120.0, Some(30.0), None, 1.0, NO_KEY);
        assert_eq!((room.corner, room.size), ([0.0, 120.0], [1280.0, 650.0]));
        assert_eq!((room.scale, room.line), (1.0, 1.5));
        // A low window's panels are over some of it.
        let room = Room::of([1280.0, 200.0], 190.0, Some(30.0), None, 1.0, NO_KEY);
        assert!((room.corner[1] - MOST_COVERED * 200.0).abs() < 1e-3);
        assert!((room.place.tall - 0.25).abs() < 1e-6);
    }

    #[test]
    fn the_drawing_is_clear_of_the_key_and_no_smaller_than_it_has_to_be() {
        for [wide, tall] in [
            [850.0, 600.0],
            [850.0, 850.0],
            [1800.0, 600.0],
            [600.0, 900.0],
        ] {
            for key in [
                [100.0, 60.0],
                [280.0, 200.0],
                [280.0, 380.0],
                [280.0, 700.0],
                [420.0, 40.0],
            ] {
                let size = [wide, tall];
                let place = place(size, [0.0; 2], size, key);
                let radius = place.tall * tall / 2.0;
                let middle = [0, 1].map(|k| place.at[k] * tall + size[k] / 2.0);
                let whole = wide.min(tall) / 2.0;
                let said = format!("{size:?} with {key:?}: {radius} at {middle:?}");
                // All of it in the picture, and no nearer the key's corner than its edge.
                assert!(middle[0] - radius >= -0.1 && middle[0] + radius <= wide + 0.1);
                let corner = [0, 1].map(|k| (middle[k] - key[k]).max(0.0));
                let far = (corner[0] * corner[0] + corner[1] * corner[1]).sqrt();
                assert!(far >= radius - 0.1, "{said}");
                // As large as it was, or else between the key and the edge.
                let is_whole = (radius - whole).abs() < 0.1;
                assert!(is_whole || middle[0] + radius > wide - 0.1, "{said}");
                // In the middle, unless it would be under the key.
                let is_moved = (middle[0] - wide / 2.0).abs() > 0.1;
                let touches = (far - radius).abs() < 0.1;
                assert!(!is_moved || touches, "{said}");
            }
        }
        // One that leaves nothing is drawn over.
        let place = place([300.0, 300.0], [0.0; 2], [300.0, 300.0], [290.0, 290.0]);
        assert!((place.tall - LEAST).abs() < 1e-5);
    }
}
