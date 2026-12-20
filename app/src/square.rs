//! What the panels that show a square have in common, at the foot of the window on the left: the predicted
//! aligned error ([`crate::trust`]), the Ramachandran plot and the rotamers ([`crate::bends`]), the
//! clusters of a run ([`crate::clusters`]), and the contact map ([`crate::touching`]). One is shown at a time.
//!
//! What is in the square is a picture worked out here and drawn by the engine, a pixel of it to each of the
//! window's.

use gizmo::core::HierarchyExt;
use gizmo::prelude::*;
use gizmo::renderer::components::{Sprite, TextAnchor};
use gizmo::renderer::sprite::{SpriteFilter, SpriteImageId};
use gizmo::renderer::sprite_sync::SpriteImageWrites;
use gizmo::renderer::text::FontId;
use gizmo::renderer::Renderer;
use gizmo::ui::{
    AlignItems, BorderRadius, Clicked, Display, FlexDirection, PositionType, Style as Layout,
    UiRect, Val, ZIndex,
};

use crate::widgets::{self, button, label, placed, plain, CLEAR, LABEL, LIT, QUIET};
use crate::{
    bends, clusters, folds, interfaces, motions, page, plots, prompt, sequence, timeline, touching,
    trust,
};

/// A square's width and height, and the least of them in a low window, pixels.
pub const SIDE: f32 = 300.0;
const LEAST: f32 = 120.0;
/// How much of the window's height it takes at most.
const SHARE: f32 = 0.42;
/// The room for the numbers at its left and under it.
pub const GUTTER: f32 = 48.0;
pub const FOOT: f32 = 22.0;
/// The room over it, where marks are.
pub const MARK: f32 = 4.0;
/// The room round all of a panel.
const PADDING: f32 = 10.0;
/// A line of text's height.
pub const LINE: f32 = 20.0;
/// The width of a number under a square.
const NUMBER: f32 = 70.0;

/// The most pixels a picture has a side: on a screen where the square is of more, it is stretched.
const PIXELS: usize = 1024;

const PANEL: [f32; 4] = [0.08, 0.09, 0.12, 0.92];

/// Over the panel: the picture and its numbers, what is marked in it, and what the pointer does there.
pub const PICTURE_LAYER: i32 = 1;
pub const MARK_LAYER: i32 = 2;
pub const POINTER_LAYER: i32 = 3;

/// How many panels have a square: the predicted aligned error, the plots of how amino acids are bent, the
/// contact map, the clusters of a run, its helices and strands, its motions, and the interfaces of chains.
const PANELS: usize = 7;

/// The pictures that squares are drawn from, which the renderer has.
struct Canvases(Vec<SpriteImageId>);

/// Has `renderer` ready a picture for each of the panels that are made next. With none, as in the
/// self-test, nothing is drawn in a square.
pub fn ready(world: &mut World, renderer: &mut Renderer) {
    let empty = vec![0; PIXELS * PIXELS * 4];
    let side = PIXELS as u32;
    let mut images = Vec::new();
    for _ in 0..PANELS {
        match renderer.load_sprite_rgba(&empty, side, side, SpriteFilter::Nearest) {
            Ok(image) => images.push(image),
            Err(e) => eprintln!("gizmol: a plot cannot be drawn here: {e}"),
        }
    }
    world.insert_resource(Canvases(images));
}

/// A panel with a square: its nodes.
pub struct Panel {
    pub root: Entity,
    pub font: FontId,
    /// What it is called, and what closes it.
    pub title: Entity,
    close: Entity,
    /// What is said over the square.
    pub said: Entity,
    /// The square and what is round it.
    pub area: Entity,
    pub square: Entity,
    /// The picture, if the renderer has one for it.
    image: Option<SpriteImageId>,
    /// The square's side, pixels of the layout, and its picture's.
    pub side: f32,
    pub pixels: usize,
    /// The numbers along two sides.
    numbers: Vec<Entity>,
}

impl Panel {
    /// Makes one called `title`, hidden, for what is under the square to be added to its `root`.
    pub fn new(world: &mut World, font: FontId, title: &str) -> Panel {
        let canvases = world.get_resource_mut::<Canvases>();
        let image = canvases.and_then(|mut canvases| canvases.0.pop());
        let root = world.spawn_bundle(plain(
            Layout {
                display: Display::None,
                position_type: PositionType::Absolute,
                inset: UiRect {
                    left: Val::Px(0.0),
                    right: Val::Auto,
                    top: Val::Auto,
                    bottom: Val::Px(0.0),
                },
                flex_direction: FlexDirection::Column,
                padding: UiRect::all(Val::Px(PADDING)),
                row_gap: Val::Px(4.0),
                ..Default::default()
            },
            PANEL,
        ));
        let head = world.spawn_bundle(plain(
            Layout {
                align_items: Some(AlignItems::Center),
                column_gap: Val::Px(8.0),
                ..Default::default()
            },
            CLEAR,
        ));
        let line = || Layout {
            flex_grow: 1.0,
            height: Val::Px(LINE),
            ..Default::default()
        };
        let name = world.spawn_bundle(plain(line(), CLEAR));
        world.add_component(name, label(title, font, TextAnchor::CenterLeft, LABEL));
        let close = a_button(world, font, "×", 24.0);
        world.add_child(head, name);
        world.add_child(head, close);
        let said = world.spawn_bundle(plain(line(), CLEAR));
        world.add_component(said, label("", font, TextAnchor::CenterLeft, QUIET));
        let area = world.spawn_bundle(plain(Layout::default(), CLEAR));
        let square = world.spawn_bundle(plain(placed(GUTTER, MARK, SIDE, SIDE), CLEAR));
        let drawn = image.unwrap_or(SpriteImageId::placeholder(0));
        world.add_component(square, Sprite::screen(drawn, Vec2::splat(SIDE), Vec2::ZERO));
        world.add_component(square, ZIndex(PICTURE_LAYER));
        world.add_child(area, square);
        for node in [head, said, area] {
            world.add_child(root, node);
        }
        Panel {
            root,
            font,
            title: name,
            close,
            said,
            area,
            square,
            image,
            side: 0.0,
            pixels: 0,
            numbers: Vec::new(),
        }
    }

    /// Whether what closes it was clicked.
    pub fn is_closed(&self, world: &World) -> bool {
        is_clicked(world, self.close)
    }

    /// What closes it, for the self-test to click.
    pub fn close(&self) -> Entity {
        self.close
    }

    /// Lays it out over the panels along the foot, its square as large as there is room for over `below`,
    /// which is under that; whether its side is another than it was.
    pub fn fit(&mut self, world: &mut World, below: f32) -> bool {
        let under = timeline::height(world)
            + sequence::height(world)
            + plots::height(world)
            + prompt::height(world);
        widgets::raise(world, self.root, under);
        let lit = widgets::is_over(world, self.close);
        widgets::fill(world, self.close, if lit { LIT } else { CLEAR });
        let high = widgets::window(world)[1];
        let menu = page::menu_height(world).unwrap_or(0.0);
        let free = high - under - menu - 3.0 * LINE - FOOT - 2.0 * PADDING - below;
        let side = SIDE.min(high * SHARE).min(free).max(LEAST).round();
        let pixels = ((side * widgets::scale(world)).round() as usize).clamp(1, PIXELS);
        if (self.side, self.pixels) == (side, pixels) {
            return false;
        }
        (self.side, self.pixels) = (side, pixels);
        let sizes = [
            (self.area, [GUTTER + side + MARK, MARK + side + FOOT]),
            (self.square, [side, side]),
        ];
        let mut layouts = world.query_mut::<&mut Layout>();
        for (node, [width, height]) in sizes {
            if let Some(mut layout) = layouts.get_mut(node) {
                (layout.width, layout.height) = (Val::Px(width), Val::Px(height));
            }
        }
        true
    }

    /// Draws `picture` in the square: [`pixels`](Self::pixels) wide and high, sRGB.
    pub fn paint(&self, world: &mut World, picture: &[u8]) {
        let Some(image) = self.image else {
            return;
        };
        // In the corner of the renderer's, the rest of which is not drawn.
        let mut whole = vec![0; PIXELS * PIXELS * 4];
        let rows = whole.chunks_mut(PIXELS * 4);
        for (to, from) in rows.zip(picture.chunks(self.pixels * 4)) {
            to[..from.len()].copy_from_slice(from);
        }
        if world.get_resource::<SpriteImageWrites>().is_none() {
            world.insert_resource(SpriteImageWrites::default());
        }
        if let Some(mut writes) = world.get_resource_mut::<SpriteImageWrites>() {
            writes.0.push((image, whole));
        }
        let part = self.pixels as f32 / PIXELS as f32;
        if let Some(mut sprite) = world.query_mut::<&mut Sprite>().get_mut(self.square) {
            sprite.uv_rect = [0.0, 0.0, part, part];
        }
    }

    /// Writes `numbers` along the foot and down the side, in place of those there are: each with how far
    /// from the left it is, and from the top if it belongs there too, pixels.
    pub fn number(&mut self, world: &mut World, numbers: &[(f32, Option<f32>, String)]) {
        for node in self.numbers.drain(..) {
            world.despawn_recursive(node);
        }
        let side = self.side;
        for (along, down, text) in numbers {
            let along = along.round();
            let tick = placed(GUTTER + along, MARK + side, 1.0, 4.0);
            self.add_number(world, tick, QUIET, None);
            let (left, anchor) = match along + NUMBER / 2.0 > side {
                true => (side - NUMBER, TextAnchor::CenterRight),
                false => (along - NUMBER / 2.0, TextAnchor::Center),
            };
            let under = placed(GUTTER + left, MARK + side + 4.0, NUMBER, FOOT - 4.0);
            self.add_number(world, under, CLEAR, Some((text, anchor)));
            let Some(down) = down else {
                continue;
            };
            let top = (MARK + down.round() - LINE / 2.0).clamp(0.0, MARK + side - LINE);
            let beside = placed(0.0, top, GUTTER - 8.0, LINE);
            self.add_number(world, beside, CLEAR, Some((text, TextAnchor::CenterRight)));
        }
    }

    fn add_number(
        &mut self,
        world: &mut World,
        layout: Layout,
        colour: [f32; 4],
        text: Option<(&str, TextAnchor)>,
    ) {
        let node = world.spawn_bundle(plain(layout, colour));
        world.add_component(node, ZIndex(PICTURE_LAYER));
        if let Some((text, anchor)) = text {
            world.add_component(node, label(text, self.font, anchor, QUIET));
        }
        world.add_child(self.area, node);
        self.numbers.push(node);
    }

    /// A box in the area, hidden until it is [`put`] somewhere.
    pub fn a_box(&self, world: &mut World, colour: [f32; 4], layer: i32) -> Entity {
        let layout = Layout {
            display: Display::None,
            ..placed(0.0, 0.0, 1.0, 1.0)
        };
        let node = world.spawn_bundle(plain(layout, colour));
        world.add_component(node, ZIndex(layer));
        world.add_child(self.area, node);
        node
    }
}

/// How far down the window the one that is shown begins, pixels of the layout.
pub fn top(world: &World) -> Option<f32> {
    let roots = [
        trust::root(world),
        bends::root(world),
        touching::root(world),
        clusters::root(world),
        folds::root(world),
        motions::root(world),
        interfaces::root(world),
    ];
    let mut places = roots.into_iter().flatten();
    places.find_map(|root| Some(widgets::place(world, root)?.0.y))
}

/// A button of `width` that says `text`.
pub fn a_button(world: &mut World, font: FontId, text: &str, width: f32) -> Entity {
    let layout = Layout {
        width: Val::Px(width),
        height: Val::Px(LINE),
        ..Default::default()
    };
    let node = world.spawn_bundle(button(layout, CLEAR));
    world.add_component(node, BorderRadius::all(4.0));
    world.add_component(node, label(text, font, TextAnchor::Center, LABEL));
    node
}

/// Whether `node`, a button, was clicked in this frame.
pub fn is_clicked(world: &World, node: Entity) -> bool {
    let clicks = world.query::<&Clicked>();
    clicks.get(node).is_some_and(|click| click.0)
}

/// Has `node` be at `place` in what it is in, its left, top, width and height; or nowhere.
pub fn put(world: &mut World, node: Entity, place: Option<[f32; 4]>) {
    let layout = match place {
        Some([left, top, width, height]) => placed(left, top, width, height),
        None => Layout {
            display: Display::None,
            ..placed(0.0, 0.0, 1.0, 1.0)
        },
    };
    let mut layouts = world.query_mut::<&mut Layout>();
    let is_same = |now: &Layout| {
        (now.display, now.inset, now.width, now.height)
            == (layout.display, layout.inset, layout.width, layout.height)
    };
    if let Some(mut now) = layouts.get_mut(node).filter(|now| !is_same(now)) {
        *now = layout;
    }
}
