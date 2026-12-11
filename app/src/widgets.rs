//! What the menus and the panels are made of, on Gizmo's UI (`gizmo::ui`): boxes, buttons and
//! their labels, in colours given as sRGB.

use gizmo::core::window::WindowInfo;
use gizmo::prelude::*;
use gizmo::renderer::components::{Text, TextAnchor};
use gizmo::renderer::text::FontId;
use gizmo::ui::{
    BackgroundColor, ButtonBundle, Display, Interaction, Node, NodeBundle, PositionType, Scroll,
    Style as Layout, UiRect, UiScale, Val,
};

use crate::draw::translucent;

/// What the pointer does in a frame.
#[derive(Clone, Copy, Debug)]
pub struct Pointer {
    /// Where it is, pixels of the [layout](scale).
    pub at: (f32, f32),
    /// Whether its left button went down.
    pub pressed: bool,
    /// Whether that is down.
    pub held: bool,
    /// Whether a residue clicked is added to what is selected (Ctrl).
    pub adding: bool,
}

/// Text's size in them, pixels.
pub const TEXT_PX: f32 = 15.0;

/// What is transparent.
pub const CLEAR: [f32; 4] = [0.0; 4];
/// What the pointer is over, or is open.
pub const LIT: [f32; 4] = [0.32, 0.38, 0.5, 1.0];
/// Text, and text that matters less.
pub const LABEL: [f32; 4] = [0.94, 0.95, 0.97, 1.0];
pub const QUIET: [f32; 4] = [0.62, 0.66, 0.74, 1.0];

/// Text in a node.
pub fn label(text: &str, font: FontId, anchor: TextAnchor, colour: [f32; 4]) -> Text {
    Text::screen(text, font, TEXT_PX, Vec2::ZERO)
        .with_anchor(anchor)
        .with_color(translucent(colour))
}

/// A box that only holds others, or a text.
pub fn plain(style: Layout, colour: [f32; 4]) -> NodeBundle {
    NodeBundle {
        style,
        background_color: BackgroundColor(translucent(colour)),
        ..Default::default()
    }
}

/// A box that is clicked.
pub fn button(style: Layout, colour: [f32; 4]) -> ButtonBundle {
    ButtonBundle {
        style,
        background_color: BackgroundColor(translucent(colour)),
        ..Default::default()
    }
}

/// A box at a place of its own in another.
pub fn placed(left: f32, top: f32, width: f32, height: f32) -> Layout {
    Layout {
        position_type: PositionType::Absolute,
        inset: UiRect {
            left: Val::Px(left),
            top: Val::Px(top),
            right: Val::Auto,
            bottom: Val::Auto,
        },
        width: Val::Px(width),
        height: Val::Px(height),
        ..Default::default()
    }
}

/// How many of the window's pixels each is that panels are laid out in: more than one on a screen of
/// high density, and where what is written is [larger](zoom). The engine scales what is laid out; what
/// is worked out here from where something is, or from the window's size, is in pixels of the layout, but
/// for where the molecule is seen.
pub fn scale(world: &World) -> f32 {
    gizmo::ui::window_px_per_layout_px(world)
}

/// How many times as large as usual the panels and what is written are, on a screen of any density.
pub fn zoom(world: &World) -> f32 {
    let scale = world.get_resource::<UiScale>();
    scale.map_or(1.0, |scale| scale.factor())
}

/// The window's width and height, pixels of the layout; a usual one's, where there is none yet.
pub fn window(world: &World) -> [f32; 2] {
    let window = world.get_resource::<WindowInfo>();
    let pixels = window.map_or([1280.0, 800.0], |w| [w.width, w.height]);
    pixels.map(|side| side / scale(world))
}

/// Where `node` is drawn, its upper left corner and its size, pixels of the layout; none, where it is
/// hidden.
pub fn place(world: &World, node: Entity) -> Option<(Vec2, Vec2)> {
    let nodes = world.query::<&Node>();
    let node = nodes.get(node).filter(|n| n.visible)?;
    let scale = scale(world);
    Some((node.position / scale, node.size / scale))
}

/// Whether the point `at` of the layout is on `node`, as it is drawn.
pub fn covers(world: &World, node: Entity, at: (f32, f32)) -> bool {
    place(world, node).is_some_and(|(min, size)| {
        let max = min + size;
        at.0 >= min.x && at.0 < max.x && at.1 >= min.y && at.1 < max.y
    })
}

/// How high `node` is drawn, pixels of the layout: nothing, where it is hidden.
pub fn height(world: &World, node: Entity) -> f32 {
    place(world, node).map_or(0.0, |(_, size)| size.y)
}

/// Scrolls `strip` by as little as brings `item`, one of its lines, into view; whether it could,
/// both being laid out.
pub fn reveal(world: &mut World, strip: Entity, item: Option<&Entity>) -> bool {
    let nodes = world.query::<&Node>();
    let (Some(shown), Some(item)) = (nodes.get(strip), item.and_then(|&i| nodes.get(i))) else {
        return false;
    };
    if item.size.y <= 0.0 || shown.size.y <= 0.0 {
        return false;
    }
    let top = item.position.y - shown.content_position().y;
    let bottom = top + item.size.y - shown.content_size().y;
    let by = if top < 0.0 { top } else { bottom.max(0.0) };
    drop(nodes);
    if by != 0.0 {
        if let Some(mut scroll) = world.query_mut::<&mut Scroll>().get_mut(strip) {
            scroll.offset.y += by;
        }
    }
    true
}

/// Whether the pointer is over `node`, a button.
pub fn is_over(world: &World, node: Entity) -> bool {
    let states = world.query::<&Interaction>();
    states.get(node).is_some_and(|s| *s != Interaction::None)
}

/// Fills `node` with `colour`, if it is not.
pub fn fill(world: &mut World, node: Entity, colour: [f32; 4]) {
    let colour = translucent(colour);
    let mut fills = world.query_mut::<&mut BackgroundColor>();
    if let Some(mut fill) = fills.get_mut(node).filter(|f| f.0 != colour) {
        fill.0 = colour;
    }
}

/// Lays `node` out, or leaves it out.
pub fn display(world: &mut World, node: Entity, shown: bool) {
    let display = if shown { Display::Flex } else { Display::None };
    let mut layouts = world.query_mut::<&mut Layout>();
    if let Some(mut layout) = layouts.get_mut(node).filter(|l| l.display != display) {
        layout.display = display;
    }
}

/// Has `node`, which stands on the window's foot, stand `under` pixels over it: on the panels there.
pub fn raise(world: &mut World, node: Entity, under: f32) {
    let under = Val::Px(under);
    let mut layouts = world.query_mut::<&mut Layout>();
    if let Some(mut layout) = layouts.get_mut(node).filter(|l| l.inset.bottom != under) {
        layout.inset.bottom = under;
    }
}

/// Writes `text` into `node`'s, in `ink`, if either changed.
pub fn write(world: &mut World, node: Entity, text: &str, ink: [f32; 4]) {
    let ink = translucent(ink);
    let mut texts = world.query_mut::<&mut Text>();
    let changed = |t: &Text| t.content != text || t.color != ink;
    if let Some(mut shown) = texts.get_mut(node).filter(|t| changed(t)) {
        (shown.content, shown.color) = (text.into(), ink);
    }
}

/// `text`, its middle left out where it is longer than this many characters of its beginning and of
/// its end.
pub fn shortened(text: &str, (first, last): (usize, usize)) -> String {
    let letters: Vec<char> = text.chars().collect();
    if letters.len() <= first + last + 1 {
        return text.into();
    }
    let ends = [&letters[..first], &letters[letters.len() - last..]];
    let [first, last] = ends.map(|end| end.iter().collect::<String>());
    format!("{}…{}", first.trim_end(), last.trim_start())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn what_is_too_long_keeps_its_ends() {
        assert_eq!(
            shortened("chain A and 40-60", (12, 14)),
            "chain A and 40-60"
        );
        let long = "polymer and residues within 4 of ligand";
        assert_eq!(shortened(long, (12, 14)), "polymer and…in 4 of ligand");
        assert_eq!(shortened("sarmalın içi", (3, 2)), "sar…çi");
    }
}
