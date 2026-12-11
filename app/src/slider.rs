//! A line with a knob on it, dragged along it: the frame shown of a run, the level of a map.

use gizmo::core::HierarchyExt;
use gizmo::prelude::*;
use gizmo::ui::{BorderRadius, Node, Style as Layout, Val, ZIndex};

use crate::widgets::{self, plain, Pointer, CLEAR, LABEL};

/// How thick the line is, and how large the knob on it, pixels.
const THICK: f32 = 4.0;
const KNOB: f32 = 14.0;

const RAIL: [f32; 4] = [1.0, 1.0, 1.0, 0.16];
const PASSED: [f32; 4] = [0.224, 0.529, 0.898, 1.0];

/// The line: its nodes, and what the pointer does on it.
pub struct Slider {
    /// What the line is in, wherever there is room for it.
    pub track: Entity,
    /// The part of it before the knob.
    passed: Entity,
    /// The knob.
    pub knob: Entity,
    /// Whether the last press was on the line, and is down.
    dragged: bool,
}

impl Slider {
    /// Makes one `height` pixels high, all of which can be pressed, as wide as there is room.
    pub fn new(world: &mut World, height: f32) -> Slider {
        let track = world.spawn_bundle(plain(
            Layout {
                width: Val::Px(0.0),
                flex_grow: 1.0,
                height: Val::Px(height),
                ..Default::default()
            },
            CLEAR,
        ));
        let mut on_track = |width: Val, high: f32, colour, round: f32, layer| {
            let layout = Layout {
                width,
                ..widgets::placed(0.0, (height - high) / 2.0, 0.0, high)
            };
            let node = world.spawn_bundle(plain(layout, colour));
            world.add_component(node, BorderRadius::all(round));
            world.add_component(node, ZIndex(layer));
            world.add_child(track, node);
            node
        };
        on_track(Val::Percent(100.0), THICK, RAIL, THICK / 2.0, 1);
        Slider {
            track,
            passed: on_track(Val::Px(0.0), THICK, PASSED, THICK / 2.0, 2),
            knob: on_track(Val::Px(KNOB), KNOB, LABEL, KNOB / 2.0, 3),
            dragged: false,
        }
    }

    /// Where the line is: its left end and its length, pixels; none before it is laid out, and where
    /// the window leaves it no room.
    pub fn line(&self, world: &World) -> Option<(Vec2, f32)> {
        let nodes = world.query::<&Node>();
        let node = nodes.get(self.track).filter(|n| n.visible)?;
        let middle = node.position + Vec2::new(0.0, node.size.y / 2.0);
        (node.size.x > KNOB).then_some((middle, node.size.x))
    }

    /// Follows the pointer: how far along the line it is, from 0 to 1, where it is over it, and
    /// whether its button is down to have the knob there.
    pub fn point(&mut self, world: &World, pointer: Pointer) -> Option<(f64, bool)> {
        let (from, length) = self.line(world)?;
        let over = widgets::covers(world, self.track, pointer.at);
        if pointer.pressed {
            self.dragged = over;
        }
        // (a press and its release may be in one frame)
        let dragged = self.dragged && (pointer.held || pointer.pressed);
        self.dragged &= pointer.held;
        if !over && !dragged {
            return None;
        }
        // The knob's middle goes from half of it in to half of it before the end.
        let along = (pointer.at.0 - from.x - KNOB / 2.0) / (length - KNOB).max(1.0);
        Some((f64::from(along.clamp(0.0, 1.0)), dragged))
    }

    /// Forgets a press on it: it is no longer shown.
    pub fn let_go(&mut self) {
        self.dragged = false;
    }

    /// Has the knob `along` the line, from 0 to 1.
    pub fn show(&self, world: &mut World, along: f64) {
        let Some((_, length)) = self.line(world) else {
            return;
        };
        let left = (along * f64::from(length - KNOB)).round() as f32;
        let mut layouts = world.query_mut::<&mut Layout>();
        let is_at = |l: &Layout| l.inset.left == Val::Px(left);
        if let Some(mut knob) = layouts.get_mut(self.knob).filter(|l| !is_at(l)) {
            knob.inset.left = Val::Px(left);
        }
        let wide = Val::Px(left + KNOB / 2.0);
        if let Some(mut passed) = layouts.get_mut(self.passed).filter(|l| l.width != wide) {
            passed.width = wide;
        }
    }
}
