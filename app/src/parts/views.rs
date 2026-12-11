//! The rows of the views kept: what each is called, how long the way to it is, and the buttons that
//! change that, move it and take it away.

use gizmo::prelude::*;
use gizmo::renderer::text::FontId;

use super::{add_buttons, make_row};
use crate::tour::Stop;
use crate::widgets::{LABEL, QUIET};

/// A view's nodes.
pub struct ViewRow {
    /// What is clicked to go there.
    pub row: Entity,
    /// Its buttons, and what each does.
    pub buttons: [(Entity, DoesToView); 4],
}

/// What the buttons on a view's row do, for the self-test to find and click.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DoesToView {
    /// Has the way to it take less long.
    Sooner,
    /// Has it take longer.
    Later,
    /// Moves it before the one before.
    Up,
    /// Keeps it no more.
    Remove,
}

/// What a row says of `stop`, in two lines; of the `first`, there is no way to it.
pub fn said(stop: &Stop, first: bool) -> [String; 2] {
    let (way, stay) = (stop.way, stop.stay);
    let way = match first {
        true => format!("the first, for {stay} s"),
        false => format!("{way} s to it, {stay} s there"),
    };
    let frame = match stop.pose.frame {
        0 => String::new(),
        frame => format!(" · frame {}", frame + 1),
    };
    [stop.called.clone(), way + &frame]
}

impl ViewRow {
    /// Makes the row that says `lines`.
    pub fn new(world: &mut World, font: FontId, lines: &[String; 2]) -> ViewRow {
        let lines = [(lines[0].as_str(), LABEL), (lines[1].as_str(), QUIET)];
        let (row, _) = make_row(world, font, None, lines);
        let nodes = add_buttons(world, font, row, ["−", "+", "↑", "×"]);
        use DoesToView::{Later, Remove, Sooner, Up};
        let does = [Sooner, Later, Up, Remove];
        ViewRow {
            row,
            buttons: [0, 1, 2, 3].map(|k| (nodes[k], does[k])),
        }
    }
}
