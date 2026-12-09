//! The text in the corner: what is shown, where in the trajectory, what went wrong, the keys.

use gizmo::app::hot_data::HotData;
use gizmo::prelude::*;
use gizmo::renderer::components::Text;
use gizmol_core::Trajectory;

use crate::controls;
use crate::view::View;

/// The text for `view`.
pub fn text(world: &World, view: &View) -> String {
    let t = &view.trajectory;
    let n = t.frames.len();
    let mut lines = Vec::new();

    let mut head = format!(
        "{} · {} atoms · {} bonds · {}",
        view.name,
        t.elements.len(),
        view.bonds.len(),
        view.style.name()
    );
    if n > 1 {
        let playing = if view.playing { " (playing)" } else { "" };
        head += &format!(" · frame {}/{n}{playing}", view.frame + 1);
    }
    lines.push(head);

    let comment = &t.frames[view.frame].comment;
    if !comment.is_empty() {
        lines.push(comment.clone());
    }
    let mut missing: Vec<&str> = t
        .elements
        .iter()
        .filter(|e| !e.has_data())
        .map(|e| e.symbol())
        .collect();
    missing.sort_unstable();
    missing.dedup();
    if !missing.is_empty() {
        lines.push(format!(
            "{}: a radius or colour is not in the element table; stand-ins are drawn",
            missing.join(", ")
        ));
    }
    let refused = world
        .get_resource::<HotData<Trajectory>>()
        .and_then(|d| d.error().map(str::to_owned));
    if let Some(error) = refused {
        lines.push(format!(
            "the file was refused; showing what was last read:\n{error}"
        ));
    }
    lines.push(controls::help(n));
    lines.join("\n")
}

/// Writes `text` into the entity's [`Text`], if it changed.
pub fn show(world: &mut World, hud: Entity, text: String) {
    if let Some(mut t) = world.query_mut::<&mut Text>().get_mut(hud) {
        if t.content != text {
            t.content = text;
        }
    }
}
