//! The mouse over the molecule: a drag turns the view or moves it, a click picks an atom or lets
//! the picked ones go, two quick ones turn the camera about one, and the wheel takes it nearer. A
//! gesture begun on a panel is the panel's.

use super::*;

/// How far, in pixels, the mouse may move between a press and its release for them to be a click
/// rather than a drag.
const CLICK_TRAVEL: f32 = 4.0;

/// A gesture of the mouse's buttons, from a press to the next.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Gesture {
    /// Whether the button went down on the menus or a panel: the gesture is theirs, and turns and
    /// picks nothing here.
    on_panel: bool,
    /// How far the mouse has moved since the button went down, pixels.
    moved: f32,
    /// Where the cursor was in the last frame of a drag that moves the view, window pixels.
    grip: Option<(f32, f32)>,
}

/// Follows the mouse for a frame of `dt` seconds. `over_panel`: whether the cursor is over the
/// menus or a panel.
pub(super) fn follow(world: &World, view: &mut View, input: &Input, dt: f32, over_panel: bool) {
    let cursor = input.mouse_position();
    let gesture = &mut view.gesture;
    let buttons = [mouse::LEFT, mouse::RIGHT, mouse::MIDDLE];
    let pressed_now = buttons.map(|b| input.is_mouse_button_just_pressed(b)) != [false; 3];
    if pressed_now {
        (gesture.moved, gesture.on_panel) = (0.0, over_panel);
    }
    // The right or the middle button moves the view, and so does the left with Shift, for a
    // touchpad; the left alone turns it.
    let held = buttons.map(|b| input.is_mouse_button_pressed(b) && !gesture.on_panel);
    let [left, right, middle] = held;
    if left || right || middle {
        // (how far the mouse went, whatever the screen's density). What it went in the frame the button
        // went down in, it went to where it was pressed, before: a cursor coming back into the window
        // and pressed at once, a click a program makes, would turn the view as far as it jumped.
        let (dx, dy) = match pressed_now {
            true => (0.0, 0.0),
            false => input.mouse_delta(),
        };
        gesture.moved += dx.abs() + dy.abs();
        // Whoever takes hold of it has it.
        view.trip = None;
        if right || middle || shifting(input) {
            let from = gesture.grip.replace(cursor).unwrap_or(cursor);
            view.eye.slide(world, view.room.place, from, cursor);
        } else {
            gesture.grip = None;
            view.eye.orbit.drag(dx, dy);
        }
    } else {
        gesture.grip = None;
    }
    // A press let go about where it began is a click: it picks the atom under the cursor, or,
    // on nothing, lets the picked ones go; two quick ones turn the camera about the atom.
    view.selected.wait(dt);
    let released = input.is_mouse_button_just_released(mouse::LEFT);
    let gesture = view.gesture;
    if released && !gesture.on_panel && gesture.moved < CLICK_TRAVEL {
        match pointed(world, view) {
            Some(Pointed::Pocket(k)) => view.visit_pocket(k),
            Some(Pointed::Atom(atom)) if commanding(input) => view.gather(atom),
            atom => view.click(atom.map(|_| atom_of(atom))),
        }
    }
    let notches = input.mouse_scroll();
    if notches != 0.0 && !over_panel && !(commanding(input) && view.turn_level(notches)) {
        view.eye.orbit.zoom(notches);
        view.trip = None;
    }
}

/// The atom under the cursor, as drawn: the first ball the ray from the camera through it meets,
/// or, in a cartoon, the alpha carbon its ribbon passes through there; on a surface, the atom
/// whose surface it is there — on a see-through one, if there is nothing inside it there.
fn pointed(world: &World, view: &View) -> Option<Pointed> {
    let ray = gizmo::pointer::cursor_ray(world)?;
    let (origin, direction) = (ray.origin.to_array(), ray.direction.to_array());
    let ball = pick::first_hit(view.shapes(&view.on_screen()).pickable(), origin, direction);
    let nearest = |see_through: bool| {
        let surfaces = view.surfaces.iter().filter(|s| s.1 == see_through);
        let hits = surfaces.filter_map(|(mesh, _)| mesh.first_hit(origin, direction));
        hits.min_by(|a, b| a.distance.total_cmp(&b.distance))
    };
    let solid = match (ball, nearest(false)) {
        (Some(ball), Some(skin)) if skin.distance < ball.distance => Some(skin),
        (ball, skin) => ball.or(skin),
    };
    // A pocket's filling is as solid as an atom.
    let room = view.room_met(origin, direction);
    let room = room.filter(|room| solid.is_none_or(|solid| room.distance < solid.distance));
    if let Some(room) = room {
        return Some(Pointed::Pocket(room.atom as usize));
    }
    let atom = solid.or_else(|| nearest(true));
    atom.map(|hit| Pointed::Atom(hit.atom))
}

/// What is under the cursor.
#[derive(Clone, Copy)]
enum Pointed {
    Atom(u32),
    /// A pocket, by how many are larger.
    Pocket(usize),
}

/// The atom that is pointed at.
fn atom_of(pointed: Option<Pointed>) -> u32 {
    match pointed {
        Some(Pointed::Atom(atom)) => atom,
        _ => 0,
    }
}
