//! A session: saved, opened again the same, and kept apart from what is opened over it.

use crate::last::Last;
use crate::view::Pose;

use gizmol_core::superpose::By;

use super::*;

/// All that a session is of, to be compared.
fn shown(run: &HeadlessFrames) -> (Pose, Vec<u32>, Option<String>, Option<By>) {
    let view = view(run);
    let state = view.state();
    let said = state.chosen.said.map(|(of, _)| of.text().to_string());
    let superposed = state.arranged.superposed;
    (
        state.pose,
        state.chosen.picks.atoms().to_vec(),
        said,
        superposed,
    )
}

fn save(run: &mut HeadlessFrames) {
    run.input.on_key_pressed(KeyCode::ControlLeft as u32);
    press(run, KeyCode::KeyS);
    run.input.on_key_released(KeyCode::ControlLeft as u32);
    run.frame(1.0 / 60.0, view::update);
}

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let dir = dir.join("sessions");
    let made = std::fs::create_dir_all(&dir).is_ok();
    let (one, other) = (dir.join("one.pdb"), dir.join("two.pdb"));
    write(&one, include_str!("../../../core/tests/data/1crn.pdb"), 0);
    write(&other, include_str!("../../../core/tests/data/1bna.pdb"), 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    if !made || view::setup(&mut world, font, [Source::File(one.clone().into())]).is_err() {
        checks.push(("crambin is read to be saved", false));
        return;
    }
    let mut run = HeadlessFrames::new(world);
    seconds(&mut run, 0.1);

    // Something of each kind, seen from a side of its own.
    let added = open(&mut run, &other, true).is_ok();
    for (text, key) in [
        ("structure one and 3-10", KeyCode::Digit3),
        ("structure one and 3-10", KeyCode::KeyI),
        ("structure two and chain B", KeyCode::KeyH),
    ] {
        with(&mut run, |view| view.select(text)).expect(text);
        press(&mut run, key);
    }
    with(&mut run, |view| [1, 20].map(|a| view.click(Some(a))));
    press(&mut run, KeyCode::KeyK);
    press(&mut run, KeyCode::KeyB);
    run.input.set_mouse_position(600.0, 400.0);
    run.input.on_mouse_button_pressed(mouse::LEFT);
    run.frame(1.0 / 60.0, view::update);
    run.input.set_mouse_position(713.0, 381.0);
    run.frame(1.0 / 60.0, view::update);
    run.input.on_mouse_button_released(mouse::LEFT);
    run.frame(1.0 / 60.0, view::update);
    with(&mut run, |view| view.click(Some(40)));
    let path = dir.join("figure.gizmol");
    let is_saved = with(&mut run, |view| view.save_in(path.clone())).is_ok();
    let saved = shown(&run);
    let says = hud(&run).contains("saved: ");

    // Another opened in its place, then the session.
    let opened = open(&mut run, &other, false).is_ok();
    let over = shown(&run);
    let no_file = view(&run).saved_in().is_none();
    let again = open(&mut run, &path, false).is_ok();
    checks.push((
        "a session opens as it was saved: structures, parts, names, measurements, picks and camera",
        added
            && is_saved
            && says
            && opened
            && no_file
            && saved != over
            && again
            && shown(&run) == saved
            && view(&run).notes.written().len() == 9
            && view(&run).saved_in() == Some(&*path),
    ));

    // Ctrl+S writes it again, and nothing undone is written over it.
    press(&mut run, KeyCode::KeyB);
    save(&mut run);
    let changed = shown(&run);
    for _ in 0..2 {
        with(&mut run, |view| view.act(Action::Undo));
    }
    let before = shown(&run).0.scene == over.0.scene && view(&run).saved_in().is_none();
    let reopened = open(&mut run, &path, false).is_ok();
    checks.push((
        "Ctrl+S saves it again; undone back to what was open before, that is not the session's",
        before && reopened && changed != saved && shown(&run) == changed,
    ));

    // What is shown is kept by itself, and there the next time: of no one's file, so that Ctrl+S asks.
    let keeps = dir.join("kept");
    with(&mut run, |view| view.last = Some(Last::begin(&keeps)));
    let resume = |run: &mut HeadlessFrames| {
        with(run, |view| {
            view.last = Some(Last::begin(&keeps));
            view.resume().is_ok()
        })
    };
    let none = with(&mut run, |view| view.resume()).is_err_and(|e| e.contains("nothing is kept"));
    seconds(&mut run, 3.5);
    let left = shown(&run);
    let alone = open(&mut run, &one, false).is_ok();
    let resumed = resume(&mut run);
    let is_there = resumed && shown(&run) == left && view(&run).saved_in().is_none();
    // Started again with nothing opened: what was before that is still there.
    let reopened = open(&mut run, &path, false).is_ok();
    press(&mut run, KeyCode::KeyB);
    let other_now = shown(&run) != left && resume(&mut run);
    checks.push((
        "what is shown is kept by itself, and opened as it was the next time",
        none && alone && is_there && reopened && other_now && shown(&run) == left,
    ));
    with(&mut run, |view| view.last = None);

    // Beside something it is refused, as it is where a file of it is gone: what is shown stays.
    let beside = open(&mut run, &path, true).is_err();
    let alone = open(&mut run, &one, false).is_ok();
    let now = shown(&run);
    let gone = std::fs::remove_file(&other).is_ok();
    let refused = open(&mut run, &path, false).is_err_and(|e| e.contains("two.pdb"));
    checks.push((
        "a session goes beside nothing, and one whose file is gone changes nothing",
        beside && alone && gone && refused && shown(&run) == now,
    ));
}
