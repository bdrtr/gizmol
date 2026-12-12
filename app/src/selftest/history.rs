//! Undo and redo: of what is drawn, of the structures shown, and of nothing else.

use gizmol_core::scene::Scene;

use super::*;

/// What is drawn, to be compared.
fn drawn(run: &HeadlessFrames) -> (Scene, Background, Vec<String>) {
    let view = view(run);
    let shown = view.models().each().iter();
    let shown = shown.map(|m| format!("{} {:?}", m.called, m.assembly));
    (view.scene.clone(), view.background, shown.collect())
}

/// Presses `key` with Ctrl held, and Shift where `shift`.
fn command(run: &mut HeadlessFrames, key: KeyCode, shift: bool) {
    let held = [KeyCode::ControlLeft, KeyCode::ShiftLeft];
    let held = &held[..if shift { 2 } else { 1 }];
    held.iter()
        .for_each(|&k| run.input.on_key_pressed(k as u32));
    press(run, key);
    held.iter()
        .for_each(|&k| run.input.on_key_released(k as u32));
    run.frame(1.0 / 60.0, view::update);
}

fn undo(run: &mut HeadlessFrames) {
    command(run, KeyCode::KeyZ, false);
}

fn redo(run: &mut HeadlessFrames) {
    command(run, KeyCode::KeyZ, true);
}

fn select(run: &mut HeadlessFrames, text: &str) {
    if let Some(mut v) = run.world.get_resource_mut::<View>() {
        v.select(text).expect(text);
    }
    run.frame(1.0 / 60.0, view::update);
}

fn said(run: &HeadlessFrames) -> String {
    let view = view(run);
    let selected = view.selected().map(|found| found.of.text().to_string());
    selected.unwrap_or_default()
}

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let (one, other) = (dir.join("undone.pdb"), dir.join("beside.pdb"));
    write(&one, include_str!("../../../core/tests/data/1crn.pdb"), 0);
    write(&other, include_str!("../../../core/tests/data/1bna.pdb"), 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    if view::setup(&mut world, font, [Source::File(one.clone().into())]).is_err() {
        checks.push(("crambin is read to be drawn and undone", false));
        return;
    }
    let mut run = HeadlessFrames::new(world);
    seconds(&mut run, 0.1);
    let first = drawn(&run);
    undo(&mut run);
    let nothing = drawn(&run) == first && hud(&run).contains("nothing to undo");

    // Steps of five kinds, each kept as it was.
    select(&mut run, "3-10");
    let mut steps = vec![first];
    for key in [
        KeyCode::Digit3,
        KeyCode::KeyC,
        KeyCode::KeyI,
        KeyCode::KeyB,
        KeyCode::KeyH,
    ] {
        press(&mut run, key);
        steps.push(drawn(&run));
    }
    let apart = steps.windows(2).all(|two| two[0] != two[1]);
    let let_go = said(&run).is_empty();
    let mut back = Vec::new();
    for _ in 1..steps.len() {
        undo(&mut run);
        back.push(drawn(&run));
    }
    back.reverse();
    let selected = said(&run) == "3-10";
    undo(&mut run);
    let no_more = drawn(&run) == steps[0] && hud(&run).contains("nothing to undo");
    let mut on = Vec::new();
    for _ in 1..steps.len() {
        redo(&mut run);
        on.push(drawn(&run));
    }
    checks.push((
        "Ctrl+Z goes back through what was drawn, Ctrl+Shift+Z on again, and what was selected returns",
        nothing
            && apart
            && let_go
            && back == steps[..steps.len() - 1]
            && selected
            && no_more
            && on == steps[1..],
    ));

    // After something else is done there is nothing to do again; the keys are not Z's and C's own;
    // turning and selecting are no steps.
    undo(&mut run);
    press(&mut run, KeyCode::KeyB);
    let now = drawn(&run);
    command(&mut run, KeyCode::KeyY, false);
    command(&mut run, KeyCode::KeyC, false);
    let gone = drawn(&run) == now;
    select(&mut run, "20");
    press(&mut run, KeyCode::KeyZ);
    let near = view(&run).eye.orbit.distance;
    undo(&mut run);
    let stays = view(&run).eye.orbit.distance == near && drawn(&run) == steps[4];
    checks.push((
        "another step ends what could be done again; the camera stays where it is",
        gone && stays,
    ));

    // N moves the camera, so undoing it puts that back too.
    select(&mut run, "3");
    let before = view(&run).pose();
    press(&mut run, KeyCode::KeyN);
    let moved = view(&run).pose().orbit != before.orbit;
    undo(&mut run);
    checks.push((
        "undoing a site puts the camera back where it was",
        moved && view(&run).pose() == before,
    ));

    // Structures: one added, one closed, one opened in place of both.
    let mut steps = vec![drawn(&run)];
    let added = open(&mut run, &other, true).is_ok();
    run.frame(1.0 / 60.0, view::update);
    steps.push(drawn(&run));
    if let Some(mut v) = run.world.get_resource_mut::<View>() {
        v.close(0).expect("another is shown");
    }
    run.frame(1.0 / 60.0, view::update);
    steps.push(drawn(&run));
    let count = view(&run).trajectory.elements.len();
    let opened = open(&mut run, &one, false).is_ok();
    run.frame(1.0 / 60.0, view::update);
    undo(&mut run);
    let closed = drawn(&run) == steps[2] && view(&run).trajectory.elements.len() == count;
    undo(&mut run);
    let both = drawn(&run) == steps[1] && view(&run).trajectory.structures.len() == 2;
    undo(&mut run);
    let alone = drawn(&run) == steps[0] && view(&run).trajectory.elements.len() == 327;
    redo(&mut run);
    let again = drawn(&run) == steps[1];
    checks.push((
        "a structure added, closed or opened over is undone, with all that was drawn of it",
        added && opened && closed && both && alone && again,
    ));

    // A file no longer there cannot be shown again: said, and nothing is changed.
    if let Some(mut v) = run.world.get_resource_mut::<View>() {
        v.close(1).expect("another is shown");
    }
    run.frame(1.0 / 60.0, view::update);
    let without = drawn(&run);
    let removed = std::fs::remove_file(&other).is_ok();
    undo(&mut run);
    let says = hud(&run);
    checks.push((
        "a closed file that is gone is not shown again, and that is said",
        removed
            && drawn(&run) == without
            && says.contains("not shown again")
            && says.matches("beside.pdb").count() == 1,
    ));
}
