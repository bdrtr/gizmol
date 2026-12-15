//! The models of an entry drawn at once: crambin in three, as an NMR file has them, each turned a little
//! further about x.

use super::*;

/// Crambin in `count` models, the k-th turned by so many tenths of a radian.
fn models(count: usize) -> String {
    let alone = include_str!("../../../core/tests/data/1crn.pdb");
    let atoms: Vec<&str> = alone.lines().filter(|l| l.starts_with("ATOM")).collect();
    let model = |k: usize| {
        let (sin, cos) = (0.1 * k as f64).sin_cos();
        let moved = atoms.iter().map(|line| {
            let number = |from: usize| line[from..from + 8].trim().parse::<f64>().expect("a place");
            let [x, y, z] = [30, 38, 46].map(number);
            let (y, z) = (y * cos - z * sin, y * sin + z * cos);
            format!("{}{x:8.3}{y:8.3}{z:8.3}{}\n", &line[..30], &line[54..])
        });
        format!("MODEL {:8}\n{}ENDMDL\n", k + 1, moved.collect::<String>())
    };
    (0..count).map(model).collect()
}

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let path = dir.join("models.pdb");
    write(&path, models(3), 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    if view::setup(&mut world, font, [Source::File(path.into())]).is_err() {
        checks.push(("a file of several models is read", false));
        return;
    }
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world);
    seconds(&mut run, 0.1);
    let with_control = |run: &mut HeadlessFrames, key: KeyCode| {
        run.input.on_key_pressed(KeyCode::ControlLeft as u32);
        press(run, key);
        run.input.on_key_released(KeyCode::ControlLeft as u32);
        seconds(run, 0.1);
    };
    let seen = |run: &HeadlessFrames| {
        let pose = view(run).state().pose;
        (pose.orbit, pose.centre)
    };
    let count = |run: &HeadlessFrames| view(run).trajectory.elements.len();
    let (one, before) = (view(&run).trajectory.clone(), seen(&run));
    with_control(&mut run, KeyCode::KeyG);
    let third = {
        let v = view(&run);
        let t = &v.trajectory;
        t.frames.count() == 1
            && t.structures.len() == 3
            && t.frames.at(0).positions[654..] == one.frames.at(2).positions
            && v.polymer.backbones.len() == 3
    };
    let says = hud(&run).contains("3 of 3 frames at once · Ctrl+G: one at a time");
    checks.push((
        "Ctrl+G draws the models of an entry at once, each by itself, and the view stays",
        one.frames.count() == 3 && count(&run) == 981 && third && says && seen(&run) == before,
    ));

    // An atom of the third picked says which it is of, and its name selects it. A run's plots need its
    // frames one at a time.
    view_of(&mut run, |v| {
        v.click(Some(654 + 1));
    });
    let picked = hud(&run).contains("models frame 3");
    let selected = view(&run).selected().map(|f| f.of.text().to_string());
    let named = selected.is_some_and(|text| text.contains("structure \"models frame 3\""));
    press(&mut run, KeyCode::KeyV);
    let refused = hud(&run).contains("drawn at once: Ctrl+G has them one at a time again");
    with_control(&mut run, KeyCode::KeyG);
    let back = count(&run) == 327
        && view(&run).trajectory.frames.count() == 3
        && view(&run).selected().is_none();
    with_control(&mut run, KeyCode::KeyZ);
    let undone = count(&run) == 981;
    checks.push((
        "an atom of one says which model it is of; Ctrl+G again has one at a time, and Ctrl+Z all",
        picked && named && refused && back && undone,
    ));
}

/// Does `what` to the view, and draws what comes of it.
fn view_of(run: &mut HeadlessFrames, what: impl FnOnce(&mut View)) {
    if let Some(mut view) = run.world.get_resource_mut::<View>() {
        what(&mut view);
    }
    seconds(run, 0.1);
}
