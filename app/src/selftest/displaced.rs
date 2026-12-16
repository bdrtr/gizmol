//! How far residues lie from their like in the first structure: crambin beside itself turned, with a stretch
//! of it moved by 6 Å, coloured by that and as a table; alone, with nothing to lie off; and the morph from the
//! one to the other, written and shown.

use super::*;

/// The residues that were moved.
const MOVED: std::ops::RangeInclusive<usize> = 20..=25;

/// Crambin a quarter turn about z from where its file has it, with those [`MOVED`].
fn other() -> String {
    let text = include_str!("../../../core/tests/data/1crn.pdb");
    let line = |line: &str| {
        if !line.starts_with("ATOM") {
            return format!("{line}\n");
        }
        let at = |k: usize| line[30 + 8 * k..38 + 8 * k].trim().parse::<f64>().unwrap();
        let number: usize = line[22..26].trim().parse().unwrap();
        let by = if MOVED.contains(&number) { 6.0 } else { 0.0 };
        let (x, y, z) = (30.0 - at(1), at(0) + by, at(2));
        format!("{}{x:8.3}{y:8.3}{z:8.3}{}\n", &line[..30], &line[54..])
    };
    text.lines().map(line).collect()
}

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let dir = &dir.join("displaced");
    let made = std::fs::create_dir_all(dir).is_ok();
    let first = dir.join("still.pdb");
    write(&first, include_str!("../../../core/tests/data/1crn.pdb"), 0);
    write(&dir.join("moved.pdb"), other(), 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    let opens = view::setup(&mut world, font, [Source::File(first.into())]).is_ok();
    if !made || !opens {
        checks.push(("crambin is read to be held to another", false));
        return;
    }
    sequence::setup(&mut world, font);
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.1);

    let colours = |run: &HeadlessFrames| mesh_colours(run, view(run).drawing.ribbons());
    let asked = does(&mut run, dir, "colour displacement").is_ok();
    settle(&mut run);
    let alone = hud(&run).contains("displacement: it is from another structure");
    let refused = does(&mut run, dir, "displacements all into none.csv");
    let refused = refused.is_err_and(|why| why.contains("it is from another structure"));
    checks.push((
        "a structure alone has nothing to be displaced from, and it is said",
        asked && alone && refused,
    ));

    // Beside another they are measured as they lie, and that is said; laid over one another, by how far what
    // moved did.
    let added = does(&mut run, dir, "add moved.pdb").is_ok();
    settle(&mut run);
    let as_filed =
        hud(&run).contains("(from still, as their files have them: M lays them over it)");
    let far = of_each(&run).iter().filter(|&&apart| apart > 10.0).count() > 60;
    press(&mut run, KeyCode::KeyM);
    settle(&mut run);
    let apart = of_each(&run);
    let is_right = |(k, apart): (usize, &f32)| match MOVED.contains(&(k % 46 + 1)) {
        true => (apart - 6.0).abs() < 0.01,
        false => *apart < 0.01,
    };
    let measured = apart.len() == 2 * 46 && apart.iter().enumerate().all(is_right);
    let says =
        "displacement (Å): blue 0, through grey, red ≥ 5; yellow where there is none (from still)";
    let said = hud(&run).contains(says);
    run.frame(1.0 / 60.0, view::update);
    let cells = sequence::shown(&run.world).expect("the panel").cells;
    let is_blue = |k: usize| {
        let colour = node_colours(&run, cells[k]).1;
        colour.z > colour.x
    };
    let lettered = (0..46).all(|k| is_blue(k) != MOVED.contains(&(k + 1)));
    checks.push((
        "coloured by displacement, what moved is red in both structures and the rest blue, its letters too",
        added && as_filed && far && measured && said && colours(&run) == 2 && lettered,
    ));

    let table = does(
        &mut run,
        dir,
        "displacements structure moved and 19-20 into d.csv",
    )
    .is_ok();
    until_written(&mut run);
    let written = std::fs::read_to_string(dir.join("d.csv")).unwrap_or_default();
    let rows = "A,PRO,19,moved,A,PRO,19,still,0.000\nA,GLY,20,moved,A,GLY,20,still,6.000\n";
    checks.push((
        "the table of displacements has each residue, its like and how far apart they are",
        table && written.lines().count() == 3 && written.ends_with(rows),
    ));

    let asked = does(&mut run, dir, "morph into way.pdb with 4 steps").is_ok();
    until_written(&mut run);
    let way = gizmol_core::formats::read(&dir.join("way.pdb"));
    let way = way.is_ok_and(|t| t.frames.count() == 5 && t.elements.len() == 327);
    let again = does(&mut run, dir, "morph into still.pdb");
    let kept = again.is_err_and(|why| why.contains("is not written over"));
    // From the menu it is written where pictures go, and shown in place of the two.
    let shown = does(&mut run, dir, "morph").is_ok();
    until_written(&mut run);
    settle(&mut run);
    let (name, frames, atoms) = {
        let view = view(&run);
        let t = &view.trajectory;
        let name = view.models().names();
        (name, t.frames.count(), t.elements.len())
    };
    let swings = frames == 61 && {
        let view = view(&run);
        let frames = &view.trajectory.frames;
        let at = |k: usize| frames.at(k).positions[150];
        let [first, half, last] = [0, 30, 60].map(at);
        let far = |a, b| gizmol_core::model::distance(a, b);
        far(first, half) > 1.0 && far(half, last) > 1.0 && far(first, last) < 6.1
    };
    checks.push((
        "a morph goes from the one to the other, as a file and, from the menu, as a run that is shown",
        asked && way && kept && shown && name == "still-to-moved-1.cif" && atoms == 327
            && frames == 61 && swings,
    ));
}

/// Lets frames pass until what is being written is.
fn until_written(run: &mut HeadlessFrames) {
    for _ in 0..2000 {
        if !view(run).is_busy() {
            return;
        }
        std::thread::sleep(std::time::Duration::from_millis(2));
        seconds(run, 0.02);
    }
}

/// How far each residue is from its like, as it is coloured, in order; none where they are not.
fn of_each(run: &HeadlessFrames) -> Vec<f32> {
    let view = view(run);
    let t = &view.trajectory;
    let Some(displaced) = &t.displaced else {
        return Vec::new();
    };
    let is_first = |&i: &usize| i == 0 || t.labels[i].number != t.labels[i - 1].number;
    let firsts = (0..t.labels.len()).filter(is_first);
    firsts.map(|i| displaced.atoms[i]).collect()
}
