//! A simulation's run opened over its structure, and followed as it is written.

use gizmol_core::colour::Colouring;

use crate::models::Models;
use crate::plots;

use super::*;

/// A DCD file as NAMD writes it: `frames` of them from step `from`, the atoms at `places` moved
/// along x by a tenth of an ångström a frame.
pub fn dcd(places: &[[f64; 3]], from: i32, frames: i32) -> Vec<u8> {
    let moved = |k: i32, atom: usize| {
        let [x, y, z] = places[atom];
        [x + f64::from(k) * 0.1, y, z]
    };
    dcd_of(places.len(), from, frames, moved)
}

/// The same with each of `count` atoms where `place` has it in a frame.
pub fn dcd_of(
    count: usize,
    from: i32,
    frames: i32,
    place: impl Fn(i32, usize) -> [f64; 3],
) -> Vec<u8> {
    let record = |bytes: Vec<u8>| {
        let length = (bytes.len() as i32).to_le_bytes();
        [&length, &bytes[..], &length].concat()
    };
    let mut head = b"CORD".to_vec();
    for k in 0..20 {
        head.extend(match k {
            0 => frames.to_le_bytes(),
            1 => (500 * from).to_le_bytes(),
            2 => 500_i32.to_le_bytes(),
            // 2 fs, in CHARMM's unit of time.
            9 => (2.0_f32 / 48.888_21).to_le_bytes(),
            19 => 24_i32.to_le_bytes(),
            _ => [0; 4],
        });
    }
    let title = [&1_i32.to_le_bytes()[..], &[b' '; 80]].concat();
    let atoms = (count as i32).to_le_bytes().to_vec();
    let mut file = [record(head), record(title), record(atoms)].concat();
    for k in from..from + frames {
        for axis in 0..3 {
            let one = |atom: usize| (place(k, atom)[axis] as f32).to_le_bytes();
            file.extend(record((0..count).flat_map(one).collect()));
        }
    }
    file
}

/// How far along x the first atom is, in the frame shown, from where it is in `places`, Å.
fn moved(run: &HeadlessFrames, places: &[[f64; 3]]) -> f64 {
    let now = view(run).trajectory.frames.at(view(run).frame());
    now.positions[0][0] - places[0][0]
}

/// Crambin as a simulation's program writes it, in a box of 45 Å each way that it has drifted over
/// the faces of.
pub fn broken(text: &str) -> String {
    let mut file = String::from("CRYST1   45.000   45.000   45.000  90.00  90.00  90.00 P 1\n");
    for line in text.lines().filter(|line| line.starts_with("ATOM")) {
        let across = [30..38, 38..46, 46..54].map(|columns| {
            let at: f64 = line[columns].trim().parse().expect("a coordinate");
            (at + 30.0).rem_euclid(45.0)
        });
        let [x, y, z] = across;
        file += &format!("{}{x:8.3}{y:8.3}{z:8.3}{}\n", &line[..30], &line[54..]);
    }
    file
}

/// The longest bond drawn, Å, how many stretches of backbone there are, and how far the atoms' centre is
/// from the middle of the box.
fn how_whole(run: &HeadlessFrames) -> (f32, usize, f64) {
    let v = view(run);
    let frame = v.trajectory.frames.first();
    let longest = (0..v.bonds.len()).map(|k| {
        let (i, j) = v.bonds[k];
        distance(&v.trajectory, 0, i as usize, j as usize)
    });
    let count = frame.positions.len() as f64;
    let middle = frame.cell.map_or([0.0; 3], |cell| cell.middle());
    let off = [0, 1, 2].map(|k| {
        let sum: f64 = frame.positions.iter().map(|p| p[k]).sum();
        sum / count - middle[k]
    });
    (
        longest.fold(0.0, f32::max),
        v.polymer.backbones.len(),
        off.iter().map(|v| v * v).sum::<f64>().sqrt(),
    )
}

/// A protein broken across its box, and the box itself.
fn boxed(run: &mut HeadlessFrames, dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let path = dir.join("broken.pdb");
    let crambin = include_str!("../../../core/tests/data/1crn.pdb");
    write(&path, broken(crambin), 0);
    let opened = open(run, &path, false).is_ok();
    let (longest, chains, off) = how_whole(run);
    let says = hud(run).contains("molecules whole");
    press(run, KeyCode::KeyJ);
    let (_, pieces, _) = how_whole(run);
    let as_filed = pieces > 1 && hud(run).contains("broken across its box");
    let (source, _) = view(run).snapshot();
    let pictured = Models::read([source]).map(|mut models| models.system());
    let pictured = pictured.is_ok_and(|t| {
        let now = &view(run).trajectory;
        t.frames.first().positions == now.frames.first().positions
    });
    undo(run);
    checks.push((
        "a protein broken across its box opens whole at the middle; J, as it is filed; undone",
        opened
            && (chains, how_whole(run).1) == (1, 1)
            && longest < 2.3
            && off < 1e-3
            && says
            && as_filed
            && pictured,
    ));

    let lines = |run: &HeadlessFrames| copies(run, view(run).outline.lines()).len();
    let (before, far) = (lines(run), view(run).eye.orbit.distance);
    press(run, KeyCode::KeyU);
    let held = view(run).eye.orbit.distance > far;
    let drawn = (lines(run), hud(run).contains("box 45 × 45 × 45 Å"));
    press(run, KeyCode::KeyU);
    checks.push((
        "U draws its box, all of it in view, and takes it away",
        before == 0 && held && drawn == (12, true) && lines(run) == 0,
    ));
}

/// Goes a step back, as Ctrl+Z does.
pub fn undo(run: &mut HeadlessFrames) {
    if let Some(mut view) = run.world.get_resource_mut::<View>() {
        view.act(Action::Undo);
    }
    run.frame(1.0 / 60.0, view::update);
}

/// Frames until the run is measured and its plots are drawn.
fn measure(run: &mut HeadlessFrames) {
    run.frame(1.0 / 60.0, view::update);
    while plots::is_measuring(&run.world) {
        std::thread::sleep(std::time::Duration::from_millis(1));
        run.frame(1.0 / 60.0, view::update);
    }
    seconds(run, 0.1);
}

/// The plots of a run, in a window of their own: crambin drifting and turning for 101 frames, its first
/// eleven residues swinging out further and further.
fn plotted(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let (structure, path) = (dir.join("swing.pdb"), dir.join("swing.dcd"));
    write(
        &structure,
        include_str!("../../../core/tests/data/1crn.pdb"),
        0,
    );
    let mut world = World::new();
    let font = HeadlessFrames::font();
    if view::setup(&mut world, font, [Source::File(structure.into())]).is_err() {
        checks.push(("crambin is read to be measured", false));
        return;
    }
    crate::sequence::setup(&mut world, font);
    plots::setup(&mut world, font);
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.1);
    let places = view(&run).trajectory.frames.first().positions.clone();
    let swings = view(&run).polymer.backbones[0].residues[11].atoms.start as usize;
    let place = |k: i32, atom: usize| {
        let [x, y, mut z] = places[atom];
        z += if atom < swings {
            f64::from(k) * 0.1
        } else {
            0.0
        };
        let (sin, cos) = (f64::from(k) * 0.02).sin_cos();
        [x * cos - y * sin + f64::from(k) * 0.2, x * sin + y * cos, z]
    };
    write(&path, dcd_of(places.len(), 0, 101, place), 0);
    let opened = open(&mut run, &path, false).is_ok();

    // By what does not swing: that stays where it is, in every frame.
    let still = places.len() - 1;
    let strays = |run: &HeadlessFrames, atom: usize| {
        let t = &view(run).trajectory;
        let at = |k: usize| t.frames.at(k).positions[atom];
        gizmol_core::model::distance(at(0), at(100))
    };
    let drifts = strays(&run, still) > 5.0;
    let select = |run: &mut HeadlessFrames, text: &str| {
        let selected = {
            let mut view = run.world.get_resource_mut::<View>().expect("the view");
            view.select(text).is_ok()
        };
        run.frame(1.0 / 60.0, view::update);
        selected
    };
    let chosen = select(&mut run, "12-46");
    press(&mut run, KeyCode::KeyG);
    let laid = strays(&run, still) < 1e-3 && (strays(&run, 0) - 10.0).abs() < 1e-3;
    let says = hud(&run).contains("every frame laid over frame 1 by 35 alpha carbons of 12-46");
    undo(&mut run);
    let undone = strays(&run, still) > 5.0 && !hud(&run).contains("laid over");
    press(&mut run, KeyCode::KeyG);
    checks.push((
        "G lays every frame over the one shown by what is selected; undone, they move as they did",
        opened && drifts && chosen && laid && says && undone && strays(&run, still) < 1e-3,
    ));

    // The plots, of all of it: eleven residues of 46 ten ångström off at the end.
    press(&mut run, KeyCode::Escape);
    press(&mut run, KeyCode::KeyV);
    measure(&mut run);
    let shown = |run: &HeadlessFrames| plots::shown(&run.world).expect("the panel");
    let panel = shown(&run);
    let motion = panel.motion.clone();
    let measured = motion.is_some_and(|m| {
        let expected = (11.0_f64 / 46.0).sqrt() * 10.0;
        m.is_done()
            && m.atoms.atoms.len() == 46
            && (m.rmsd[100] - expected).abs() < 1e-3
            && m.rmsd[0] < 1e-3
            && (0..46).all(|k| (m.rmsf[k] > 2.5) == (k < 11) && (k < 11 || m.rmsf[k] < 1e-3))
    });
    let drawn = panel.columns.each_ref().map(|columns| {
        let shown = columns.iter().filter(|&&c| node_shown(&run, c));
        shown.count()
    });
    let wide = panel.areas.map(|(_, size)| size.x as usize);
    let says = text(&run, panel.said[0]);
    let described =
        says == "46 alpha carbons · every frame laid over frame 1 by 35 alpha carbons of 12-46";
    checks.push((
        "V plots each frame's RMSD and each residue's RMSF, over the sequence",
        node_shown(&run, panel.root) && measured && drawn == wide && wide[0] > 500 && described,
    ));

    // A click on the first goes to the frame there, and a drag on to the last; one on the second
    // picks the residue there. The camera stays where it is.
    let [frames, residues] = panel.areas;
    let at = |(corner, size): (Vec2, Vec2), along: f32| corner + size * Vec2::new(along, 0.5);
    let turned = view(&run).eye.orbit;
    click(&mut run, at(frames, 0.5));
    let gone = view(&run).frame() == 50 && text(&run, panel.said[1]).contains("frame 51 · 50 ps");
    let (from, to) = (at(frames, 0.5), at(frames, 1.1));
    point(&mut run, from);
    run.input.on_mouse_button_pressed(mouse::LEFT);
    run.frame(1.0 / 60.0, view::update);
    point(&mut run, to);
    run.frame(1.0 / 60.0, view::update);
    run.input.on_mouse_button_released(mouse::LEFT);
    run.frame(1.0 / 60.0, view::update);
    let dragged = view(&run).frame() == 100 && text(&run, panel.said[1]).starts_with("RMSD 4.89 Å");
    click(&mut run, at(residues, 9.0 / 45.0));
    let tenth = view(&run).polymer.backbones[0].residues[9].ca;
    let picked = view(&run).picks().atoms() == [tenth];
    let named = text(&run, panel.said[2]).ends_with("Å · ARG 10 CA, chain A");
    checks.push((
        "a click on the RMSD goes to its frame, a drag along it on; one on the RMSF picks its residue",
        gone && dragged && picked && named && view(&run).eye.orbit == turned,
    ));

    // The button beside the first has it of how compact each frame is, by all the atoms' masses, and
    // written as a table so; again, of the RMSD.
    let other = node_centre(&run, panel.other);
    click(&mut run, other);
    seconds(&mut run, 0.05);
    let compact = text(&run, panel.said[1]).starts_with("radius of gyration ");
    let wider = shown(&run).motion.is_some_and(|m| {
        let all = m
            .gyration
            .iter()
            .all(|radius| radius.is_finite() && *radius > 5.0);
        all && m.gyration.len() == 101 && m.gyration[100] > m.gyration[0] + 0.5
    });
    let still_drawn = {
        let columns = &shown(&run).columns[0];
        columns.iter().filter(|&&c| node_shown(&run, c)).count() == wide[0]
    };
    let table = node_centre(&run, panel.tables[0]);
    click(&mut run, table);
    let written = std::fs::read_to_string(dir.join("swing-gyration.csv")).unwrap_or_default();
    let lines: Vec<&str> = written.lines().collect();
    let listed = lines.len() == 102 && lines[0] == "frame,time (ps),radius of gyration (Å)";
    let asked = does(&mut run, dir, "follow-gyration protein into rg.csv").is_ok();
    until_written(&mut run);
    let same = std::fs::read_to_string(dir.join("rg.csv")).is_ok_and(|table| table == written);
    click(&mut run, other);
    seconds(&mut run, 0.05);
    let back = text(&run, panel.said[1]).starts_with("RMSD ");
    checks.push((
        "the plot of the frames is of each one's radius of gyration too, which follow-gyration has as a table",
        compact && wider && still_drawn && listed && asked && same && back,
    ));

    // What is selected then measured instead, and the numbers written as a table.
    seconds(&mut run, 0.05);
    let again = node_centre(&run, panel.again);
    click(&mut run, again);
    measure(&mut run);
    let of = shown(&run)
        .motion
        .map(|m| (m.atoms.atoms.len(), m.rmsd[100]));
    let instead = of.is_some_and(|(count, rmsd)| count > 3 && (rmsd - 10.0).abs() < 1e-3);
    let table = node_centre(&run, panel.tables[0]);
    click(&mut run, table);
    let written = std::fs::read_to_string(dir.join("swing-rmsd.csv")).unwrap_or_default();
    let lines: Vec<&str> = written.lines().collect();
    let listed = lines.len() == 102
        && lines[0] == "frame,time (ps),RMSD (Å)"
        && lines[101].ends_with(",10.0000")
        && hud(&run).contains("swing-rmsd.csv");
    press(&mut run, KeyCode::KeyV);
    run.frame(1.0 / 60.0, view::update);
    checks.push((
        "what is selected is measured instead, its numbers written as a table; V takes the plots away",
        instead && listed && !node_shown(&run, panel.root) && shown(&run).motion.is_none(),
    ));
    shared(&mut run, checks);
}

/// How much of the same run each contact of the residues that swing is there.
fn shared(run: &mut HeadlessFrames, checks: &mut Vec<(&'static str, bool)>) {
    let act = |run: &mut HeadlessFrames, action: Action| {
        if let Some(mut view) = run.world.get_resource_mut::<View>() {
            view.act(action);
        }
        view::make_ready(&mut run.world);
    };
    if let Some(mut view) = run.world.get_resource_mut::<View>() {
        view.select("1-11").expect("there are eleven");
    }
    press(run, KeyCode::Home);
    act(run, Action::Share);
    let written = |run: &HeadlessFrames| -> Vec<String> {
        let view = view(run);
        let written = view.notes.written().iter();
        written.map(|(text, _)| text.clone()).collect()
    };
    let first = written(run);
    // They swing out of the first frame's hydrogen bonds, and come by others.
    let parts = |text: &String| text.trim_end_matches('%').parse::<usize>().ok();
    let shares: Vec<usize> = first.iter().filter_map(parts).collect();
    let said = hud(run).contains("percent: in how many of the 101 frames each is there");
    press(run, KeyCode::End);
    let last = written(run);
    let given = run.world.get_resource_mut::<View>();
    let given = given.is_some_and(|mut view| view.shares().is_some());
    act(run, Action::Share);
    press(run, KeyCode::Home);
    let none = written(run).is_empty() && !view(run).contacts.is_empty();
    checks.push((
        "Ctrl+X writes beside each contact in how much of the run it is there, and takes it away",
        shares.len() == first.len()
            && shares.len() > 4
            && shares.iter().all(|share| (1..100).contains(share))
            && said
            && last.len() > 1
            && last != first
            && given
            && none,
    ));
}

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let dir = dir.join("simulation");
    let made = std::fs::create_dir_all(&dir).is_ok();
    let structure = dir.join("md.pdb");
    write(
        &structure,
        include_str!("../../../core/tests/data/1crn.pdb"),
        0,
    );
    let mut world = World::new();
    let font = HeadlessFrames::font();
    if !made || view::setup(&mut world, font, [Source::File(structure.into())]).is_err() {
        checks.push(("crambin is read to be moved", false));
        return;
    }
    let mut run = HeadlessFrames::new(world);
    seconds(&mut run, 0.1);
    let places = view(&run).trajectory.frames.first().positions.clone();
    let (first, then, other) = (
        dir.join("md.dcd"),
        dir.join("md2.dcd"),
        dir.join("other.dcd"),
    );
    write(&first, dcd(&places, 0, 5), 0);
    write(&then, dcd(&places, 5, 3), 0);
    write(&other, dcd(&places[1..], 0, 5), 0);

    // Over the structure that is open, as it is drawn.
    press(&mut run, KeyCode::KeyC);
    let opened = open(&mut run, &first, false).is_ok();
    press(&mut run, KeyCode::End);
    let says = hud(&run);
    checks.push((
        "a run opens over its structure, whose colours stay: its frames, and when each was",
        opened
            && view(&run).trajectory.frames.count() == 5
            && view(&run).scene.look().1 == Colouring::Chain
            && (moved(&run, &places) - 0.4).abs() < 1e-5
            && [
                "md.pdb + md.dcd · 327 atoms",
                "frame 5/5",
                "4 ps · step 2000",
            ]
            .iter()
            .all(|said| says.contains(said)),
    ));

    // A simulation still running: what it writes is followed from the last frame.
    write(&first, dcd(&places, 0, 9), 1);
    seconds(&mut run, 2.0);
    let followed = view(&run).frame() == 8 && (moved(&run, &places) - 0.8).abs() < 1e-5;
    let cut = dcd(&places, 0, 10);
    write(&first, &cut[..cut.len() - 100], 2);
    seconds(&mut run, 2.0);
    checks.push((
        "a run is followed as it grows, and a frame half written is waited for",
        followed && view(&run).trajectory.frames.count() == 9 && view(&run).frame() == 8,
    ));

    // Its next part after it, taken back again; and one of other atoms, which changes nothing.
    let beside = open(&mut run, &then, true).is_ok();
    let both = view(&run).trajectory.frames.count();
    let refused = open(&mut run, &other, false);
    let refused = refused.is_err_and(|e| e.contains("326 atoms, and ") && e.contains("of 327"));
    let stays = view(&run).trajectory.frames.count() == 12;
    let mut undone = Vec::new();
    for _ in 0..2 {
        undo(&mut run);
        undone.push(view(&run).trajectory.frames.count());
    }
    checks.push((
        "a run's next part goes after it, one of other atoms is refused, and both are undone",
        beside && both == 12 && refused && stays && undone == [9, 1],
    ));
    boxed(&mut run, &dir, checks);
    plotted(&dir, checks);
}
