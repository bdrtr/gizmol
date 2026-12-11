//! A simulation's run opened over its structure, and followed as it is written.

use gizmol_core::colour::Colouring;

use crate::history::Way;
use crate::models::Models;

use super::*;

/// A DCD file as NAMD writes it: `frames` of them from step `from`, the atoms at `places` moved
/// along x by a tenth of an ångström a frame.
fn dcd(places: &[[f64; 3]], from: i32, frames: i32) -> Vec<u8> {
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
    let atoms = (places.len() as i32).to_le_bytes().to_vec();
    let mut file = [record(head), record(title), record(atoms)].concat();
    for k in from..from + frames {
        for axis in 0..3 {
            let moved = if axis == 0 { f64::from(k) * 0.1 } else { 0.0 };
            let one = |p: &[f64; 3]| ((p[axis] + moved) as f32).to_le_bytes();
            file.extend(record(places.iter().flat_map(one).collect()));
        }
    }
    file
}

/// How far along x the first atom is, in the frame shown, from where it is in `places`, Å.
fn moved(run: &HeadlessFrames, places: &[[f64; 3]]) -> f64 {
    let now = view(run).trajectory.frames.at(view(run).frame);
    now.positions[0][0] - places[0][0]
}

/// Crambin as a simulation's program writes it, in a box of 45 Å each way that it has drifted over
/// the faces of.
fn broken(text: &str) -> String {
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
    if let Some(mut view) = run.world.get_resource_mut::<View>() {
        view.go(Way::Back);
    }
    run.frame(1.0 / 60.0, view::update);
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
    let (before, far) = (lines(run), view(run).orbit.distance);
    press(run, KeyCode::KeyU);
    let held = view(run).orbit.distance > far;
    let drawn = (lines(run), hud(run).contains("box 45 × 45 × 45 Å"));
    press(run, KeyCode::KeyU);
    checks.push((
        "U draws its box, all of it in view, and takes it away",
        before == 0 && held && drawn == (12, true) && lines(run) == 0,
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
    let followed = view(&run).frame == 8 && (moved(&run, &places) - 0.8).abs() < 1e-5;
    let cut = dcd(&places, 0, 10);
    write(&first, &cut[..cut.len() - 100], 2);
    seconds(&mut run, 2.0);
    checks.push((
        "a run is followed as it grows, and a frame half written is waited for",
        followed && view(&run).trajectory.frames.count() == 9 && view(&run).frame == 8,
    ));

    // Its next part after it, taken back again; and one of other atoms, which changes nothing.
    let beside = open(&mut run, &then, true).is_ok();
    let both = view(&run).trajectory.frames.count();
    let refused = open(&mut run, &other, false);
    let refused = refused.is_err_and(|e| e.contains("326 atoms, and ") && e.contains("of 327"));
    let stays = view(&run).trajectory.frames.count() == 12;
    let mut undone = Vec::new();
    for _ in 0..2 {
        if let Some(mut view) = run.world.get_resource_mut::<View>() {
            view.go(Way::Back);
        }
        run.frame(1.0 / 60.0, view::update);
        undone.push(view(&run).trajectory.frames.count());
    }
    checks.push((
        "a run's next part goes after it, one of other atoms is refused, and both are undone",
        beside && both == 12 && refused && stays && undone == [9, 1],
    ));
    boxed(&mut run, &dir, checks);
}
