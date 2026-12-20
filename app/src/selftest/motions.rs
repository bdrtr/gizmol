//! The motions a run mostly makes (`pca`), in a window of their own: crambin in nine frames, its first twelve
//! amino acids from 4 Å to one side to 4 Å to the other, and its last six a little up and down beside.

use crate::motions;

use super::*;

/// Crambin in those frames, as a file of models.
fn models() -> String {
    let crambin = include_str!("../../../core/tests/data/1crn.pdb");
    let atoms: Vec<&str> = (crambin.lines().filter(|l| l.starts_with("ATOM"))).collect();
    let model = |k: usize| {
        let moved = atoms.iter().map(|line| {
            let number: usize = line[22..26].trim().parse().expect("a number");
            let at = |from: usize| line[from..from + 8].trim().parse::<f64>().expect("a place");
            let x = at(30) + if number <= 12 { k as f64 - 4.0 } else { 0.0 };
            let y = at(38)
                + if number > 40 {
                    0.3 * ((k * 5) % 3) as f64
                } else {
                    0.0
                };
            format!("{}{x:8.3}{y:8.3}{}\n", &line[..30], &line[46..])
        });
        format!("MODEL {:8}\n{}ENDMDL\n", k + 1, moved.collect::<String>())
    };
    (0..9).map(model).collect()
}

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let dir = &dir.join("motions");
    let made = std::fs::create_dir_all(dir).is_ok();
    let path = dir.join("sways.pdb");
    write(&path, models(), 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    let opens = view::setup(&mut world, font, [Source::File(path.into())]).is_ok();
    if !made || !opens {
        checks.push(("crambin's frames are read for their motions", false));
        return;
    }
    sequence::setup(&mut world, font);
    crate::bends::setup(&mut world, font);
    motions::setup(&mut world, font);
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.1);
    let shown = |run: &HeadlessFrames| motions::shown(&run.world).expect("the panel");
    let is_shown = |run: &HeadlessFrames| node_shown(run, shown(run).root);
    let gone_through = |run: &mut HeadlessFrames| {
        run.frame(1.0 / 60.0, view::update);
        while motions::is_measuring(&run.world) {
            std::thread::sleep(std::time::Duration::from_millis(1));
            run.frame(1.0 / 60.0, view::update);
        }
        seconds(run, 0.1);
    };

    // One motion is nearly all of it: the twelve that go from side to side.
    let before = is_shown(&run);
    let asked = does(&mut run, dir, "pca all").is_ok();
    gone_through(&mut run);
    let modes = shown(&run).modes;
    let found = modes.as_ref().is_some_and(|modes| {
        let along = &modes.each[0].along;
        modes.atoms.len() == 46
            && modes.frames == (0..9).collect::<Vec<_>>()
            && modes.share(0) > 0.9
            && modes.share(0) + modes.share(1) > 0.99
            && (along[8] - along[0]).abs() > 20.0
            && along
                .windows(2)
                .all(|two| (two[1] - two[0]).signum() == (along[8] - along[0]).signum())
    });
    let said = text(&run, shown(&run).said);
    let listed = text(&run, shown(&run).lines[0]);
    let told = said == "of 46 alpha carbons, over frame 1" && listed.contains("% of the motion, ");
    checks.push((
        "pca finds the motions a run mostly makes, and how much of all its motion each is",
        !before && asked && is_shown(&run) && found && told,
    ));

    // A click on a motion draws it on the molecule as arrows, the longest 7 Å; again, no more. A press on a
    // dot of the square goes to its frame.
    let first = node_centre(&run, shown(&run).lines[0]);
    click(&mut run, first);
    settle(&mut run);
    let drawn = {
        let view = view(&run);
        let arrows = view.arrows();
        let long = |way: &[f64; 3]| way.iter().map(|v| v * v).sum::<f64>().sqrt();
        let mesh = run.world.query::<&MeshData>();
        arrows.is_some_and(|arrows| {
            // (laid over one another, what stands still goes the other way, less far)
            let lengths: Vec<f64> = arrows.ways.iter().map(long).collect();
            let longest = lengths.iter().copied().fold(0.0, f64::max);
            let least_moving = lengths[..12].iter().copied().fold(f64::INFINITY, f64::min);
            let most_still = lengths[12..40].iter().copied().fold(0.0, f64::max);
            let sideways = arrows.ways[..12]
                .iter()
                .all(|way| way[0].abs() > 0.9 * long(way));
            arrows.atoms.len() == 46
                && (longest - 7.0).abs() < 1e-9
                && least_moving > 1.3 * most_still
                && sideways
        }) && mesh.get(view.drawing.arrows()).is_some()
    };
    click(&mut run, first);
    settle(&mut run);
    let gone = view(&run).arrows().is_none();
    let (corner, size) = shown(&run).square;
    // (the last frame is at one end of the first motion, in the middle of the second)
    let ends = [0.05, 0.95].map(|x| corner + size * Vec2::new(x, 0.5));
    let mut went = Vec::new();
    for end in ends {
        for dy in [-0.06, -0.03, 0.0, 0.03, 0.06] {
            click(&mut run, end + Vec2::new(0.0, dy * size.y));
        }
        went.push(view(&run).frame());
    }
    went.sort_unstable();
    checks.push((
        "a click on a motion draws it as arrows on the molecule; a press on the square goes to the frame there",
        drawn && gone && went == [0, 8],
    ));

    // The frames that lie along a motion, written and, from the panel, shown as a run; and the tables.
    let written = does(&mut run, dir, "mode 1 of all into swing.pdb with 4 steps").is_ok();
    until_written(&mut run);
    let swing = gizmol_core::formats::read(&dir.join("swing.pdb"));
    let swing = swing.is_ok_and(|t| t.frames.count() == 8 && t.elements.len() == 327);
    let tables = does(&mut run, dir, "modes all into m.csv").is_ok();
    until_written(&mut run);
    let along = does(&mut run, dir, "follow-modes all into a.csv").is_ok();
    until_written(&mut run);
    let read = |name: &str| std::fs::read_to_string(dir.join(name)).unwrap_or_default();
    let (m, a) = (read("m.csv"), read("a.csv"));
    let tabled = m.starts_with("mode,variance (Å²),% of the motion,% so far\n1,")
        && a.starts_with("frame,mode 1 (Å),mode 2 (Å)")
        && a.lines().count() == 10;
    let play = node_centre(&run, shown(&run).play);
    click(&mut run, play);
    until_written(&mut run);
    settle(&mut run);
    let played = {
        let view = view(&run);
        view.models().names().starts_with("sways-mode-1-") && view.trajectory.frames.count() > 8
    };
    let dna = dir.join("motions-dna.pdb");
    write(&dna, include_str!("../../../core/tests/data/1bna.pdb"), 0);
    let opened = open(&mut run, &dna, false).is_ok();
    checks.push((
        "the frames along a motion are written as a run, and played from the panel; the motions are tables too",
        written && swing && tables && along && tabled && played && opened
            && does(&mut run, dir, "pca all").is_err(),
    ));
}
