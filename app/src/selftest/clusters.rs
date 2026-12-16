//! The clusters of a run (`clusters`), in a window of their own: crambin in ten frames that each drift, its
//! first residues where they belong in six, out to one side in three, and to another in the last.

use crate::clusters;

use super::*;

/// Crambin in those frames, as a file of models.
fn models() -> String {
    let crambin = include_str!("../../../core/tests/data/1crn.pdb");
    let atoms: Vec<&str> = (crambin.lines().filter(|l| l.starts_with("ATOM"))).collect();
    let model = |k: usize| {
        let out = match k {
            0..6 => 0.0,
            6..9 => 12.0,
            _ => -20.0,
        };
        let moved = atoms.iter().map(|line| {
            let number: usize = line[22..26].trim().parse().expect("a number");
            let at = |from: usize| line[from..from + 8].trim().parse::<f64>().expect("a place");
            let x = at(30) + 3.0 * k as f64 + if number < 12 { out } else { 0.0 };
            // (and each a little off)
            let y = at(38) + 0.02 * ((number * (k + 1)) % 7) as f64;
            format!("{}{x:8.3}{y:8.3}{}\n", &line[..30], &line[46..])
        });
        format!("MODEL {:8}\n{}ENDMDL\n", k + 1, moved.collect::<String>())
    };
    (0..10).map(model).collect()
}

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let path = dir.join("drift.pdb");
    write(&path, models(), 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    if view::setup(&mut world, font, [Source::File(path.into())]).is_err() {
        checks.push(("crambin's frames are read to be clustered", false));
        return;
    }
    sequence::setup(&mut world, font);
    crate::bends::setup(&mut world, font);
    clusters::setup(&mut world, font);
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.1);
    let shown = |run: &HeadlessFrames| clusters::shown(&run.world).expect("the panel");
    let is_shown = |run: &HeadlessFrames| node_shown(run, shown(run).root);
    let compared = |run: &mut HeadlessFrames| {
        run.frame(1.0 / 60.0, view::update);
        while clusters::is_measuring(&run.world) {
            std::thread::sleep(std::time::Duration::from_millis(1));
            run.frame(1.0 / 60.0, view::update);
        }
        seconds(run, 0.1);
    };
    let sizes = |run: &HeadlessFrames| {
        let clusters = shown(run).clusters.expect("compared");
        let sizes = clusters.each.iter().map(|c| c.members.len());
        sizes.collect::<Vec<_>>()
    };

    // Within what is found, and then so far that all are alike.
    let before = is_shown(&run);
    let done = does(&mut run, dir, "clusters all within 1").is_ok();
    compared(&mut run);
    let now = shown(&run);
    let three = sizes(&run);
    let said = now.said.map(|node| text(&run, node));
    let lines = now.lines.map(|node| node_shown(&run, node));
    let more = node_centre(&run, now.more);
    click(&mut run, more);
    let further = text(&run, now.within);
    let all = does(&mut run, dir, "clusters all within 30").is_ok();
    compared(&mut run);
    let one = sizes(&run);
    let again = does(&mut run, dir, "clusters all").is_ok();
    compared(&mut run);
    checks.push((
        "clusters has the frames that are alike together, within a distance given, changed or found",
        !before
            && done
            && is_shown(&run)
            && three == [6, 3, 1]
            && said[0].starts_with("60.0 %, 6 frames · frame ")
            && said[2] == "10.0 %, 1 frame · frame 10 stands for itself"
            && lines == [true, true, true, false, false]
            && further != "within 1 Å"
            && all
            && one == [10]
            && again
            && sizes(&run) == [6, 3, 1],
    ));

    // A cluster's line goes to its middle, the square to the frame along it; and what stands for them is
    // drawn at once, and no more.
    let now = shown(&run);
    let middles = now.clusters.as_ref().expect("compared").each.clone();
    let second = node_centre(&run, now.lines[1]);
    click(&mut run, second);
    let gone = view(&run).frame() == middles[1].middle && (6..9).contains(&middles[1].middle);
    let (corner, size) = now.square;
    click(&mut run, corner + size * Vec2::new(0.35, 0.8));
    let along = view(&run).frame();
    let at_once = node_centre(&run, now.at_once);
    click(&mut run, at_once);
    seconds(&mut run, 0.1);
    let together = view(&run).trajectory.structures.len();
    let stays = is_shown(&run) && sizes(&run) == [6, 3, 1];
    click(&mut run, at_once);
    seconds(&mut run, 0.1);
    let apart = view(&run).trajectory.frames.count();
    checks.push((
        "a cluster's line goes to the frame that stands for it, and those are drawn at once",
        gone && along == 3 && together == 3 && stays && apart == 10 && is_shown(&run),
    ));

    let other = does(&mut run, dir, "ramachandran on").is_ok();
    let gives_way = !is_shown(&run);
    let back = does(&mut run, dir, "clusters all").is_ok();
    compared(&mut run);
    let close = node_centre(&run, shown(&run).close);
    click(&mut run, close);
    seconds(&mut run, 0.05);
    let closed = !is_shown(&run);
    let dna = dir.join("clusters-dna.pdb");
    write(&dna, include_str!("../../../core/tests/data/1bna.pdb"), 0);
    let opened = open(&mut run, &dna, false).is_ok();
    checks.push((
        "the clusters give way to another plot; × closes them; and of one frame there are none",
        other
            && gives_way
            && back
            && closed
            && opened
            && does(&mut run, dir, "clusters all").is_err(),
    ));
}
