//! Residues in several conformations: the first of each, and every one of them.

use super::*;

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let file = dir.join("conformations.pdb");
    let text = include_str!("../../../core/tests/data/1ejg_19-27.pdb");
    write(&file, text, 0);
    let count = |letters: &str| {
        let lines = text.lines().filter(|line| line.starts_with("ATOM"));
        lines.filter(|line| letters.contains(&line[16..17])).count()
    };
    let mut world = World::new();
    let font = HeadlessFrames::font();
    if view::setup(&mut world, font, [Source::File(file.into())]).is_err() {
        checks.push(("residues in several conformations are read", false));
        return;
    }
    world.insert_resource(gizmo::core::window::WindowInfo {
        width: 1280.0,
        height: 800.0,
    });
    let mut run = HeadlessFrames::new(world);
    seconds(&mut run, 0.1);
    press(&mut run, KeyCode::Digit1);
    let drawn = |run: &HeadlessFrames| counts(run).0;
    let place = |run: &HeadlessFrames| {
        let pose = view(run).pose();
        (pose.centre, pose.orbit.distance)
    };
    let bonds = |run: &HeadlessFrames| view(run).bonds.len();

    let first = (drawn(&run), bonds(&run), place(&run));
    let said = hud(&run);
    press(&mut run, KeyCode::Digit0);
    let every = (drawn(&run), bonds(&run), place(&run));
    checks.push((
        "0 shows every conformation of the residues that have several, from the same side",
        first.0 == count(" A")
            && said.contains("4 residues in several conformations, the first of each · 0: all")
            && every.0 == count(" ABC")
            && every.1 > first.1
            && every.2 == first.2
            && hud(&run).contains("4 residues in all their conformations · 0: the first"),
    ));

    // One of them seen by hiding the others; an atom of it says which it is.
    let hide = |run: &mut HeadlessFrames, text: &str| {
        if let Some(mut v) = run.world.get_resource_mut::<View>() {
            v.select(text).expect("there are some");
            v.act(Action::Hide);
        }
        seconds(run, 0.1);
        drawn(run)
    };
    let second = hide(&mut run, "alt A, C");
    let alone = hide(&mut run, "alt none");
    let labels = view(&run).trajectory.labels.clone();
    let atom = labels.iter().position(|l| l.alternate == Some('B'));
    click_atom(&mut run, atom.expect("there is one") as u32);
    let said = hud(&run);
    let picked = view(&run).picks.atoms().first().copied();
    let is_said = picked.is_some_and(|i| {
        let label = &labels[i as usize];
        let part = view(&run).trajectory.occupancies[i as usize];
        label.alternate == Some('B')
            && said.contains(&format!("  {label}  #"))
            && said.contains(&format!("  occupancy {part:.2}  "))
    });
    checks.push((
        "one of them alone, the others hidden by their letters, and an atom picked says its own",
        (second, alone) == (count(" B"), count("B")) && is_said,
    ));

    press(&mut run, KeyCode::Digit0);
    let again = hud(&run).contains("the first of each · 0: all");
    if let Some(mut v) = run.world.get_resource_mut::<View>() {
        v.act(Action::Undo);
    }
    seconds(&mut run, 0.1);
    let undone = drawn(&run) == count("B");
    checks.push((
        "0 again shows the first of each; undone, all of them",
        again && undone && hud(&run).contains("in all their conformations"),
    ));
}
