//! Names written on the molecule and measurements that stay: over crambin, then over a molecule
//! that moves.

use super::*;

/// What is written on the molecule.
fn written(run: &HeadlessFrames) -> Vec<String> {
    let view = view(run);
    let written = view.notes.written().iter();
    written.map(|(text, _)| text.clone()).collect()
}

fn dashes(run: &HeadlessFrames) -> usize {
    copies(run, view(run).notes.dashes()).len()
}

fn select(run: &mut HeadlessFrames, text: &str) {
    if let Some(mut v) = run.world.get_resource_mut::<View>() {
        v.select(text).expect(text);
    }
}

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let (protein, moving) = (dir.join("named.pdb"), dir.join("named.xyz"));
    let crambin = include_str!("../../../core/tests/data/1crn.pdb");
    write(&protein, crambin, 0);
    let stretch = samples::water_stretch(24);
    write(&moving, xyz::write(&stretch), 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    if view::setup(&mut world, font, [Source::File(protein.into())]).is_err() {
        checks.push(("crambin is read to be named", false));
        return;
    }
    parts::setup(&mut world, font);
    world.insert_resource(gizmo::core::window::WindowInfo {
        width: 1280.0,
        height: 800.0,
    });
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.1);

    // I: the residues' names, the atoms', none. With nothing selected it takes all away.
    press(&mut run, KeyCode::KeyI);
    let nothing = written(&run).is_empty() && hud(&run).contains("select what to name first");
    select(&mut run, "3, 10");
    press(&mut run, KeyCode::Digit3);
    press(&mut run, KeyCode::KeyI);
    let residues = written(&run) == ["Cys3", "Arg10"];
    press(&mut run, KeyCode::KeyI);
    let atoms = written(&run).len() == 17 && written(&run)[5] == "SG";
    press(&mut run, KeyCode::KeyI);
    let none = written(&run).is_empty();
    press(&mut run, KeyCode::KeyI);
    press(&mut run, KeyCode::Escape);
    let stays = written(&run).len() == 2;
    press(&mut run, KeyCode::KeyI);
    checks.push((
        "I writes what is selected's residue names, then its atoms', then none; all gone with nothing",
        nothing && residues && atoms && none && stays && written(&run).is_empty(),
    ));

    // K keeps what is measured between the atoms picked: two at once, each with its line, its
    // value on the molecule and a row in the list, which turns it off and takes it away.
    press(&mut run, KeyCode::KeyK);
    let refused = dashes(&run) == 0 && hud(&run).contains("pick two to four atoms first");
    let pick = |run: &mut HeadlessFrames, atoms: &[u32]| {
        if let Some(mut v) = run.world.get_resource_mut::<View>() {
            atoms.iter().for_each(|&atom| v.picks.click(Some(atom)));
        }
        press(run, KeyCode::KeyK);
    };
    pick(&mut run, &[1, 20]);
    let one = dashes(&run);
    pick(&mut run, &[1, 20, 300]);
    seconds(&mut run, 0.05);
    let text_of = |run: &HeadlessFrames, node: Entity| text(run, node);
    let values = written(&run);
    let rows = [0, 1].map(|k| parts::measure(&run.world, k));
    let listed = rows[0].is_some_and(|[_, _, value, _]| text_of(&run, value) == values[0])
        && rows[1].is_some_and(|[_, _, value, _]| text_of(&run, value) == values[1])
        && values[0].ends_with(" Å")
        && values[1].ends_with('°');
    let both = dashes(&run);
    let click_node = |run: &mut HeadlessFrames, k: usize, which: usize| {
        if let Some(nodes) = parts::measure(&run.world, k) {
            let at = node_centre(run, nodes[which]);
            click(run, at);
            seconds(run, 0.05);
        }
    };
    click_node(&mut run, 1, 1);
    let off = dashes(&run) == one && written(&run).len() == 1;
    click_node(&mut run, 1, 1);
    click_node(&mut run, 0, 3);
    checks.push((
        "K keeps a measurement, with others; the list turns it off and takes it away",
        refused
            && one > 0
            && both > one
            && listed
            && view(&run).picks.atoms().is_empty()
            && off
            && written(&run) == [values[1].clone()]
            && parts::measure(&run.world, 1).is_none(),
    ));

    // Over a trajectory, its value is the frame's.
    let opened = open(&mut run, &moving, false).is_ok();
    pick(&mut run, &[0, 1]);
    let value = |frame: usize| format!("{:.2} Å", distance(&stretch, frame, 0, 1));
    let first = written(&run) == [value(0)];
    press(&mut run, KeyCode::End);
    checks.push((
        "a measurement kept follows the frames",
        opened && first && value(0) != value(23) && written(&run) == [value(23)],
    ));
}
