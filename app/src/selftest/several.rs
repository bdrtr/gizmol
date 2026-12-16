//! Several structures at once: crambin, the same turned and moved aside, and DNA.

use super::*;

const CRAMBIN: &str = include_str!("../../../core/tests/data/1crn.pdb");

/// A PDB file's text with each atom a quarter turn about z from where it was, and `aside` Å along x.
fn turned(text: &str, aside: f64) -> String {
    let line = |line: &str| {
        if !line.starts_with("ATOM") && !line.starts_with("HETATM") {
            return format!("{line}\n");
        }
        let at = |k: usize| line[30 + 8 * k..38 + 8 * k].trim().parse::<f64>().unwrap();
        let (x, y, z) = (aside - at(1), at(0), at(2));
        format!("{}{x:8.3}{y:8.3}{z:8.3}{}\n", &line[..30], &line[54..])
    };
    text.lines().map(line).collect()
}

/// How far apart, Å, the atoms of crambin and of the other in its place are at the most.
fn apart(run: &HeadlessFrames) -> f64 {
    let view = view(run);
    let frame = view.trajectory.frames.first();
    let (one, two) = frame.positions.split_at(327);
    let pairs = one.iter().zip(two);
    pairs
        .map(|(a, b)| gizmol_core::model::distance(*a, *b))
        .fold(0.0, f64::max)
}

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let files = ["one.pdb", "two.pdb", "strands.pdb"].map(|name| dir.join(name));
    write(&files[0], CRAMBIN, 0);
    write(&files[1], turned(CRAMBIN, 40.0), 0);
    let dna = include_str!("../../../core/tests/data/1bna.pdb");
    write(&files[2], dna, 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    if view::setup(&mut world, font, [Source::File(files[0].clone().into())]).is_err() {
        checks.push(("the first of several is read", false));
        return;
    }
    sequence::setup(&mut world, font);
    parts::setup(&mut world, font);
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.1);

    // Some of the first drawn another way; then another beside it, in the style of everything.
    if let Some(mut v) = run.world.get_resource_mut::<View>() {
        v.select("5-10").expect("there are such residues");
    }
    press(&mut run, KeyCode::Digit3);
    let (alone, sticks) = (ribbon_vertices(&run), copies(&run, sets(&run).1).len());
    let opened = open(&mut run, &files[1], true).is_ok();
    seconds(&mut run, 0.1);
    let parts = |run: &HeadlessFrames| -> Vec<String> {
        let view = view(run);
        let parts = view.scene.parts.iter();
        parts.map(|part| part.of.text().to_string()).collect()
    };
    let called = |run: &HeadlessFrames| -> Vec<String> {
        let view = view(run);
        let models = view.models().each().iter();
        models.map(|m| m.called.clone()).collect()
    };
    checks.push((
        "a file added beside another: both drawn, what was drawn another way still the first's",
        opened
            && called(&run) == ["one", "two"]
            && view(&run).trajectory.elements.len() == 2 * 327
            && ribbon_vertices(&run) > alone
            && sticks > 0
            && copies(&run, sets(&run).1).len() == sticks
            && parts(&run) == ["all", "structure one and (5-10)"]
            && hud(&run).starts_with("one.pdb, two.pdb · 654 atoms · "),
    ));

    // The list of the structures, on the right: a click selects one, a second lets it go. The
    // chains of both in the sequence panel, told apart.
    let selected = |run: &HeadlessFrames| {
        let view = view(run);
        let found = view.selected();
        found.map(|f| (f.of.text().to_string(), f.set.residues))
    };
    press(&mut run, KeyCode::Escape);
    let click_row = |run: &mut HeadlessFrames, k: usize, close: bool| {
        seconds(run, 0.05);
        let Some((row, button)) = parts::structure(&run.world, k) else {
            return;
        };
        let at = node_centre(run, if close { button } else { row });
        click(run, at);
        seconds(run, 0.05);
    };
    click_row(&mut run, 1, false);
    let second = selected(&run);
    click_row(&mut run, 1, false);
    let chains = sequence::shown(&run.world).expect("the panel").chains;
    checks.push((
        "a click on a structure in the list selects it, a second lets it go",
        second == Some(("structure two".into(), 46))
            && selected(&run).is_none()
            && chains.len() == 2
            && chains[1].structure == 1,
    ));

    // M lays the second over the first, and says how near they come; its file read again, it is
    // laid over it again; M again, and it is where its file has it.
    let before = apart(&run);
    press(&mut run, KeyCode::KeyM);
    let laid = apart(&run);
    let said = hud(&run).contains("two over one: RMSD 0.00 Å over 46 residues (chain A on A)\n");
    write(&files[1], turned(CRAMBIN, -25.0), 2);
    seconds(&mut run, 1.5);
    let again = apart(&run);
    press(&mut run, KeyCode::KeyM);
    checks.push((
        "M lays the second over the first, and follows its file there; M again puts it back",
        before > 20.0 && laid < 0.01 && said && again < 0.01 && apart(&run) > 20.0,
    ));

    // With some of the first selected it is laid by that, and said so; with words that neither has any of,
    // it stays where it was and that is said.
    if let Some(mut v) = run.world.get_resource_mut::<View>() {
        v.select("structure one and 5-10")
            .expect("there are such residues");
    }
    press(&mut run, KeyCode::KeyM);
    let by_some =
        "two over one by structure one and 5-10: RMSD 0.00 Å over 6 residues (chain A on A)\n";
    let laid = apart(&run) < 0.05 && hud(&run).contains(by_some);
    press(&mut run, KeyCode::KeyM);
    let back = apart(&run) > 20.0;
    let wrong = does(&mut run, dir, "superpose by chain Q");
    let kept = apart(&run) > 20.0 && view(&run).models().superposed().is_none();
    press(&mut run, KeyCode::Escape);
    checks.push((
        "M lays it by what is selected, if anything is; what neither has any of moves nothing",
        laid && back
            && kept
            && wrong.is_err_and(|why| why.contains("nothing in either is chain Q")),
    ));

    // DNA has no chain to lay on a protein's, and is said to have none. Closed, what is drawn
    // goes back to two; then the first is, and the part that was of it alone goes with it.
    press(&mut run, KeyCode::KeyM);
    let opened = open(&mut run, &files[2], true).is_ok();
    let three = called(&run) == ["one", "two", "strands"];
    let refused = hud(&run).contains("strands is not laid over one: they have");
    click_row(&mut run, 2, true);
    let two = called(&run) == ["one", "two"] && parts(&run).len() == 2;
    click_row(&mut run, 0, true);
    checks.push((
        "what cannot be laid over the first is said; one closed takes its parts with it",
        opened
            && three
            && refused
            && two
            && called(&run) == ["two"]
            && parts(&run) == ["all"]
            && view(&run).trajectory.elements.len() == 327
            && hud(&run).starts_with("two.pdb · 327 atoms · ")
            && parts::structure(&run.world, 0).is_none(),
    ));
}
