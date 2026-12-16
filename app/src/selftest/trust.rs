//! The predicted aligned error of a prediction (`pae`), in a window of its own: crambin as if it were one,
//! of two halves that are each sure of themselves and not of one another.

use crate::trust;

use super::*;

/// The error of residue `of` laid by residue `by`: small within a half, large between the two, and more
/// so laid by the second.
fn error(by: usize, of: usize) -> f32 {
    match (by < 20, of < 20) {
        (true, true) | (false, false) => (by.abs_diff(of) as f32 * 0.1).min(2.0),
        (true, false) => 20.0,
        (false, true) => 24.5,
    }
}

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    // Named as ColabFold names the two.
    let path = dir.join("halves_unrelaxed_rank_001_model_1.pdb");
    write(&path, include_str!("../../../core/tests/data/1crn.pdb"), 0);
    let rows = (0..46).map(|by| (0..46).map(|of| error(by, of)).collect());
    let rows: Vec<Vec<f32>> = rows.collect();
    let written = serde_json::json!({ "plddt": vec![90.0; 46], "pae": rows });
    write(
        &dir.join("halves_scores_rank_001_model_1.json"),
        written.to_string(),
        0,
    );
    write(&dir.join("other.json"), r#"{"pae":[[0,1],[1,0]]}"#, 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    if view::setup(&mut world, font, [Source::File(path.clone().into())]).is_err() {
        checks.push(("crambin is read to be trusted", false));
        return;
    }
    sequence::setup(&mut world, font);
    trust::setup(&mut world, font);
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.1);
    let shown = |run: &HeadlessFrames| trust::shown(&run.world).expect("the panel");
    let is_shown = |run: &HeadlessFrames| node_shown(run, shown(run).root);

    // Found beside the structure's file, and what the pointer is over said: the one that may be off
    // along, the one it is laid by down.
    let before = is_shown(&run);
    let found = does(&mut run, dir, "pae").is_ok();
    seconds(&mut run, 0.1);
    let (corner, size) = shown(&run).square;
    let at = |by: usize, of: usize| {
        corner + size * Vec2::new((of as f32 + 0.5) / 46.0, (by as f32 + 0.5) / 46.0)
    };
    point(&mut run, at(4, 29));
    run.frame(1.0 / 60.0, view::update);
    let one = text(&run, shown(&run).said);
    point(&mut run, at(29, 4));
    run.frame(1.0 / 60.0, view::update);
    let other = text(&run, shown(&run).said);
    checks.push((
        "pae shows the predicted aligned error beside a prediction's file, and says it of two residues",
        !before
            && found
            && is_shown(&run)
            && size.x == size.y
            && one == "20.0 Å: THR 30 by PRO 5"
            && other == "24.5 Å: PRO 5 by THR 30",
    ));

    // A drag selects the residues along both sides of what it marks, and has their mean.
    let turned = view(&run).eye.orbit;
    let held = |run: &mut HeadlessFrames, from: Vec2, to: Vec2| {
        point(run, from);
        run.input.on_mouse_button_pressed(mouse::LEFT);
        run.frame(1.0 / 60.0, view::update);
        point(run, to);
        run.frame(1.0 / 60.0, view::update);
        let said = text(run, shown(run).said);
        run.input.on_mouse_button_released(mouse::LEFT);
        run.frame(1.0 / 60.0, view::update);
        said
    };
    let selected = |run: &HeadlessFrames| {
        let view = view(run);
        let found = view.selected();
        found.map(|found| found.of.text().to_string())
    };
    let between = held(&mut run, at(2, 24), at(9, 29));
    let both = selected(&run);
    let within = held(&mut run, at(19, 19), at(0, 0));
    let half = selected(&run);
    click(&mut run, at(4, 29));
    let two = selected(&run);
    checks.push((
        "a drag over it selects the residues along both its sides and has their mean, a click the two",
        between == "20.0 Å: ILE 25–THR 30 by CYS 3–ARG 10"
            && both.as_deref() == Some("chain A and 3-10, 25-30")
            && within.ends_with(" Å: THR 1–GLY 20 by THR 1–GLY 20")
            && half.as_deref() == Some("chain A and 1-20")
            && two.as_deref() == Some("chain A and 5, 30")
            && view(&run).eye.orbit == turned,
    ));

    // One of another structure is refused, and what is shown stays; closed, it is gone; and it goes with
    // its structure.
    let refused = does(&mut run, dir, "pae other.json");
    let refused = refused.is_err_and(|why| why.contains("2 residues, and it has 46"));
    let stays = is_shown(&run);
    let close = node_centre(&run, shown(&run).close);
    click(&mut run, close);
    seconds(&mut run, 0.05);
    let closed = !is_shown(&run);
    let again = does(&mut run, dir, "pae halves_scores_rank_001_model_1.json").is_ok();
    seconds(&mut run, 0.05);
    let again = again && is_shown(&run);
    let dna = dir.join("trust-dna.pdb");
    write(&dna, include_str!("../../../core/tests/data/1bna.pdb"), 0);
    let opened = open(&mut run, &dna, false).is_ok();
    seconds(&mut run, 0.05);
    checks.push((
        "an error of another structure is refused; × closes the panel, and it goes with its structure",
        refused && stays && closed && again && opened && !is_shown(&run),
    ));
}
