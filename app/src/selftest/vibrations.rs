//! How a molecule vibrates (`vibration`): water as a Molden file has it.

use super::*;

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let dir = &dir.join("vibrations");
    let made = std::fs::create_dir_all(dir).is_ok();
    let path = dir.join("water.molden");
    write(
        &path,
        include_str!("../../../core/tests/data/molden/water.molden"),
        0,
    );
    let mut world = World::new();
    let font = HeadlessFrames::font();
    let opens = view::setup(&mut world, font, [Source::File(path.into())]).is_ok();
    if !made || !opens {
        checks.push(("a Molden file is read", false));
        return;
    }
    sequence::setup(&mut world, font);
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.1);

    let said = match does(&mut run, dir, "vibrations") {
        Ok(Said::Answer(said)) => said,
        _ => String::new(),
    };
    let told = said == "2 vibrations, 1595.2 cm⁻¹ to 3657.0i cm⁻¹, 1 imaginary";
    let arrows = |run: &HeadlessFrames| {
        let entity = view(run).drawing.arrows();
        let mesh = run.world.query::<&MeshData>();
        mesh.get(entity).is_some_and(|mesh| !mesh.is_empty())
    };
    let none = !arrows(&run);
    let still = does(&mut run, dir, "vibration 1").is_err();
    let beyond = does(&mut run, dir, "vibration 4").is_err();
    let shown = does(&mut run, dir, "vibration 2").is_ok();
    settle(&mut run);
    seconds(&mut run, 0.1);
    let drawn = arrows(&run) && view(&run).scene.vibrating() == Some(1);
    let in_words = hud(&run).contains("vibration 2 of 3: 1595.2 cm⁻¹");
    let listed = does(&mut run, dir, "vibration-list into modes.csv").is_ok();
    until_written(&mut run);
    let table = std::fs::read_to_string(dir.join("modes.csv")).unwrap_or_default();
    let has_each = table.lines().count() == 4 && table.lines().nth(2) == Some("2,1595.2,71.5,H2");
    let off = does(&mut run, dir, "vibration off").is_ok();
    settle(&mut run);
    seconds(&mut run, 0.1);
    let gone = !arrows(&run) && view(&run).scene.vibrating().is_none();
    // As a run that swings: written, and shown in its place.
    let swung = does(&mut run, dir, "vibration 2 into bend.xyz").is_ok();
    settle(&mut run);
    seconds(&mut run, 0.1);
    let is_run = view(&run).trajectory.frames.count() == 24 && dir.join("bend.xyz").exists();
    checks.push((
        "vibration draws a mode of the file's as arrows and writes it as a run that swings; the table has each one's wavenumber",
        told && none && still && beyond && shown && drawn && in_words && listed && has_each && off && gone
            && swung && is_run,
    ));
}
