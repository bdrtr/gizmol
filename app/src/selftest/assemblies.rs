//! Biological assemblies: crambin, whose file states itself alone, and the same file stating two
//! of it, the second half a turn about z away.

use super::*;

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let alone = include_str!("../../../core/tests/data/1crn.pdb");
    let last = "REMARK 350   BIOMT3   1  0.000000  0.000000  1.000000        0.00000";
    let second = "
REMARK 350   BIOMT1   2 -1.000000  0.000000  0.000000       40.00000
REMARK 350   BIOMT2   2  0.000000 -1.000000  0.000000        0.00000
REMARK 350   BIOMT3   2  0.000000  0.000000  1.000000        0.00000";
    let path = dir.join("assembly.pdb");
    write(
        &path,
        alone.replacen(last, &format!("{last}{second}"), 1),
        0,
    );
    let mut world = World::new();
    let font = HeadlessFrames::font();
    if view::setup(&mut world, font, [Source::File(path.clone().into())]).is_err() {
        checks.push(("a file stating an assembly is read", false));
        return;
    }
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world);
    seconds(&mut run, 0.1);
    let (one, two) = (
        view(&run).models().each()[0].file().clone(),
        view(&run).trajectory.clone(),
    );
    let there: Vec<[f64; 3]> = one
        .frames
        .at(0)
        .positions
        .iter()
        .map(|[x, y, z]| [40.0 - x, -y, *z])
        .collect();
    checks.push((
        "a file that states an assembly opens as it, copies and all",
        one.elements.len() == 327
            && two.elements.len() == 654
            && two.frames.at(0).positions[..327] == one.frames.at(0).positions
            && two.frames.at(0).positions[327..] == there
            && view(&run).polymer.backbones.len() == 2
            && hud(&run).contains("654 atoms · 674 bonds")
            && hud(&run).contains("assembly 1 of 1, monomeric · A: the next"),
    ));

    // The copy's alpha carbon nearest the camera picked: who it is in the file, and its chain's
    // second copy. The file read again keeps the assembly and the pick.
    let ca = {
        let v = view(&run);
        let eye = position(&run, v.eye.camera());
        let away = |ca: &u32| centre_of(&v, *ca).distance(eye);
        let copy = v.polymer.backbones[1].residues.iter().map(|r| r.ca);
        copy.min_by(|a, b| away(a).total_cmp(&away(b)))
            .expect("46 of them")
    };
    click_atom(&mut run, ca);
    let picked = view(&run).picks().atoms().to_vec();
    let number = picked.first().map_or(0, |a| a % 327 + 1);
    let said = hud(&run);
    write(
        &path,
        alone.replacen(last, &format!("{last}{second}"), 1),
        1,
    );
    seconds(&mut run, 1.0);
    checks.push((
        "a copy's atom is named by its number in the file and its own chain, through a re-read",
        picked.len() == 1
            && picked[0] >= 327
            && said.contains(&format!(" A-2  #{number} "))
            && view(&run).loaded == 2
            && view(&run).picks().atoms() == picked,
    ));

    // A: the atoms as listed, framed afresh from the same side, the pick gone; A again: both.
    let before = view(&run).eye.orbit;
    press(&mut run, KeyCode::KeyA);
    let listed = {
        let v = view(&run);
        v.trajectory.elements.len() == 327
            && v.picks().atoms().is_empty()
            && v.eye.orbit.distance < before.distance
            && v.eye.orbit.yaw == before.yaw
    };
    let said = hud(&run).contains("the atoms as the file lists them · A: the assembly it states");
    press(&mut run, KeyCode::KeyA);
    let again = view(&run).trajectory.elements.len() == 654 && view(&run).eye.orbit == before;
    checks.push((
        "A goes between the assembly and the atoms as the file lists them",
        listed && said && again,
    ));

    // Opened in its place, the file that states crambin alone: nothing to choose, and A says so.
    let path = dir.join("alone.pdb");
    write(&path, alone, 0);
    let opened = open(&mut run, &path, false).is_ok();
    seconds(&mut run, 0.1);
    let silent = !hud(&run).contains("assembly");
    press(&mut run, KeyCode::KeyA);
    checks.push((
        "an assembly that is what the file lists is shown as it, and said to be when asked",
        opened
            && silent
            && view(&run).trajectory.elements.len() == 327
            && hud(&run).contains("the one assembly the file states is what it lists"),
    ));

    // What its crystal has beside it: each a copy of the 327 atoms, and the camera where it was.
    let with_control = |run: &mut HeadlessFrames, key: KeyCode| {
        run.input.on_key_pressed(KeyCode::ControlLeft as u32);
        press(run, key);
        run.input.on_key_released(KeyCode::ControlLeft as u32);
        seconds(run, 0.1);
    };
    let select = |run: &mut HeadlessFrames, text: &str| {
        if let Some(mut v) = run.world.get_resource_mut::<View>() {
            v.select(text).expect("a residue of it");
        }
        seconds(run, 0.1);
    };
    let seen = |run: &HeadlessFrames| {
        let pose = view(run).state().pose;
        (pose.orbit, pose.centre)
    };
    let before = seen(&run);
    let count = |run: &HeadlessFrames| view(run).trajectory.elements.len();
    with_control(&mut run, KeyCode::KeyB);
    let all = view(&run).trajectory.neighbours.len();
    let says = hud(&run).contains(&format!(
        "{all} neighbours in its crystal, within 5 Å of all"
    ));
    let copies = count(&run) == 327 * (all + 1) && view(&run).polymer.backbones.len() == all + 1;
    let copies = copies && all > 2 && seen(&run) == before;
    with_control(&mut run, KeyCode::KeyB);
    let gone = count(&run) == 327 && !hud(&run).contains("in its crystal");
    // Of one residue that has a neighbour, then undone, and of one that has none.
    select(&mut run, "20");
    with_control(&mut run, KeyCode::KeyB);
    let near = view(&run).trajectory.neighbours.len() == 1;
    let kept = view(&run).selected().is_some_and(|f| f.of.text() == "20");
    with_control(&mut run, KeyCode::KeyZ);
    let undone = count(&run) == 327;
    select(&mut run, "10");
    with_control(&mut run, KeyCode::KeyB);
    let none = count(&run) == 327 && hud(&run).contains("its crystal has nothing within 5 Å of 10");
    checks.push((
        "Ctrl+B shows what the crystal has beside all of it or what is selected, and takes it away",
        says && copies && gone && near && kept && undone && none,
    ));
}
