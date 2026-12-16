//! A glycan drawn as the symbols of its sugars (Ctrl+4): what is drawn, said, clicked and selected of it.

use super::*;

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let dir = &dir.join("sugars");
    let made = std::fs::create_dir_all(dir).is_ok();
    let path = dir.join("glycan.pdb");
    let glycan = include_str!("../../../core/tests/data/3d11_glycan.pdb");
    write(&path, glycan, 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    let opens = view::setup(&mut world, font, [Source::File(path.into())]).is_ok();
    if !made || !opens {
        checks.push(("a glycan is read for its symbols", false));
        return;
    }
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world);
    seconds(&mut run, 0.1);
    let before = (counts(&run), ribbon_vertices(&run));
    run.input.on_key_pressed(KeyCode::ControlLeft as u32);
    press(&mut run, KeyCode::Digit4);
    run.input.on_key_released(KeyCode::ControlLeft as u32);
    seconds(&mut run, 0.1);
    let after = (counts(&run), ribbon_vertices(&run));
    let is_drawn = look(&run).0 == Style::Symbols
        // (the five sugars' atoms, and then none: what is left are the links)
        && before.0 .0 == 61
        && after.0 .0 == 0
        && after.0 .2 == 10
        && after.1 > before.1;
    let said = hud(&run).contains("sugars: 2 GlcNAc, 3 Man");

    // A click beside a symbol's own atoms takes it, and so it is marked.
    let trace = view(&run).polymer.sugars[3].trace();
    let off = view(&run).eye.orbit.rotation() * Vec3::X * 1.4;
    let at = seen(&run, centre_of(&view(&run), trace) + off).expect("it is in view");
    click(&mut run, at);
    let (atoms, halos, _) = picked(&run);
    let dots = copies(&run, view(&run).marks.dots()).len();
    let selected = view(&run)
        .selected()
        .map(|found| found.of.text().to_string());
    let is_taken =
        atoms == [trace] && (halos, dots) == (1, 1) && selected.as_deref() == Some("chain D and 4");
    does(&mut run, dir, "select sugar").ok();
    seconds(&mut run, 0.1);
    let all = copies(&run, view(&run).marks.dots()).len();
    checks.push((
        "Ctrl+4 draws sugars as their symbols, joined by sticks; each is said, clicked and marked",
        is_drawn && said && is_taken && all == 5,
    ));
}
