//! A picture's page: its size on paper typed, the frame that shows it, and the key to the colours.

use gizmol_core::key::Entry;
use gizmol_core::paper::Paper;

use super::*;
use crate::key;
use crate::page::Page;

/// Presses `key` with Ctrl held.
fn command(run: &mut HeadlessFrames, key: KeyCode) {
    run.input.on_key_pressed(KeyCode::ControlLeft as u32);
    press(run, key);
    run.input.on_key_released(KeyCode::ControlLeft as u32);
}

/// Types `text` into the field for a picture's size, in place of what it has, and presses Enter.
fn size(run: &mut HeadlessFrames, text: &str) {
    command(run, KeyCode::KeyP);
    command(run, KeyCode::KeyA);
    press(run, KeyCode::Backspace);
    run.input.on_text(text);
    run.frame(1.0 / 60.0, view::update);
    press(run, KeyCode::Enter);
    seconds(run, 0.05);
}

/// What the key says: of a scale, what it is of.
fn said(run: &HeadlessFrames) -> Vec<String> {
    let entries = key::shown(&run.world).into_iter();
    let said = entries.map(|entry| match entry {
        Entry::Colour(_, of) | Entry::Scale { of, .. } => of,
    });
    said.collect()
}

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let file = dir.join("paged.pdb");
    write(&file, include_str!("../../../core/tests/data/1crn.pdb"), 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    if view::setup(&mut world, font, [Source::File(file.into())]).is_err() {
        checks.push(("crambin is read for a figure", false));
        return;
    }
    key::setup(&mut world, font);
    view::setup_panels(&mut world, font);
    world.insert_resource(gizmo::core::window::WindowInfo {
        width: 1280.0,
        height: 800.0,
    });
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.1);

    // Ctrl+P and a size: no key of it does anything else, and the molecule is in the middle of a
    // frame of that shape, with the letters as large in it as on paper.
    let page = |run: &HeadlessFrames| view(run).page;
    let before = (look(&run), view(&run).orbit);
    size(&mut run, "85x60 mm 600dpi");
    let framed = {
        let paper = page(&run).paper;
        let room = view(&run).room;
        let ([left, below], [wide, tall]) = (room.corner, room.size);
        let middle = gizmo::pointer::world_to_screen(&run.world, Vec3::ZERO);
        let at = [left + wide / 2.0, 800.0 - below - tall / 2.0];
        paper.map(|paper| paper.pixels()) == Some((2008, 1417))
            && (wide / tall - 85.0 / 60.0).abs() < 1e-3
            && below > 0.0
            && middle.is_some_and(|m| (m.x - at[0]).abs() < 0.5 && (m.y - at[1]).abs() < 0.5)
            && (room.scale * 18.0 / tall - 7.0 / 72.0 * 25.4 / 60.0).abs() < 1e-4
    };
    let untouched = before == (look(&run), view(&run).orbit);
    size(&mut run, "85 by 60");
    let refused = hud(&run).contains("85 by 60: give a width and a height, as 85x60mm")
        && page(&run).paper.is_some()
        && menu::is_typing(&run.world);
    press(&mut run, KeyCode::Escape);
    size(&mut run, "");
    checks.push((
        "Ctrl+P takes a picture's size in print: a frame of that shape about the molecule; or none",
        framed && untouched && refused && page(&run) == Page::default(),
    ));

    // Ctrl+K: what is drawn, as it is coloured, whatever comes to be drawn.
    command(&mut run, KeyCode::KeyK);
    let cartoon = said(&run) == ["helix", "strand", "loop"];
    press(&mut run, KeyCode::KeyC);
    seconds(&mut run, 0.05);
    let chains = said(&run) == ["chain A"];
    press(&mut run, KeyCode::Digit3);
    seconds(&mut run, 0.05);
    let sticks = said(&run) == ["chain A", "N", "O", "S"];
    checks.push((
        "Ctrl+K shows the key to the colours, and it goes with the style and the colouring",
        cartoon && chains && sticks,
    ));

    // Undone as any other step; and what was laid out for it is gone, all of it.
    let count = run.world.entity_count();
    for _ in 0..5 {
        command(&mut run, KeyCode::KeyK);
        run.frame(1.0 / 60.0, view::update);
        command(&mut run, KeyCode::KeyK);
        run.frame(1.0 / 60.0, view::update);
    }
    let as_many = run.world.entity_count() == count;
    size(&mut run, "3.5x2.5in");
    let inches = page(&run);
    for _ in 0..2 {
        command(&mut run, KeyCode::KeyZ);
    }
    run.frame(1.0 / 60.0, view::update);
    checks.push((
        "a size and the key are steps to undo, and a key taken away leaves nothing behind",
        as_many
            && inches
                == Page {
                    paper: Paper::read("88.9 x 63.5 mm").ok(),
                    keyed: true,
                }
            && page(&run) == Page::default()
            && said(&run).is_empty(),
    ));
}
