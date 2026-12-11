//! The command line in the window: what is typed there is done and answered, the lines typed before come
//! back, and no key of it does anything else.

use super::*;
use crate::command::Command;
use crate::prompt::{self, Entry};

/// Types `line` where the keyboard is, and presses Enter.
fn say(run: &mut HeadlessFrames, line: &str) {
    run.input.on_text(line);
    run.frame(1.0 / 60.0, view::update);
    press(run, KeyCode::Enter);
    seconds(run, 0.1);
}

/// What is in the field.
fn typed(run: &HeadlessFrames) -> String {
    let (field, _) = prompt::shown(&run.world).expect("the command line");
    let fields = run.world.query::<&gizmo::ui::TextInput>();
    let field = fields.get(field).expect("its field");
    field.value.clone()
}

/// The last thing said.
fn last(run: &HeadlessFrames) -> Entry {
    view(run).log.entries().last().expect("something").clone()
}

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let file = dir.join("asked of.pdb");
    write(&file, include_str!("../../../core/tests/data/1crn.pdb"), 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    if view::setup(&mut world, font, [Source::File(file.into())]).is_err() {
        checks.push(("crambin is read to be asked of", false));
        return;
    }
    view::setup_panels(&mut world, font);
    world.insert_resource(gizmo::core::window::WindowInfo {
        width: 1280.0,
        height: 800.0,
    });
    // No renderer measures its texts here: each line as high as it is about drawn.
    world.insert_resource(gizmo::ui::ContentMeasure(Arc::new(|world, node| {
        let texts = world.query::<&Text>();
        let lines = texts.get(node)?.content.lines().count();
        Some(Vec2::new(200.0, 18.0 * lines as f32))
    })));
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.1);

    // Enter opens it, on the window's foot; what is typed is done, and none of its letters is a key.
    let before = (look(&run), view(&run).background, view(&run).orbit);
    press(&mut run, KeyCode::Enter);
    seconds(&mut run, 0.05);
    let opened = prompt::is_typing(&run.world) && prompt::height(&run.world) > 20.0;
    for (key, letter) in [(KeyCode::KeyB, "b"), (KeyCode::Digit3, "3")] {
        run.input.on_text(letter);
        press(&mut run, key);
    }
    let untouched = before == (look(&run), view(&run).background, view(&run).orbit);
    press(&mut run, KeyCode::Backspace);
    press(&mut run, KeyCode::Backspace);
    say(&mut run, "style licorice");
    let done = look(&run).0 == Style::Licorice && prompt::is_typing(&run.world);
    checks.push((
        "Enter opens the command line: what is typed there is done, and its letters are no keys",
        opened && untouched && done,
    ));

    // An answer, and why one was not done, stand over the field; the HUD has neither.
    say(&mut run, "measure #1 to #2");
    let answered = matches!(last(&run), Entry::Said(said) if said.ends_with(" Å"));
    say(&mut run, "stile cartoon");
    let refused = matches!(last(&run), Entry::Wrong(why) if why.contains("stile"));
    let quiet = !hud(&run).contains("stile") && view(&run).log.entries().len() == 5;
    let texts = {
        let (_, rows) = prompt::shown(&run.world).expect("the command line");
        rows.iter().map(|&row| text(&run, row)).collect::<Vec<_>>()
    };
    let written = texts.len() == 5
        && texts[..2] == ["› style licorice", "› measure #1 to #2"]
        && texts[3] == "› stile cartoon";
    // A long one is cut to the panel, its beginning in view.
    say(&mut run, "help");
    seconds(&mut run, 0.1);
    let (_, rows) = prompt::shown(&run.world).expect("the command line");
    let in_view = {
        let nodes = run.world.query::<&gizmo::ui::Node>();
        let asked = nodes.get(rows[rows.len() - 2]).expect("a row");
        let answer = nodes.get(rows[rows.len() - 1]).expect("a row");
        let high = prompt::height(&run.world);
        let under = crate::timeline::height(&run.world) + sequence::height(&run.world);
        let top = 800.0 - under - high;
        high < 400.0 && answer.size.y > 600.0 && (asked.position.y - top).abs() < 12.0
    };
    checks.push((
        "what it answers stands over it, and so does why a line was not done; long ones from the top",
        answered && refused && quiet && written && in_view,
    ));

    // The lines typed before come back, the last first, and what was being typed after them.
    run.input.on_text("col");
    run.frame(1.0 / 60.0, view::update);
    let mut seen = Vec::new();
    for key in [
        KeyCode::ArrowUp,
        KeyCode::ArrowUp,
        KeyCode::ArrowDown,
        KeyCode::ArrowDown,
    ] {
        press(&mut run, key);
        seen.push(typed(&run));
    }
    let gone_through = seen == ["help", "stile cartoon", "help", "col"];
    say(&mut run, "our chain");
    let finished = look(&run) == (Style::Licorice, Colouring::Chain);
    // What was typed is undone as what a key did is; Escape closes it and lets nothing picked go.
    if let Some(mut v) = run.world.get_resource_mut::<View>() {
        v.click(Some(5));
    }
    let picks = view(&run).picks.atoms().to_vec();
    press(&mut run, KeyCode::Escape);
    seconds(&mut run, 0.05);
    let closed = !prompt::is_shown(&run.world)
        && prompt::height(&run.world) == 0.0
        && !prompt::is_typing(&run.world)
        && !picks.is_empty()
        && view(&run).picks.atoms() == picks;
    press(&mut run, KeyCode::KeyB);
    let keys_again = view(&run).background != before.1;
    run.input.on_key_pressed(KeyCode::ControlLeft as u32);
    (0..3).for_each(|_| press(&mut run, KeyCode::KeyZ));
    run.input.on_key_released(KeyCode::ControlLeft as u32);
    let undone = look(&run).1 == before.0 .1;
    checks.push((
        "\u{2191} and \u{2193} go through the lines typed, Ctrl+Z undoes one, and Escape closes it alone",
        gone_through && finished && closed && keys_again && undone,
    ));

    // What is shown saved as a script there, and that opened like any file.
    press(&mut run, KeyCode::Enter);
    let script = dir.join("as it was.gzs");
    say(&mut run, "draw 5-9 as ball and stick, charge");
    say(&mut run, &Command::Save(script.clone()).to_string());
    let drawn = view(&run).pose().scene;
    let is_saved = matches!(last(&run), Entry::Said(said) if said.starts_with("saved: "));
    say(&mut run, "clear");
    let cleared = view(&run).pose().scene != drawn;
    let opened = open(&mut run, &script, false).is_ok();
    seconds(&mut run, 0.2);
    checks.push((
        "what is shown is saved as a script there, and the script opened has it shown again",
        is_saved && cleared && opened && view(&run).pose().scene == drawn && script.exists(),
    ));
}
