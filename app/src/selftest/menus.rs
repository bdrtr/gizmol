//! The bar along the top, over crambin: a menu opened and an item clicked, another by passing over
//! its title, and the field for an identifier, whose letters are no keys.

use super::*;

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let path = dir.join("menu-1crn.pdb");
    write(&path, include_str!("../../../core/tests/data/1crn.pdb"), 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    if view::setup(&mut world, font, [Source::File(path.into())]).is_err() {
        checks.push(("crambin is read for the menus", false));
        return;
    }
    sequence::setup(&mut world, font);
    parts::setup(&mut world, font);
    menu::setup(&mut world, font);
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.25);
    let title = |run: &HeadlessFrames, name: &str| {
        node_centre(run, menu::title_node(&run.world, name).expect("a menu"))
    };
    let item = |run: &HeadlessFrames, action: Action| {
        node_centre(run, menu::item_node(&run.world, action).expect("an item"))
    };

    // An alpha carbon picked; then the style from its menu. The clicks are the menu's: nothing is
    // turned, picked or let go.
    let ca = view(&run).polymer.backbones[0].residues[9].ca;
    click_atom(&mut run, ca);
    let picked = view(&run).picks().atoms().to_vec();
    let before = view(&run).eye.orbit;
    let at = title(&run, "Style");
    click(&mut run, at);
    seconds(&mut run, 0.1);
    let opened = menu::is_open(&run.world);
    let at = item(&run, Action::Style(Style::Licorice));
    click(&mut run, at);
    seconds(&mut run, 0.1);
    checks.push((
        "a menu's item does what its key does; its clicks turn and pick nothing",
        opened
            && view(&run).look().0 == Style::Licorice
            && !menu::is_open(&run.world)
            && picked.len() == 1
            && view(&run).eye.orbit == before
            && view(&run).picks().atoms() == picked
            && look(&run).0 == Style::Cartoon,
    ));

    // One menu open, another by passing over its title; a press beside them closes it, and Escape
    // does, and lets nothing go.
    let at = title(&run, "Style");
    click(&mut run, at);
    let over = title(&run, "Background");
    point(&mut run, over);
    seconds(&mut run, 0.1);
    let at = item(&run, Action::Background(Background::White));
    click(&mut run, at);
    let white = view(&run).background == Background::White;
    let at = title(&run, "File");
    click(&mut run, at);
    press(&mut run, KeyCode::Escape);
    checks.push((
        "passing over a title opens its menu in the other's place; Escape closes it alone",
        white && !menu::is_open(&run.world) && view(&run).picks().atoms() == picked,
    ));

    by_keys(&mut run, checks);

    // F, and an identifier's letters and digits: none of them a key's. Enter on what is none says
    // so; Escape leaves the field alone.
    press(&mut run, KeyCode::KeyF);
    for (key, letter) in [
        (KeyCode::Digit1, "1"),
        (KeyCode::KeyC, "c"),
        (KeyCode::KeyB, "b"),
    ] {
        run.input.on_text(letter);
        press(&mut run, key);
    }
    let untouched = {
        let v = view(&run);
        (v.look(), v.background)
    } == ((Style::Licorice, Colouring::Standard), Background::White);
    press(&mut run, KeyCode::Enter);
    run.frame(1.0 / 60.0, view::update);
    let said = hud(&run).contains("1cb: not an identifier; one is like 4HHB");
    press(&mut run, KeyCode::KeyF);
    press(&mut run, KeyCode::Escape);
    let kept = view(&run).picks().atoms() == picked;
    press(&mut run, KeyCode::Digit1);
    checks.push((
        "an identifier's letters are not keys while it is typed; what is none is said to be",
        untouched && said && kept && view(&run).look().0 == Style::BallAndStick,
    ));

    // The field beside it shows what is picked as words. W, and others typed over it: their atoms
    // selected, the pick let go, and the keys for them alone. What is none is said to be, and is
    // there to be put right.
    let field = |run: &HeadlessFrames| menu::selection_shown(&run.world).expect("the field");
    let shown = field(&run).starts_with("chain A and ");
    let say = |run: &mut HeadlessFrames, words: &str| {
        press(run, KeyCode::KeyW);
        run.input.on_key_pressed(KeyCode::ControlLeft as u32);
        press(run, KeyCode::KeyA);
        run.input.on_key_released(KeyCode::ControlLeft as u32);
        run.input.on_text(words);
        run.frame(1.0 / 60.0, view::update);
        press(run, KeyCode::Enter);
        seconds(run, 0.05);
    };
    let selected = |run: &HeadlessFrames| {
        let of = |f: &crate::selected::Found| {
            let atoms = f.set.atoms.iter().filter(|&&a| a).count();
            (f.of.text().to_string(), atoms)
        };
        view(run).selected().map(of)
    };
    say(&mut run, "element S");
    let sulphurs = selected(&run) == Some(("element S".into(), 6))
        && field(&run) == "element S"
        && view(&run).picks().atoms().is_empty()
        && !menu::is_typing(&run.world);
    press(&mut run, KeyCode::Digit2);
    let filled = view(&run)
        .scene
        .parts
        .last()
        .map(|p| p.of.text().to_string());
    say(&mut run, "chain");
    let wrong = hud(&run).contains("chain: a chain's name is missing here")
        && field(&run) == "chain"
        && menu::is_typing(&run.world)
        && selected(&run) == Some(("element S".into(), 6));
    press(&mut run, KeyCode::Escape);
    seconds(&mut run, 0.05);
    let restored = field(&run) == "element S";
    checks.push((
        "words typed in the field select; a pick is written there; what is wrong is said and kept",
        shown && sulphurs && filled.as_deref() == Some("element S") && wrong && restored,
    ));

    // The list on the right comes up with the sulphurs' row over the cartoon's. A click on the
    // cartoon's has the keys for it: the sulphurs stay as they are. The mark turns the sulphurs
    // off; the buttons put them under the cartoon, and take them away.
    let row = |run: &mut HeadlessFrames, k: usize, does: Does| {
        let at = node_centre(run, parts::node(&run.world, k, does).expect("a row"));
        click(run, at);
        seconds(run, 0.05);
    };
    let of = |run: &HeadlessFrames| -> Vec<(String, Option<(Style, Colouring)>)> {
        let parts = &view(run).scene.parts;
        let parts = parts.iter();
        parts.map(|p| (p.of.text().into(), p.look())).collect()
    };
    if let Some(mut v) = run.world.get_resource_mut::<View>() {
        v.show(view::Look::default()).expect("everything is there");
    }
    seconds(&mut run, 0.05);
    let down = !parts::is_shown(&run.world);
    say(&mut run, "element S");
    press(&mut run, KeyCode::Digit2);
    seconds(&mut run, 0.05);
    let up = down && parts::is_shown(&run.world);
    press(&mut run, KeyCode::Escape);
    row(&mut run, 0, Does::Choose);
    let chosen = view(&run).chosen_part() == Some(0) && view(&run).selected().is_none();
    press(&mut run, KeyCode::Digit3);
    seconds(&mut run, 0.05);
    let fill = Some((Style::SpaceFilling, Colouring::Standard));
    let stick = Some((Style::Licorice, Colouring::Standard));
    let under = of(&run) == [("all".into(), stick), ("element S".into(), fill)];
    row(&mut run, 1, Does::Choose);
    let sulphurs = selected(&run) == Some(("element S".into(), 6));
    row(&mut run, 1, Does::Toggle);
    let thick = |run: &HeadlessFrames| {
        let balls = copies(run, sets(run).0);
        balls.iter().filter(|ball| scale_of(ball).0 > 1.0).count()
    };
    let off = thick(&run) == 0;
    row(&mut run, 1, Does::Toggle);
    let on = thick(&run) == 6;
    row(&mut run, 1, Does::Up);
    let first = of(&run)[0].0 == "element S" && thick(&run) == 0;
    let followed = view(&run).chosen_part() == Some(0);
    row(&mut run, 0, Does::Remove);
    press(&mut run, KeyCode::KeyL);
    let gone = of(&run) == [("all".into(), stick)] && parts::is_shown(&run.world);
    press(&mut run, KeyCode::KeyL);
    checks.push((
        "the list's rows choose a part for the keys, turn it off, move it and take it away; L hides it",
        up && chosen && under && sulphurs && off && on && first && followed && gone
            && !parts::is_shown(&run.world),
    ));
    say(&mut run, "element S");

    // The menu's choices: the rest of it, and its chain; with nothing selected, why not.
    let choose = |run: &mut HeadlessFrames, choice: Choice| {
        let at = title(run, "Select");
        click(run, at);
        seconds(run, 0.1);
        let at = item(run, Action::Select(choice));
        click(run, at);
        seconds(run, 0.1);
        selected(run)
    };
    let others = choose(&mut run, Choice::Others);
    let chains = choose(&mut run, Choice::Chains);
    press(&mut run, KeyCode::Escape);
    let none =
        choose(&mut run, Choice::Others).is_none() && hud(&run).contains("nothing is selected yet");
    let water = choose(&mut run, Choice::Water).is_none()
        && hud(&run).contains("water: there is none of it here");
    checks.push((
        "the menu selects all but what is selected, or its chains; what there is none of is said",
        others == Some(("not (element S)".into(), 321))
            && chains == Some(("chains (not (element S))".into(), 327))
            && none
            && water,
    ));
}

/// The menus and the camera, with nothing but keys.
fn by_keys(run: &mut HeadlessFrames, checks: &mut Vec<(&'static str, bool)>) {
    let style = |run: &HeadlessFrames| view(run).look().0;
    let picked = view(run).picks().atoms().to_vec();
    let before = (view(run).frame(), style(run));
    // To Style, the third, and in it down to the second of its items, up past the first to the last,
    // and on to the first again.
    press(run, KeyCode::F10);
    let opened = menu::is_open(&run.world);
    for key in [KeyCode::ArrowRight, KeyCode::ArrowRight, KeyCode::ArrowDown] {
        press(run, key);
    }
    press(run, KeyCode::Enter);
    let filled = style(run) == Style::ALL[1] && !menu::is_open(&run.world);
    press(run, KeyCode::F10);
    for key in [KeyCode::ArrowRight, KeyCode::ArrowRight, KeyCode::ArrowUp] {
        press(run, key);
    }
    press(run, KeyCode::ArrowDown);
    press(run, KeyCode::Enter);
    let first = style(run) == Style::ALL[0];
    // The one before the first is the last there is, and no arrow does what it does with none open.
    press(run, KeyCode::F10);
    press(run, KeyCode::ArrowLeft);
    let last = menu::is_open(&run.world);
    press(run, KeyCode::F10);
    let closed = !menu::is_open(&run.world);
    with(run, |view| view.act(Action::Undo));
    with(run, |view| view.act(Action::Undo));
    checks.push((
        "F10 opens the menus, the arrows go about them, Enter does an item; no click anywhere",
        opened
            && filled
            && first
            && last
            && closed
            && before == (view(run).frame(), style(run))
            && view(run).picks().atoms() == picked,
    ));

    let held = |run: &mut HeadlessFrames, keys: &[KeyCode]| {
        let keys = keys.iter().map(|&key| key as u32);
        keys.clone().for_each(|key| run.input.on_key_pressed(key));
        seconds(run, 0.5);
        keys.for_each(|key| run.input.on_key_released(key));
        seconds(run, 0.05);
    };
    let orbit = view(run).eye.orbit;
    held(run, &[KeyCode::ShiftLeft, KeyCode::ArrowRight]);
    let right = view(run).eye.orbit;
    held(run, &[KeyCode::ShiftLeft, KeyCode::ArrowUp]);
    let up = view(run).eye.orbit;
    let turned = right.pitch == orbit.pitch
        && (0.5..1.1).contains(&(orbit.yaw - right.yaw))
        && up.yaw == right.yaw
        && up.pitch < right.pitch;
    held(run, &[KeyCode::NumpadAdd]);
    let nearer = view(run).eye.orbit.distance;
    held(run, &[KeyCode::NumpadSubtract]);
    let zoomed = nearer < 0.9 * orbit.distance
        && (view(run).eye.orbit.distance / orbit.distance - 1.0).abs() < 0.05;
    // What is drawn goes the way the arrow points.
    let from = seen_at(run, picked[0]);
    held(run, &[KeyCode::ControlLeft, KeyCode::ArrowRight]);
    let to = seen_at(run, picked[0]);
    let moved = to.x - from.x > 100.0 && (to.y - from.y).abs() < 1.0;
    press(run, KeyCode::KeyR);
    checks.push((
        "Shift and the arrows turn the view, Ctrl and the arrows move it, + and − go nearer and farther",
        turned && zoomed && moved && view(run).frame() == before.0,
    ));

    // Ctrl+I: what was asked for last, and what is picked; then all of it again.
    let corner = |run: &mut HeadlessFrames| {
        run.input.on_key_pressed(KeyCode::ControlLeft as u32);
        press(run, KeyCode::KeyI);
        run.input.on_key_released(KeyCode::ControlLeft as u32);
        run.frame(1.0 / 60.0, view::update);
        hud(run)
    };
    let full = hud(run);
    let brief = corner(run);
    checks.push((
        "Ctrl+I leaves what is picked in the corner, and takes the rest away; then it is there again",
        full.contains("atoms ·") && brief.starts_with("1  ") && corner(run) == full,
    ));
}
