//! Views kept, the ways between them, and a film: over a small molecule that moves.

use super::*;
use crate::film::Of;
use crate::orbit::Orbit;
use crate::parts::DoesToView;

/// What the views kept are called, and how long the ways to them are.
fn kept(run: &HeadlessFrames) -> Vec<(String, f32)> {
    let view = view(run);
    let stops = view.stops().iter();
    stops.map(|stop| (stop.called.clone(), stop.way)).collect()
}

/// Clicks the row of view `k`, or its button that `does` something.
fn click_view(run: &mut HeadlessFrames, k: usize, does: Option<DoesToView>) {
    if let Some(node) = parts::view_node(&run.world, k, does) {
        let at = node_centre(run, node);
        click(run, at);
        run.frame(1.0 / 60.0, view::update);
    }
}

/// Whether two places to see from are one, but for rounding.
fn is_at(a: Orbit, b: Orbit) -> bool {
    let off = [
        a.yaw - b.yaw,
        a.pitch - b.pitch,
        (a.distance - b.distance) / b.distance,
    ];
    off.iter().all(|off| off.abs() < 1e-3)
}

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let moving = dir.join("toured.xyz");
    let stretch = samples::water_stretch(24);
    write(&moving, xyz::write(&stretch), 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    if view::setup(&mut world, font, [Source::File(moving.into())]).is_err() {
        checks.push((
            "a molecule that moves is read, to be seen from here and there",
            false,
        ));
        return;
    }
    parts::setup(&mut world, font);
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.1);
    press(&mut run, KeyCode::Home);

    // Two views, the second from elsewhere, of another frame and drawn another way. Tab goes to
    // them in turn: what is drawn at once, the camera in a while.
    press(&mut run, KeyCode::Tab);
    let none = hud(&run).contains("no view is kept") && kept(&run).is_empty();
    with(&mut run, |view| view.act(Action::KeepView));
    let first = (view(&run).eye.orbit, look(&run));
    with(&mut run, |view| {
        (view.eye.orbit.yaw, view.eye.orbit.distance) = (first.0.yaw + 1.0, first.0.distance / 2.0);
        view.act(Action::Style(Style::Licorice));
    });
    press(&mut run, KeyCode::End);
    with(&mut run, |view| view.act(Action::KeepView));
    let second = (view(&run).eye.orbit, look(&run));
    let named = kept(&run) == [("view 1".into(), 2.0), ("view 2".into(), 2.0)];
    press(&mut run, KeyCode::Tab);
    seconds(&mut run, 0.4);
    let between = view(&run).eye.orbit;
    let on_the_way = look(&run) == first.1
        && (0.1..0.9).contains(&(between.yaw - first.0.yaw))
        && between.distance < first.0.distance
        && between.distance > second.0.distance;
    seconds(&mut run, 0.6);
    let there = is_at(view(&run).eye.orbit, first.0) && view(&run).frame() == 0;
    press(&mut run, KeyCode::Tab);
    seconds(&mut run, 1.0);
    let back =
        is_at(view(&run).eye.orbit, second.0) && (look(&run), view(&run).frame()) == (second.1, 23);
    checks.push((
        "views are kept, and Tab goes from one to the next: the camera, the frame and what is drawn",
        none && named && on_the_way && there && back,
    ));

    // Taking hold of the view ends the way; so does another frame.
    press(&mut run, KeyCode::Tab);
    seconds(&mut run, 0.2);
    run.input.on_mouse_scroll(-1.0);
    run.frame(1.0 / 60.0, view::update);
    let held = view(&run).eye.orbit;
    seconds(&mut run, 1.0);
    let stays = view(&run).eye.orbit == held && !is_at(held, first.0);
    press(&mut run, KeyCode::Tab);
    seconds(&mut run, 0.2);
    press(&mut run, KeyCode::End);
    seconds(&mut run, 1.0);
    checks.push((
        "the wheel and another frame end the way to a view, where it is",
        stays && view(&run).frame() == 23 && !is_at(view(&run).eye.orbit, second.0),
    ));

    // The list: a row goes there, its buttons change the way and the order and take it away, and
    // all of that can be undone.
    click_view(&mut run, 0, None);
    seconds(&mut run, 1.0);
    let went = is_at(view(&run).eye.orbit, first.0) && view(&run).chosen_stop() == Some(0);
    click_view(&mut run, 1, Some(DoesToView::Later));
    let later = kept(&run)[1].1 == 3.0;
    click_view(&mut run, 1, Some(DoesToView::Sooner));
    click_view(&mut run, 1, Some(DoesToView::Sooner));
    let sooner = kept(&run)[1].1 == 1.0;
    click_view(&mut run, 1, Some(DoesToView::Up));
    let raised = kept(&run) == [("view 2".into(), 1.0), ("view 1".into(), 2.0)];
    click_view(&mut run, 0, Some(DoesToView::Remove));
    let removed = kept(&run) == [("view 1".into(), 2.0)];
    with(&mut run, |view| view.act(Action::Undo));
    let again = kept(&run).len() == 2;
    with(&mut run, |view| view.act(Action::Undo));
    let in_order = kept(&run) == [("view 1".into(), 2.0), ("view 2".into(), 1.0)];
    checks.push((
        "the list of the views goes to one, has the way longer, moves it, takes it away; undone",
        went && later && sooner && raised && removed && again && in_order,
    ));

    // One kept in place of the one gone to; and from view to view, as long as their film is:
    // 1 s at the first, 1 s to the second, 1 s there.
    click_view(&mut run, 0, None);
    seconds(&mut run, 1.0);
    with(&mut run, |view| {
        view.eye.orbit.yaw -= 1.0;
        view.act(Action::KeepInPlace);
    });
    let replaced = kept(&run).len() == 2
        && (view(&run).stops()[0].pose.orbit.yaw - first.0.yaw + 1.0).abs() < 1e-3;
    with(&mut run, |view| view.act(Action::PlayViews));
    seconds(&mut run, 0.9);
    let waits = view(&run).frame() == 0 && look(&run) == first.1;
    seconds(&mut run, 0.6);
    let goes = (1..23).contains(&view(&run).frame()) && look(&run) == second.1;
    seconds(&mut run, 0.6);
    let arrives = is_at(view(&run).eye.orbit, second.0) && view(&run).frame() == 23;
    checks.push((
        "a view is kept in place of another, and the views are gone through as in their film",
        replaced && waits && goes && arrives,
    ));

    film(dir, &mut run, checks);
}

/// A film of the run, as small as one can be: 24 pictures beside the file. Where there is no graphics
/// driver the HUD says why there is none.
fn film(dir: &Path, run: &mut HeadlessFrames, checks: &mut Vec<(&'static str, bool)>) {
    let small = gizmol_core::paper::Paper::read("20x15mm 100dpi").expect("a size");
    with(run, |view| view.page.paper = Some(small));
    let start = |run: &mut HeadlessFrames| {
        let mut view = run.world.remove_resource::<View>().expect("the view");
        let is_begun = view.start_film(&run.world, Of::Run).is_ok();
        run.world.insert_resource(view);
        run.frame(1.0 / 60.0, view::update);
        is_begun && hud(run).contains("film: ")
    };
    let wait = |run: &mut HeadlessFrames| {
        for _ in 0..6000 {
            let said = hud(run);
            if said.contains("film: not drawn") || said.contains(".mp4") {
                break;
            }
            std::thread::sleep(std::time::Duration::from_millis(20));
            run.frame(1.0 / 60.0, view::update);
        }
        hud(run)
    };
    let films = |dir: &Path| -> Vec<String> {
        let entries = std::fs::read_dir(dir).expect("the folder").flatten();
        let names = entries.map(|e| e.file_name().to_string_lossy().into_owned());
        names.filter(|name| name.contains(".mp4")).collect()
    };
    let begun = start(run);
    let said = wait(run);
    let no_driver = said.contains("film: not drawn: cannot draw without a window");
    let written = || {
        let film = std::fs::read(dir.join("toured-1.mp4")).unwrap_or_default();
        films(dir) == ["toured-1.mp4"] && film.len() > 1000 && &film[4..8] == b"ftyp"
    };
    let ends = no_driver && films(dir).is_empty() || said.contains("toured-1.mp4") && written();
    // (without a driver there is nothing to stop)
    let mut then = String::new();
    let stops = no_driver || {
        let begun = start(run);
        with(run, |view| view.act(Action::StopFilm));
        then = wait(run);
        begun && then.contains("film: not drawn: it was stopped") && written()
    };
    let passed = begun && ends && stops;
    if !passed {
        // What a run elsewhere, a CI's, has to go on.
        let of_films = |said: &str| {
            said.lines()
                .filter(|l| l.contains("film"))
                .collect::<Vec<_>>()
                .join(" / ")
        };
        let [said, then] = [&said, &then].map(|s| of_films(s));
        println!(
            "[test]      the film: {said:?}, then {then:?}; in the folder {:?}",
            films(dir)
        );
    }
    checks.push((
        "a film of a run is written beside the file; one that is stopped leaves nothing",
        passed,
    ));
}
