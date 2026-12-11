//! A run played, gone through along the timeline, and smoothed.

use crate::timeline;

use super::simulation::{dcd_of, undo};
use super::*;

/// How many frames crambin turns and drifts for, the turn of each, radians, and its drift, Å.
const FRAMES: i32 = 101;
const TURN: f64 = 0.02;
const DRIFT: f64 = 0.6;

/// How far atom 5 of the frame shown is drawn from the axis it turns about, which is at its 200th,
/// and how far it is from there by itself.
fn out(run: &HeadlessFrames) -> (f64, f64) {
    let v = view(run);
    let now = v.trajectory.frames.at(v.frame);
    let apart = |at: &[[f64; 3]]| gizmol_core::model::distance(at[5], at[200]);
    (apart(&now.positions), apart(now.exact()))
}

/// The least and the greatest that an atom of the frame drawn is before the camera, and the camera's
/// near and far planes.
fn depths(run: &HeadlessFrames) -> ([f32; 2], [f32; 2]) {
    let v = view(run);
    let at = |e: Entity| {
        let transforms = run.world.query::<&Transform>();
        transforms.get(e).map(|t| (t.position, t.rotation))
    };
    let (eye, turned) = at(v.camera).expect("a camera");
    let depth = |atom: u32| {
        let centre = Vec3::from(v.ball(atom).centre);
        (centre - eye).dot(turned * Vec3::NEG_Z)
    };
    let each = (0..v.trajectory.elements.len() as u32).map(depth);
    let reach = each.fold([f32::MAX, f32::MIN], |[least, most], d| {
        [least.min(d), most.max(d)]
    });
    let cameras = run.world.query::<&Camera>();
    let planes = cameras.get(v.camera).map(|c| [c.near, c.far]);
    (reach, planes.expect("a camera"))
}

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let dir = dir.join("timeline");
    let made = std::fs::create_dir_all(&dir).is_ok();
    let (structure, path) = (dir.join("turn.pdb"), dir.join("turn.dcd"));
    write(
        &structure,
        include_str!("../../../core/tests/data/1crn.pdb"),
        0,
    );
    let mut world = World::new();
    let font = HeadlessFrames::font();
    if !made || view::setup(&mut world, font, [Source::File(structure.into())]).is_err() {
        checks.push(("crambin is read to be played", false));
        return;
    }
    view::setup_panels(&mut world, font);
    world.insert_resource(gizmo::core::window::WindowInfo {
        width: 1280.0,
        height: 800.0,
    });
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.1);
    let shown = |run: &HeadlessFrames| timeline::shown(&run.world).expect("the timeline");
    let alone = !node_shown(&run, shown(&run).root);

    let places = view(&run).trajectory.frames.first().positions.clone();
    let [ax, ay, _] = places[200];
    let place = |k: i32, atom: usize| {
        let [x, y, z] = places[atom];
        let (sin, cos) = (f64::from(k) * TURN).sin_cos();
        let (x, y) = (x - ax, y - ay);
        let along = ax + x * cos - y * sin + f64::from(k) * DRIFT;
        [along, ay + x * sin + y * cos, z]
    };
    write(&path, dcd_of(places.len(), 0, FRAMES, place), 0);
    let opened = open(&mut run, &path, false).is_ok();
    seconds(&mut run, 0.1);

    // The line is as long as there is room for; a click on its middle goes there, a drag past its
    // end to the last frame. The molecule is not turned by it.
    let bar = shown(&run);
    let (from, length) = bar.line;
    let on = |along: f32| from + Vec2::new(length * along, 0.0);
    let turned = view(&run).orbit;
    let stands = {
        let sequence = crate::sequence::shown(&run.world)
            .expect("the sequence")
            .root;
        let nodes = run.world.query::<&gizmo::ui::Node>();
        let of = |node: Entity| nodes.get(node).map(|n| (n.position.y, n.size.y));
        let (bar, over) = (
            of(bar.root).expect("laid out"),
            of(sequence).expect("laid out"),
        );
        bar.0 + bar.1 == 800.0 && over.0 + over.1 == bar.0
    };
    click(&mut run, on(0.5));
    let gone = (view(&run).frame, text(&run, bar.said[0]));
    run.input.on_mouse_button_pressed(mouse::LEFT);
    run.frame(1.0 / 60.0, view::update);
    let end = on(1.2);
    run.input.set_mouse_position(end.x, end.y - 300.0);
    run.frame(1.0 / 60.0, view::update);
    let dragged = (view(&run).frame, text(&run, bar.said[0]));
    run.input.on_mouse_button_released(mouse::LEFT);
    run.frame(1.0 / 60.0, view::update);
    let knob = node_centre(&run, bar.knob).x;
    checks.push((
        "a run has a timeline under the sequence: a click goes to its frame, a drag on through them",
        alone
            && opened
            && stands
            && length > 500.0
            && gone == (50, "51/101 · 50 ps".into())
            && dragged == (100, "101/101 · 100 ps".into())
            && (knob - (from.x + length - 7.0)).abs() <= 1.0
            && view(&run).orbit == turned,
    ));

    // Sixty ångström from where it began, and drawn whole.
    let mut kept = true;
    for yaw in [0.0, 1.57, 3.1, 4.7] {
        if let Some(mut view) = run.world.get_resource_mut::<View>() {
            view.orbit.yaw = yaw;
            view.orbit.distance = 120.0;
        }
        run.frame(1.0 / 60.0, view::update);
        let ([least, most], [near, far]) = depths(&run);
        kept &= near < least && far > most;
    }
    checks.push((
        "what drifts far from where its run began is not cut off by the camera's planes",
        kept,
    ));

    // Played from its button, at the pace of the two beside it: thirty a second, sixty, and back.
    press(&mut run, KeyCode::Home);
    let play = node_centre(&run, bar.play);
    click(&mut run, play);
    let begun = view(&run).frame;
    seconds(&mut run, 0.5);
    let at_thirty = view(&run).frame - begun;
    let [slower, faster, less, more] = bar.steps.map(|node| node_centre(&run, node));
    click(&mut run, faster);
    let begun = view(&run).frame;
    let says = [text(&run, bar.play), text(&run, bar.said[1])];
    seconds(&mut run, 0.5);
    let at_sixty = view(&run).frame - begun;
    press(&mut run, KeyCode::ArrowDown);
    click(&mut run, slower);
    let slow = text(&run, bar.said[1]);
    click(&mut run, play);
    checks.push((
        "its buttons play it, faster and slower, as the keys do",
        (14..=16).contains(&at_thirty)
            && (29..=31).contains(&at_sixty)
            && says == ["Pause", "60 fps"]
            && slow == "20 fps"
            && !view(&run).playing
            && text(&run, bar.play) == "Play",
    ));

    // What turns is smaller in the mean of its frames, and what is measured of it is not.
    click(&mut run, on(0.5));
    let (_, really) = out(&run);
    click(&mut run, more);
    let three = text(&run, bar.said[2]);
    for _ in 0..8 {
        press(&mut run, KeyCode::KeyE);
    }
    let (drawn, measured) = out(&run);
    // The mean of a circle's points from 15 turns before to 15 after.
    let mean = (1..=15).map(|k| 2.0 * (f64::from(k) * TURN).cos());
    let mean = (1.0 + mean.sum::<f64>()) / 31.0;
    let [five, axis] = [5, 200].map(|atom: usize| places[atom]);
    let across = ((five[0] - axis[0]).powi(2) + (five[1] - axis[1]).powi(2)).sqrt();
    let expected = ((across * mean).powi(2) + (five[2] - axis[2]).powi(2)).sqrt();
    let says = hud(&run).contains("atoms drawn at their mean over 31 frames, measured in this one");
    let most = text(&run, bar.said[2]);
    undo(&mut run);
    let undone = text(&run, bar.said[2]);
    click(&mut run, less);
    press(&mut run, KeyCode::KeyQ);
    let fewer = text(&run, bar.said[2]);
    checks.push((
        "E smooths a run over more frames and Q over fewer: drawn at the mean, measured as it is",
        view(&run).frame == 50
            && three == "smooth 3"
            && [most, undone, fewer] == ["smooth 31", "smooth 21", "smooth 7"]
            && (drawn - expected).abs() < 1e-3
            && really - drawn > 0.1
            && (measured - really).abs() < 1e-9
            && says,
    ));

    // Laid over one another first, nothing turns, and nothing is smaller.
    press(&mut run, KeyCode::KeyG);
    let (drawn, _) = out(&run);
    (0..4).for_each(|_| press(&mut run, KeyCode::KeyQ));
    let says = text(&run, bar.said[2]);
    checks.push((
        "what is laid over one another is smoothed as it lies, and Q at last leaves each frame alone",
        (drawn - really).abs() < 1e-3 && says == "not smooth" && !hud(&run).contains("mean over"),
    ));
}
