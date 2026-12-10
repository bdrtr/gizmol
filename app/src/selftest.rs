//! `gizmol --test`: the viewer driven without a window, through a watched file in a temporary
//! directory — loaded, played, stepped, turned, zoomed, replaced by another molecule, refused when
//! broken, and recovered.

use std::path::Path;

use gizmo::core::input::mouse;
use gizmo::prelude::*;
use gizmo::renderer::components::Text;
use gizmo::simple::HeadlessFrames;
use gizmol_core::formats::xyz;
use gizmol_core::{samples, Trajectory};

use gizmol_core::style::Style;

use crate::view::{self, Source, View};

/// Writes `text` and moves the file's time on by `tick` seconds from a fixed epoch, so a file
/// system with a coarse clock still shows the change.
fn write(path: &Path, text: &str, tick: u64) {
    std::fs::write(path, text).expect("the temporary file is written");
    let file = std::fs::File::options()
        .write(true)
        .open(path)
        .expect("and opened");
    file.set_modified(
        std::time::SystemTime::UNIX_EPOCH + std::time::Duration::from_secs(2_000_000 + tick),
    )
    .expect("and its time set");
}

fn seconds(run: &mut HeadlessFrames, s: f32) {
    for _ in 0..(s * 60.0).round() as u32 {
        run.frame(1.0 / 60.0, view::update);
    }
}

fn press(run: &mut HeadlessFrames, key: KeyCode) {
    run.input.on_key_pressed(key as u32);
    run.frame(1.0 / 60.0, view::update);
    run.input.on_key_released(key as u32);
}

fn view(run: &HeadlessFrames) -> impl std::ops::Deref<Target = View> + '_ {
    run.world.get_resource::<View>().expect("the view")
}

/// The copies a set draws.
fn copies(run: &HeadlessFrames, set: Entity) -> Vec<MeshInstance> {
    run.world
        .query::<&MeshInstances>()
        .get(set)
        .map(|s| s.instances().to_vec())
        .unwrap_or_default()
}

/// The balls' and the sticks' sets.
fn sets(run: &HeadlessFrames) -> (Entity, Entity) {
    let v = view(run);
    (v.drawing.balls(), v.drawing.sticks())
}

/// Balls, bonds and sticks.
fn counts(run: &HeadlessFrames) -> (usize, usize, usize) {
    let (balls, sticks) = sets(run);
    let bonds = view(run).bonds.len();
    (copies(run, balls).len(), bonds, copies(run, sticks).len())
}

/// How far a copy's transform scales its mesh's X and Y.
fn scale_of(copy: &MeshInstance) -> (f32, f32) {
    (
        copy.transform.x_axis.truncate().length(),
        copy.transform.y_axis.truncate().length(),
    )
}

fn position(run: &HeadlessFrames, e: Entity) -> Vec3 {
    run.world
        .query::<&Transform>()
        .get(e)
        .map_or(Vec3::NAN, |t| t.position)
}

/// The two halves of bond `k`, end to end: the bond's drawn length.
fn stick_length(run: &HeadlessFrames, k: usize) -> f32 {
    let sticks = copies(run, sets(run).1);
    (0..2)
        .map(|h| {
            sticks
                .get(2 * k + h)
                .map_or(f32::NAN, |c| scale_of(c).1 * 2.0)
        })
        .sum()
}

fn distance(t: &Trajectory, frame: usize, i: usize, j: usize) -> f32 {
    let (a, b) = (t.frames[frame].positions[i], t.frames[frame].positions[j]);
    (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>().sqrt() as f32
}

fn hud(run: &HeadlessFrames) -> String {
    let texts = run.world.query::<&Text>();
    texts
        .iter()
        .map(|t| t.content.clone())
        .next()
        .unwrap_or_default()
}

pub fn run() -> bool {
    let dir = std::env::temp_dir().join(format!("gizmol-test-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("a temporary directory");
    let path = dir.join("stretch.xyz");
    let stretch = samples::water_stretch(24);
    write(&path, &xyz::write(&stretch), 0);

    let mut world = World::new();
    if let Err(e) = view::setup(
        &mut world,
        HeadlessFrames::font(),
        Source::File(path.clone()),
    ) {
        println!("gizmol --test: the first load failed: {e}");
        return false;
    }
    let mut run = HeadlessFrames::new(world);
    seconds(&mut run, 0.25);
    let mut checks: Vec<(&str, bool)> = Vec::new();

    // Loaded: 3 balls, 2 bonds of 2 halves, each drawn as long as the bond is.
    let framed = view(&run).orbit;
    let stick = copies(&run, sets(&run).1).first().copied();
    checks.push(("3 atoms, 2 bonds, 4 sticks", counts(&run) == (3, 2, 4)));
    let oh = distance(&stretch, 0, 0, 1);
    checks.push((
        "a bond is drawn its length",
        (stick_length(&run, 0) - oh).abs() < 1e-4,
    ));
    checks.push((
        "the sticks are as thick as the style says",
        stick
            .zip(Style::BallAndStick.stick_radius())
            .is_some_and(|(c, r)| (scale_of(&c).0 - r).abs() < 1e-6),
    ));

    // Space plays at PLAY_FPS: half a second is ~15 frames on, and the bond follows the frame.
    press(&mut run, KeyCode::Space);
    seconds(&mut run, 0.5);
    let (frame, playing) = (view(&run).frame, view(&run).playing);
    checks.push(("space plays", playing && (13..=17).contains(&frame)));
    checks.push((
        "the bond follows the frame",
        (stick_length(&run, 0) - distance(&stretch, frame, 0, 1)).abs() < 1e-4,
    ));
    press(&mut run, KeyCode::Space);
    let paused_at = view(&run).frame;
    press(&mut run, KeyCode::ArrowRight);
    press(&mut run, KeyCode::End);
    let stepped = (view(&run).playing, view(&run).frame);
    checks.push((
        "space pauses, right steps, End goes last",
        stepped == (false, 23) && paused_at < 23,
    ));

    // A drag turns the camera about the centre at the same distance; the wheel brings it nearer.
    let before = view(&run).orbit;
    run.input.on_mouse_button_pressed(mouse::LEFT);
    run.input.on_mouse_delta(40.0, -25.0);
    run.frame(1.0 / 60.0, view::update);
    run.input.on_mouse_button_released(mouse::LEFT);
    let turned = view(&run).orbit;
    let eye = position(&run, view(&run).camera);
    checks.push((
        "a drag turns the camera, distance kept",
        turned.yaw != before.yaw
            && turned.pitch != before.pitch
            && turned.distance == before.distance
            && eye.distance(turned.eye()) < 1e-4,
    ));
    run.input.on_mouse_scroll(2.0);
    run.frame(1.0 / 60.0, view::update);
    let mut expected = turned;
    expected.zoom(2.0);
    checks.push((
        "the wheel zooms",
        view(&run).orbit.distance == expected.distance && expected.distance < turned.distance,
    ));
    press(&mut run, KeyCode::KeyR);
    checks.push(("R reframes", view(&run).orbit == framed));

    // 2 fills space: no sticks, balls at the van der Waals radius; 3 is licorice; 1 goes back.
    press(&mut run, KeyCode::Digit2);
    let filled = copies(&run, sets(&run).0).first().map(|c| scale_of(c).0);
    let vdw = gizmol_core::Element::O.vdw_radius() as f32;
    checks.push((
        "2: space filling, no sticks, vdW balls",
        counts(&run) == (3, 2, 0)
            && filled.is_some_and(|r| (r - vdw).abs() < 1e-5)
            && hud(&run).contains("space filling"),
    ));
    press(&mut run, KeyCode::Digit3);
    press(&mut run, KeyCode::Digit1);
    checks.push((
        "3 then 1: licorice, then ball and stick again",
        counts(&run) == (3, 2, 4) && hud(&run).contains("ball and stick"),
    ));

    // The file becomes benzene: drawn again, by the same two sets.
    write(&path, &xyz::write(&samples::benzene()), 1);
    seconds(&mut run, 1.5);
    checks.push((
        "the file changed: benzene, 12 atoms, 12 bonds",
        counts(&run) == (12, 12, 24),
    ));
    checks.push((
        "two sets draw it all",
        run.world.query::<&MeshInstances>().iter().count() == 2,
    ));

    // A broken file is refused: benzene stays, and the HUD says why.
    write(&path, "12\nbenzene, cut short\nC 0 0 0\n", 2);
    seconds(&mut run, 1.5);
    checks.push((
        "a broken file is refused, the last one kept",
        counts(&run).0 == 12 && hud(&run).contains("refused"),
    ));
    write(&path, &xyz::write(&samples::water()), 3);
    seconds(&mut run, 1.5);
    checks.push((
        "mended, it is read again",
        counts(&run).0 == 3 && !hud(&run).contains("refused"),
    ));
    std::fs::remove_dir_all(&dir).ok();

    let ok = checks.iter().all(|c| c.1);
    for (name, passed) in &checks {
        println!("[test] {} {name}", if *passed { "ok  " } else { "FAIL" });
    }
    println!(
        "gizmol --test: {} of {} → {}",
        checks.iter().filter(|c| c.1).count(),
        checks.len(),
        if ok { "ok" } else { "FAILED" }
    );
    ok
}
