//! How a drawing is finished: its light, its lines, and what is far fading.

use gizmo::renderer::components::MeshInstances;

use super::*;
use crate::finish::{Finish, Light};
use crate::orbit::Place;

/// What the light says of a drawing: how strong the lamp is, how rough its balls are, and the sum of
/// each ball's colour.
fn lit(run: &HeadlessFrames) -> (f32, f32, Vec<f32>) {
    let lamps = run.world.query::<&DirectionalLight>();
    let balls = view(run).drawing.balls();
    let materials = run.world.query::<&MaterialDesc>();
    let copies = run.world.query::<&MeshInstances>();
    let copies = copies.get(balls).expect("the balls' set");
    (
        lamps.iter().map(|lamp| lamp.intensity).sum(),
        materials.get(balls).map_or(-1.0, |m| m.roughness),
        copies
            .instances()
            .iter()
            .map(|c| c.color.x + c.color.y + c.color.z)
            .collect(),
    )
}

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let file = dir.join("finished.pdb");
    write(&file, include_str!("../../../core/tests/data/1crn.pdb"), 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    if view::setup(&mut world, font, [Source::File(file.into())]).is_err() {
        checks.push(("crambin is read to be lit", false));
        return;
    }
    let mut run = HeadlessFrames::new(world);
    seconds(&mut run, 0.1);
    press(&mut run, KeyCode::Digit2);
    seconds(&mut run, 0.1);

    // The colours under a lamp are the atoms' own; under the sky each is as dark as it lies deep, and
    // the lamp is faint; without light they are their own again, and nothing shines.
    let lamp = lit(&run);
    press(&mut run, KeyCode::Digit9);
    let soft = lit(&run);
    press(&mut run, KeyCode::Digit9);
    let flat = lit(&run);
    press(&mut run, KeyCode::Digit9);
    let again = lit(&run);
    let parts = soft.2.iter().zip(&lamp.2).map(|(s, l)| s / l);
    let parts: Vec<f32> = parts.collect();
    let buried = parts.iter().filter(|part| **part < 0.5).count();
    let out = parts.iter().filter(|part| **part > 0.9).count();
    checks.push((
        "9 lights it from all around, the deep atoms dark; then not at all; then by the lamp again",
        parts.len() == 327
            && parts.iter().all(|part| (0.2..1.001).contains(part))
            && buried > 30
            && out > 30
            && (0.1..lamp.0).contains(&soft.0)
            && (flat.0, flat.1) == (0.0, 1.0)
            && flat.2 == lamp.2
            && again == lamp,
    ));

    // 7 and 8, and undone one by one.
    let finish = |run: &HeadlessFrames| view(run).finish;
    press(&mut run, KeyCode::Digit7);
    press(&mut run, KeyCode::Digit8);
    let both = finish(&run);
    let mut back = Vec::new();
    for _ in 0..2 {
        if let Some(mut v) = run.world.get_resource_mut::<View>() {
            v.act(Action::Undo);
        }
        run.frame(1.0 / 60.0, view::update);
        back.push(finish(&run));
    }
    let plain = Finish::default();
    let lined = Finish {
        outlined: true,
        ..plain
    };
    checks.push((
        "7 draws lines round it and 8 has what is far fade, between its front and its back; undone",
        both == Finish {
            light: Light::Standard,
            outlined: true,
            faded: true,
        } && back == [lined, plain]
            && {
                let view = view(&run);
                let (front, back) = view.eye.depths;
                let middle = view.eye.orbit.away(Place::default());
                front > 0.0 && (front..back).contains(&middle)
            },
    ));
}
