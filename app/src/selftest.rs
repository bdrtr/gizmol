//! `gizmol --test`: the viewer driven without a window, through a watched file in a temporary
//! directory — loaded, played, stepped, turned, zoomed, its atoms picked and measured, replaced by
//! another molecule, refused when broken, and recovered — then a protein in a cartoon.

mod assemblies;
mod base_pairs;
mod bends;
mod chemistry;
mod clusters;
mod commands;
mod conformations;
mod crystals;
mod density;
mod displaced;
mod dna;
mod ensemble;
mod finish;
mod fit;
mod folds;
mod history;
mod interface;
mod maps;
mod menus;
mod motions;
mod notes;
mod page;
mod pockets;
mod prompt;
mod protein;
mod proteins;
mod record;
mod sequence_panel;
mod session;
mod several;
mod simulation;
mod sugars;
mod surface;
mod timeline;
mod touching;
mod tour;
mod trust;
mod values;
mod vibrations;

use std::cell::Cell;
use std::path::Path;
use std::sync::Arc;

use gizmo::core::input::mouse;
use gizmo::core::window::{DisplayScale, WindowInfo};
use gizmo::prelude::*;
use gizmo::renderer::components::Text;
use gizmo::renderer::Vertex;
use gizmo::simple::{GpuFrames, GpuFramesError, HeadlessFrames};
use gizmol_core::colour::Colouring;
use gizmol_core::formats::xyz;
use gizmol_core::measure::Measure;
use gizmol_core::mesh::TriMesh;
use gizmol_core::secondary::Secondary;
use gizmol_core::{samples, Trajectory};

use gizmol_core::style::Style;

use crate::background::{Background, EXPOSURE};
use crate::command::Command;
use crate::controls::{Action, Choice};
use crate::menu;
use crate::models::Source;
use crate::parts::{self, Does};
use crate::script::Said;
use crate::sequence;
use crate::settings;
use crate::view::{self, View};
use crate::widgets;

/// Writes `contents` and moves the file's time on by `tick` seconds from a fixed epoch, so a file
/// system with a coarse clock still shows the change.
fn write(path: &Path, contents: impl AsRef<[u8]>, tick: u64) {
    std::fs::write(path, contents).expect("the temporary file is written");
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

/// Opens `path` as the file dialog does, in place of what is shown or `beside` it.
fn open(run: &mut HeadlessFrames, path: &Path, beside: bool) -> Result<(), String> {
    let mut view = run.world.remove_resource::<View>().expect("the view");
    let opened = view.open(&[path.into()], beside);
    run.world.insert_resource(view);
    run.frame(1.0 / 60.0, view::update);
    opened
}

/// Whether a picture would be drawn by the processor: there is no graphics card.
pub fn draws_by_processor() -> bool {
    let drawn = GpuFrames::new(16, 16, |_, _| {});
    matches!(drawn, Err(GpuFramesError::SoftwareAdapter))
}

thread_local! {
    /// The screen the windows are on: how dense it is, and how large what is written there is, per cent.
    static SCREEN: Cell<(f32, u32)> = const { Cell::new((1.0, settings::USUAL)) };
}

/// Gives `world` a window that has room for a layout of 1280×800, on the [`SCREEN`] there is.
fn a_window(world: &mut World) {
    let (density, text) = SCREEN.get();
    settings::set(world, text);
    world.insert_resource(DisplayScale::from_window(1.0, 1.0, density));
    let [width, height] = [1280.0, 800.0].map(|side| side * widgets::scale(world));
    world.insert_resource(WindowInfo { width, height });
}

/// Has the pointer at `at`, pixels of the [layout](widgets::scale).
fn point(run: &mut HeadlessFrames, at: Vec2) {
    let at = at * widgets::scale(&run.world);
    run.input.set_mouse_position(at.x, at.y);
}

/// Where a point of what is drawn is in the window, pixels of the layout.
fn seen(run: &HeadlessFrames, point: Vec3) -> Option<Vec2> {
    let at = gizmo::pointer::world_to_screen(&run.world, point)?;
    Some(at / widgets::scale(&run.world))
}

/// A drag of the left button by `(dx, dy)` pixels, as a hand makes it: pressed in one frame, moved in
/// the next, then let go.
fn drag(run: &mut HeadlessFrames, (dx, dy): (f32, f32)) {
    run.input.on_mouse_button_pressed(mouse::LEFT);
    run.frame(1.0 / 60.0, view::update);
    run.input.on_mouse_delta(dx, dy);
    run.frame(1.0 / 60.0, view::update);
    run.input.on_mouse_button_released(mouse::LEFT);
}

fn press(run: &mut HeadlessFrames, key: KeyCode) {
    run.input.on_key_pressed(key as u32);
    run.frame(1.0 / 60.0, view::update);
    run.input.on_key_released(key as u32);
}

/// Does the command `line`, its files in `dir`, as a script would.
fn does(run: &mut HeadlessFrames, dir: &Path, line: &str) -> Result<Said, String> {
    let command = Command::read(line).expect(line).expect("a command");
    let mut view = run.world.remove_resource::<View>().expect("the view");
    let done = view.run(&mut run.world, &command.in_folder(dir));
    view.take_step();
    run.world.insert_resource(view);
    seconds(run, 0.1);
    done
}

/// Frames until what is on the screen is what the view asks for: at most one once the surface
/// being made is done, and two where that was another's.
fn settle(run: &mut HeadlessFrames) {
    for _ in 0..3 {
        view(run).wait_for_surface();
        if !view(run).is_behind() {
            return;
        }
        run.frame(1.0 / 60.0, view::update);
    }
}

/// Does `what` to the view, and draws a frame.
fn with<T>(run: &mut HeadlessFrames, what: impl FnOnce(&mut View) -> T) -> T {
    let mut view = run.world.get_resource_mut::<View>().expect("the view");
    let done = what(&mut view);
    drop(view);
    run.frame(1.0 / 60.0, view::update);
    done
}

fn view(run: &HeadlessFrames) -> impl std::ops::Deref<Target = View> + '_ {
    run.world.get_resource::<View>().expect("the view")
}

/// The style and the colouring of everything that no part of the scene says otherwise of.
fn look(run: &HeadlessFrames) -> (Style, Colouring) {
    view(run).scene.look()
}

/// The one surface drawn, if one is.
fn surface(run: &HeadlessFrames) -> Option<Arc<TriMesh>> {
    match view(run).surfaces.as_slice() {
        [(mesh, _)] => Some(mesh.clone()),
        _ => None,
    }
}

/// Whether each atom is in a residue with an atom within 5 Å of one of the residue `atom` is in, in
/// the first frame; and how many residues those are.
fn near(run: &HeadlessFrames, atom: u32) -> (Vec<bool>, usize) {
    let v = view(run);
    let t = &v.trajectory;
    let of = |i: usize| (&t.labels[i].chain, &t.labels[i].number);
    let count = t.elements.len();
    let own: Vec<usize> = (0..count).filter(|&i| of(i) == of(atom as usize)).collect();
    let touches = |&i: &usize| own.iter().any(|&j| distance(t, 0, i, j) <= 5.0);
    let near: std::collections::HashSet<_> = (0..count).filter(touches).map(of).collect();
    (
        (0..count).map(|i| near.contains(&of(i))).collect(),
        near.len(),
    )
}

/// How near to what it was given a copy's scale and colour are, where that is about 1: it keeps them as
/// 16-bit floats, a two-thousandth off at most.
const KEPT: f32 = 1e-3;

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
    let (a, b) = (
        t.frames.at(frame).positions[i],
        t.frames.at(frame).positions[j],
    );
    (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>().sqrt() as f32
}

fn hud(run: &HeadlessFrames) -> String {
    let hud = view(run).hud();
    text(run, hud)
}

fn text(run: &HeadlessFrames, e: Entity) -> String {
    run.world
        .query::<&Text>()
        .get(e)
        .map(|t| t.content.clone())
        .unwrap_or_default()
}

/// A click at `at`, pixels of the layout: the button down in one frame and up in the next, the mouse
/// still.
fn click(run: &mut HeadlessFrames, at: Vec2) {
    point(run, at);
    run.input.on_mouse_button_pressed(mouse::LEFT);
    run.frame(1.0 / 60.0, view::update);
    run.input.on_mouse_button_released(mouse::LEFT);
    run.frame(1.0 / 60.0, view::update);
}

/// Where the centre of atom `atom`'s ball is, of one that is in the frame drawn.
fn centre_of(view: &View, atom: u32) -> Vec3 {
    let ball = view.ball(atom).expect("the atom is in the frame");
    ball.centre.into()
}

/// Where the centre of atom `atom`'s ball is in the window.
fn seen_at(run: &HeadlessFrames, atom: u32) -> Vec2 {
    let centre = centre_of(&view(run), atom);
    seen(run, centre).expect("the atom is in view")
}

/// A click on atom `atom`, where its ball's centre is in the window.
fn click_atom(run: &mut HeadlessFrames, atom: u32) {
    let at = seen_at(run, atom);
    click(run, at);
}

/// The atoms picked, the halos drawn, and the numbers shown.
fn picked(run: &HeadlessFrames) -> (Vec<u32>, usize, Vec<String>) {
    let (atoms, halos, numbers) = {
        let v = view(run);
        let numbers = v.marks.numbers().to_vec();
        (v.picks().atoms().to_vec(), v.marks.halos(), numbers)
    };
    let numbers = numbers.into_iter().map(|e| text(run, e)).collect();
    (atoms, copies(run, halos).len(), numbers)
}

/// What the HUD should say the atoms picked measure in frame `frame`.
fn measured(t: &Trajectory, frame: usize, atoms: &[usize]) -> String {
    let points: Vec<[f64; 3]> = atoms
        .iter()
        .map(|&a| t.frames.at(frame).positions[a])
        .collect();
    Measure::of(&points).map_or_else(String::new, |m| m.to_string())
}

/// The vertices drawn of the ribbons: none while there are none.
fn ribbon_vertices(run: &HeadlessFrames) -> usize {
    vertices(run, view(run).drawing.ribbons())
}

/// The vertices drawn of the surface: none while there is none, or it is hidden.
fn surface_vertices(run: &HeadlessFrames) -> usize {
    let surface = view(run).drawing.surfaces()[0];
    let hidden = run.world.query::<&gizmo::core::IsHidden>();
    if hidden.get(surface).is_some() {
        return 0;
    }
    vertices(run, surface)
}

fn vertices(run: &HeadlessFrames, mesh: Entity) -> usize {
    let data = run.world.query::<&MeshData>();
    data.get(mesh).map_or(0, MeshData::vertex_count)
}

/// How many colours the vertices of `mesh` are in.
fn mesh_colours(run: &HeadlessFrames, mesh: Entity) -> usize {
    run.world.query::<&MeshData>().get(mesh).map_or(0, |d| {
        let colours: std::collections::HashSet<[u32; 4]> = d
            .vertices()
            .iter()
            .map(|v| v.color.map(f32::to_bits))
            .collect();
        colours.len()
    })
}

/// Where a UI node is, its corner and its size, pixels of the layout.
fn node_place(run: &HeadlessFrames, node: Entity) -> (Vec2, Vec2) {
    widgets::place(&run.world, node).expect("a node laid out and shown")
}

/// The middle of a UI node, pixels of the layout.
fn node_centre(run: &HeadlessFrames, node: Entity) -> Vec2 {
    let (corner, size) = node_place(run, node);
    corner + size / 2.0
}

/// Whether a UI node is drawn.
fn node_shown(run: &HeadlessFrames, node: Entity) -> bool {
    let nodes = run.world.query::<&gizmo::ui::Node>();
    nodes.get(node).is_some_and(|n| n.visible && n.size.x > 0.0)
}

/// A UI node's fill and its label's colour.
fn node_colours(run: &HeadlessFrames, node: Entity) -> (Vec4, Vec4) {
    let fill = run
        .world
        .query::<&gizmo::ui::BackgroundColor>()
        .get(node)
        .map(|f| f.0);
    let text = run.world.query::<&Text>().get(node).map(|t| t.color);
    (fill.unwrap_or(Vec4::ZERO), text.unwrap_or(Vec4::ZERO))
}

pub fn run() -> bool {
    let dir = std::env::temp_dir().join(format!("gizmol-test-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("a temporary directory");
    let path = dir.join("stretch.xyz");
    let stretch = samples::water_stretch(24);
    write(&path, xyz::write(&stretch), 0);

    let mut world = World::new();
    if let Err(e) = view::setup(
        &mut world,
        HeadlessFrames::font(),
        [Source::File(path.clone().into())],
    ) {
        println!("gizmol --test: the first load failed: {e}");
        return false;
    }
    // The window the pointer is in: what a click's ray is cast through.
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world);
    seconds(&mut run, 0.25);
    let mut checks: Vec<(&str, bool)> = Vec::new();

    // Loaded: 3 balls, 2 bonds of 2 halves, each drawn as long as the bond is.
    let framed = view(&run).eye.orbit;
    let stick = copies(&run, sets(&run).1).first().copied();
    checks.push(("3 atoms, 2 bonds, 4 sticks", counts(&run) == (3, 2, 4)));
    let oh = distance(&stretch, 0, 0, 1);
    checks.push((
        "a bond is drawn its length",
        (stick_length(&run, 0) - oh).abs() < KEPT,
    ));
    checks.push((
        "the sticks are as thick as the style says",
        stick
            .zip(Style::BallAndStick.stick_radius())
            .is_some_and(|(c, r)| (scale_of(&c).0 - r).abs() < KEPT * r),
    ));

    // Space plays at PLAY_FPS: half a second is ~15 frames on, and the bond follows the frame.
    press(&mut run, KeyCode::Space);
    seconds(&mut run, 0.5);
    let (frame, playing) = (view(&run).frame(), view(&run).playback.is_playing());
    checks.push(("space plays", playing && (13..=17).contains(&frame)));
    checks.push((
        "the bond follows the frame",
        (stick_length(&run, 0) - distance(&stretch, frame, 0, 1)).abs() < KEPT,
    ));
    press(&mut run, KeyCode::Space);
    let paused_at = view(&run).frame();
    press(&mut run, KeyCode::ArrowRight);
    press(&mut run, KeyCode::End);
    let stepped = (view(&run).playback.is_playing(), view(&run).frame());
    checks.push((
        "space pauses, right steps, End goes last",
        stepped == (false, 23) && paused_at < 23,
    ));

    // A drag turns the camera about the centre at the same distance; the wheel brings it nearer.
    // Where the cursor jumped to as the button went down (back into the window, or a click a program
    // makes) is not dragged.
    let before = view(&run).eye.orbit;
    run.input.on_mouse_delta(300.0, 200.0);
    drag(&mut run, (40.0, -25.0));
    let turned = view(&run).eye.orbit;
    let mut by_hand = before;
    by_hand.drag(40.0, -25.0);
    let eye = position(&run, view(&run).eye.camera());
    checks.push((
        "a drag turns the camera, distance kept; a jump as it is pressed does not",
        turned.yaw != before.yaw
            && turned.pitch != before.pitch
            && turned.distance == before.distance
            && turned == by_hand
            && eye.distance(turned.eye()) < 1e-4,
    ));

    // What a picture (P) is drawn from, set up again as the picture's thread does, without a GPU:
    // the last frame with the first, the camera where the window's is, the bond as long.
    let (source, pose) = view(&run).snapshot();
    let mut world = World::new();
    let copied = view::setup(&mut world, HeadlessFrames::font(), [source]).is_ok();
    if let Some(mut v) = world.get_resource_mut::<View>() {
        v.set_pose(pose);
    }
    let mut copy = HeadlessFrames::new(world);
    copy.frame(1.0 / 60.0, view::update);
    let (here, there) = (view(&run).pose(), view(&copy).pose());
    checks.push((
        "a picture is drawn from the frame and camera the window shows",
        copied
            && view(&copy).trajectory.frames.count() == 2
            && there == view::Pose { frame: 1, ..here }
            && position(&copy, view(&copy).eye.camera()).distance(eye) < 1e-4
            && (stick_length(&copy, 0) - stick_length(&run, 0)).abs() < 1e-6,
    ));
    run.input.on_mouse_scroll(2.0);
    run.frame(1.0 / 60.0, view::update);
    let mut expected = turned;
    expected.zoom(2.0);
    checks.push((
        "the wheel zooms",
        view(&run).eye.orbit.distance == expected.distance && expected.distance < turned.distance,
    ));
    // A drag of the right button moves the view: what was in the middle stays under the cursor,
    // the camera as far from what it turns about, and turned as it was.
    press(&mut run, KeyCode::KeyR);
    let (reframed, at_first) = (view(&run).eye.orbit == framed, seen_at(&run, 0));
    let middle = Vec3::ZERO;
    let (from, to) = (Vec2::new(640.0, 400.0), Vec2::new(790.0, 330.0));
    point(&mut run, from);
    run.input.on_mouse_button_pressed(mouse::RIGHT);
    run.frame(1.0 / 60.0, view::update);
    point(&mut run, to);
    run.input.on_mouse_delta(to.x - from.x, to.y - from.y);
    run.frame(1.0 / 60.0, view::update);
    run.input.on_mouse_button_released(mouse::RIGHT);
    run.frame(1.0 / 60.0, view::update);
    let under = seen(&run, middle);
    checks.push((
        "a drag of the right button moves the view with the cursor",
        under.is_some_and(|at| at.distance(to) < 0.1) && view(&run).eye.orbit == framed,
    ));
    // The file read again with the same atoms, as while a simulation writes it: the view stays.
    write(&path, xyz::write(&stretch), 1);
    let (moved, loaded) = (seen_at(&run, 0), view(&run).loaded);
    seconds(&mut run, 1.5);
    checks.push((
        "a file read again leaves the view where it was moved",
        view(&run).loaded == loaded + 1 && seen_at(&run, 0).distance(moved) < 0.1,
    ));
    press(&mut run, KeyCode::KeyR);
    let back = seen_at(&run, 0).distance(at_first) < 0.1;
    checks.push((
        "R reframes, turned, zoomed or moved",
        reframed && view(&run).eye.orbit == framed && back,
    ));

    // A click picks the atom under the cursor: a halo, its number, its line in the HUD.
    let last = view(&run).frame();
    click_atom(&mut run, 1);
    let numbered = |n: usize| -> Vec<String> {
        (1..=4)
            .map(|k| if k <= n { k.to_string() } else { String::new() })
            .collect()
    };
    checks.push((
        "a click picks an atom: a halo, its number, its line",
        picked(&run) == (vec![1], 1, numbered(1)) && hud(&run).contains("\n1  H  #2  ("),
    ));
    // H, O, H: the angle at the oxygen, as the file has it.
    click_atom(&mut run, 0);
    click_atom(&mut run, 2);
    checks.push((
        "three picks: the angle at the second",
        picked(&run) == (vec![1, 0, 2], 3, numbered(3))
            && hud(&run).contains(&measured(&stretch, last, &[1, 0, 2]))
            && hud(&run).contains("angle 1–2–3: 104.5°"),
    ));
    // The third clicked again, not at once, is let go: two, a distance, followed from frame to
    // frame.
    seconds(&mut run, 0.5);
    click_atom(&mut run, 2);
    let at_last = hud(&run);
    press(&mut run, KeyCode::Home);
    checks.push((
        "a picked atom clicked again is let go; the distance follows the frame",
        picked(&run).0 == [1, 0]
            && at_last.contains(&measured(&stretch, last, &[1, 0]))
            && hud(&run).contains(&measured(&stretch, 0, &[1, 0]))
            && measured(&stretch, last, &[1, 0]) != measured(&stretch, 0, &[1, 0]),
    ));
    // Two quick clicks on an atom: it is in the middle of the window, the camera as far away, and
    // what was picked still is, in the order it was.
    seconds(&mut run, 0.5);
    let before = view(&run).eye.orbit;
    click_atom(&mut run, 1);
    click_atom(&mut run, 1);
    checks.push((
        "a double click centres on the atom, the picks as they were",
        seen_at(&run, 1).distance(Vec2::new(640.0, 400.0)) < 0.1
            && view(&run).eye.orbit == before
            && picked(&run).0 == [1, 0],
    ));
    press(&mut run, KeyCode::KeyR);
    // A drag is not a click; a click on nothing, and Esc, let them all go.
    drag(&mut run, (30.0, 0.0));
    run.frame(1.0 / 60.0, view::update);
    let dragged = picked(&run).0;
    press(&mut run, KeyCode::KeyR);
    click(&mut run, Vec2::new(5.0, 795.0));
    let emptied = picked(&run);
    click_atom(&mut run, 0);
    press(&mut run, KeyCode::Escape);
    checks.push((
        "a drag picks nothing; a click on nothing and Esc let them go",
        dragged == [1, 0]
            && emptied == (vec![], 0, numbered(0))
            && picked(&run).0.is_empty()
            && !hud(&run).contains("distance"),
    ));

    // 2 fills space: no sticks, balls at the van der Waals radius; 3 is licorice; 1 goes back.
    press(&mut run, KeyCode::Digit2);
    let filled = copies(&run, sets(&run).0).first().map(|c| scale_of(c).0);
    let vdw = gizmol_core::Element::O.vdw_radius() as f32;
    checks.push((
        "2: space filling, no sticks, vdW balls",
        counts(&run) == (3, 2, 0)
            && filled.is_some_and(|r| (r - vdw).abs() < KEPT)
            && hud(&run).contains("space filling"),
    ));
    press(&mut run, KeyCode::Digit3);
    press(&mut run, KeyCode::Digit1);
    checks.push((
        "3 then 1: licorice, then ball and stick again",
        counts(&run) == (3, 2, 4) && hud(&run).contains("ball and stick"),
    ));

    // B: on white, the text dark; on black, and grey again, pale.
    let mut looks = Vec::new();
    for _ in 0..3 {
        press(&mut run, KeyCode::KeyB);
        let v = view(&run);
        let cameras = run.world.query::<&Camera>();
        let behind = cameras.get(v.eye.camera()).and_then(|c| c.clear_color);
        let behind = behind.map(|c| c.x * EXPOSURE);
        let texts = run.world.query::<&Text>();
        let ink = texts.get(v.hud()).map(|t| t.color.x);
        looks.push((behind, ink.is_some_and(|i| i > 0.5)));
    }
    checks.push((
        "B draws on white, the text dark, then on black and on grey again",
        looks == [(Some(1.0), false), (Some(0.0), true), (Some(0.05), true)],
    ));

    // The file becomes benzene: drawn again, by the same sets.
    let set_count = |run: &HeadlessFrames| run.world.query::<&MeshInstances>().iter().count();
    let before = (sets(&run), set_count(&run));
    write(&path, xyz::write(&samples::benzene()), 2);
    seconds(&mut run, 1.5);
    checks.push((
        "the file changed: benzene, 12 atoms, 12 bonds",
        counts(&run) == (12, 12, 24),
    ));
    checks.push((
        "the same sets draw it, none added",
        (sets(&run), set_count(&run)) == before,
    ));

    // A broken file is refused: benzene stays, and the HUD says why.
    write(&path, "12\nbenzene, cut short\nC 0 0 0\n", 3);
    seconds(&mut run, 1.5);
    checks.push((
        "a broken file is refused, the last one kept",
        counts(&run).0 == 12 && hud(&run).contains("refused"),
    ));
    write(&path, xyz::write(&samples::water()), 4);
    seconds(&mut run, 1.5);
    checks.push((
        "mended, it is read again",
        counts(&run).0 == 3 && !hud(&run).contains("refused"),
    ));
    protein::check(&dir, &mut checks);
    dna::check(&dir, &mut checks);
    sequence_panel::check(&dir, &mut checks);
    assemblies::check(&dir, &mut checks);
    ensemble::check(&dir, &mut checks);
    values::check(&dir, &mut checks);
    several::check(&dir, &mut checks);
    notes::check(&dir, &mut checks);
    history::check(&dir, &mut checks);
    session::check(&dir, &mut checks);
    simulation::check(&dir, &mut checks);
    timeline::check(&dir, &mut checks);
    trust::check(&dir, &mut checks);
    bends::check(&dir, &mut checks);
    touching::check(&dir, &mut checks);
    clusters::check(&dir, &mut checks);
    chemistry::check(&dir, &mut checks);
    conformations::check(&dir, &mut checks);
    finish::check(&dir, &mut checks);
    page::check(&dir, &mut checks);
    tour::check(&dir, &mut checks);
    commands::check(&dir, &mut checks);
    record::check(&dir, &mut checks);
    prompt::check(&dir, &mut checks);
    maps::check(&dir, &mut checks);
    menus::check(&dir, &mut checks);
    fit::check(&dir, &mut checks);
    displaced::check(&dir, &mut checks);
    sugars::check(&dir, &mut checks);
    density::check(&dir, &mut checks);
    pockets::check(&dir, &mut checks);
    folds::check(&dir, &mut checks);
    motions::check(&dir, &mut checks);
    interface::check(&dir, &mut checks);
    base_pairs::check(&dir, &mut checks);
    proteins::check(&dir, &mut checks);
    crystals::check(&dir, &mut checks);
    vibrations::check(&dir, &mut checks);
    surface::check(&dir, &mut checks);
    checks.push((
        "all that is in a window is where it should be on a dense screen, what is written large",
        on_a_dense_screen(&dir),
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

/// Goes through what has to do with where things are in a window once more, on a screen of one and a
/// quarter times the density, what is written 1.6 times as large as usual: whether all is as it was. What
/// is not is named.
fn on_a_dense_screen(dir: &Path) -> bool {
    let dir = dir.join("dense");
    std::fs::create_dir_all(&dir).expect("a temporary directory");
    let usual = SCREEN.replace((1.25, 160));
    let mut checks = Vec::new();
    sequence_panel::check(&dir, &mut checks);
    several::check(&dir, &mut checks);
    notes::check(&dir, &mut checks);
    simulation::check(&dir, &mut checks);
    timeline::check(&dir, &mut checks);
    trust::check(&dir, &mut checks);
    bends::check(&dir, &mut checks);
    touching::check(&dir, &mut checks);
    clusters::check(&dir, &mut checks);
    page::check(&dir, &mut checks);
    prompt::check(&dir, &mut checks);
    maps::check(&dir, &mut checks);
    menus::check(&dir, &mut checks);
    SCREEN.set(usual);
    let wrong = checks.iter().filter(|(_, passed)| !passed);
    wrong.for_each(|(name, _)| println!("[test] FAIL on a dense screen: {name}"));
    checks.iter().all(|(_, passed)| *passed)
}

/// Lets frames pass until what is being written is.
fn until_written(run: &mut HeadlessFrames) {
    for _ in 0..2000 {
        if !view(run).is_busy() {
            return;
        }
        std::thread::sleep(std::time::Duration::from_millis(2));
        seconds(run, 0.02);
    }
}
