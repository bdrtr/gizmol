//! `gizmol --test`: the viewer driven without a window, through a watched file in a temporary
//! directory — loaded, played, stepped, turned, zoomed, its atoms picked and measured, replaced by
//! another molecule, refused when broken, and recovered — then a protein in a cartoon.

mod chemistry;
mod commands;
mod conformations;
mod finish;
mod history;
mod maps;
mod notes;
mod page;
mod prompt;
mod record;
mod session;
mod several;
mod simulation;
mod timeline;
mod tour;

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
use crate::controls::{Action, Choice};
use crate::menu;
use crate::models::Source;
use crate::parts::{self, Does};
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

fn press(run: &mut HeadlessFrames, key: KeyCode) {
    run.input.on_key_pressed(key as u32);
    run.frame(1.0 / 60.0, view::update);
    run.input.on_key_released(key as u32);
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

/// Crambin from its PDB file, in a view of its own: opened as a cartoon, picked on its ribbon,
/// shown in another style and back, coloured three ways, and its helices and strands worked out
/// once the file no longer states them.
fn protein(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let path = dir.join("crambin.pdb");
    let text = include_str!("../../core/tests/data/1crn.pdb");
    write(&path, text, 0);
    let mut world = World::new();
    if view::setup(
        &mut world,
        HeadlessFrames::font(),
        [Source::File(path.clone().into())],
    )
    .is_err()
    {
        checks.push(("crambin is read", false));
        return;
    }
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world);
    seconds(&mut run, 0.25);
    let balls = |run: &HeadlessFrames| copies(run, sets(run).0).len();
    checks.push((
        "a protein opens as a cartoon: ribbons, no balls, its structure as the file states",
        look(&run).0 == Style::Cartoon
            && ribbon_vertices(&run) > 0
            && balls(&run) == 0
            && hud(&run).contains(
                "cartoon: 46 amino acids in 1 chain · helices and strands as the file states",
            ),
    ));

    // A click on the ribbon where it passes an alpha carbon picks one.
    let ca = view(&run).polymer.backbones[0].residues[9].ca;
    click_atom(&mut run, ca);
    let picked = view(&run).picks().atoms().to_vec();
    let name = |a: &u32| view(&run).trajectory.labels[*a as usize].name;
    checks.push((
        "a click on the ribbon picks an alpha carbon",
        picked.len() == 1 && name(&picked[0]) == "CA" && hud(&run).contains("\n1  C  CA "),
    ));

    // With it picked the keys are for its residue: over the cartoon, in licorice and then in
    // balls, its own atoms alone.
    let ribbons = ribbon_vertices(&run);
    let labels = view(&run).trajectory.labels.clone();
    let number = &labels[picked[0] as usize].number;
    let residue = labels.iter().filter(|l| l.number == *number).count();
    let keys = format!("selected: chain A and {number} · 1 residue, {residue} atoms · ");
    let target = hud(&run).contains(&format!("{keys}cartoon"));
    press(&mut run, KeyCode::Digit3);
    let licorice = (ribbon_vertices(&run), balls(&run), look(&run).0);
    press(&mut run, KeyCode::Digit2);
    let parts = view(&run).scene.parts.len();
    let filling = hud(&run).contains(&format!("{keys}space filling"));
    press(&mut run, KeyCode::Escape);
    checks.push((
        "3 with a residue picked draws it in licorice over the cartoon; 2, the same one in balls",
        target
            && licorice == (ribbons, residue, Style::Cartoon)
            && filling
            && parts == 2
            && balls(&run) == residue,
    ));

    press(&mut run, KeyCode::Digit1);
    let as_balls = (ribbon_vertices(&run), balls(&run));
    press(&mut run, KeyCode::Digit4);
    checks.push((
        "1 draws its 327 atoms and no ribbons; 4 the cartoon again, the residue over it",
        as_balls == (0, 327) && ribbon_vertices(&run) == ribbons && balls(&run) == residue,
    ));
    if let Some(mut v) = run.world.get_resource_mut::<View>() {
        v.show(view::Look::default()).expect("everything is there");
    }
    run.frame(1.0 / 60.0, view::update);

    // C steps the colouring: by structure (helix, strand, coil), by chain (crambin has one), a
    // rainbow (an amino acid each), by B factor, its scale in the HUD, and back.
    let mut seen = Vec::new();
    let mut scaled = Vec::new();
    for _ in 0..4 {
        scaled.push(hud(&run).contains("B factor: blue"));
        seen.push((
            mesh_colours(&run, view(&run).drawing.ribbons()),
            hud(&run).contains(look(&run).1.name()),
        ));
        press(&mut run, KeyCode::KeyC);
    }
    checks.push((
        "C colours the cartoon by structure, by chain, as a rainbow, by B factor, and back",
        seen[..3] == [(3, true), (1, true), (46, true)]
            && seen[3].0 > 20
            && seen[3].1
            && scaled == [false, false, false, true]
            && mesh_colours(&run, view(&run).drawing.ribbons()) == 3,
    ));

    // N on Tyr 29's alpha carbon: the residues around it in ball and stick over the cartoon, the
    // camera nearer; N again, everything as it was.
    press(&mut run, KeyCode::Escape);
    let tyr = view(&run).polymer.backbones[0].residues[28].ca;
    click_atom(&mut run, tyr);
    let before = (view(&run).eye.orbit.distance, balls(&run));
    press(&mut run, KeyCode::KeyN);
    let (atoms, residues) = near(&run, tyr);
    let atoms = atoms.iter().filter(|&&a| a).count();
    let narrowed = (
        balls(&run),
        ribbon_vertices(&run) > 0,
        view(&run).eye.orbit.distance,
    );
    let said = hud(&run).contains(&format!(
        "site: {residues} residues, residues within 5 of (chain A and 29) ·"
    ));
    press(&mut run, KeyCode::KeyN);
    let after = (view(&run).eye.orbit.distance, balls(&run));
    checks.push((
        "N shows the residues around the picked one over the cartoon, nearer; N again, all",
        atoms == narrowed.0 && narrowed.1 && narrowed.2 < before.0 && said && after == before,
    ));
    press(&mut run, KeyCode::Escape);

    // P, the view turned: a picture of it beside the file, twice the window's size, and the HUD
    // says where. Without a graphics driver (a CI machine) the HUD says why there is none.
    if let Some(mut v) = run.world.get_resource_mut::<View>() {
        v.eye.orbit.yaw += 1.0;
    }
    if draws_by_processor() {
        println!("[test] --   P: not tried, a picture that large takes the processor minutes");
    } else {
        press(&mut run, KeyCode::KeyP);
        let drawing = hud(&run).contains("picture: drawing");
        for _ in 0..600 {
            if !hud(&run).contains("picture: drawing") {
                break;
            }
            std::thread::sleep(std::time::Duration::from_millis(20));
            run.frame(1.0 / 60.0, view::update);
        }
        let out = dir.join("crambin-1.png");
        let said = hud(&run);
        let written = image::image_dimensions(&out).ok() == Some((2560, 1600))
            && said.contains(&format!("picture: {}", out.display()));
        let no_driver =
            !out.exists() && said.contains("picture: not drawn: cannot draw without a window");
        checks.push((
            "P draws the view, turned, into a picture beside the file, twice the window's size",
            drawing && (written || no_driver),
        ));
    }

    // The file without its HELIX and SHEET records: the structure from hydrogen bonds.
    let stated = view(&run).structure.clone();
    let unstated: String = text
        .lines()
        .filter(|l| !l.starts_with("HELIX") && !l.starts_with("SHEET"))
        .map(|l| format!("{l}\n"))
        .collect();
    write(&path, &unstated, 1);
    seconds(&mut run, 1.5);
    let found = view(&run).structure.clone();
    checks.push((
        "a file that states no helices: found from hydrogen bonds",
        hud(&run).contains("helices and strands from hydrogen bonds")
            && found.len() == 1
            && found != stated
            && found[0].iter().filter(|&&k| k == Secondary::Helix).count() >= 15,
    ));
}

/// The Drew–Dickerson dodecamer, in a view of its own: opened as a cartoon of two strands, its
/// water hidden, a click on the tube picking a sugar's C4′.
fn dna(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let path = dir.join("dodecamer.pdb");
    write(&path, include_str!("../../core/tests/data/1bna.pdb"), 0);
    let mut world = World::new();
    if view::setup(
        &mut world,
        HeadlessFrames::font(),
        [Source::File(path.into())],
    )
    .is_err()
    {
        checks.push(("1BNA is read", false));
        return;
    }
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world);
    seconds(&mut run, 0.25);
    let shown = look(&run).0 == Style::Cartoon
        && ribbon_vertices(&run) > 0
        && copies(&run, sets(&run).0).is_empty()
        && hud(&run).contains("cartoon: 24 nucleotides in 2 chains\n");
    let c4 = view(&run).polymer.nucleic[0].nucleotides[5].c4;
    click_atom(&mut run, c4);
    let picked = view(&run).picks().atoms().to_vec();
    let name = |a: u32| view(&run).trajectory.labels[a as usize].name;
    checks.push((
        "DNA opens as a cartoon, its water hidden; a click on the tube picks a C4'",
        shown && picked.len() == 1 && name(picked[0]) == "C4'",
    ));

    // H on the picked C4' (strand A): strand A's tube and rungs gone, strand B's kept, the pick
    // let go; H with nothing picked, both again.
    let both = ribbon_vertices(&run);
    press(&mut run, KeyCode::KeyH);
    let one = ribbon_vertices(&run);
    let hid = hud(&run).contains("hidden: chain A ·") && view(&run).picks().atoms().is_empty();
    press(&mut run, KeyCode::KeyH);
    checks.push((
        "H hides the picked atom's chain; with nothing picked, shows it again",
        hid && one > 0
            && 2 * one == both
            && ribbon_vertices(&run) == both
            && !hud(&run).contains("hidden:"),
    ));

    // O's opening, without the dialog: crambin in place of the DNA (its file as `protein` left
    // it, without HELIX and SHEET), nothing picked; a broken file refused, the view kept; then
    // crambin's file changed, and followed.
    let crambin = dir.join("crambin.pdb");
    let opened = open(&mut run, &crambin, false).is_ok()
        && view(&run).models().names() == "crambin.pdb"
        && view(&run).picks().atoms().is_empty()
        && view(&run).polymer.nucleic.is_empty()
        && hud(&run).contains(
            "cartoon: 46 amino acids in 1 chain · helices and strands from hydrogen bonds",
        );
    let broken = dir.join("broken.pdb");
    write(&broken, "ATOM      1  N   GLY A   1       0.000\n", 0);
    let refused = open(&mut run, &broken, false).is_err_and(|e| e.contains("line 1"))
        && view(&run).models().names() == "crambin.pdb";
    write(&crambin, include_str!("../../core/tests/data/1crn.pdb"), 2);
    seconds(&mut run, 1.5);
    checks.push((
        "a file opened in place of another: drawn, nothing picked, a broken one refused, watched",
        opened && refused && hud(&run).contains("helices and strands as the file states"),
    ));

    // Bond orders: crambin in ball and stick draws each of its 62 double bonds (its carbonyls,
    // its rings in their Kekulé form) as two thinner sticks — from its mmCIF file, which states
    // them, and from its PDB file, which does not, from the dictionary's table.
    let thin_sticks = |run: &HeadlessFrames| {
        let thickness: Vec<f32> = copies(run, sets(run).1)
            .iter()
            .map(|c| scale_of(c).0)
            .collect();
        let thickest = thickness.iter().copied().fold(0.0, f32::max);
        thickness.iter().filter(|&&s| s < 0.8 * thickest).count()
    };
    press(&mut run, KeyCode::Digit1);
    let (_, pdb_bonds, pdb_sticks) = counts(&run);
    let pdb_thin = thin_sticks(&run);
    let cif = dir.join("crambin.cif");
    write(&cif, include_str!("../../core/tests/data/1crn.cif"), 0);
    let opened = open(&mut run, &cif, false).is_ok();
    press(&mut run, KeyCode::Digit1);
    let (_, bonds, sticks) = counts(&run);
    checks.push((
        "a double bond is two thinner sticks, from an mmCIF file's orders or the dictionary's",
        opened
            && bonds == pdb_bonds
            && sticks == pdb_sticks
            && sticks == 2 * (bonds + 62)
            && pdb_thin == 4 * 62
            && thin_sticks(&run) == 4 * 62,
    ));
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

/// The sequence panel (S), in a window of its own: crambin's letters, clicks on them and on the
/// panel, the wheel over it, then 1BNA's two strands.
fn sequence_panel(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let path = dir.join("panel-crambin.pdb");
    write(&path, include_str!("../../core/tests/data/1crn.pdb"), 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    if view::setup(&mut world, font, [Source::File(path.into())]).is_err() {
        checks.push(("crambin is read for the sequence panel", false));
        return;
    }
    sequence::setup(&mut world, font);
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.25);
    let panel = |run: &HeadlessFrames| sequence::shown(&run.world).expect("the panel");

    // Crambin's 46 letters along the bottom, Ile 7 in the helix's colour; S hides them and shows
    // them again.
    let sequence::Shown {
        chains,
        cells,
        root,
        ..
    } = panel(&run);
    let letters: String = cells
        .iter()
        .filter_map(|&c| run.world.query::<&Text>().get(c).map(|t| t.content.clone()))
        .collect();
    let (corner, size) = node_place(&run, root);
    let bottom = corner.y + size.y;
    let helix = crate::draw::opaque(Secondary::Helix.colour());
    let listed = chains.len() == 1
        && letters == chains[0].letters()
        && letters.len() == 46
        && (bottom - 800.0).abs() < 0.01
        && node_colours(&run, cells[6]).1 == helix;
    press(&mut run, KeyCode::KeyS);
    run.frame(1.0 / 60.0, view::update);
    let hidden = !node_shown(&run, root);
    press(&mut run, KeyCode::KeyS);
    run.frame(1.0 / 60.0, view::update);
    checks.push((
        "the sequence panel lists crambin's 46 letters, coloured as the cartoon; S hides it",
        listed && hidden && node_shown(&run, root),
    ));

    // A click on Tyr 29's letter picks its alpha carbon, marks the letter and names the residue;
    // a click on the panel beside the letters lets nothing go, and the wheel over the panel does
    // not zoom.
    let tyrosine = view(&run).polymer.backbones[0].residues[28].ca;
    let letter = node_centre(&run, cells[28]);
    click(&mut run, letter);
    let picked = view(&run).picks().atoms() == [tyrosine];
    let marked =
        node_colours(&run, cells[28]).0.w > 0.3 && node_colours(&run, cells[27]).0.w == 0.0;
    let named = hud(&run).contains("sequence: TYR 29, chain A");
    let (corner, size) = node_place(&run, root);
    let beside = corner + Vec2::new(size.x - 4.0, 4.0);
    click(&mut run, beside);
    let kept = view(&run).picks().atoms() == [tyrosine];
    let distance = view(&run).eye.orbit.distance;
    run.input.on_mouse_scroll(3.0);
    run.frame(1.0 / 60.0, view::update);
    checks.push((
        "a click on a letter picks its residue, marked and named; the panel is no click on nothing",
        picked && marked && named && kept && view(&run).eye.orbit.distance == distance,
    ));

    // A drag along the letters, from Cys 4 to Arg 10 and back to Val 8, selects what it is over, and
    // is no click; with Ctrl, another is added to it. Ctrl and a click on a letter adds a residue,
    // and on one that is selected takes it out. Each is marked, in the letters and the molecule.
    let selected = |run: &HeadlessFrames| {
        let found = view(run).selected().map(|f| f.of.text().to_string());
        found.unwrap_or_default()
    };
    let dots = |run: &HeadlessFrames| copies(run, view(run).marks.dots()).len();
    let drag = |run: &mut HeadlessFrames, letters: &[usize]| {
        for (k, &letter) in letters.iter().enumerate() {
            let at = node_centre(run, cells[letter]);
            point(run, at);
            if k == 0 {
                run.input.on_mouse_button_pressed(mouse::LEFT);
            }
            seconds(run, 0.05);
        }
        run.input.on_mouse_button_released(mouse::LEFT);
        seconds(run, 0.05);
    };
    drag(&mut run, &[3, 9, 7]);
    let first = (selected(&run), dots(&run), view(&run).picks().atoms().len());
    let lit = |run: &HeadlessFrames, k: usize| node_colours(run, cells[k]).0.w > 0.3;
    let marks = [2, 3, 7, 8].map(|k| lit(&run, k));
    run.input.on_key_pressed(KeyCode::ControlLeft as u32);
    drag(&mut run, &[19, 21]);
    let both = selected(&run);
    for letter in [30, 4] {
        let at = node_centre(&run, cells[letter]);
        click(&mut run, at);
        seconds(&mut run, 0.05);
    }
    run.input.on_key_released(KeyCode::ControlLeft as u32);
    let gathered = (selected(&run), dots(&run));
    press(&mut run, KeyCode::Escape);
    checks.push((
        "a drag along the letters selects residues; with Ctrl it adds, and a click adds or takes one",
        first == ("chain A and 4-8".into(), 5, 0)
            && marks == [false, true, true, false]
            && both == "chain A and 4-8, 20-22"
            && gathered == ("chain A and 4, 6-8, 20-22, 31".into(), 8)
            && (selected(&run), dots(&run)) == (String::new(), 0),
    ));

    // 1BNA opened in its place: a tab for each strand. A click on B lists strand B; a C4' of
    // strand A picked on the molecule brings strand A back, its letter marked.
    let dodecamer = dir.join("panel-1bna.pdb");
    write(
        &dodecamer,
        include_str!("../../core/tests/data/1bna.pdb"),
        0,
    );
    let opened = open(&mut run, &dodecamer, false).is_ok();
    seconds(&mut run, 0.1);
    let tabs = panel(&run).tabs;
    let tab = node_centre(&run, tabs[1]);
    click(&mut run, tab);
    let sequence::Shown {
        chains,
        chosen,
        cells,
        ..
    } = panel(&run);
    let chain_of = |run: &HeadlessFrames, k: usize| {
        let trace = chains[chosen].monomers[k].trace;
        view(run).trajectory.labels[trace as usize].chain
    };
    let strand_b = chosen == 1 && cells.len() == 12 && chain_of(&run, 0) == "B";
    let c4 = view(&run).polymer.nucleic[0].nucleotides[5].c4;
    if let Some(mut v) = run.world.get_resource_mut::<View>() {
        v.pick(Some(c4));
    }
    seconds(&mut run, 0.05);
    let sequence::Shown { chosen, cells, .. } = panel(&run);
    checks.push((
        "a tab for each strand of 1BNA; a tab shows its strand, a pick on the molecule its own",
        opened
            && tabs.len() == 2
            && strand_b
            && chosen == 0
            && node_colours(&run, cells[5]).0.w > 0.3,
    ));
}

/// Biological assemblies: crambin, whose file states itself alone, and the same file stating two
/// of it, the second half a turn about z away.
fn assemblies(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let alone = include_str!("../../core/tests/data/1crn.pdb");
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
}

/// The bar along the top, over crambin: a menu opened and an item clicked, another by passing over
/// its title, and the field for an identifier, whose letters are no keys.
fn menu_bar(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let path = dir.join("menu-1crn.pdb");
    write(&path, include_str!("../../core/tests/data/1crn.pdb"), 0);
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

/// The spot of the surface drawn that is nearest the camera, in the window, and the atom it is the
/// surface of; `beside` the ribbons, the nearest with no alpha carbon before or behind it.
fn front_of_surface(run: &HeadlessFrames, beside: bool) -> (Vec2, u32) {
    let v = view(run);
    let surface = surface(run).expect("a surface");
    let eye = v.eye.orbit.eye();
    let carbons: Vec<Vec3> = v
        .polymer
        .monomers()
        .map(|(_, trace)| centre_of(&v, trace) - eye)
        .collect();
    let clear = |spot: Vec3| {
        let along = (spot - eye).normalize();
        carbons.iter().all(|c| c.cross(along).length() > 1.5)
    };
    let spot = surface
        .triangles
        .iter()
        .flatten()
        .map(|&k| Vec3::from(surface.positions[k as usize]))
        .filter(|&spot| !beside || clear(spot))
        .min_by(|a, b| (*a - eye).length().total_cmp(&(*b - eye).length()))
        .expect("triangles");
    let hit = surface.first_hit(eye.to_array(), (spot - eye).to_array());
    let at = seen(run, spot).expect("in view");
    (at, hit.expect("the surface").atom)
}

/// The alpha carbon nearest the camera of those behind another atom's surface, in the window, and
/// which atom it is.
fn front_of_ribbons(run: &HeadlessFrames) -> (Vec2, u32) {
    let v = view(run);
    let surface = surface(run).expect("a surface");
    let eye = v.eye.orbit.eye();
    let to = |atom: u32| centre_of(&v, atom) - eye;
    let mut carbons: Vec<u32> = v.polymer.monomers().map(|(_, trace)| trace).collect();
    carbons.sort_by(|&a, &b| to(a).length().total_cmp(&to(b).length()));
    let behind = |k: usize| {
        let along = to(carbons[k]).normalize();
        let hit = surface.first_hit(eye.to_array(), along.to_array());
        // And no nearer one before it, which the click would meet.
        let nearer = carbons[..k].iter();
        hit.is_some_and(|hit| hit.atom != carbons[k])
            && nearer
                .map(|&c| to(c).cross(along).length())
                .all(|d| d > 1.5)
    };
    let k = (0..carbons.len()).find(|&k| behind(k));
    let atom = carbons[k.expect("an alpha carbon behind another atom")];
    let at = seen(run, eye + to(atom)).expect("in view");
    (at, atom)
}

/// Whether the surface drawn lies on the atoms it is the surface of, as they are drawn now, and is
/// only of those `which` says.
fn surface_lies_on(run: &HeadlessFrames, which: impl Fn(u32) -> bool) -> bool {
    let v = view(run);
    let Some(surface) = surface(run).filter(|s| !s.triangles.is_empty()) else {
        return false;
    };
    surface.triangles.iter().flatten().all(|&k| {
        let atom = surface.owner[k as usize];
        let away = Vec3::from(surface.positions[k as usize]) - centre_of(&v, atom);
        let radius = v.trajectory.elements[atom as usize].vdw_radius() as f32;
        which(atom) && (-0.1..1.4).contains(&(away.length() - radius))
    })
}

/// Whether every triangle drawn of the surface has its three corners in one colour.
fn surface_is_cut(run: &HeadlessFrames) -> bool {
    let v = view(run);
    let colours = look(run).1.atoms(&v.trajectory, &v.polymer);
    surface(run).is_some_and(|surface| {
        surface.triangles.iter().all(|tri| {
            let [a, b, c] = tri.map(|k| colours[surface.owner[k as usize] as usize]);
            a == b && b == c
        })
    })
}

/// The molecular surface (5): crambin's, clicked and cut to a site; then a strand of 1BNA's hidden,
/// and a molecule that moves.
fn molecular_surface(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let path = dir.join("surface-crambin.pdb");
    write(&path, include_str!("../../core/tests/data/1crn.pdb"), 0);
    let mut world = World::new();
    if view::setup(
        &mut world,
        HeadlessFrames::font(),
        [Source::File(path.into())],
    )
    .is_err()
    {
        checks.push(("crambin is read for its surface", false));
        return;
    }
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world);
    run.frame(1.0 / 60.0, view::update);
    // While it is being made the cartoon stays, and the HUD says why.
    let ribbons = ribbon_vertices(&run);
    press(&mut run, KeyCode::Digit5);
    let waited = view(&run).is_behind()
        && (ribbon_vertices(&run), surface_vertices(&run)) == (ribbons, 0)
        && hud(&run).contains("surface: being made");
    settle(&mut run);
    let whole = surface_vertices(&run);
    let drawn = waited
        && whole > 0
        && ribbon_vertices(&run) == 0
        && counts(&run).0 == 0
        && mesh_colours(&run, view(&run).drawing.surfaces()[0]) == 4
        && surface_lies_on(&run, |_| true)
        && hud(&run).contains("surface: what water can touch");
    let (at, atom) = front_of_surface(&run, false);
    click(&mut run, at);
    checks.push((
        "5 draws crambin's surface once it is made; a click on it picks the atom there",
        drawn && view(&run).picks().atoms() == [atom],
    ));
    press(&mut run, KeyCode::Escape);

    // C: the old colours stay until the new are ready. Along the chain each amino acid has its own,
    // and more borders to cut; in either colouring no triangle is of two.
    let clean = surface_is_cut(&run);
    press(&mut run, KeyCode::KeyC);
    let kept = view(&run).is_behind() && surface_vertices(&run) == whole;
    settle(&mut run);
    while look(&run).1 != Colouring::Rainbow {
        press(&mut run, KeyCode::KeyC);
        settle(&mut run);
    }
    let coloured = mesh_colours(&run, view(&run).drawing.surfaces()[0]) > 40
        && surface_vertices(&run) > whole
        && surface_is_cut(&run)
        && surface_lies_on(&run, |_| true);
    while look(&run).1 != Colouring::Standard {
        press(&mut run, KeyCode::KeyC);
        settle(&mut run);
    }
    checks.push((
        "C colours the surface again once it is ready, every triangle in one colour",
        clean && kept && coloured && surface_vertices(&run) == whole,
    ));

    // N: the part of it that is the site's, about its atoms as they are drawn now, the camera
    // turned about them; N again, all of it. Then the cartoon, and no surface to click.
    let (in_site, _) = near(&run, atom);
    // Later than a double click's second.
    seconds(&mut run, 0.5);
    click(&mut run, at);
    press(&mut run, KeyCode::KeyN);
    settle(&mut run);
    let part = surface_vertices(&run);
    let cut = part > 0 && part < whole && surface_lies_on(&run, |a| in_site[a as usize]);
    press(&mut run, KeyCode::KeyN);
    settle(&mut run);
    let again = surface_vertices(&run) == whole && surface_lies_on(&run, |_| true);
    press(&mut run, KeyCode::Escape);
    press(&mut run, KeyCode::Digit4);
    checks.push((
        "N cuts the surface to the site's; N again, all of it; 4, the cartoon in its place",
        cut && again
            && (ribbon_vertices(&run), surface_vertices(&run)) == (ribbons, 0)
            && surface(&run).is_none(),
    ));

    // 6: the ribbons inside the same surface, which is drawn see-through, there at once. A click
    // goes to what is inside, and beside it to the surface. 5: as before.
    press(&mut run, KeyCode::Digit6);
    let material = |run: &HeadlessFrames| {
        let surface = view(run).drawing.surfaces()[0];
        let m = run.world.query::<&MaterialDesc>().get(surface).cloned();
        m.map(|m| (m.is_transparent, m.single_layer, m.albedo.w < 1.0))
    };
    let within = !view(&run).is_behind()
        && (ribbon_vertices(&run), surface_vertices(&run)) == (ribbons, whole)
        && material(&run) == Some((true, true, true))
        && hud(&run).contains("cartoon: 46 amino acids")
        && hud(&run).contains("surface: what water can touch");
    press(&mut run, KeyCode::Escape);
    let (at, nearest) = front_of_ribbons(&run);
    click(&mut run, at);
    let inside = view(&run).picks().atoms() == [nearest];
    press(&mut run, KeyCode::Escape);
    let (at, atom) = front_of_surface(&run, true);
    click(&mut run, at);
    let beside = view(&run).picks().atoms() == [atom];
    // N: the site's part of the surface, its atoms inside, no ribbon before them.
    press(&mut run, KeyCode::KeyN);
    settle(&mut run);
    let pocket = ribbon_vertices(&run) == 0
        && (1..whole).contains(&surface_vertices(&run))
        && counts(&run).0 > 0
        && !hud(&run).contains("cartoon:");
    press(&mut run, KeyCode::KeyN);
    settle(&mut run);
    press(&mut run, KeyCode::Escape);
    press(&mut run, KeyCode::Digit5);
    let solid = (ribbon_vertices(&run), surface_vertices(&run)) == (0, whole)
        && material(&run) == Some((false, false, false));
    checks.push((
        "6 draws the cartoon inside the surface, seen through; a click goes to what is inside first",
        within && inside && beside && pocket && solid,
    ));

    // 1BNA in its place, strand A hidden: strand B's surface alone. Then a molecule of three
    // atoms that moves: its surface with it.
    let dodecamer = dir.join("surface-1bna.pdb");
    write(
        &dodecamer,
        include_str!("../../core/tests/data/1bna.pdb"),
        0,
    );
    let opened = open(&mut run, &dodecamer, false).is_ok();

    // N while the surface is being made: the camera turns to the site at once, in the cartoon still
    // there, and nothing moves when the surface comes.
    let c4 = view(&run).polymer.nucleic[0].nucleotides[5].c4;
    let place = |run: &HeadlessFrames| {
        let centre = centre_of(&view(run), c4);
        seen(run, centre).unwrap_or(Vec2::NAN)
    };
    let whole_view = place(&run);
    press(&mut run, KeyCode::Digit5);
    if let Some(mut v) = run.world.get_resource_mut::<View>() {
        v.pick(Some(c4));
    }
    press(&mut run, KeyCode::KeyN);
    // The tube on the screen passes the C4' where the view says it is.
    let passed = {
        let (mesh, centre) = (view(&run).drawing.ribbons(), centre_of(&view(&run), c4));
        run.world.query::<&MeshData>().get(mesh).is_some_and(|d| {
            let away = |v: &Vertex| (Vec3::from(v.position) - centre).length();
            d.vertices().iter().any(|v| away(v) < 0.7)
        })
    };
    let waiting = (view(&run).is_behind() && passed, place(&run));
    settle(&mut run);
    let still = waiting.0
        && (waiting.1 - whole_view).length() > 20.0
        && (waiting.1 - place(&run)).length() < 0.5;
    press(&mut run, KeyCode::KeyN);
    settle(&mut run);
    let both = surface_lies_on(&run, |_| true);
    press(&mut run, KeyCode::KeyH);
    settle(&mut run);
    let labels = view(&run).trajectory.labels.clone();
    let alone = surface_lies_on(&run, |a| labels[a as usize].chain == "B");
    checks.push((
        "N while a surface is made moves the camera alone; H closes a strand's over the other's place",
        opened && still && both && alone,
    ));

    // A molecule of three atoms that moves, played: each frame's surface on its atoms, whichever
    // frames there was time for. Then its file written again with fewer frames than the one on the
    // screen, an atom picked: the view goes to the last there is.
    let moving = dir.join("surface-water.xyz");
    write(&moving, xyz::write(&samples::water_stretch(600)), 0);
    let opened = open(&mut run, &moving, false).is_ok();
    press(&mut run, KeyCode::Digit5);
    settle(&mut run);
    press(&mut run, KeyCode::Space);
    let mut seen = std::collections::BTreeSet::new();
    let mut on_atoms = true;
    // As fast as the frames go, so that several pass while each surface is made.
    let begun = std::time::Instant::now();
    while seen.len() <= 5 && begun.elapsed().as_secs() < 5 {
        run.frame(1.0 / 60.0, view::update);
        on_atoms &= surface_lies_on(&run, |_| true);
        if !view(&run).is_behind() {
            let spot = surface(&run).map(|s| s.positions.clone());
            seen.insert(format!("{spot:?}"));
        }
    }
    press(&mut run, KeyCode::End);
    settle(&mut run);
    if let Some(mut v) = run.world.get_resource_mut::<View>() {
        v.pick(Some(1));
    }
    write(&moving, xyz::write(&samples::water_stretch(4)), 1);
    let mut shorter = false;
    for _ in 0..240 {
        run.frame(1.0 / 60.0, view::update);
        shorter |= view(&run).trajectory.frames.count() == 4;
    }
    settle(&mut run);
    checks.push((
        "a molecule that moves is played with its surface on it, and followed when its file shrinks",
        opened
            && on_atoms
            && seen.len() > 5
            && shorter
            && view(&run).frame() == 3
            && picked(&run).0 == [1]
            && surface_lies_on(&run, |_| true),
    ));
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
    let before = view(&run).eye.orbit;
    run.input.on_mouse_button_pressed(mouse::LEFT);
    run.input.on_mouse_delta(40.0, -25.0);
    run.frame(1.0 / 60.0, view::update);
    run.input.on_mouse_button_released(mouse::LEFT);
    let turned = view(&run).eye.orbit;
    let eye = position(&run, view(&run).eye.camera());
    checks.push((
        "a drag turns the camera, distance kept",
        turned.yaw != before.yaw
            && turned.pitch != before.pitch
            && turned.distance == before.distance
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
    run.input.on_mouse_button_pressed(mouse::LEFT);
    run.input.on_mouse_delta(30.0, 0.0);
    run.frame(1.0 / 60.0, view::update);
    run.input.on_mouse_button_released(mouse::LEFT);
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
    protein(&dir, &mut checks);
    dna(&dir, &mut checks);
    sequence_panel(&dir, &mut checks);
    assemblies(&dir, &mut checks);
    several::check(&dir, &mut checks);
    notes::check(&dir, &mut checks);
    history::check(&dir, &mut checks);
    session::check(&dir, &mut checks);
    simulation::check(&dir, &mut checks);
    timeline::check(&dir, &mut checks);
    chemistry::check(&dir, &mut checks);
    conformations::check(&dir, &mut checks);
    finish::check(&dir, &mut checks);
    page::check(&dir, &mut checks);
    tour::check(&dir, &mut checks);
    commands::check(&dir, &mut checks);
    record::check(&dir, &mut checks);
    prompt::check(&dir, &mut checks);
    maps::check(&dir, &mut checks);
    menu_bar(&dir, &mut checks);
    molecular_surface(&dir, &mut checks);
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

/// Goes through what has to do with where things are in a window once more, on a screen of one and a
/// quarter times the density, what is written 1.6 times as large as usual: whether all is as it was. What
/// is not is named.
fn on_a_dense_screen(dir: &Path) -> bool {
    let dir = dir.join("dense");
    std::fs::create_dir_all(&dir).expect("a temporary directory");
    let usual = SCREEN.replace((1.25, 160));
    let mut checks = Vec::new();
    sequence_panel(&dir, &mut checks);
    several::check(&dir, &mut checks);
    notes::check(&dir, &mut checks);
    simulation::check(&dir, &mut checks);
    timeline::check(&dir, &mut checks);
    page::check(&dir, &mut checks);
    prompt::check(&dir, &mut checks);
    maps::check(&dir, &mut checks);
    menu_bar(&dir, &mut checks);
    SCREEN.set(usual);
    let wrong = checks.iter().filter(|(_, passed)| !passed);
    wrong.for_each(|(name, _)| println!("[test] FAIL on a dense screen: {name}"));
    checks.iter().all(|(_, passed)| *passed)
}
