//! Maps: a crystal's density about crambin, a potential that colours its surface, two orbitals with
//! their molecule, and a density with no atoms.

use gizmo::core::IsHidden;
use gizmol_core::contour::{Dial, Shape};

use crate::parts;

use super::*;

const CRAMBIN: &str = include_str!("../../../core/tests/data/1crn.pdb");
/// Crambin's unit cell: its sides, Å, and the angle that is not right.
const CELL: ([f32; 3], f32) = ([40.96, 18.65, 22.52], 90.77);
/// How many points a map of it has along each.
const POINTS: [i32; 3] = [60, 28, 34];

/// A CCP4 map: `values` at `points` of a cell of `sides` with angle `beta`, its first at `origin`, as
/// a crystal's with no symmetry or as a microscope's.
fn ccp4(
    (points, sides, beta): ([i32; 3], [f32; 3], f32),
    origin: [f32; 3],
    values: impl Iterator<Item = f32>,
) -> Vec<u8> {
    let mut words = vec![[0u8; 4]; 256];
    for k in 0..3 {
        words[k] = points[k].to_le_bytes();
        words[7 + k] = points[k].to_le_bytes();
        words[10 + k] = sides[k].to_le_bytes();
        words[13 + k] = if k == 1 { beta } else { 90.0 }.to_le_bytes();
        words[16 + k] = (k as i32 + 1).to_le_bytes();
        words[49 + k] = origin[k].to_le_bytes();
    }
    words[3] = 2_i32.to_le_bytes();
    words[22] = 1_i32.to_le_bytes();
    words[52] = *b"MAP ";
    let mut bytes = words.concat();
    bytes.extend(values.flat_map(f32::to_le_bytes));
    bytes
}

/// The density of `atoms` in crambin's cell: as much at each as at any, and none 2 Å away.
pub fn density(atoms: &[[f64; 3]]) -> Vec<u8> {
    let ([a, b, c], beta) = CELL;
    let (sin, cos) = f64::from(beta).to_radians().sin_cos();
    let edges = [
        [f64::from(a), 0.0, 0.0],
        [0.0, f64::from(b), 0.0],
        [f64::from(c) * cos, 0.0, f64::from(c) * sin],
    ];
    let place = |at: [f64; 3]| -> [f64; 3] {
        std::array::from_fn(|k| (0..3).map(|j| at[j] * edges[j][k]).sum())
    };
    let [nx, ny, nz] = POINTS;
    let mut values = vec![0.0f32; (nx * ny * nz) as usize];
    for atom in atoms {
        // Where it is of the cell's edges, and the points about it there.
        let z = atom[2] / edges[2][2];
        let at = [
            (atom[0] - z * edges[2][0]) / edges[0][0],
            atom[1] / edges[1][1],
            z,
        ];
        let near: [i32; 3] = std::array::from_fn(|k| (at[k] * f64::from(POINTS[k])).round() as i32);
        for i in 0..343 {
            let point = [i % 7, i / 7 % 7, i / 49];
            let point: [i32; 3] = std::array::from_fn(|k| near[k] + point[k] - 3);
            let there = place(std::array::from_fn(|k| {
                f64::from(point[k]) / f64::from(POINTS[k])
            }));
            let apart = gizmol_core::model::distance(there, *atom);
            let [x, y, z]: [i32; 3] = std::array::from_fn(|k| point[k].rem_euclid(POINTS[k]));
            values[((z * ny + y) * nx + x) as usize] += (-2.0 * apart * apart).exp() as f32;
        }
    }
    ccp4((POINTS, CELL.0, CELL.1), [0.0; 3], values.into_iter())
}

/// Two orbitals about hydrogen's molecule, as Gaussian writes them: the sum of a function at each
/// nucleus, and their difference.
pub fn orbitals() -> String {
    let mut text = String::from(
        "H2\nby hand\n   -2  -5.0 -5.0 -5.0\n   21   0.5  0.0  0.0\n   21   0.0  0.5  0.0\n   \
         21   0.0  0.0  0.5\n    1   1.0  0.0  0.0 -0.7\n    1   1.0  0.0  0.0  0.7\n    2    1    2\n",
    );
    for i in 0..21 * 21 * 21 {
        let at = [i / 441, i / 21 % 21, i % 21].map(|v| f64::from(v) * 0.5 - 5.0);
        let [down, up] =
            [-0.7, 0.7].map(|z| (-gizmol_core::model::distance(at, [0.0, 0.0, z])).exp() * 0.5);
        text += &format!(" {:.5E} {:.5E}\n", up + down, up - down);
    }
    text
}

/// What is drawn of map `k` over zero or `under` it: as a surface, with how many vertices; as lines,
/// how many and where each begins; none where it is hidden or there is none.
fn drawn(run: &HeadlessFrames, k: usize, under: bool) -> Option<(usize, Vec<Vec3>)> {
    let [surface, lines] = view(run).maps().nodes(k, under)?;
    let hidden = run.world.query::<&IsHidden>();
    let shown = |node: Entity| hidden.get(node).is_none();
    let place = position(run, lines);
    let starts = copies(run, lines)
        .into_iter()
        .map(|line| place + line.transform.transform_point3(Vec3::NEG_Y));
    match (shown(surface), shown(lines)) {
        (true, false) => Some((vertices(run, surface), Vec::new())),
        (false, true) => Some((0, starts.collect())),
        _ => None,
    }
}

/// How far, Å, the farthest of `places` is from the nearest of the atoms `of` marks, as drawn.
fn farthest(run: &HeadlessFrames, places: &[Vec3], of: impl Fn(u32) -> bool) -> f32 {
    let view = view(run);
    let atoms = 0..view.trajectory.elements.len() as u32;
    let atoms: Vec<Vec3> = atoms
        .filter(|&a| of(a))
        .map(|a| centre_of(&view, a))
        .collect();
    let nearest = |p: &Vec3| {
        let apart = atoms.iter().map(|a| a.distance(*p));
        apart.fold(f32::MAX, f32::min)
    };
    places.iter().map(nearest).fold(0.0, f32::max)
}

fn level(run: &HeadlessFrames, k: usize) -> f64 {
    view(run).maps().shown()[k].contour.level
}

/// Opens `path`, and waits until what is drawn of it is there.
fn opened(run: &mut HeadlessFrames, path: &Path) -> bool {
    let opened = open(run, path, false).is_ok();
    settle(run);
    seconds(run, 0.1);
    opened
}

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let dir = dir.join("maps");
    let made = std::fs::create_dir_all(&dir).is_ok();
    let structure = dir.join("1crn.pdb");
    write(&structure, CRAMBIN, 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    if !made || view::setup(&mut world, font, [Source::File(structure.into())]).is_err() {
        checks.push(("crambin is read to have its density drawn", false));
        return;
    }
    view::setup_panels(&mut world, font);
    world.insert_resource(gizmo::core::window::WindowInfo {
        width: 1280.0,
        height: 800.0,
    });
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.1);
    density_about_atoms(&dir, &mut run, checks);
    levels(&mut run, checks);
    shapes_and_rows(&mut run, checks);
    potential_on_surface(&dir, &mut run, checks);
    orbitals_and_alone(&dir, &mut run, checks);
}

/// A crystal's density opened over crambin: lines about its atoms, about those selected alone, or
/// about a site.
fn density_about_atoms(
    dir: &Path,
    run: &mut HeadlessFrames,
    checks: &mut Vec<(&'static str, bool)>,
) {
    let menu = menu::title_node(&run.world, "Map").expect("a menu");
    let had_menu = node_shown(run, menu);
    let atoms = view(run).trajectory.frames.first().positions.clone();
    let path = dir.join("1crn.ccp4");
    write(&path, density(&atoms), 0);
    let before = view(run).orbit;
    let there = opened(run, &path);
    let (_, lines) = drawn(run, 0, false).unwrap_or_default();
    let reach = farthest(run, &lines, |_| true);
    checks.push((
        "a crystal's density opened with O is laid on the atoms shown: lines within 2 Å of them",
        there
            && !had_menu
            && node_shown(run, menu)
            && view(run).trajectory.elements.len() == 327
            && view(run).orbit == before
            && lines.len() > 5000
            && (0.3..2.001).contains(&reach)
            && drawn(run, 0, true).is_none()
            && hud(run).contains("1crn: electron density at 1.50 σ, blue\n"),
    ));

    let of = |text: &str, run: &HeadlessFrames| -> Vec<bool> {
        let view = view(run);
        let of = gizmol_core::select::Selection::parse(text).expect(text);
        let atoms = of.atoms(&view.trajectory, &view.polymer, 0);
        atoms.expect(text)
    };
    let residues = of("10-12", run);
    with(run, |view| {
        view.select("10-12").expect("there are such residues");
        view.act(Action::Near);
    });
    settle(run);
    let (_, few) = drawn(run, 0, false).unwrap_or_default();
    let near = farthest(run, &few, |a| residues[a as usize]);
    let said = hud(run).contains("1crn: electron density at 1.50 σ, blue · within 2 Å of 10-12\n");
    with(run, |view| {
        view.act(Action::ClearPicks);
        view.act(Action::Near);
    });
    settle(run);
    let (_, again) = drawn(run, 0, false).unwrap_or_default();
    with(run, |view| {
        view.select("10-12").expect("there are such residues");
        view.act(Action::Site);
    });
    settle(run);
    let (_, narrowed) = drawn(run, 0, false).unwrap_or_default();
    let site = view(run).plan.site.clone().expect("a site").atoms;
    let in_site = farthest(run, &narrowed, |a| site[a as usize]);
    with(run, |view| {
        view.act(Action::ClearPicks);
        view.act(Action::Site);
    });
    settle(run);
    checks.push((
        "it is drawn near what is selected alone, or near the site the drawing is narrowed to",
        few.len() > 100
            && few.len() < lines.len() / 5
            && near < 2.001
            && said
            && again.len() == lines.len()
            && (few.len()..lines.len()).contains(&narrowed.len())
            && in_site < 2.001,
    ));
}

/// Its level raised and lowered by keys, the wheel and the line in the list.
fn levels(run: &mut HeadlessFrames, checks: &mut Vec<(&'static str, bool)>) {
    let count = |run: &HeadlessFrames| drawn(run, 0, false).map_or(0, |(_, lines)| lines.len());
    let first = count(run);
    press(run, KeyCode::PageUp);
    press(run, KeyCode::PageUp);
    let by_keys = level(run, 0);
    let before = view(run).orbit;
    run.input.on_key_pressed(KeyCode::ControlLeft as u32);
    run.input.set_mouse_position(300.0, 400.0);
    run.input.on_mouse_scroll(-1.0);
    run.frame(1.0 / 60.0, view::update);
    run.input.on_key_released(KeyCode::ControlLeft as u32);
    run.frame(1.0 / 60.0, view::update);
    let by_wheel = level(run, 0);
    let kept = view(run).orbit == before;

    let ([_, _, said, _], (from, length)) = parts::map(&run.world, 0).expect("a row");
    let drag = |run: &mut HeadlessFrames, along: f32| {
        run.input
            .set_mouse_position(from.x + length * along, from.y + 1.0);
        run.frame(1.0 / 60.0, view::update);
    };
    drag(run, 0.2);
    run.input.on_mouse_button_pressed(mouse::LEFT);
    for along in [0.2, 0.3, 0.4, 0.5] {
        drag(run, along);
    }
    run.input.on_mouse_button_released(mouse::LEFT);
    run.frame(1.0 / 60.0, view::update);
    settle(run);
    let dragged = level(run, 0);
    let fewer = count(run);
    let written = text(run, said);
    let turned = view(run).orbit != before;
    with(run, |view| view.act(Action::Undo));
    settle(run);
    checks.push((
        "its level goes by PgUp and PgDn, Ctrl and the wheel, and a drag in the list; undone at once",
        (by_keys - 1.7).abs() < 1e-9
            && (by_wheel - 1.6).abs() < 1e-9
            && kept
            && !turned
            && dragged > 3.0
            && fewer > 0
            && fewer < first
            && written == format!("{dragged:.2} σ · lines")
            && level(run, 0) == 1.5
            && count(run) == first,
    ));
}

/// Drawn as a surface, turned off and on, closed, and read again from its file.
fn shapes_and_rows(run: &mut HeadlessFrames, checks: &mut Vec<(&'static str, bool)>) {
    let lines = drawn(run, 0, false);
    press(run, KeyCode::KeyY);
    settle(run);
    let shape = view(run).maps().shown()[0].contour.shape;
    let surface = drawn(run, 0, false);
    let row = |run: &HeadlessFrames| parts::map(&run.world, 0).map(|(nodes, _)| nodes);
    let press_row = |run: &mut HeadlessFrames, which: usize| {
        let at = node_centre(run, row(run).expect("a row")[which]);
        click(run, at);
        seconds(run, 0.05);
    };
    press_row(run, 1);
    let off = drawn(run, 0, false);
    press_row(run, 1);
    let on = drawn(run, 0, false);
    press_row(run, 0);
    let chosen = view(run).chosen_map();
    press_row(run, 3);
    let closed = view(run).maps().shown().is_empty() && row(run).is_none();
    let gone = !hud(run).contains("electron density");
    with(run, |view| view.act(Action::Undo));
    settle(run);
    let back = drawn(run, 0, false);
    checks.push((
        "Y has it a surface; its mark turns it off and on, its × closes it, and undo opens it again",
        lines.is_some_and(|(_, lines)| !lines.is_empty())
            && shape == Shape::SeeThrough
            && surface.as_ref().is_some_and(|s| s.0 > 1000 && s.1.is_empty())
            && off.is_none()
            && on == surface
            && chosen == Some(0)
            && closed
            && gone
            && back == surface,
    ));
}

/// A potential that rises by half a kT/e an Å along z from crambin's middle, as APBS writes them.
pub fn potential(middle: [f64; 3]) -> String {
    let [x, y, z] = middle.map(|v| v - 30.0);
    let mut text = format!(
        "# by hand\nobject 1 class gridpositions counts 31 31 31\norigin {x} {y} {z}\n\
         delta 2 0 0\ndelta 0 2 0\ndelta 0 0 2\n\
         object 2 class gridconnections counts 31 31 31\n\
         object 3 class array type double rank 0 items 29791 data follows\n"
    );
    for i in 0..31 * 31 * 31 {
        text += &format!("{}\n", i % 31 - 15);
    }
    text
}

/// Crambin's surface in the colours of a potential opened over it, and how far those go.
fn potential_on_surface(
    dir: &Path,
    run: &mut HeadlessFrames,
    checks: &mut Vec<(&'static str, bool)>,
) {
    let path = dir.join("1crn.dx");
    let middle = view(run).pose().centre;
    write(&path, potential(middle), 0);
    let there = opened(run, &path);
    let by_itself = [false, true].map(|under| drawn(run, 1, under).map_or(0, |d| d.0));
    press(run, KeyCode::Digit5);
    with(run, |view| {
        view.act(Action::Colour(Colouring::Potential));
    });
    settle(run);
    // How much bluer than red each vertex is, and how high: about the middle that is drawn at 0.
    let blue = |run: &HeadlessFrames| -> Vec<(f32, f32)> {
        let surface = view(run).drawing.surfaces()[0];
        let data = run.world.query::<&MeshData>();
        let vertices = data.get(surface).map(|d| d.vertices().to_vec());
        let vertices = vertices.unwrap_or_default().into_iter();
        vertices
            .map(|v| (v.position[2], v.color[2] - v.color[0]))
            .collect()
    };
    let coloured = blue(run);
    let is_split = |coloured: &[(f32, f32)]| {
        let mut far = coloured.iter().filter(|(z, _)| z.abs() > 3.0);
        far.all(|(z, blue)| z.signum() == blue.signum())
    };
    let gave_way = drawn(run, 1, false).is_none() && drawn(run, 1, true).is_none();
    let said = "potential 1.4 Å off the surface (1crn): red under zero, blue over it, to ±5 kT/e\n";
    let is_said = hud(run).contains(said);
    checks.push((
        "a potential is drawn by itself, or colours the surface: red under zero and blue over it",
        there
            && by_itself.iter().all(|&n| n > 100)
            && coloured.len() > 1000
            && is_split(&coloured)
            && gave_way
            && is_said,
    ));

    // Its line in the list is for how far the colours go: dragged to a tenth, all of it is at an end.
    let ([_, _, said, _], (from, length)) = parts::map(&run.world, 1).expect("a row");
    let drag = |run: &mut HeadlessFrames, along: f32| {
        run.input
            .set_mouse_position(from.x + length * along, from.y + 1.0);
        run.frame(1.0 / 60.0, view::update);
    };
    drag(run, 0.4);
    run.input.on_mouse_button_pressed(mouse::LEFT);
    for along in [0.4, 0.2, -0.1] {
        drag(run, along);
    }
    run.input.on_mouse_button_released(mouse::LEFT);
    run.frame(1.0 / 60.0, view::update);
    settle(run);
    let scale = view(run).maps().shown()[1].contour.scale;
    let written = text(run, said);
    let steeper = blue(run);
    // What part of it is as blue or as red as some is.
    let at_end = |coloured: &[(f32, f32)]| {
        let most = |sign: f32| coloured.iter().map(|(_, b)| b * sign).fold(0.0, f32::max);
        let ends = [most(1.0), most(-1.0)];
        let is_there = |b: f32| b > 0.99 * ends[0] || -b > 0.99 * ends[1];
        coloured.iter().filter(|(_, b)| is_there(*b)).count() as f32 / coloured.len() as f32
    };
    with(run, |view| view.act(Action::Undo));
    settle(run);
    let undone = view(run).maps().shown()[1].contour.scale;
    let back = blue(run);
    with(run, |view| view.remove_map(1));
    settle(run);
    checks.push((
        "how far its colours go is dragged in the list, and undone at once; closed, there are none",
        scale.is_some_and(|s| (s - 0.1).abs() < 1e-9)
            && written == "colours the surface, to ±0.1 kT/e"
            && is_split(&steeper)
            && at_end(&steeper) > 0.9
            && at_end(&coloured) < 0.5
            && undone.is_none()
            && back == coloured
            && hud(run).contains("potential: none is shown to colour by"),
    ));
    with(run, |view| {
        view.act(Action::Style(Style::Cartoon));
        view.act(Action::Colour(Colouring::Standard));
    });
    settle(run);
}

/// A cube's molecule with its two orbitals, saved and opened again; and a density by itself.
fn orbitals_and_alone(
    dir: &Path,
    run: &mut HeadlessFrames,
    checks: &mut Vec<(&'static str, bool)>,
) {
    let cube = dir.join("h2.cube");
    write(&cube, orbitals(), 0);
    let there = opened(run, &cube);
    let of_first = [false, true].map(|under| drawn(run, 0, under));
    let off = drawn(run, 1, false);
    with(run, |view| {
        view.toggle_map(0);
        view.toggle_map(1);
    });
    settle(run);
    // Over zero about one nucleus, and under it about the other.
    let of_second = [false, true].map(|under| drawn(run, 1, under).map_or(0, |d| d.0));
    let said = hud(run).contains("h2, orbital 2: orbital at ±0.02, blue, and orange under zero\n");
    checks.push((
        "a cube is its molecule and its orbitals, the first shown: what is over zero and what is under",
        there
            && view(run).trajectory.elements.len() == 2
            && of_first[0].as_ref().is_some_and(|d| d.0 > 100)
            && of_first[1].as_ref().is_some_and(|d| d.0 == 0)
            && off.is_none()
            && of_second[0] > 100
            && of_second[0].abs_diff(of_second[1]) < 10
            && said,
    ));

    let session = dir.join("orbitals.gizmol");
    let is_saved = with(run, |view| {
        view.set_dial(1, Dial::Level, 0.8);
        view.save_in(session.clone()).is_ok()
    });
    settle(run);
    let saved = (view(run).pose().maps, drawn(run, 1, false));
    let points = [24; 3];
    let ball = (0..24 * 24 * 24).map(|i| {
        let at = [i % 24, i / 24 % 24, i / 576].map(|v| f64::from(v) - 12.0);
        (8.0 - gizmol_core::model::distance(at, [0.0; 3])) as f32
    });
    let alone = dir.join("ball.mrc");
    write(
        &alone,
        ccp4((points, [48.0; 3], 90.0), [100.0, 0.0, 0.0], ball),
        0,
    );
    // (over a file's atoms it would be laid on them)
    let mut empty = World::new();
    let font = HeadlessFrames::font();
    let built_in = Source::Memory("benzene".into(), Box::new(samples::benzene()));
    let set_up = view::setup(&mut empty, font, [built_in]).is_ok();
    let mut other = HeadlessFrames::new(empty);
    let shown = set_up && opened(&mut other, &alone);
    let (is_solid, looked_at) = {
        let view = view(&other);
        let shape = view.maps().shown().first().map(|s| s.contour.shape);
        (shape == Some(Shape::Surface), view.pose().centre)
    };
    let surface = drawn(&other, 0, false).map_or(0, |d| d.0);
    let hud_alone = hud(&other);
    checks.push((
        "a density with no atoms is shown by itself, the camera on it",
        shown
            && is_solid
            && surface > 100
            && gizmol_core::model::distance(looked_at, [124.0, 24.0, 24.0]) < 1.0
            && hud_alone.starts_with("ball.mrc\nball: density at "),
    ));
    let again = opened(&mut other, &session);
    checks.push((
        "a session opens with its maps as they were",
        is_saved
            && again
            && view(&other).pose().maps == saved.0
            && drawn(&other, 1, false) == saved.1
            && drawn(&other, 0, false).is_none(),
    ));
}
