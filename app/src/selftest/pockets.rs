//! Pockets (`pockets`): two tubes of carbons with room in them, the longer closed and the shorter open at one
//! end, in two frames; drawn, clicked, listed, and where they are through the run.

use gizmol_core::formats::read_maps;
use gizmol_core::map::Kind;

use super::*;

/// How wide a tube is, Å, by where its atoms' middles are.
const WIDE: f64 = 4.5;

/// The atoms of a tube whose axis is from −`half` to `half` along z at `x`, 3 Å apart and each some way off
/// its place; without those of its upper end near the axis, if it is `open`.
fn tube(x: f64, half: f64, open: bool) -> Vec<[f64; 3]> {
    use std::f64::consts::PI;
    let mut atoms = Vec::new();
    let rings = (2.0 * half / 3.0).round() as usize;
    for ring in 0..=rings {
        let z = -half + 2.0 * half * ring as f64 / rings as f64;
        for k in 0..9 {
            let turn = (k as f64 + 0.5 * (ring % 2) as f64) * 2.0 * PI / 9.0;
            atoms.push([WIDE * turn.cos(), WIDE * turn.sin(), z]);
        }
    }
    for rise in [0.35 * PI, 0.18 * PI, 0.0] {
        for end in [-1.0, 1.0] {
            let ring = WIDE * (0.5 * PI - rise).sin().max(0.0);
            let lift = WIDE * (0.5 * PI - rise).cos();
            let count = match rise == 0.0 {
                true => 1,
                false => (2.0 * PI * ring / 3.0).round() as usize,
            };
            for k in 0..count {
                let turn = k as f64 * 2.0 * PI / count as f64;
                let at = [ring * turn.cos(), ring * turn.sin(), end * (half + lift)];
                if !(open && end > 0.0 && ring < 4.0) {
                    atoms.push(at);
                }
            }
        }
    }
    let mut chance = 7u64;
    let mut off = || {
        chance = chance
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((chance >> 33) % 1000) as f64 / 1000.0 - 0.5
    };
    let moved = atoms
        .iter()
        .map(|&[ax, ay, az]| [ax + x + off(), ay + off(), az + off()]);
    moved.collect()
}

/// The two tubes as a file, in two models: chain A the longer. Each atom is a residue of its own: several so
/// far apart in one would be beads.
fn models() -> String {
    let chains = [('A', tube(0.0, 15.0, false)), ('B', tube(40.0, 8.0, true))];
    let mut model = String::new();
    let mut number = 0;
    for (chain, atoms) in &chains {
        for [x, y, z] in atoms {
            number += 1;
            model += &format!(
                "HETATM{number:5}  C   TUB {chain}{number:4}    {x:8.3}{y:8.3}{z:8.3}  1.00  0.00           C\n"
            );
        }
    }
    (1..=2)
        .map(|k| format!("MODEL {k:8}\n{model}ENDMDL\n"))
        .collect()
}

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let dir = &dir.join("pockets");
    let made = std::fs::create_dir_all(dir).is_ok();
    let path = dir.join("tubes.pdb");
    write(&path, models(), 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    let opens = view::setup(&mut world, font, [Source::File(path.into())]).is_ok();
    if !made || !opens {
        checks.push(("two tubes are read for the room in them", false));
        return;
    }
    sequence::setup(&mut world, font);
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.1);

    // The room in each is a pocket: the longer first, closed, and the other open; each filled with balls.
    let none = view(&run).pockets().is_empty() && view(&run).room_balls().is_empty();
    let asked = does(&mut run, dir, "pockets all").is_ok();
    settle(&mut run);
    let (found, filled, said) = {
        let view = view(&run);
        let pockets = view.pockets();
        let inside = |x: f64| {
            let off = |p: &&gizmol_core::pockets::Pocket| {
                ((p.middle[0] - x).powi(2) + p.middle[1].powi(2)).sqrt()
            };
            pockets.iter().position(|p| off(&p) < 1.5)
        };
        let (long, short) = (inside(0.0), inside(40.0));
        let are_so = long == Some(0)
            && short.is_some_and(|short| {
                pockets[0].is_closed
                    && !pockets[short].is_closed
                    && pockets[0].volume > 1.3 * pockets[short].volume
            });
        let spheres: usize = pockets.iter().map(|p| p.spheres.len()).sum();
        let drawn = copies(&run, view.drawing.rooms()).len();
        let filled = spheres > 30 && drawn == spheres && view.room_balls().len() == spheres;
        (are_so, filled, view.pockets_said().unwrap_or_default())
    };
    let told = said.starts_with("pockets between all: ")
        && said.contains(" closed, the largest ")
        && said.contains(" Å³ between ")
        && hud(&run).contains("pockets between all: ");
    checks.push((
        "pockets finds the room between atoms, the largest first, says which are closed, and fills each with balls",
        none && asked && found && filled && told,
    ));

    // A click on one selects the residues it is between; the table has them all.
    let hidden = does(&mut run, dir, "hide all").is_ok();
    settle(&mut run);
    let ball = view(&run).room_balls()[0];
    let at = seen(&run, ball.centre.into());
    at.into_iter().for_each(|at| click(&mut run, at));
    settle(&mut run);
    let between = {
        let view = view(&run);
        let selected = view.selected().map(|found| found.set.atoms.clone());
        let is_of = |pocket: &gizmol_core::pockets::Pocket| {
            let of = gizmol_core::select::of_residues(&view.trajectory, &pocket.atoms);
            let of = of.and_then(|text| gizmol_core::select::Selection::parse(&text).ok());
            let atoms = of.and_then(|of| of.atoms(&view.trajectory, &view.polymer, 0).ok());
            atoms.is_some() && atoms == selected
        };
        view.pockets().iter().any(is_of) && view.picks().atoms().is_empty()
    };
    let listed = does(&mut run, dir, "pocket-list all into p.csv").is_ok();
    until_written(&mut run);
    let table = std::fs::read_to_string(dir.join("p.csv")).unwrap_or_default();
    let rows: Vec<&str> = table.lines().collect();
    let count = view(&run).pockets().len();
    let is_listed = rows.len() == count + 1
        && rows[0].starts_with("pocket,volume (Å³),alpha spheres,open,x,y,z,")
        && rows[1].starts_with("1,")
        && rows[1].split(',').nth(3) == Some("no")
        && rows[1].contains("chain A and ");
    checks.push((
        "a click on a pocket selects the residues it is between, and pocket-list has each with how large it is",
        hidden && at.is_some() && between && listed && is_listed,
    ));

    // From the menu they are of what is selected, and with nothing selected no more; through the run, a map
    // of where there is one, in percent of the frames.
    let nothing = does(&mut run, dir, "select nothing").is_ok();
    let off = does(&mut run, dir, "pockets").is_ok();
    settle(&mut run);
    let gone = view(&run).pockets().is_empty() && view(&run).pockets_said().is_none();
    let on =
        does(&mut run, dir, "select chain B").is_ok() && does(&mut run, dir, "pockets").is_ok();
    settle(&mut run);
    let of_one = {
        let view = view(&run);
        let all_at_b = view.pockets().iter().all(|p| p.middle[0] > 20.0);
        !view.pockets().is_empty() && all_at_b
    };
    let middle = view(&run).pockets()[0].middle;
    let written = does(&mut run, dir, "pocket-density chain B into rooms.dx").is_ok();
    until_written(&mut run);
    let maps = read_maps(&dir.join("rooms.dx")).unwrap_or_default();
    let is_there = maps.len() == 1
        && maps[0].kind == Kind::Room
        && maps[0].at(middle.map(f64::round)) == Some(100.0)
        && maps[0].range() == [0.0, 100.0];
    let none_left = does(&mut run, dir, "pockets nothing").is_ok();
    settle(&mut run);
    checks.push((
        "from the menu the pockets are of what is selected, or no more; pocket-density has where they are through the run",
        nothing && off && gone && on && of_one && written && is_there && none_left
            && view(&run).pockets().is_empty(),
    ));
}
