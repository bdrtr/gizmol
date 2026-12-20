//! A crystal as chemistry writes it: rutile's CIF, two atoms listed and six in the cell.

use super::*;

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let dir = &dir.join("crystals");
    let made = std::fs::create_dir_all(dir).is_ok();
    let path = dir.join("rutile.cif");
    write(
        &path,
        include_str!("../../../core/tests/data/crystals/rutile.cif"),
        0,
    );
    let mut world = World::new();
    let font = HeadlessFrames::font();
    let opens = view::setup(&mut world, font, [Source::File(path.into())]).is_ok();
    if !made || !opens {
        checks.push(("a crystal's CIF is read", false));
        return;
    }
    sequence::setup(&mut world, font);
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.1);

    // The cell's contents, and no bond between its two titaniums.
    let bonds_of = |run: &HeadlessFrames, atom: u32| {
        let view = view(run);
        let its = view.bonds.iter().filter(|(i, j)| *i == atom || *j == atom);
        its.count()
    };
    let (six, no_metals) = {
        let view = view(&run);
        let is_metal = |i: u32| view.trajectory.elements[i as usize].is_metal();
        let none = view.bonds.iter().all(|&(i, j)| is_metal(i) != is_metal(j));
        (
            view.trajectory.elements.len() == 6,
            none && !view.bonds.is_empty(),
        )
    };
    let cut = bonds_of(&run, 0) < 6;
    // With what is beside it across the cell's faces, each titanium has its six oxygens.
    let beside = does(&mut run, dir, "neighbours within 2.2 of all").is_ok();
    settle(&mut run);
    seconds(&mut run, 0.1);
    let whole = bonds_of(&run, 0) == 6 && bonds_of(&run, 1) == 6;
    let more = view(&run).trajectory.elements.len() > 6;
    // Its cell twice along each edge, written and shown.
    let larger = does(&mut run, dir, "cells 2 2 2 into larger.vasp").is_ok();
    settle(&mut run);
    seconds(&mut run, 0.1);
    let (count, edge) = {
        let view = view(&run);
        let cell = view.trajectory.frames.at(0).cell;
        (
            view.trajectory.elements.len(),
            cell.map_or(0.0, |cell| cell.edges[0][0]),
        )
    };
    let is_larger = count == 48 && (edge - 2.0 * 4.5937).abs() < 1e-6;
    checks.push((
        "a crystal's CIF is its cell's contents; neighbours make whole what its faces cut, and cells writes it several times over",
        six && no_metals && cut && beside && whole && more && larger && is_larger,
    ));
}
