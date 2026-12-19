//! Where atoms are through a run, as a map (`density`): crambin in ten frames, each 3 Å further along, with a
//! water that goes with it and an ion that stays where it is.

use gizmol_core::formats::read_maps;
use gizmol_core::map::{Kind, Map};

use super::*;
use crate::script::Outcome;

/// Where the water is in the first frame: the middle of a cell.
const WATER: [f64; 3] = [30.0, 20.0, 10.0];

/// Where the ion is in every frame.
const ION: [f64; 3] = [-10.0, 20.0, 10.0];

/// Crambin in those frames, as a file of models.
fn models() -> String {
    let crambin = include_str!("../../../core/tests/data/1crn.pdb");
    let atoms: Vec<&str> = (crambin.lines().filter(|l| l.starts_with("ATOM"))).collect();
    let other = |number: usize, name: &str, residue: &str, element: &str, [x, y, z]: [f64; 3]| {
        format!(
            "HETATM{number:5} {name:<4} {residue:>3} A{number:4}    {x:8.3}{y:8.3}{z:8.3}  1.00  0.00          {element:>2}\n"
        )
    };
    let model = |k: usize| {
        let along = 3.0 * k as f64;
        let moved = atoms.iter().map(|line| {
            let x = line[30..38].trim().parse::<f64>().expect("a place") + along;
            format!("{}{x:8.3}{}\n", &line[..30], &line[38..])
        });
        let [x, y, z] = WATER;
        // (a little off in each, and still in its cell)
        let water = [x + along + 0.03 * k as f64, y, z];
        format!(
            "MODEL {:8}\n{}{}{}ENDMDL\n",
            k + 1,
            moved.collect::<String>(),
            other(900, "O", "HOH", "O", water),
            other(901, "NA", "NA", "NA", ION),
        )
    };
    (0..10).map(model).collect()
}

/// The one map in the file `name` of `dir`, if it is one.
fn map_in(dir: &Path, name: &str) -> Option<Map> {
    let mut maps = read_maps(&dir.join(name)).ok()?;
    (maps.len() == 1).then(|| maps.remove(0))
}

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let dir = &dir.join("density");
    let made = std::fs::create_dir_all(dir).is_ok();
    let path = dir.join("drift.pdb");
    write(&path, models(), 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    let opens = view::setup(&mut world, font, [Source::File(path.into())]).is_ok();
    if !made || !opens {
        checks.push(("crambin's frames are read for where its water is", false));
        return;
    }
    sequence::setup(&mut world, font);
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.1);
    let note = |said: Option<Outcome>| match said {
        Some(Ok(Said::Note(said))) => said,
        _ => String::new(),
    };
    let written = |run: &mut HeadlessFrames, line: &str| {
        let asked = does(run, dir, line).is_ok();
        until_written(run);
        let said = with(run, |view| view.take_end());
        (asked, note(said))
    };
    let highest = |map: &Map| map.range()[1];
    let is_about = |found: Option<f64>, this: f64| found.is_some_and(|v| (v - this).abs() < 1e-6);

    // As the frames move, the water is in ten cells, a tenth of the run in each, and the ion in one.
    let (asked, said) = written(&mut run, "density water into moving.dx");
    let moving = map_in(dir, "moving.dx");
    let is_spread = moving.as_ref().is_some_and(|map| {
        let of_water = map.kind == (Kind::Presence { is_water: true });
        let [x, y, z] = WATER;
        let there = |k: usize| is_about(map.at([x + 3.0 * k as f64, y, z]), 0.1);
        of_water && is_about(Some(highest(map)), 0.1) && (0..10).all(there)
    });
    let warned = said.starts_with("written: ")
        && said.contains("moving.dx, 1 atoms counted in 10 frames, in cells of 1 Å")
        && said.contains("the frames are as they move");
    let (ion, _) = written(&mut run, "density ions into ion.dx with cells of 2");
    let ion = ion
        && map_in(dir, "ion.dx").is_some_and(|map| {
            map.kind == (Kind::Presence { is_water: false }) && map.at(ION) == Some(0.125)
        });
    checks.push((
        "density writes how many of the atoms are in each cell through the run, as a map",
        asked && is_spread && warned && ion,
    ));

    // Laid over one another, it is in one place by the protein in all of them.
    let laid = does(&mut run, dir, "fit protein").is_ok();
    let (asked, said) = written(&mut run, "density water into still.dx");
    let still = map_in(dir, "still.dx");
    let stays = still
        .as_ref()
        .is_some_and(|map| map.at(WATER) == Some(1.0) && map.grid().size == [3; 3]);
    let about = std::fs::read_to_string(dir.join("still.dx")).unwrap_or_default();
    let about: Vec<&str> = about.lines().take(4).collect();
    let is_told = about.len() == 4
        && about[0] == "# ATOMS PER CUBIC ANGSTROM OF WATER'S OXYGENS"
        && about[1].starts_with("# written by gizmol ")
        && about[2] == "# water of drift.pdb"
        && about[3].starts_with("# frames laid over frame 1 by ");
    let none = does(&mut run, dir, "density resname XYZ into none.dx").is_err();
    checks.push((
        "of frames laid over one another it has what stays by the molecule, and the file says what it is of",
        laid && asked && stays && !said.contains('·') && is_told && none,
    ));

    // From the menu it is of water, written where pictures go, and shown on what is; of what is selected
    // if something is.
    let shown = does(&mut run, dir, "density").is_ok();
    let counting = hud(&run).contains("density: count");
    until_written(&mut run);
    settle(&mut run);
    let on_it = {
        let view = view(&run);
        let maps = view.maps();
        let name = |k: usize| maps.shown().get(k).and_then(|s| s.which.file.file_name());
        let kind = maps.shown().first().and_then(|s| maps.map(s));
        maps.shown().len() == 1
            && name(0).is_some_and(|name| name == "drift-density-1.dx")
            && kind.is_some_and(|map| map.kind == (Kind::Presence { is_water: true }))
            && view.trajectory.frames.count() == 10
            && view.models().names() == "drift.pdb"
    };
    let said = view(&run).maps_said().join("\n");
    let named = said.contains("water through the run at ")
        && said.contains(" per Å³ (")
        && said.contains(" × bulk)");
    let selected = does(&mut run, dir, "select ions").is_ok();
    let again = does(&mut run, dir, "density").is_ok();
    until_written(&mut run);
    settle(&mut run);
    let of_ions = {
        let view = view(&run);
        let maps = view.maps();
        let second = maps.shown().get(1).and_then(|s| maps.map(s));
        maps.shown().len() == 2
            && second.is_some_and(|map| map.kind == (Kind::Presence { is_water: false }))
    };
    let dna = dir.join("one-frame.pdb");
    write(&dna, include_str!("../../../core/tests/data/1bna.pdb"), 0);
    let opened = open(&mut run, &dna, false).is_ok();
    let no_run = does(&mut run, dir, "density").is_err();
    checks.push((
        "from the menu it is of water or of what is selected, and is shown on the structure; of one frame there is none",
        shown && (counting || on_it) && on_it && named && selected && again && of_ions && opened && no_run,
    ));
}
