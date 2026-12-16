//! How well a model fits its density: crambin in one that has its first half alone, coloured by that and as
//! a table, in a frame it is moved in, and with no density to fit.

use super::*;

/// The last of crambin's residues that its density has.
const HALF: usize = 23;

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let dir = &dir.join("fit");
    let made = std::fs::create_dir_all(dir).is_ok();
    let crambin = dir.join("1crn.pdb");
    write(
        &crambin,
        include_str!("../../../core/tests/data/1crn.pdb"),
        0,
    );
    let mut world = World::new();
    let font = HeadlessFrames::font();
    let opens = view::setup(&mut world, font, [Source::File(crambin.into())]).is_ok();
    if !made || !opens {
        checks.push(("crambin is read to be held to its density", false));
        return;
    }
    sequence::setup(&mut world, font);
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.1);
    let (there, moved): (Vec<_>, Vec<_>) = {
        let view = view(&run);
        let number = |i: usize| view.trajectory.labels[i].number.as_str().parse::<usize>();
        let first = view.trajectory.frames.first();
        let atoms = first.positions.iter().enumerate();
        let half = atoms.filter(|(i, _)| number(*i).is_ok_and(|n| n <= HALF));
        half.map(|(_, at)| (*at, [at[0], at[1] + 1.0, at[2]]))
            .unzip()
    };
    write(&dir.join("half.ccp4"), maps::density(&there), 0);
    write(&dir.join("beside.ccp4"), maps::density(&moved), 0);

    let colours = |run: &HeadlessFrames| mesh_colours(run, view(run).drawing.ribbons());
    let asked = does(&mut run, dir, "colour q-score").is_ok();
    settle(&mut run);
    let none = hud(&run).contains("Q-score: no density is shown to fit");
    let standard = colours(&run);
    let refused = does(&mut run, dir, "q-scores all into none.csv");
    let refused = refused.is_err_and(|why| why.contains("no density is shown to fit"));
    checks.push((
        "with no density there is no Q-score: it says so, and draws the standard colours",
        asked && none && refused && standard < 6,
    ));

    // Opened, it is fitted to by itself: the colours go with the map.
    let opened = does(&mut run, dir, "add half.ccp4").is_ok();
    settle(&mut run);
    let of_each = q_of_each(&run);
    let is_half = |(k, q): (usize, &f32)| match k < HALF {
        true => *q > 0.8,
        // (none, where there is nothing at all round it)
        false => q.is_nan() || *q < 0.2,
    };
    let fits = of_each.len() == 46 && of_each.iter().enumerate().all(is_half);
    let says = "Q-score: blue ≥ 0.8, through grey, red ≤ 0.2; yellow where there is none (half; 0.";
    let coloured = colours(&run) == 3 && hud(&run).contains(says);
    run.frame(1.0 / 60.0, view::update);
    let cells = sequence::shown(&run.world).expect("the panel").cells;
    let letter = |k: usize| node_colours(&run, cells[k]).1;
    let is_blue = |colour: Vec4| colour.z > colour.x;
    let lettered = (0..HALF).all(|k| is_blue(letter(k))) && !is_blue(letter(HALF + 6));
    checks.push((
        "coloured by Q-score, the half of crambin that its density has fits and the rest does not, its \
         letters too",
        opened && fits && coloured && lettered,
    ));

    let table = does(&mut run, dir, "q-scores 1-3 into q.csv").is_ok();
    let path = dir.join("q.csv");
    for _ in 0..500 {
        if !view(&run).is_busy() {
            break;
        }
        std::thread::sleep(std::time::Duration::from_millis(2));
        seconds(&mut run, 0.02);
    }
    let written = std::fs::read_to_string(&path).unwrap_or_default();
    let first = format!(
        "chain,residue,number,structure,Q-score\nA,THR,1,1crn,{:.3}\n",
        of_each[0]
    );
    checks.push((
        "the table of Q-scores has those residues it is asked for, with what they are coloured by",
        table && written.starts_with(&first) && written.lines().count() == 4,
    ));

    // Another map in its place, and none.
    let gone = does(&mut run, dir, "map 1 remove").is_ok();
    settle(&mut run);
    let gone = gone && colours(&run) == standard && view(&run).trajectory.fit.is_none();
    let other = does(&mut run, dir, "add beside.ccp4").is_ok();
    settle(&mut run);
    let beside = q_of_each(&run);
    let is_worse = |(k, q): (usize, &f32)| k >= HALF || *q < of_each[k] - 0.2;
    let worse = beside.len() == 46 && beside.iter().enumerate().all(is_worse);
    checks.push((
        "the Q-scores go with their map, and one that lies an Å beside the model fits it worse",
        gone && other && worse,
    ));
}

/// The Q-score that each residue is coloured by, in order; none where they are not.
fn q_of_each(run: &HeadlessFrames) -> Vec<f32> {
    let view = view(run);
    let t = &view.trajectory;
    let Some(fit) = &t.fit else {
        return Vec::new();
    };
    let is_first = |&i: &usize| i == 0 || t.labels[i].number != t.labels[i - 1].number;
    (0..t.labels.len())
        .filter(is_first)
        .map(|i| fit.atoms[i])
        .collect()
}
