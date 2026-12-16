//! The contact map (`contact-map`), in a window of its own: crambin, and crambin beside itself with a stretch
//! of it far from all that it touched.

use crate::touching;

use super::*;

/// The residues that are moved.
const MOVED: std::ops::RangeInclusive<usize> = 28..=32;

/// Crambin with those [`MOVED`] far above the others.
fn other() -> String {
    let number = |line: &str| line.get(22..26)?.trim().parse::<usize>().ok();
    let line = |line: &str| match number(line) {
        Some(number) if line.starts_with("ATOM") && MOVED.contains(&number) => {
            let z: f64 = line[46..54].trim().parse().expect("a number");
            format!("{}{:8.3}{}\n", &line[..46], z + 40.0, &line[54..])
        }
        _ => format!("{line}\n"),
    };
    let text = include_str!("../../../core/tests/data/1crn.pdb");
    text.lines().map(line).collect()
}

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let dir = &dir.join("touching");
    let made = std::fs::create_dir_all(dir).is_ok();
    let first = dir.join("whole.pdb");
    write(&first, include_str!("../../../core/tests/data/1crn.pdb"), 0);
    write(&dir.join("parted.pdb"), other(), 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    let opens = view::setup(&mut world, font, [Source::File(first.into())]).is_ok();
    if !made || !opens {
        checks.push(("crambin is read for its contact map", false));
        return;
    }
    sequence::setup(&mut world, font);
    touching::setup(&mut world, font);
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.1);
    let shown = |run: &HeadlessFrames| touching::shown(&run.world).expect("the panel");
    let is_shown = |run: &HeadlessFrames| node_shown(run, shown(run).root);
    let selected = |run: &HeadlessFrames| {
        let view = view(run);
        let found = view.selected();
        found.map(|found| found.of.text().to_string())
    };
    let at = |run: &HeadlessFrames, down: usize, along: usize| {
        let (corner, size) = shown(run).square;
        corner + size * Vec2::new((along as f32 + 0.5) / 46.0, (down as f32 + 0.5) / 46.0)
    };

    let before = is_shown(&run);
    let asked = does(&mut run, dir, "contact-map").is_ok();
    seconds(&mut run, 0.1);
    let all = text(&run, shown(&run).said);
    let place = at(&run, 2, 39);
    point(&mut run, place);
    run.frame(1.0 / 60.0, view::update);
    let bonded = text(&run, shown(&run).said);
    click(&mut run, place);
    let two = selected(&run);
    let [touch, first, second] = shown(&run).counts;
    checks.push((
        "the contact map has the residues that touch, says how far apart two are, and selects them",
        !before
            && asked
            && is_shown(&run)
            && all == format!("{touch} pairs of residues touch")
            && (touch, first, second) == (102, 0, 0)
            && bonded == "2.00 Å: CYS 3 and CYS 40"
            && two.as_deref() == Some("chain A and 3, 40")
            && !node_shown(&run, shown(&run).differing),
    ));

    // Beside another, what differs in the two: what those moved touched.
    does(&mut run, dir, "select none").ok();
    let added = does(&mut run, dir, "add parted.pdb").is_ok();
    settle(&mut run);
    seconds(&mut run, 0.1);
    let [both, gone, new] = shown(&run).counts;
    let legend = shown(&run).legend.map(|node| text(&run, node));
    let differing = node_centre(&run, shown(&run).differing);
    click(&mut run, differing);
    let atoms = view(&run).selected().map(|found| found.set.atoms.clone());
    let system = view(&run).trajectory.clone();
    let has = |structure: usize, number: &str| {
        let atoms = atoms.as_ref();
        atoms.is_some_and(|atoms| {
            (0..atoms.len()).any(|k| {
                atoms[k] && system.structure_of(k) == structure && system.labels[k].number == number
            })
        })
    };
    checks.push((
        "of two structures it has what touches in one alone, and selects the residues of that in both",
        added
            && is_shown(&run)
            && gone > 0
            && new == 0
            && both + gone == touch
            && legend
                == [
                    format!("both: {both}"),
                    format!("only whole: {gone}"),
                    "only parted: 0".into(),
                ]
            && has(0, "30")
            && has(1, "30")
            && !has(0, "1"),
    ));

    // The table has the same; and the panel gives its place to another of that corner, and is closed.
    let written = does(&mut run, dir, "touching 28-32 into table.csv").is_ok();
    until_written(&mut run);
    let table = std::fs::read_to_string(dir.join("table.csv")).unwrap_or_default();
    let is_gone = |line: &&str| line.ends_with(",whole");
    let lines = table.lines().skip(1);
    let same = lines.clone().count() > gone && lines.filter(is_gone).count() == gone;
    let another = does(&mut run, dir, "ramachandran on").is_ok();
    seconds(&mut run, 0.1);
    let left = !is_shown(&run) && view(&run).touching.is_none();
    let again = does(&mut run, dir, "contact-map on").is_ok();
    seconds(&mut run, 0.1);
    let back = is_shown(&run) && view(&run).bends.is_none();
    let close = node_centre(&run, shown(&run).close);
    click(&mut run, close);
    seconds(&mut run, 0.1);
    checks.push((
        "its table has the same, and its panel has the corner to itself until it is closed",
        written && same && another && left && again && back && !is_shown(&run),
    ));
}
