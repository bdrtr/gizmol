//! The Ramachandran plot (`ramachandran`) and the rotamers (`rotamers`), in a window of their own: crambin
//! with one of its glycines called alanine, which hardly any alanine's backbone is bent as, and one of its
//! asparagines leucine, which hardly any leucine's side chain is.

use gizmol_core::ramachandran::{Kind, Verdict};

use crate::{bends, trust};

use super::*;

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let crambin = include_str!("../../../core/tests/data/1crn.pdb");
    let path = dir.join("bent.pdb");
    let bent = (crambin.replace("GLY A  20", "ALA A  20"))
        .replace("OD1 ASN A  14", "CD1 LEU A  14")
        .replace("ASN A  14", "LEU A  14");
    write(&path, bent, 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    if view::setup(&mut world, font, [Source::File(path.into())]).is_err() {
        checks.push(("crambin is read for its backbone", false));
        return;
    }
    sequence::setup(&mut world, font);
    trust::setup(&mut world, font);
    bends::setup(&mut world, font);
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.1);
    let shown = |run: &HeadlessFrames| bends::shown(&run.world).expect("the panel");
    let is_shown = |run: &HeadlessFrames| node_shown(run, shown(run).root);
    let selected = |run: &HeadlessFrames| {
        let view = view(run);
        let found = view.selected();
        found.map(|found| found.of.text().to_string())
    };

    // All but the ends, the kinds with their doubtful ones, and what the pointer is on.
    let before = is_shown(&run);
    let done = does(&mut run, dir, "ramachandran on").is_ok();
    let now = shown(&run);
    let said = text(&run, now.said);
    let tabs: Vec<String> = now.tabs.iter().map(|&tab| text(&run, tab)).collect();
    let (corner, size) = now.square;
    let place = |run: &HeadlessFrames, number: &str| {
        let trajectory = &view(run).trajectory;
        let is_it = |atom: u32| trajectory.labels[atom as usize].number == number;
        let dot = now.dots.iter().find(|d| is_it(d.atom)).expect(number);
        corner + size * Vec2::from(dot.at)
    };
    let twentieth = place(&run, "20");
    point(&mut run, twentieth);
    run.frame(1.0 / 60.0, view::update);
    let on_it = text(&run, now.said);
    checks.push((
        "ramachandran shows how each amino acid is bent, and says which are as hardly any is",
        !before
            && done
            && is_shown(&run)
            && size.x == size.y
            && said == "44 residues: 95.5 % favoured, 2.3 % outliers"
            && tabs[0] == "general: 1"
            && tabs[3] == Kind::Glycine.name()
            && on_it == "ALA 20: φ 106°, ψ 7°, outlier"
            && text(&run, now.doubt) == "1 outlier",
    ));

    // A dot picks its residue, of the kind shown; what goes through the doubtful turns about each.
    let tenth = place(&run, "10");
    click(&mut run, tenth);
    let picked = selected(&run);
    let tab = node_centre(&run, now.tabs[3]);
    click(&mut run, tab);
    let glycine = place(&run, "31");
    click(&mut run, glycine);
    let of_its_kind = selected(&run);
    let all = node_centre(&run, now.all);
    click(&mut run, all);
    let of_all = selected(&run);
    click(&mut run, glycine);
    let on = node_centre(&run, now.on);
    click(&mut run, on);
    seconds(&mut run, 0.05);
    let gone_to = selected(&run);
    let doubtful = now.dots.iter().find(|d| d.verdict == Verdict::Outlier);
    let is_about = doubtful.is_some_and(|dot| {
        let view = view(&run);
        let at = view.trajectory.frames.at(0).positions[dot.atom as usize];
        (0..3).all(|k| (view.eye.centre[k] - at[k]).abs() < 1e-6)
    });
    checks.push((
        "a click on its dots picks the residue, and the arrows go to each that is doubtful",
        picked.as_deref() == Some("chain A and 10")
            && of_its_kind.as_deref().is_some_and(|s| s.contains("31"))
            && of_all.as_deref() == Some("chain A and 20")
            && gone_to.as_deref() == Some("chain A and 20")
            && is_about
            && text(&run, now.doubt) == "ALA 20, 1 of 1",
    ));

    // The same square for the side chains, a kind with two angles and one with one.
    let done = does(&mut run, dir, "rotamers on").is_ok();
    let sides = shown(&run);
    let said = text(&run, sides.said);
    let doubt = text(&run, sides.doubt);
    let is_on = |run: &HeadlessFrames| view(run).bends == Some(bends::Angles::SideChains);
    let dot = |number: &str| {
        let trajectory = &view(&run).trajectory;
        let is_it = |atom: u32| trajectory.labels[atom as usize].number == number;
        let dot = sides.dots.iter().find(|d| is_it(d.atom)).expect(number);
        (
            dot.kind,
            sides.square.0 + sides.square.1 * Vec2::from(dot.at),
        )
    };
    let (doubtful, valine, serine) = (dot("14"), dot("15"), dot("11"));
    let on = node_centre(&run, sides.on);
    click(&mut run, on);
    let gone_to = selected(&run);
    point(&mut run, doubtful.1);
    run.frame(1.0 / 60.0, view::update);
    let on_it = text(&run, sides.said);
    let tab = node_centre(&run, sides.tabs[valine.0]);
    click(&mut run, tab);
    let of_its_kind = text(&run, sides.said);
    click(&mut run, valine.1);
    let picked = selected(&run);
    let table = does(&mut run, dir, "side-chains 14-15 into sides.csv").is_ok();
    until_written(&mut run);
    let table = table.then(|| std::fs::read_to_string(dir.join("sides.csv")).unwrap_or_default());
    let table = table.unwrap_or_default();
    let was_on = is_on(&run) && is_shown(&run);
    let off = does(&mut run, dir, "rotamers off").is_ok();
    run.frame(1.0 / 60.0, view::update);
    let serine_is_at = (serine.1.y - sides.square.0.y) / sides.square.1.y;
    checks.push((
        "rotamers shows the same of the side chains, whose table has the angles and the names",
        done && was_on
            && off
            && !is_shown(&run)
            && said == "37 residues: 94.6 % favoured, 2.7 % outliers"
            && doubt == "1 outlier"
            && sides.tabs.len() == 18
            && gone_to.as_deref() == Some("chain A and 14")
            && on_it == "LEU 14: χ −73° −24°, outlier"
            && of_its_kind == "2 Val: 100.0 % favoured, 0.0 % outliers"
            && picked.as_deref() == Some("chain A and 15")
            // (the second of the two serines, in the order of the chain)
            && (serine_is_at - 0.75).abs() < 0.01
            && table.contains("A,LEU,14,bent,,0.05,outlier,-73.0,-24.2,,\n")
            && table.contains("A,VAL,15,bent,t,61.72,favoured,171.0,,,\n"),
    ));

    // One panel has the corner at a time; × closes it; and where there is no protein there is none.
    let rows = vec![vec![1.0; 46]; 46];
    let error = serde_json::json!({ "pae": rows }).to_string();
    write(&dir.join("bent.json"), error, 0);
    let other = does(&mut run, dir, "pae bent.json").is_ok();
    let gives_way = !is_shown(&run) && view(&run).trust.is_some();
    let back = does(&mut run, dir, "ramachandran on").is_ok();
    let takes_over = is_shown(&run) && view(&run).trust.is_none();
    let close = node_centre(&run, shown(&run).close);
    click(&mut run, close);
    seconds(&mut run, 0.05);
    let closed = !is_shown(&run);
    let dna = dir.join("bends-dna.pdb");
    write(&dna, include_str!("../../../core/tests/data/1bna.pdb"), 0);
    let opened = open(&mut run, &dna, false).is_ok();
    let refused = does(&mut run, dir, "ramachandran on");
    checks.push((
        "it and the aligned error show in one place, one at a time; DNA has no such plot",
        other
            && gives_way
            && back
            && takes_over
            && closed
            && opened
            && refused.is_err_and(|why| why.contains("no protein")),
    ));
}
