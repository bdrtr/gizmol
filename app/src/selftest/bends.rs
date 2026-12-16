//! The Ramachandran plot (`ramachandran`), in a window of its own: crambin with one of its glycines called
//! alanine, which hardly any alanine is bent as.

use gizmol_core::ramachandran::{Kind, Verdict};

use crate::{bends, trust};

use super::*;

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let crambin = include_str!("../../../core/tests/data/1crn.pdb");
    let path = dir.join("bent.pdb");
    write(&path, crambin.replace("GLY A  20", "ALA A  20"), 0);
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
    let tabs = now.tabs.map(|tab| text(&run, tab));
    let (corner, size) = now.square;
    let place = |run: &HeadlessFrames, number: &str| {
        let trajectory = &view(run).trajectory;
        let is_it = |atom: u32| trajectory.labels[atom as usize].number == number;
        let bend = now.bends.iter().find(|b| is_it(b.atom)).expect(number);
        let [x, y] = [bend.phi + 180.0, 180.0 - bend.psi].map(|angle| angle as f32 / 360.0);
        corner + size * Vec2::new(x, y)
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
    let doubtful = now.bends.iter().find(|b| b.verdict() == Verdict::Outlier);
    let is_about = doubtful.is_some_and(|bend| {
        let view = view(&run);
        let at = view.trajectory.frames.at(0).positions[bend.atom as usize];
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
