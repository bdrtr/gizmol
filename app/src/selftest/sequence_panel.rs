//! The sequence panel (S), in a window of its own: crambin's letters, clicks on them and on the
//! panel, the wheel over it, then 1BNA's two strands.

use super::*;

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let path = dir.join("panel-crambin.pdb");
    write(&path, include_str!("../../../core/tests/data/1crn.pdb"), 0);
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
        include_str!("../../../core/tests/data/1bna.pdb"),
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
