//! The Drew–Dickerson dodecamer, in a view of its own: opened as a cartoon of two strands, its
//! water hidden, a click on the tube picking a sugar's C4′.

use super::*;

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let path = dir.join("dodecamer.pdb");
    write(&path, include_str!("../../../core/tests/data/1bna.pdb"), 0);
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
    write(
        &crambin,
        include_str!("../../../core/tests/data/1crn.pdb"),
        2,
    );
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
    write(&cif, include_str!("../../../core/tests/data/1crn.cif"), 0);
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
