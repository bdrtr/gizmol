//! Values of one's own: crambin coloured by what tables have for its residues, from a command, undone, and
//! kept by what is shown after it.

use super::*;

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let crambin = dir.join("valued.pdb");
    write(
        &crambin,
        include_str!("../../../core/tests/data/1crn.pdb"),
        0,
    );
    let table = dir.join("my values.csv");
    let rows: String = (1..=40).map(|k| format!("A,{k},{}\n", k % 4)).collect();
    write(&table, format!("chain,number,grade\n{rows}"), 0);
    let others = dir.join("of others.csv");
    write(&others, "chain,number,grade\nB,1,5\n", 0);

    let mut world = World::new();
    let font = HeadlessFrames::font();
    view::setup(&mut world, font, [Source::File(crambin.into())]).expect("crambin opens");
    let mut run = HeadlessFrames::new(world);
    seconds(&mut run, 0.1);
    let colours = |run: &HeadlessFrames| {
        let ribbons = view(run).drawing.ribbons();
        mesh_colours(run, ribbons)
    };
    let standard = colours(&run);
    let says = "grade: blue 0, through grey, red 3; yellow where there is none";

    let said = does(&mut run, dir, "values \"my values.csv\"");
    let said = matches!(said, Ok(Said::Note(said))
        if said == "grade: 40 residues have a value, 6 have none");
    // Four values, and none.
    let drawn = look(&run).1 == Colouring::Values && colours(&run) == 5 && hud(&run).contains(says);
    let wrong = does(&mut run, dir, "values \"of others.csv\"").is_err_and(|why| {
        why.contains("none of its residues are here: it has 1 of chain B, for one")
    });
    let stays = colours(&run) == 5;
    run.input.on_key_pressed(KeyCode::ControlLeft as u32);
    press(&mut run, KeyCode::KeyZ);
    run.input.on_key_released(KeyCode::ControlLeft as u32);
    let undone = look(&run).1 == Colouring::Standard && colours(&run) == standard;
    checks.push((
        "a table's values colour the residues it has, others another colour, and a step back neither",
        said && drawn && wrong && stays && undone && standard != 5,
    ));

    // With some of it hidden its middle is elsewhere, but nothing moves for a table.
    let centre = |run: &HeadlessFrames| view(run).state().pose.centre;
    let before = centre(&run);
    let hidden = does(&mut run, dir, "hide 1-20").is_ok();
    let given = does(&mut run, dir, "values \"my values.csv\"").is_ok();
    let with = centre(&run);
    let taken = does(&mut run, dir, "values off").is_ok();
    checks.push((
        "nothing moves when a table's values are given or taken away, with some of it hidden either",
        hidden && given && taken && with == before && centre(&run) == before,
    ));
}
