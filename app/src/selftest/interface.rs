//! The interface of two parts (`interface`): crambin beside a copy of itself 16 Å along, which it touches,
//! and one 100 Å along, which it does not.

use super::*;

/// Crambin as chain A, and as chains B and C so far along x.
fn three() -> String {
    let crambin = include_str!("../../../core/tests/data/1crn.pdb");
    let atoms: Vec<&str> = (crambin.lines().filter(|l| l.starts_with("ATOM"))).collect();
    let copy = |chain: char, along: f64| {
        let moved = atoms.iter().map(move |line| {
            let x = line[30..38].trim().parse::<f64>().expect("a place") + along;
            format!(
                "{}{chain}{}{x:8.3}{}\n",
                &line[..21],
                &line[22..30],
                &line[38..]
            )
        });
        moved.collect::<String>()
    };
    [copy('A', 0.0), copy('B', 16.0), copy('C', 100.0)].concat()
}

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let dir = &dir.join("interface");
    let made = std::fs::create_dir_all(dir).is_ok();
    let path = dir.join("three.pdb");
    write(&path, three(), 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    let opens = view::setup(&mut world, font, [Source::File(path.into())]).is_ok();
    if !made || !opens {
        checks.push(("three crambins are read for their interfaces", false));
        return;
    }
    sequence::setup(&mut world, font);
    crate::interfaces::setup(&mut world, font);
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.1);
    let answer = |said: Result<Said, String>| match said {
        Ok(Said::Answer(said)) => said,
        _ => String::new(),
    };
    let said = answer(does(&mut run, dir, "interface chain A with chain B"));
    let area = said
        .split(' ')
        .nth(1)
        .and_then(|area| area.parse::<f64>().ok());
    let told = said.starts_with("interface: ") && said.contains(" Å² of the first in ");
    let selected = {
        let view = view(&run);
        let chains = |found: &crate::selected::Found| {
            let atoms = (0..found.set.atoms.len()).filter(|&i| found.set.atoms[i]);
            let mut chains: Vec<String> = atoms
                .map(|i| view.trajectory.labels[i].chain.to_string())
                .collect();
            chains.dedup();
            chains
        };
        view.selected().map(chains)
    };
    let listed = does(
        &mut run,
        dir,
        "interface-residues chain A with chain B into i.csv",
    )
    .is_ok();
    until_written(&mut run);
    let table = std::fs::read_to_string(dir.join("i.csv")).unwrap_or_default();
    let rows: Vec<&str> = table.lines().collect();
    let buried: f64 = rows
        .iter()
        .skip(1)
        .filter_map(|row| row.split(',').nth(6)?.parse::<f64>().ok())
        .sum();
    let is_listed = rows.len() > 5
        && rows[0].starts_with("part,chain,residue,number,structure,area alone (Å²),buried (Å²)")
        && rows.iter().any(|row| row.starts_with("2,B,"))
        && area.is_some_and(|area| (0.5 * buried - area).abs() < 0.6);
    // What crosses it: each contact from an atom of the first to one of the second, and how many is said.
    let crossing = does(
        &mut run,
        dir,
        "interface-contacts chain A with chain B into c.csv",
    )
    .is_ok();
    until_written(&mut run);
    let table = std::fs::read_to_string(dir.join("c.csv")).unwrap_or_default();
    let rows: Vec<Vec<&str>> = table.lines().map(|row| row.split(',').collect()).collect();
    let across = rows.len() > 1
        && rows[0]
            .join(",")
            .starts_with("contact,chain,residue,number,atom,other chain,")
        && rows[1..]
            .iter()
            .all(|row| row.len() == 10 && row[1] == "A" && row[5] == "B")
        && said.contains(&format!(
            " · across it {} ",
            rows[1..].iter().filter(|r| r[0] == rows[1][0]).count()
        ));
    let apart = answer(does(&mut run, dir, "interface chain A with chain C"));
    let itself = does(&mut run, dir, "interface chain A with chain A").is_err();
    checks.push((
        "interface says how much two parts bury of one another and what crosses between them, selects the residues there, and lists both",
        told && area.is_some_and(|area| area > 100.0)
            && selected == Some(vec!["A".to_string(), "B".to_string()])
            && listed && is_listed
            && crossing && across
            && apart == "interface: they do not touch"
            && itself,
    ));

    // All of them at once: a square of the chains, with the one interface there is; a click on its place,
    // or on its line of the list, selects the residues at it.
    let shown = |run: &HeadlessFrames| crate::interfaces::shown(&run.world).expect("the panel");
    let before = node_shown(&run, shown(&run).root);
    let on = does(&mut run, dir, "interfaces on").is_ok();
    for _ in 0..2000 {
        run.frame(1.0 / 60.0, view::update);
        if !crate::interfaces::is_measuring(&run.world) && shown(&run).found.is_some() {
            break;
        }
        std::thread::sleep(std::time::Duration::from_millis(1));
    }
    seconds(&mut run, 0.1);
    let found = shown(&run).found;
    let is_found = found.as_ref().is_some_and(|found| {
        let names: Vec<&str> = found
            .chains
            .iter()
            .map(|chain| chain.name.as_str())
            .collect();
        names == ["A", "B", "C"] && found.between.len() == 1 && found.between[0].chains == [0, 1]
    });
    let told = text(&run, shown(&run).said) == "3 chains, 1 interface"
        && text(&run, shown(&run).lines[0])
            .trim_start()
            .starts_with("A – B: ");
    let chains_selected = |run: &HeadlessFrames| {
        let view = view(run);
        let chains = |found: &crate::selected::Found| {
            let atoms = (0..found.set.atoms.len()).filter(|&i| found.set.atoms[i]);
            let mut chains: Vec<String> = atoms
                .map(|i| view.trajectory.labels[i].chain.to_string())
                .collect();
            chains.dedup();
            chains
        };
        view.selected().map(chains)
    };
    let both = Some(vec!["A".to_string(), "B".to_string()]);
    let cleared = does(&mut run, dir, "select nothing").is_ok() && chains_selected(&run).is_none();
    let (corner, size) = shown(&run).square;
    click(&mut run, corner + size * Vec2::new(0.5, 1.0 / 6.0));
    let by_square = chains_selected(&run) == both;
    let again = does(&mut run, dir, "select nothing").is_ok();
    let line = node_centre(&run, shown(&run).lines[0]);
    click(&mut run, line);
    let by_list = chains_selected(&run) == both;
    let off = does(&mut run, dir, "interfaces off").is_ok();
    seconds(&mut run, 0.05);
    let table = does(&mut run, dir, "interface-list all into l.csv").is_ok();
    until_written(&mut run);
    let list = std::fs::read_to_string(dir.join("l.csv")).unwrap_or_default();
    let is_listed = list.lines().count() == 2
        && list
            .lines()
            .nth(1)
            .is_some_and(|row| row.starts_with("A,B,"));
    checks.push((
        "interfaces has every two chains that touch as a square and a list; a click on either selects the residues there",
        !before && on && is_found && told && cleared && by_square && again && by_list && off
            && !node_shown(&run, shown(&run).root)
            && table && is_listed,
    ));
}
