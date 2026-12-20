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
}
