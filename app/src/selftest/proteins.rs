//! Which protein a chain is (`proteins`, `uniprot`): crambin, whose file says it is P01542 of UniProt's.

use super::*;

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let dir = &dir.join("proteins");
    let made = std::fs::create_dir_all(dir).is_ok();
    let path = dir.join("crambin.cif");
    write(&path, include_str!("../../../core/tests/data/1crn.cif"), 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    let opens = view::setup(&mut world, font, [Source::File(path.into())]).is_ok();
    if !made || !opens {
        checks.push(("a protein is read for what UniProt calls it", false));
        return;
    }
    sequence::setup(&mut world, font);
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.1);

    let said = match does(&mut run, dir, "proteins all") {
        Ok(Said::Answer(said)) => said,
        _ => String::new(),
    };
    let told = said.starts_with("chain A: P01542, 1 to 46 of it (as the file says");
    let selected = does(&mut run, dir, "select uniprot 10-12").is_ok();
    let three = {
        let view = view(&run);
        let found = view.selected();
        let residues = view
            .trajectory
            .labels
            .iter()
            .zip(found.map_or(&[][..], |f| &f.set.atoms));
        let mut numbers: Vec<_> = residues
            .filter(|(_, &is)| is)
            .map(|(l, _)| l.number)
            .collect();
        numbers.dedup();
        numbers.iter().map(|n| n.to_string()).collect::<Vec<_>>() == ["10", "11", "12"]
    };
    let other = does(&mut run, dir, "select uniprot Q00000").is_err();
    let listed = does(&mut run, dir, "protein-numbers all into p.csv").is_ok();
    until_written(&mut run);
    let table = std::fs::read_to_string(dir.join("p.csv")).unwrap_or_default();
    let is_listed =
        table.lines().count() == 47 && table.lines().nth(3) == Some("A,CYS,3,crambin,P01542,3");
    checks.push((
        "proteins says which protein of UniProt's a chain is, uniprot selects by its numbers, and the table has each residue's",
        told && selected && three && other && listed && is_listed,
    ));
}
