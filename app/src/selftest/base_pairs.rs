//! The base pairs of DNA (`base-pairs`): the dodecamer 1BNA, twelve of Watson and Crick's.

use gizmol_core::base_pairs::Kind;
use gizmol_core::contacts;

use super::*;

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let dir = &dir.join("base-pairs");
    let made = std::fs::create_dir_all(dir).is_ok();
    let path = dir.join("helix.pdb");
    write(&path, include_str!("../../../core/tests/data/1bna.pdb"), 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    let opens = view::setup(&mut world, font, [Source::File(path.into())]).is_ok();
    if !made || !opens {
        checks.push(("a double helix is read for its base pairs", false));
        return;
    }
    sequence::setup(&mut world, font);
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.1);

    let none = view(&run).pairs().is_empty() && view(&run).pairs_said().is_none();
    let asked = does(&mut run, dir, "base-pairs nucleic").is_ok();
    settle(&mut run);
    seconds(&mut run, 0.1);
    let (found, held, said) = {
        let view = view(&run);
        let pairs = view.pairs();
        let found = pairs.len() == 12 && pairs.iter().all(|pair| pair.kind == Kind::WatsonCrick);
        let bonds = view
            .contacts
            .iter()
            .filter(|c| c.kind == contacts::Kind::Hydrogen);
        (found, bonds.count(), view.pairs_said().unwrap_or_default())
    };
    let told = said == "base pairs of nucleic: 12 base pairs: 12 Watson–Crick"
        && hud(&run).contains(&said);
    let selected = does(&mut run, dir, "select paired").is_ok();
    let all_of_it = {
        let view = view(&run);
        let nucleic = view
            .polymer
            .nucleic
            .iter()
            .flat_map(|strand| &strand.nucleotides);
        let found = view.selected();
        found.is_some_and(|found| nucleic.clone().all(|n| found.set.atoms[n.c4 as usize]))
    };
    let unpaired = does(&mut run, dir, "select unpaired").is_err();
    let listed = does(&mut run, dir, "base-pair-list nucleic into p.csv").is_ok();
    until_written(&mut run);
    let table = std::fs::read_to_string(dir.join("p.csv")).unwrap_or_default();
    let is_listed = table.lines().count() == 13
        && table
            .lines()
            .nth(1)
            .is_some_and(|row| row.starts_with("A,DC,1,helix,B,DG,24,helix,Watson–Crick,"));
    let nothing = does(&mut run, dir, "select nothing").is_ok();
    let off = does(&mut run, dir, "base-pairs").is_ok();
    settle(&mut run);
    seconds(&mut run, 0.1);
    let gone = view(&run).pairs().is_empty() && view(&run).contacts.is_empty();
    checks.push((
        "base-pairs finds which bases pair and how, draws what holds them, and paired selects them; the table has each",
        none && asked && found && (30..=36).contains(&held) && told && selected && all_of_it
            && unpaired && listed && is_listed && nothing && off && gone,
    ));
}
