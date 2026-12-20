//! The helices and strands of a run (`secondary`), in a window of their own: crambin in six frames, in the
//! last three of which its first four amino acids are far from the strand they lie beside.

use gizmol_core::secondary::Secondary;

use crate::folds;

use super::*;

/// Crambin in those frames, as a file of models.
fn models() -> String {
    let crambin = include_str!("../../../core/tests/data/1crn.pdb");
    let atoms: Vec<&str> = (crambin.lines().filter(|l| l.starts_with("ATOM"))).collect();
    let model = |k: usize| {
        let moved = atoms.iter().map(|line| {
            let number: usize = line[22..26].trim().parse().expect("a number");
            let x = line[30..38].trim().parse::<f64>().expect("a place");
            let away = if k >= 3 && number <= 4 { 15.0 } else { 0.0 };
            format!("{}{:8.3}{}\n", &line[..30], x + away, &line[38..])
        });
        format!("MODEL {:8}\n{}ENDMDL\n", k + 1, moved.collect::<String>())
    };
    (0..6).map(model).collect()
}

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let dir = &dir.join("folds");
    let made = std::fs::create_dir_all(dir).is_ok();
    let path = dir.join("frays.pdb");
    write(&path, models(), 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    let opens = view::setup(&mut world, font, [Source::File(path.into())]).is_ok();
    if !made || !opens {
        checks.push((
            "crambin's frames are read for their helices and strands",
            false,
        ));
        return;
    }
    sequence::setup(&mut world, font);
    crate::bends::setup(&mut world, font);
    folds::setup(&mut world, font);
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.1);
    let shown = |run: &HeadlessFrames| folds::shown(&run.world).expect("the panel");
    let is_shown = |run: &HeadlessFrames| node_shown(run, shown(run).root);
    let gone_through = |run: &mut HeadlessFrames| {
        run.frame(1.0 / 60.0, view::update);
        while folds::is_measuring(&run.world) {
            std::thread::sleep(std::time::Duration::from_millis(1));
            run.frame(1.0 / 60.0, view::update);
        }
        seconds(run, 0.1);
    };
    let count = |each: &[Secondary], kind: Secondary| each.iter().filter(|s| **s == kind).count();

    // Every frame's, from where its atoms are: the strand is gone where the amino acids beside it are.
    let before = is_shown(&run);
    let asked = does(&mut run, dir, "secondary all").is_ok();
    gone_through(&mut run);
    let found = shown(&run).found;
    let each = |k: usize| found.as_ref().and_then(|found| found.each[k].clone());
    let (first, last) = (each(0), each(5));
    let folded = found
        .as_ref()
        .is_some_and(|f| f.through == 6 && f.amino.len() == 46)
        && first.as_ref().is_some_and(|first| {
            count(first, Secondary::Helix) > 15 && count(first, Secondary::Sheet) >= 4
        })
        && first
            .as_ref()
            .zip(last.as_ref())
            .is_some_and(|(first, last)| {
                count(last, Secondary::Sheet) < count(first, Secondary::Sheet)
                    && count(last, Secondary::Helix) == count(first, Secondary::Helix)
            });
    let said = text(&run, shown(&run).said);
    let told = said.starts_with("of 46 amino acids, ") && said.ends_with(" in a strand on average");
    checks.push((
        "secondary has which amino acids are in a helix or a strand in every frame, from where they are in it",
        !before && asked && is_shown(&run) && folded && told,
    ));

    // A press on the square goes to the frame along it, and says what is there; the table has every frame.
    let (corner, size) = shown(&run).square;
    click(&mut run, corner + size * Vec2::new(0.9, 0.3));
    let went = view(&run).frame() == 5;
    point(&mut run, corner + size * Vec2::new(0.9, 0.3));
    run.frame(1.0 / 60.0, view::update);
    let named = text(&run, shown(&run).said).starts_with("frame 6 · ");
    let listed = does(&mut run, dir, "follow-secondary all into f.csv").is_ok();
    until_written(&mut run);
    let table = std::fs::read_to_string(dir.join("f.csv")).unwrap_or_default();
    let rows: Vec<&str> = table.lines().collect();
    let letters = |each: &[Secondary]| {
        let letter = |kind: &Secondary| match kind {
            Secondary::Helix => 'H',
            Secondary::Sheet => 'E',
            Secondary::Coil => '-',
        };
        each.iter().map(letter).collect::<String>()
    };
    let is_listed = rows.len() == 7
        && rows[0] == "frame,in a helix,in a strand,each amino acid"
        && first.as_ref().is_some_and(|first| {
            let (helix, strand) = (
                count(first, Secondary::Helix),
                count(first, Secondary::Sheet),
            );
            rows[1] == format!("1,{helix},{strand},{}", letters(first))
        })
        && last
            .as_ref()
            .is_some_and(|last| rows[6].ends_with(&letters(last)));
    checks.push((
        "a press on the square goes to its frame; follow-secondary has each frame's as letters",
        went && named && listed && is_listed,
    ));

    let other = does(&mut run, dir, "ramachandran on").is_ok();
    let gives_way = !is_shown(&run);
    let back = does(&mut run, dir, "secondary protein").is_ok();
    gone_through(&mut run);
    let again = is_shown(&run);
    let off = does(&mut run, dir, "secondary off").is_ok();
    seconds(&mut run, 0.05);
    let closed = !is_shown(&run);
    let dna = dir.join("folds-dna.pdb");
    write(&dna, include_str!("../../../core/tests/data/1bna.pdb"), 0);
    let opened = open(&mut run, &dna, false).is_ok();
    checks.push((
        "the helices and strands give way to another plot, and are closed; of one frame there are none",
        other && gives_way && back && again && off && closed && opened
            && does(&mut run, dir, "secondary all").is_err(),
    ));
}
