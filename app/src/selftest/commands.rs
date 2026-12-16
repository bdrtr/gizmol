//! Commands: a script without a window, what comes of a wrong one, the answers to another program, and
//! a script in a window, which goes on while that is drawn.

use super::*;
use crate::command::Command;
use crate::script::{self, Said};

const CRAMBIN: &str = include_str!("../../../core/tests/data/1crn.pdb");

/// A world with no window that shows benzene, as `gizmol --run` has it.
pub fn world() -> World {
    let mut world = World::new();
    let nothing = gizmo::renderer::text::FontId::UNRESOLVED;
    let built_in = Source::Memory("benzene".into(), Box::new(samples::benzene()));
    view::setup(&mut world, nothing, [built_in]).expect("benzene is shown");
    world
}

/// `path` as a command has it.
fn named(path: &Path) -> String {
    let command = Command::Run(path.into()).to_string();
    command.trim_start_matches("run ").into()
}

/// What comes of the script `text`, put in a file of `dir`: what it says, how it ends, and the world
/// then.
fn run_script(dir: &Path, text: &str) -> (Vec<Said>, Result<(), String>, World) {
    let file = dir.join("a script.gzs");
    std::fs::write(&file, text).expect("the script is written");
    let mut world = world();
    let mut said = Vec::new();
    let done = script::without_a_window(&mut world, Some(Command::Run(file)), |what| {
        if what != Said::Nothing {
            said.push(what);
        }
    });
    (said, done, world)
}

fn note(text: String) -> Said {
    Said::Note(text)
}

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let crambin = dir.join("scripted crambin.pdb");
    write(&crambin, CRAMBIN, 0);
    let moving = dir.join("scripted.xyz");
    let stretch = samples::water_stretch(24);
    write(&moving, xyz::write(&stretch), 0);
    without_a_window(dir, &crambin, &moving, checks);
    for_another_program(&crambin, checks);
    in_a_window(dir, &moving, checks);
}

fn without_a_window(
    dir: &Path,
    crambin: &Path,
    moving: &Path,
    checks: &mut Vec<(&'static str, bool)>,
) {
    let session = dir.join("scripted.gizmol");
    let table = dir.join("scripted distances.csv");
    let lines = format!(
        "# a figure\n\
         open {}\n\
         style surface\n\
         colour chain\n\
         draw 1-10 as licorice, rainbow\n\
         hide 40-46\n\
         label 5\n\
         measure #1 to #100\n\
         light soft\n\
         outlines on\n\
         outlines on\n\
         turn 90 -10\n\
         zoom 2\n\
         keep \"the front\"\n\
         part 3 off\n\
         save {}\n",
        named(crambin),
        named(&session)
    );
    let (said, done, world) = run_script(dir, &lines);
    let shown = world.get_resource::<View>().expect("the view");
    let pose = shown.pose();
    let parts = pose
        .scene
        .parts
        .iter()
        .map(|part| format!("{} as {}", part.of.text(), part.role.text()));
    let parts: Vec<String> = parts.collect();
    let is_drawn = parts
        == [
            "all as surface, chain",
            "1-10 as licorice, rainbow",
            "40-46 as hidden",
            "5 as residue names",
        ]
        && !pose.scene.parts[2].on
        && pose.scene.measures.len() == 1
        && pose.finish.outlined
        && shown.stops().len() == 1;
    let framed = shown.stops()[0].pose.orbit == pose.orbit;
    checks.push((
        "a script does what its lines say, and what is measured is its answer",
        done.is_ok()
            && is_drawn
            && framed
            && matches!(&said[..], [Said::Answer(value), Said::Note(_), Said::Note(saved)]
                if value.ends_with(" Å") && saved.starts_with("saved: ")),
    ));

    let (_, done, world) = run_script(dir, &format!("open {}", named(&session)));
    let again = world.get_resource::<View>().expect("the view").pose();
    checks.push((
        "what a script saved opens as it was",
        done.is_ok() && again.scene == pose.scene && again.finish == pose.finish,
    ));

    let lines = format!(
        "open {}\nfollow #1 to #2 into {}\nframe last\natoms #1",
        named(moving),
        named(&table)
    );
    let (said, done, _) = run_script(dir, &lines);
    let written = std::fs::read_to_string(&table).unwrap_or_default();
    let stretch = samples::water_stretch(24);
    let far = format!("24,{:.4}", distance(&stretch, 23, 0, 1));
    let x = stretch.frames.at(23).positions[0][0];
    checks.push((
        "a distance in every frame goes into a table, and the atoms of a frame are told",
        done.is_ok()
            && written.lines().count() == 25
            && written.starts_with("frame,distance (Å)\n1,")
            && written.lines().last() == Some(&*far)
            && said.first() == Some(&note(format!("table: {}", table.display())))
            && matches!(said.last(), Some(Said::Answer(atoms))
                if atoms.lines().count() == 2 && atoms.contains(&format!(",{x},"))),
    ));

    let lines = format!(
        "open {}\narea all\narea 1-9\narea 1-9 beside all\nareas 1-9 beside all\nopen {}\nfollow-area all",
        named(crambin),
        named(moving)
    );
    let (said, done, _) = run_script(dir, &lines);
    let answers = said.iter().filter_map(|said| match said {
        Said::Answer(answer) => Some(answer.as_str()),
        _ => None,
    });
    let answers: Vec<&str> = answers.collect();
    let of = |answer: &str| {
        answer
            .strip_suffix(" Å²")
            .and_then(|n| n.parse::<f64>().ok())
    };
    let whole = matches!(&answers[..], [whole, alone, beside, each, frames]
        if of(whole) > of(alone)
            && of(alone) > of(beside)
            && of(beside) > Some(0.0)
            && each.lines().count() == 10
            && frames.lines().count() == 25);
    checks.push((
        "the area water can touch is said, of a part alone and beside the rest, and in every frame",
        done.is_ok() && whole,
    ));

    writes_atoms(dir, crambin, moving, checks);
    writes_models(dir, crambin, checks);

    let lines = format!("open {}\n\nhide 99\nstyle licorice", named(crambin));
    let (_, done, world) = run_script(dir, &lines);
    let shown = world.get_resource::<View>().expect("the view");
    let style = shown.pose().scene.look().0;
    let itself = dir.join("a script.gzs");
    let (_, ends, _) = run_script(dir, &format!("run {}", named(&itself)));
    checks.push((
        "the first line that cannot be done ends a script, and is named",
        done.is_err_and(|why| why.contains("a script.gzs:3: 99: there is none of it here"))
            && style != Style::Licorice
            && ends.is_err_and(|why| why.contains("run one another")),
    ));
}

fn writes_atoms(dir: &Path, crambin: &Path, moving: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let [part, frame, again] = ["a part.cif", "a frame.pdb", "written.gzs"].map(|f| dir.join(f));
    let lines = format!(
        "open {}\nwrite 1-10 into {}\nopen {}\nframe 12\nwrite all into {}\nsave {}",
        named(crambin),
        named(&part),
        named(moving),
        named(&frame),
        named(&again)
    );
    let (said, done, _) = run_script(dir, &lines);
    let atoms = |path: &Path| gizmol_core::read(path).ok();
    let part_is_it = atoms(&part).is_some_and(|t| {
        let count = t.elements.len();
        let told = format!("written: {}, {count} atoms", part.display());
        t.labels.last().is_some_and(|l| l.number.as_str() == "10") && said.contains(&note(told))
    });
    let stretch = samples::water_stretch(24);
    let of_frame = stretch.frames.at(11).positions[1];
    let frame_is_it = atoms(&frame).is_some_and(|t| {
        let is = t.frames.at(0).positions[1];
        t.frames.count() == 1 && (0..3).all(|k| (is[k] - of_frame[k]).abs() < 1e-3)
    });
    let script = std::fs::read_to_string(&again).unwrap_or_default();
    let (_, over, _) = run_script(
        dir,
        &format!("open {0}\nwrite 1-10 into {0}", named(crambin)),
    );
    checks.push((
        "some atoms, and a frame of a run, are written for other programs, and not over what is shown",
        done.is_ok()
            && part_is_it
            && frame_is_it
            && script.contains("write 1-10 into \"a part.cif\"")
            && over.is_err_and(|why| why.contains("is not written over"))
            && atoms(crambin).is_some_and(|t| t.elements.len() == 327),
    ));
}

fn writes_models(dir: &Path, crambin: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let [model, shapes, again] =
        ["drawn.glb", "for a printer.stl", "made.gzs"].map(|f| dir.join(f));
    let lines = format!(
        "open {}\nstyle cartoon\ndraw residue 10-12 as space filling\n\
         draw residue 40 as see-through surface\nexport {}\nexport {}\nsave {}",
        named(crambin),
        named(&model),
        named(&shapes),
        named(&again)
    );
    let (said, done, _) = run_script(dir, &lines);
    // The first chunk of the one is JSON, after 20 bytes; the other says after 80 how many it has.
    let model = std::fs::read(&model).unwrap_or_default();
    let number = |bytes: &[u8], at: usize| {
        let four = bytes.get(at..at + 4)?.try_into().ok()?;
        Some(u32::from_le_bytes(four) as usize)
    };
    let json = number(&model, 12).and_then(|size| model.get(20..20 + size));
    let json: Option<serde_json::Value> = json.and_then(|json| serde_json::from_slice(json).ok());
    let names: Option<Vec<String>> = json.and_then(|json| {
        let names = json["nodes"].as_array()?.iter();
        Some(
            names
                .filter_map(|n| Some(n["name"].as_str()?.to_string()))
                .collect(),
        )
    });
    let bytes = std::fs::read(&shapes).unwrap_or_default();
    let count = number(&bytes, 80).unwrap_or_default();
    let script = std::fs::read_to_string(&again).unwrap_or_default();
    let (_, nothing, _) = run_script(
        dir,
        &format!("open {}\nhide all\nexport none.glb", named(crambin)),
    );
    checks.push((
        "what is drawn is written as a 3D model, each part by its name, and nothing is not",
        done.is_ok()
            && said
                .iter()
                .any(|said| matches!(said, Said::Note(note) if note.contains("drawn.glb, ")))
            && names.is_some_and(|names| {
                let expected = [
                    "residue 10-12, atoms",
                    "the rest, ribbons",
                    "residue 40, ribbons",
                    "residue 40, surface",
                ];
                names == expected
            })
            && count > 10_000
            && bytes.len() == 84 + 50 * count
            && ["export drawn.glb\n", "export \"for a printer.stl\"\n"]
                .iter()
                .all(|line| script.contains(line))
            && nothing.is_err_and(|why| why.contains("nothing is drawn"))
            && !dir.join("none.glb").exists(),
    ));
}

fn for_another_program(crambin: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let asks = format!(
        "open {}\nmeasure #1 to #2\nflurb\n\nkeep \"a \\\"b\\\"\"\nlist\n",
        named(crambin)
    );
    let mut answers = Vec::new();
    let done = script::answered(&mut world(), asks.as_bytes(), &mut answers);
    let answers = String::from_utf8(answers).unwrap_or_default();
    let answers: Vec<serde_json::Value> = answers
        .lines()
        .filter_map(|line| serde_json::from_str(line).ok())
        .collect();
    let has = |k: usize, name: &str, text: &str| {
        let said = answers.get(k).and_then(|a| a[name].as_str());
        said.is_some_and(|said| said.contains(text))
    };
    checks.push((
        "another program has one answer to each line, and goes on after a wrong one",
        done.is_ok()
            && answers.len() == 7
            && has(0, "gizmol", env!("CARGO_PKG_VERSION"))
            && answers[1] == serde_json::json!({})
            && has(2, "answer", " Å")
            && has(3, "error", "no command flurb")
            && answers[4] == serde_json::json!({})
            && has(5, "note", "a \"b\" is kept")
            && has(6, "answer", "structure scripted crambin: "),
    ));
}

fn in_a_window(dir: &Path, moving: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let mut world = world();
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world);
    seconds(&mut run, 0.1);
    let table = dir.join("in a window.csv");
    let lines = [
        format!("open {}", named(moving)),
        "style licorice".into(),
        format!("follow #1 to #2 into {}", named(&table)),
        "keep".into(),
        "frame 24".into(),
        "turn 180".into(),
        "view 1".into(),
        "background white".into(),
    ];
    with(&mut run, |view| {
        lines.iter().for_each(|line| view.script.add(line))
    });
    // The way to the view kept takes its time here, and what is after it waits.
    let mut waited = false;
    for _ in 0..600 {
        if view(&run).script.is_done() {
            break;
        }
        waited |= view(&run).is_busy() && view(&run).background != Background::White;
        std::thread::sleep(std::time::Duration::from_millis(1));
        run.frame(1.0 / 60.0, view::update);
    }
    let there = {
        let view = view(&run);
        let kept = &view.stops()[0].pose;
        view.script.is_done()
            && view.frame() == 0
            && view.background == Background::White
            && (view.eye.orbit.yaw - kept.orbit.yaw).abs() < 1e-3
            && view.pose().scene.look().0 == Style::Licorice
    };
    let undone = with(&mut run, |view| {
        view.act(Action::Undo);
        view.background
    });
    checks.push((
        "in a window a script goes on as that is drawn, and its last step is undone by itself",
        waited && there && table.exists() && undone != Background::White,
    ));

    with(&mut run, |view| {
        ["style blob", "style cartoon"]
            .iter()
            .for_each(|line| view.script.add(*line));
    });
    run.frame(1.0 / 60.0, view::update);
    checks.push((
        "a wrong line is told in the window, and those after it are not done",
        hud(&run).contains("style is one of")
            && view(&run).script.is_done()
            && view(&run).pose().scene.look().0 == Style::Licorice,
    ));
}
