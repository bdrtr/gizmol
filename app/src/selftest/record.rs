//! What was done, saved as a script: whatever that was, the script does it again. Commands, keys and
//! clicks are drawn by lot, sessions are saved on the way, and the script that comes of it has to save
//! the same ones and show the same in the end.

use std::path::PathBuf;

use super::*;
use crate::command::Command;
use crate::history::State;
use crate::record;
use crate::script;

const CRAMBIN: &str = include_str!("../../../core/tests/data/1crn.pdb");

/// How many scripts are made, and of how many steps.
const SCRIPTS: u64 = 60;
const STEPS: u64 = 25;

/// What is said to a view by lot: files are in the folder of the test.
const LINES: &[&str] = &[
    "open crambin.pdb",
    "open dna.pdb crambin.pdb",
    "open crambin.pdb crambin.pdb",
    "open twice.pdb",
    "open several.pdb",
    "open broken.pdb broken.dcd",
    "open broken.pdb",
    "open crambin.pdb potential.dx",
    "open h2.cube",
    "open density.ccp4",
    "open broken.dcd",
    "add crambin.pdb",
    "add dna.pdb",
    "add glycan.pdb",
    "style sugar-symbols",
    "draw sugar as sugar symbols, chain",
    "draw sugar and 3 as licorice",
    "add density.ccp4",
    "add potential.dx",
    "close crambin",
    "close crambin-2",
    "close dna",
    "call crambin one",
    "call dna \"the other\"",
    "assembly none",
    "assembly 2",
    "neighbours within 5 of all",
    "neighbours within 8 of 20",
    "neighbours off",
    "assembly 1 of crambin",
    "assembly none of twice",
    "conformations all",
    "conformations first",
    "whole off",
    "whole on",
    "fit protein",
    "fit 1-20",
    "fit structure crambin and 1-20",
    "fit off",
    "smooth 5",
    "smooth off",
    "values grades.csv",
    "values grades.csv column depth from 9 to -1",
    "values others.csv",
    "values off",
    "colour values",
    "draw 10-20 as licorice, values",
    "frames all",
    "frames 2-9 by 3",
    "frames off",
    "superpose on",
    "superpose by 1-20",
    "superpose by structure dna and 3-9",
    "superpose by within 6 of 12",
    "superpose off",
    "box on",
    "box off",
    "frame 4",
    "frame 9",
    "pace 12",
    "style surface",
    "style licorice",
    "colour chain",
    "colour potential",
    "colour hydrophobicity",
    "colour q-score",
    "colour displacement",
    "draw 12-18 as surface, displacement",
    "draw 12-18 as surface, q-score",
    "colour structure",
    "colour teal",
    "draw 12-18 as cartoon, #d0c0a0",
    "draw 10-20 as licorice",
    "draw 10-20 as space filling, charge",
    "draw residues within 6 of 12 as ball and stick",
    "draw protein as surface, potential",
    "draw all as cartoon, rainbow",
    "draw structure dna as licorice",
    "hide 1-5",
    "hide within 9 of 30",
    "hide nothing",
    "around 16",
    "site 7",
    "around nothing",
    "label 16",
    "label-atoms 16",
    "contacts 12",
    "polar-contacts 12",
    "contacts-percent 12",
    "polar-contacts-percent 12",
    "contacts-percent",
    "pockets 12",
    "pockets protein",
    "pockets nothing",
    "base-pairs nucleic",
    "base-pairs nothing",
    "polyhedra all",
    "polyhedra nothing",
    "pockets",
    "label nothing",
    "part 1 off",
    "part 1 on",
    "part 2 off",
    "part 2 up",
    "part 1 down",
    "part 1 remove",
    "part 2 remove",
    "part 2 as cartoon, chain",
    "part 2 as hidden",
    "clear",
    "measure #1 to #30",
    "measure #1 to #30 to #50",
    "measure structure dna and #3 to structure dna and #9",
    "measurement 1 off",
    "measurement 1 remove",
    "level 1.5 as lines",
    "level of 1: ±2 as surface",
    "both-sides off",
    "near 12",
    "near within 4 of 12",
    "near structure dna and 5",
    "near nothing",
    "scale 3",
    "scale usual",
    "map 1 off",
    "map 2 on",
    "map 1 remove",
    "background white",
    "light soft",
    "light flat",
    "outlines on",
    "depth-cue on",
    "key on",
    "size 85x60mm",
    "size off",
    "camera turned 1 0.5 distance 60 centre 5 6 7",
    "turn 30 10",
    "zoom 1.5",
    "centre 12",
    "keep here",
    "keep there",
    "view here way 3",
    "view there stay 2",
    "view there up",
    "view here called \"over there\"",
    "view here remove",
    "view 1",
    "reset",
    "defaults",
    "select 5-9",
    "select within 5 of 20",
    "select nothing",
];

/// Numbers by lot, the same for the same seed.
struct Lot(u64);

impl Lot {
    /// One under `count`.
    fn draw(&mut self, count: usize) -> usize {
        // (Knuth's, as MMIX has it; its upper bits are the better ones)
        let next = self.0.wrapping_mul(6_364_136_223_846_793_005);
        self.0 = next.wrapping_add(1_442_695_040_888_963_407);
        ((self.0 >> 33) as usize) % count
    }
}

/// What of `a` is not as in `b`, if something is not.
fn apart(a: &State, b: &State) -> Option<&'static str> {
    let plain = |pose: &view::Pose| record::plain(pose.clone());
    let (p, q) = (&plain(&a.pose), &plain(&b.pose));
    let names = |state: &State| -> Vec<(String, String)> {
        let each = state.arranged.each.iter();
        each.map(|shown| (shown.called.clone(), shown.name.clone()))
            .collect()
    };
    let camera = |pose: &view::Pose| (pose.orbit, pose.centre);
    let stops = |state: &State| -> Vec<(String, f32, f32)> {
        let stops = state.stops.iter();
        stops
            .map(|stop| (stop.called.clone(), stop.way, stop.stay))
            .collect()
    };
    let looks_so = |(a, b): (&crate::tour::Stop, &crate::tour::Stop)| {
        let (a, b) = (plain(&a.pose), plain(&b.pose));
        a == b
    };
    let same = [
        ("the names", names(a) == names(b)),
        ("the structures", a.arranged == b.arranged),
        ("the scene", p.scene == q.scene),
        ("the maps", p.maps == q.maps),
        ("the background", p.background == q.background),
        ("the finish", p.finish == q.finish),
        ("the page", p.page == q.page),
        ("the box", p.boxed == q.boxed),
        ("the frame", p.frame == q.frame),
        ("the camera", camera(p) == camera(q)),
        ("the views", stops(a) == stops(b)),
        (
            "what the views show",
            a.stops.iter().zip(b.stops.iter()).all(looks_so),
        ),
    ];
    same.iter()
        .find(|(_, is_same)| !is_same)
        .map(|(what, _)| *what)
}

/// The view in a world of its own, without a window, and what is done to it.
struct Alone(World);

impl Alone {
    fn new() -> Alone {
        Alone(commands::world())
    }

    fn with<T>(&mut self, what: impl FnOnce(&mut View, &mut World) -> T) -> T {
        let mut view = self.0.remove_resource::<View>().expect("the view");
        let done = what(&mut view, &mut self.0);
        self.0.insert_resource(view);
        done
    }

    /// Does `command`, and all it goes on with.
    fn run(&mut self, command: &Command) -> Result<(), String> {
        self.with(|view, world| {
            let done = view.run(world, command).map(|_| ());
            while view.is_busy() {
                view.go_on();
            }
            view.take_step();
            done
        })
    }

    /// Does a step by lot: a line, a key or a click on an atom. Whether it begins anew, with nothing of
    /// what was done before for a script to do again.
    fn step(&mut self, lot: &mut Lot, dir: &Path) -> bool {
        match lot.draw(8) {
            0 => {
                let actions = Action::every();
                let action = actions[lot.draw(actions.len())];
                // (the files are compared by their names, each written once; and nothing is fetched)
                let writes = matches!(
                    action,
                    Action::Picture
                        | Action::CutOut
                        | Action::Film(_)
                        | Action::Save
                        | Action::FetchMaps
                        | Action::Trust
                );
                if !writes && !action.needs_a_window() {
                    self.run(&Command::Do(action)).ok();
                }
            }
            1 => self.with(|view, _| {
                let count = view.trajectory.elements.len();
                view.click((count > 0).then(|| lot.draw(count) as u32));
                view.take_step();
            }),
            _ => {
                let line = LINES[lot.draw(LINES.len())];
                let command = Command::read(line).expect(line).expect("a command");
                // (some lines are for what is not there)
                let is_new = command == Command::Defaults;
                self.run(&command.in_folder(dir)).ok();
                return is_new;
            }
        }
        false
    }

    fn state(&mut self) -> State {
        // (as a script has it: without what is of no atoms there are)
        self.with(|view, _| view.moment().state)
    }
}

/// What is wrong with the script that comes of what is done by lot from `seed`, if something is; and how
/// often a script had to say that it lacks something.
fn wrong(dir: &Path, seed: u64) -> (Option<String>, bool) {
    let mut lot = Lot(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15));
    let mut done = Alone::new();
    let first = Command::read("open crambin.pdb").expect("it reads");
    done.run(&first.expect("a command").in_folder(dir))
        .expect("crambin is there");
    let mut saved: Vec<(PathBuf, State)> = Vec::new();
    for k in 0..STEPS {
        if done.step(&mut lot, dir) {
            saved.clear();
        }
        if lot.draw(8) == 0 {
            let file = dir.join(format!("then {k}.gizmol"));
            if done.run(&Command::Save(file.clone())).is_ok() {
                saved.push((file, done.state()));
            }
        }
    }
    let file = dir.join("done.gzs");
    if let Err(why) = done.run(&Command::Save(file.clone())) {
        return (Some(why), false);
    }
    let text = std::fs::read_to_string(&file).unwrap_or_default();
    if text.contains("# Not in it") {
        return (None, true);
    }
    saved.iter().for_each(|(file, _)| {
        std::fs::remove_file(file).ok();
    });
    if text.matches("\nsave ").count() != saved.len() {
        return (
            Some(format!("seed {seed}: other files are saved\n{text}")),
            false,
        );
    }
    let mut again = commands::world();
    let run = Some(Command::Run(file));
    let mut wrong = script::without_a_window(&mut again, run, |_| ()).err();
    for (file, state) in &saved {
        let mut alone = Alone::new();
        let opened = alone.run(&Command::Open {
            names: vec![file.to_string_lossy().into()],
            beside: false,
        });
        let how = opened.map(|()| apart(state, &alone.state()));
        let what = match how {
            Ok(None) => continue,
            Ok(Some(what)) => what.to_string(),
            Err(why) => why,
        };
        wrong = wrong.or(Some(format!("{}: {what}", file.display())));
    }
    let (end, now) = (Alone(again).state(), done.state());
    let wrong = wrong.or_else(|| apart(&now, &end).map(|what| format!("in the end: {what}")));
    (
        wrong.map(|what| format!("seed {seed}: {what}\n{text}")),
        false,
    )
}

/// Whether a script and a session of each format there was still make the same, with one of everything in
/// them. Those files are as they were then, and stay so.
fn kept(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let formats = [(
        include_str!("../../formats/1/figure.gzs"),
        include_str!("../../formats/1/figure.gizmol"),
    )];
    let differs = |(script, session): (&str, &str)| {
        let (one, other) = (dir.join("kept.gzs"), dir.join("kept.gizmol"));
        write(&one, script, 0);
        write(&other, session, 0);
        let mut made = commands::world();
        let run = Some(Command::Run(one));
        script::without_a_window(&mut made, run, |_| ())?;
        let mut opened = Alone::new();
        opened.run(&Command::Open {
            names: vec![other.to_string_lossy().into()],
            beside: false,
        })?;
        let (made, opened) = (Alone(made).state(), opened.state());
        let count = (made.pose.scene.parts.len(), made.pose.maps.len());
        if (count, made.stops.len(), made.arranged.each.len()) != ((10, 2), 2, 3) {
            return Err(format!("the script makes something else: {count:?}"));
        }
        apart(&made, &opened).map_or(Ok(()), |what| Err(what.into()))
    };
    let wrong = formats.into_iter().find_map(|each| differs(each).err());
    if let Some(why) = &wrong {
        println!("[test] a script and a session kept are not the same: {why}");
    }
    checks.push((
        "scripts and sessions of every format there was make what they made",
        wrong.is_none(),
    ));
}

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let dir = dir.join("done again");
    std::fs::create_dir_all(&dir).expect("a folder of its own");
    write(&dir.join("crambin.pdb"), CRAMBIN, 0);
    let crambin = gizmol_core::formats::read(&dir.join("crambin.pdb")).expect("crambin");
    let atoms = &crambin.frames.first().positions;
    let copy = "REMARK 350   BIOMT3   1  0.000000  0.000000  1.000000        0.00000";
    let second = "
REMARK 350   BIOMT1   2 -1.000000  0.000000  0.000000       40.00000
REMARK 350   BIOMT2   2  0.000000 -1.000000  0.000000        0.00000
REMARK 350   BIOMT3   2  0.000000  0.000000  1.000000        0.00000";
    write(
        &dir.join("twice.pdb"),
        CRAMBIN.replacen(copy, &format!("{copy}{second}"), 1),
        0,
    );
    write(
        &dir.join("dna.pdb"),
        include_str!("../../../core/tests/data/1bna.pdb"),
        0,
    );
    write(
        &dir.join("glycan.pdb"),
        include_str!("../../../core/tests/data/3d11_glycan.pdb"),
        0,
    );
    write(
        &dir.join("several.pdb"),
        include_str!("../../../core/tests/data/1ejg_19-27.pdb"),
        0,
    );
    let rows = (1..40).map(|k| format!("{k},{},{}\n", 7 - k, k % 7));
    let grades = format!("number,depth,grade\n{}", rows.collect::<String>());
    write(&dir.join("grades.csv"), grades, 0);
    let others = "structure,number,grade\ndna,5,1\ntwice,6,2\n";
    write(&dir.join("others.csv"), others, 0);
    write(&dir.join("broken.pdb"), simulation::broken(CRAMBIN), 0);
    write(&dir.join("broken.dcd"), simulation::dcd(atoms, 1, 12), 0);
    write(&dir.join("density.ccp4"), maps::density(atoms), 0);
    write(
        &dir.join("potential.dx"),
        maps::potential([9.0, 9.0, 7.0]),
        0,
    );
    write(&dir.join("h2.cube"), maps::orbitals(), 0);
    kept(&dir, checks);
    let (mut wrongs, mut lacking) = (Vec::new(), 0);
    // More of them, where that is asked for: a new command is worth ten thousand.
    let asked = std::env::var("GIZMOL_SCRIPTS");
    let count = asked.map_or(SCRIPTS, |n| n.parse().expect("GIZMOL_SCRIPTS is a number"));
    for seed in 0..count {
        let (wrong, lacks) = wrong(&dir, seed);
        wrongs.extend(wrong);
        lacking += u64::from(lacks);
    }
    if let Some(first) = wrongs.first() {
        println!(
            "[test] {} of {count} scripts are wrong. {first}",
            wrongs.len()
        );
    }
    checks.push((
        "what was done by lot is done again by the script saved of it",
        wrongs.is_empty() && lacking < count / 10,
    ));
}
