//! Sessions: what is shown, as a text file that opens as it was saved. It is TOML, to be read and
//! changed by hand or by a script, and holds no atoms: a structure is named by its file or, if it
//! came from an archive, by its entry there, and everything drawn of it by its selection.
//!
//! The file's first line says which version of this format it is in ([`VERSION`]). A key added, or
//! one that means something else, is a new version, which an older gizmol then refuses by name
//! instead of drawing half of it; a newer one reads those before it (`app/formats`).

use std::fmt::Write;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use gizmol_core::conformations::Conformations;
use gizmol_core::contour::{Contour, Shape};
use gizmol_core::crystal::Around;
use gizmol_core::ensemble::Ensemble;
use gizmol_core::notes::Measured;
use gizmol_core::paper::Paper;
use gizmol_core::scene::{Part, Role, Scene};
use gizmol_core::select::Selection;
use gizmol_core::superpose::By;
use gizmol_core::values::Given;
use serde::Deserialize;

use crate::background::Background;
use crate::fetch::{self, Entry};
use crate::finish::{Finish, Light};
use crate::history::State;
use crate::maps::{Shown, Which};
use crate::models::{self, Arranged, Files, Onto, Origin};
use crate::orbit::Orbit;
use crate::page::Page;
use crate::selected::Chosen;
use crate::tour::{self, Stop};
use crate::view::Pose;

mod reading;
mod writing;

/// The format's version, written in every file. Those before it are read too, as `formats/` has them.
const VERSION: i64 = 1;

/// What a session's file is called, after the dot.
pub const EXTENSION: &str = "gizmol";

/// What was shown.
#[derive(Clone)]
pub struct Session {
    /// All but the atoms picked, which are numbers there.
    pub state: State,
    /// The atoms picked, each a selection of one.
    pub picked: Vec<Selection>,
}

/// Whether `path` is a session's, by its name.
pub fn is_one(path: &Path) -> bool {
    path.extension()
        .is_some_and(|e| e.eq_ignore_ascii_case(EXTENSION))
}

/// The session among `paths`, if there is one. It is all there is to show, so it is opened alone.
pub fn among(paths: &[PathBuf]) -> Result<Option<&Path>, String> {
    let session = paths.iter().find(|path| is_one(path));
    match session {
        Some(path) if paths.len() > 1 => Err(format!(
            "{}: a session is opened by itself, not with other files",
            path.display()
        )),
        session => Ok(session.map(PathBuf::as_path)),
    }
}

/// The file to save a session in where `path` was chosen: named as one.
pub fn named(path: PathBuf) -> Result<PathBuf, String> {
    named_as(path, EXTENSION)
}

/// `path` with this `extension`, if it does not have it. A file of that name that whoever chose was not
/// asked about is not written over.
pub fn named_as(path: PathBuf, extension: &str) -> Result<PathBuf, String> {
    let has_it = |e: &std::ffi::OsStr| e.eq_ignore_ascii_case(extension);
    if path.extension().is_some_and(has_it) {
        return Ok(path);
    }
    let mut name = path.into_os_string();
    name.push(format!(".{extension}"));
    let path = PathBuf::from(name);
    match crate::host::is_there(&path) {
        true => Err(format!(
            "{} is there already: choose it by its whole name",
            path.display()
        )),
        false => Ok(path),
    }
}

impl Session {
    /// Reads the session at `path`.
    pub fn open(path: &Path) -> Result<Session, String> {
        let said = |e: String| format!("{}: {e}", path.display());
        let text = gizmol_core::files::read_to_string(path).map_err(|e| said(e.to_string()))?;
        Session::read(&text, &folder_of(path)?).map_err(said)
    }

    /// Writes it to `path`, whole or not at all.
    pub fn save(&self, path: &Path) -> Result<(), String> {
        let text = self.text(&folder_of(path)?)?;
        crate::host::write(path, text.as_bytes())
    }

    /// The entries of it that have to be fetched before it can be shown.
    pub fn missing(&self) -> Vec<Entry> {
        let files = self.state.arranged.each.iter();
        let files = files.filter_map(|shown| match &shown.from {
            Origin::File(files) if !crate::host::is_there(&fetch::found(&files.structure)) => {
                fetch::entry_at(&files.structure)
            }
            _ => None,
        });
        let kept = self.state.stops.iter().flat_map(|stop| &stop.pose.maps);
        let maps = self.state.pose.maps.iter().chain(kept);
        let maps = maps.filter(|map| !crate::host::is_there(&map.which.file));
        let mut entries: Vec<Entry> = files.collect();
        for map in maps.filter_map(|map| fetch::entry_at(&map.which.file)) {
            if !entries.contains(&map) {
                entries.push(map);
            }
        }
        entries
    }
}

/// The files `shown` is from.
fn files(shown: &models::Shown) -> Result<&Files, String> {
    match &shown.from {
        Origin::File(files) => Ok(files),
        Origin::Memory(_) => Err(format!(
            "{} is in no file, and a session only names files: open one first",
            shown.name
        )),
    }
}

/// A file as it is seen from `folder`: one there, or in a folder in it, from there, with `/` between
/// its folders; another by its whole path.
pub fn seen_from(path: &Path, folder: &Path) -> Result<String, String> {
    let whole = crate::host::absolute(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let odd = || format!("{}: its name is not text", path.display());
    let file = match whole.strip_prefix(folder) {
        Ok(within) => {
            let steps = within.iter().map(|step| step.to_str());
            let steps: Option<Vec<&str>> = steps.collect();
            steps.ok_or_else(odd)?.join("/")
        }
        Err(_) => whole.to_str().ok_or_else(odd)?.into(),
    };
    Ok(file)
}

/// The file a session in `folder` calls `file`: there, or, if it is not where it was, beside the
/// session, where someone who was sent both has it.
fn find(file: &str, folder: &Path) -> PathBuf {
    let path = folder.join(file);
    // Of a path as any system writes it.
    let name = file.rsplit(['/', '\\']).next().unwrap_or(file);
    let beside = folder.join(name);
    if !crate::host::is_there(&path) && crate::host::is_there(&beside) {
        beside
    } else {
        path
    }
}

/// The folder the file at `path` is in, its whole path.
pub fn folder_of(path: &Path) -> Result<PathBuf, String> {
    let whole = crate::host::absolute(path).map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(whole.parent().unwrap_or(&whole).to_path_buf())
}

#[cfg(test)]
mod tests {
    use super::*;
    use gizmol_core::colour::Colouring;
    use gizmol_core::notes::Naming;
    use gizmol_core::style::Style;

    fn parsed(text: &str) -> Selection {
        Selection::parse(text).expect(text)
    }

    /// Two structures, one fetched and one in `folder`, and one of everything that is drawn.
    fn session(folder: &Path) -> Session {
        let shown = |called: &str, path: PathBuf, assembly| models::Shown {
            name: crate::models::file_name(&path),
            called: called.into(),
            from: Origin::File(path.into()),
            assembly,
            whole: assembly.is_some(),
            onto: None,
            beside: 0,
        };
        let fetched = fetch::path_of(&Entry::parse("4hhb").expect("an entry"));
        let drawn = |style, colouring| Role::Drawn(style, colouring);
        let part = |of: &str, role, frame| Part::new(parsed(of), role, frame);
        Session {
            state: State {
                arranged: Arranged {
                    each: vec![
                        shown("4hhb", fetched, Some(0)),
                        shown("run \"2\"", folder.join("md").join("run.pdb"), None),
                    ],
                    superposed: Some(By::Selected(parsed("chain A and 40-60"))),
                    around: Some(Around::read("within 4.5 of ligand").expect("it is one")),
                    ensemble: Some(Ensemble::read("1-1000 by 50").expect("it is one")),
                    values: Some(Given {
                        file: folder.join("md").join("my scores.csv"),
                        column: Some("the \"grade\"".into()),
                        ends: Some([9.0, -1e-7]),
                    }),
                },
                pose: Pose {
                    scene: Scene {
                        parts: vec![
                            part("all", drawn(Style::Cartoon, Colouring::Standard), 0),
                            Part {
                                on: false,
                                ..part("ligand", drawn(Style::SeeThrough, Colouring::BFactor), 0)
                            },
                            part("water and within 5 of ligand", Role::Hidden, 11),
                            part("residues within 5 of ligand", Role::Site, 0),
                            part("chain \"A B\"", Role::Named(Naming::Residues), 0),
                            part("#3", Role::Named(Naming::Atoms), 0),
                        ],
                        measures: vec![
                            Measured {
                                between: vec![parsed("#1"), parsed("87 and atom NE2")],
                                on: true,
                            },
                            Measured {
                                between: vec![parsed("#1"), parsed("#2"), parsed("#3")],
                                on: false,
                            },
                        ],
                    },
                    background: Background::White,
                    finish: Finish {
                        light: Light::Soft,
                        outlined: true,
                        faded: true,
                    },
                    page: Page {
                        paper: Some(Paper::read("3.5x2.25in 600dpi").expect("a size")),
                        keyed: true,
                    },
                    boxed: true,
                    maps: vec![
                        Shown {
                            which: Which {
                                file: folder.join("md").join("diff.ccp4"),
                                number: 0,
                            },
                            contour: Contour {
                                level: 3.15,
                                both: true,
                                shape: Shape::Lines,
                                near: Some((parsed("ligand"), 2)),
                                scale: None,
                                on: true,
                            },
                        },
                        Shown {
                            which: Which {
                                file: folder.join("homo.cube"),
                                number: 4,
                            },
                            contour: Contour {
                                level: 0.1 + 0.2,
                                both: false,
                                shape: Shape::SeeThrough,
                                near: None,
                                scale: Some(0.1),
                                on: false,
                            },
                        },
                    ],
                    frame: 6,
                    orbit: Orbit {
                        yaw: 0.1 + 0.2,
                        pitch: -1.0 / 3.0,
                        distance: 1.0e-7,
                    },
                    centre: [1.0, -2.0 / 3.0, 1.0e21],
                },
                chosen: Chosen {
                    said: Some((parsed("ligand"), 3)),
                    ..Chosen::default()
                },
                stops: Arc::default(),
                document: 0,
            },
            picked: vec![parsed("#7"), parsed("chain A and 4 and atom N")],
        }
    }

    fn folder(name: &str) -> PathBuf {
        let folder = std::env::temp_dir().join(format!("gizmol-{name}-{}", std::process::id()));
        std::fs::create_dir_all(&folder).expect("a folder");
        folder
    }

    /// With a run laid over a frame, and views kept.
    fn whole_session(folder: &Path) -> Session {
        let mut session = session(folder);
        if let Origin::File(files) = &mut session.state.arranged.each[1].from {
            files.run = ["md/run.xtc", "run.part0002.xtc"]
                .map(|f| folder.join(f))
                .to_vec();
        }
        let onto = |frame, by: &str| {
            let by = parsed(by);
            Some(Onto { frame, by })
        };
        session.state.arranged.each[0].onto = onto(0, "all");
        if let Origin::File(files) = &mut session.state.arranged.each[0].from {
            files.conformations = Conformations::All;
        }
        session.state.arranged.each[1].onto = onto(4, "chain A and 1-30");
        session.state.arranged.each[1].beside = 3;
        // Views kept: as it is shown but from elsewhere, and with everything else.
        let mut near = session.state.pose.clone();
        near.page.paper = None;
        near.orbit.distance = 12.5;
        let other = Pose {
            orbit: near.orbit,
            ..Pose::default()
        };
        let mut drawn = near.clone();
        drawn.scene.parts.truncate(2);
        drawn.maps.remove(0);
        let views = [near, other, drawn].into_iter().enumerate();
        let views = views.map(|(k, pose)| Stop {
            called: format!("the \"{k}\""),
            pose,
            way: k as f32 / 2.0,
            stay: 0.1 + k as f32,
        });
        session.state.stops = Arc::new(views.collect());
        session
    }

    #[test]
    fn a_session_of_format_1_says_what_it_did() {
        // As gizmol wrote it when that was the format. It is never written anew: what a later format
        // has besides is as usual here.
        let folder = std::env::temp_dir().join("gizmol-nowhere");
        let kept = include_str!("../formats/1/session.gizmol");
        let read = Session::read(kept, &folder).expect("it is read");
        let was = whole_session(&folder);
        assert_eq!(read.state.pose, was.state.pose);
        assert_eq!(read.state.stops, was.state.stops);
        assert_eq!(read.state.chosen.said, was.state.chosen.said);
        assert_eq!(read.picked, was.picked);
        assert_eq!(
            read.state.arranged.superposed,
            was.state.arranged.superposed
        );
        assert_eq!(read.state.arranged.around, was.state.arranged.around);
        assert_eq!(read.state.arranged.ensemble, was.state.arranged.ensemble);
        assert_eq!(read.state.arranged.values, was.state.arranged.values);
        let each = read.state.arranged.each.iter();
        for (read, was) in each.zip(&was.state.arranged.each) {
            let mut read = read.clone();
            read.name.clone_from(&was.name);
            assert!(read == *was, "{}", was.called);
        }
    }

    #[test]
    fn structures_are_superposed_by_their_chains_in_sessions_before_there_was_another_way() {
        let kept = include_str!("../formats/1/session.gizmol");
        let by = "superpose = \"chain A and 40-60\" # by these";
        assert!(kept.contains(by));
        let read = |said: &str| {
            let read = Session::read(&kept.replace(by, said), &std::env::temp_dir());
            read.expect(said).state.arranged.superposed
        };
        assert_eq!(read("superpose = true"), Some(By::Chains));
        assert_eq!(read("superpose = false"), None);
    }

    #[test]
    fn a_map_of_an_archive_s_is_named_by_its_identifier_and_fetched_where_it_is_not_kept() {
        let folder = folder("archived");
        let mut session = whole_session(&folder);
        // (one that there is none of, so that it is not kept here either)
        let map = Entry::parse("EMD-999999").expect("an identifier");
        let pose = &mut session.state.pose;
        pose.maps[0].which.file = fetch::path_of(&map);
        let path = folder.join("figure.gizmol");
        session.save(&path).expect("it is written");
        let text = std::fs::read_to_string(&path).expect("it is there");
        assert!(text.contains("[[map]]\nentry = \"EMD-999999\"\n"), "{text}");
        let read = Session::open(&path).expect("it is read");
        assert_eq!(read.state.pose.maps, session.state.pose.maps);
        assert_eq!(read.missing().last(), Some(&map));
        std::fs::remove_dir_all(&folder).ok();
    }

    #[test]
    fn what_is_written_is_read_the_same() {
        let folder = folder("session");
        let mut session = whole_session(&folder);
        let path = folder.join("figure.gizmol");
        session.save(&path).expect("it is written");
        let read = Session::open(&path).expect("it is read");
        assert_eq!(read.state.stops, session.state.stops);
        assert_eq!(read.state.arranged.each[1].name, "run.pdb + 2 files");
        session.state.arranged.each[1].name = "run.pdb + 2 files".into();
        assert_eq!(read.state.pose, session.state.pose);
        assert!(read.state.arranged == session.state.arranged);
        assert_eq!(read.state.chosen.said, session.state.chosen.said);
        assert_eq!(read.picked, session.picked);
        let alone = std::fs::read_dir(&folder).expect("the folder").count();
        assert_eq!(alone, 1, "nothing is left beside it");
        let text = std::fs::read_to_string(&path).expect("it is there");
        for line in [
            "entry = \"4HHB\"",
            "conformations = \"all\"",
            "file = \"md/run.pdb\"",
            "run = [\"md/run.xtc\", \"run.part0002.xtc\"]",
            "as = \"see-through surface, B factor\"",
            "as = \"atom names\"",
            "fit = 1",
            "fit_by = \"chain A and 1-30\"",
            "smooth = 7",
            "frame = 12",
            "called = \"the \\\"0\\\"\"",
            "outlines = false",
            "map = []",
        ] {
            assert!(text.lines().any(|l| l == line), "{line}:\n{text}");
        }
        std::fs::remove_dir_all(&folder).ok();
    }

    #[test]
    fn a_file_moved_with_its_session_is_found() {
        let (was, is) = (folder("was"), folder("is"));
        let mut session = session(&was);
        session.state.arranged.each.remove(0);
        let path = is.join("figure.gizmol");
        let file = |path: &Path| {
            let read = Session::open(path).expect("it is read");
            match &read.state.arranged.each[0].from {
                Origin::File(files) => files.structure.clone(),
                Origin::Memory(_) => panic!("it is of a file"),
            }
        };
        // In another folder: by its whole path, and by its name once that is nowhere.
        session.save(&path).expect("it is written");
        assert_eq!(file(&path), was.join("md").join("run.pdb"));
        std::fs::write(is.join("run.pdb"), "").expect("it is written");
        assert_eq!(file(&path), is.join("run.pdb"));
        for folder in [was, is] {
            std::fs::remove_dir_all(folder).ok();
        }
        assert_eq!(
            find("C:\\data\\no.pdb", Path::new("/nowhere")),
            Path::new("/nowhere").join("C:\\data\\no.pdb")
        );
    }

    #[test]
    fn what_is_wrong_with_a_session_is_said() {
        let folder = std::env::temp_dir();
        let session = session(&folder);
        let text = session.text(&folder).expect("it is written")
            + "\n[[kept]]\ncalled = \"all\"\nway = 2.0\n[kept.view]\n\
               turned = [0.0, 0.0]\ndistance = 9.0\ncentre = [0.0, 0.0, 0.0]\n";
        let read = |text: &str| Session::read(text, &folder).map(|_| ());
        assert_eq!(read(&text), Ok(()));
        for (from, to, says) in [
            ("gizmol = 1", "gizmol = 2", "format 2"),
            ("gizmol = 1", "", "not a session"),
            ("gizmol = 1", "gizmol = ", "line 2"),
            ("frame = 7", "frame = 0", "counted from 1"),
            ("frame = 7", "fram = 7", "line 5: unknown field `fram`"),
            ("\"white\"", "\"pink\"", "no background pink"),
            ("as = \"hidden\"", "as = \"gone\"", "no style `gone`"),
            (
                "called = \"4hhb\"",
                "called = \"4hhb\"\nconformations = \"B\"",
                "`conformations` is \"first\" or \"all\"",
            ),
            (
                "called = \"4hhb\"",
                "called = \"4hhb\"\nconformations = \"all\"\nrun = [\"a.xtc\"]",
                "a run is of one conformation",
            ),
            ("of = \"ligand\"", "of = \"chain\"", "chain: "),
            ("entry = \"4HHB\"", "entry = \"haemoglobin\"", "no entry"),
            ("entry = \"4HHB\"", "", "its `file`, or its `entry`"),
            ("\"#1\", \"87 and atom NE2\"", "\"#1\"", "not 1"),
            ("way = 2.0", "way = -2.0", "all: -2 is no number of seconds"),
            ("way = 2.0", "light = \"pink\"", "all: no light"),
            ("way = 2.0", "wey = 2.0", "unknown field `wey`"),
            // A view that places no camera: before, it was taken in and nothing was drawn.
            (
                "turned = [",
                "turned = [nan, 0.0] # ",
                "[view]: turned NaN 0.0: give two numbers",
            ),
            (
                "distance = 9.0",
                "distance = 0.0",
                "all: distance 0.0: give a number over 0",
            ),
            (
                "centre = [0.0, 0.0, 0.0]",
                "centre = [inf, 0.0, 0.0]",
                "all: centre inf 0.0 0.0",
            ),
        ] {
            assert!(text.contains(from), "{from}");
            let error = read(&text.replacen(from, to, 1)).expect_err(to);
            assert!(error.contains(says), "{to}: {error}");
        }
    }

    #[test]
    fn a_session_is_saved_under_a_name_of_its_own() {
        let folder = folder("named");
        assert_eq!(named("a.GIZMOL".into()), Ok("a.GIZMOL".into()));
        let pocket = folder.join("pocket.v2");
        let whole = folder.join("pocket.v2.gizmol");
        assert_eq!(named(pocket.clone()), Ok(whole.clone()));
        std::fs::write(&whole, "").expect("it is written");
        assert!(named(pocket).is_err());
        assert_eq!(named(whole.clone()), Ok(whole));
        std::fs::remove_dir_all(&folder).ok();
    }

    #[test]
    fn a_session_is_opened_alone() {
        let paths = |names: &[&str]| names.iter().map(PathBuf::from).collect::<Vec<_>>();
        assert_eq!(among(&paths(&["a.pdb", "4hhb"])), Ok(None));
        assert_eq!(
            among(&paths(&["a.GIZMOL"])),
            Ok(Some(Path::new("a.GIZMOL")))
        );
        assert!(among(&paths(&["a.gizmol", "a.pdb"])).is_err());
    }
}
