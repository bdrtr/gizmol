//! Sessions: what is shown, as a text file that opens as it was saved. It is TOML, to be read and
//! changed by hand or by a script, and holds no atoms: a structure is named by its file or, if it
//! came from an archive, by its entry there, and everything drawn of it by its selection.
//!
//! The file's first line says which version of this format it is in ([`VERSION`]). A key added, or
//! one that means something else, is a new version, which an older gizmol then refuses by name
//! instead of drawing half of it.

use std::fmt::Write;
use std::path::{Path, PathBuf};

use gizmol_core::conformations::Conformations;
use gizmol_core::contour::{Contour, Shape};
use gizmol_core::notes::Measured;
use gizmol_core::paper::Paper;
use gizmol_core::scene::{Part, Role, Scene};
use gizmol_core::select::Selection;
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
use crate::view::Pose;

/// The format's version, written in every file and the only one read.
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

/// The file to save a session in where `path` was chosen: named as one. A file of that name that
/// whoever chose was not asked about is not written over.
pub fn named(path: PathBuf) -> Result<PathBuf, String> {
    if is_one(&path) {
        return Ok(path);
    }
    let mut name = path.into_os_string();
    name.push(format!(".{EXTENSION}"));
    let path = PathBuf::from(name);
    match path.exists() {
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
        let text = std::fs::read_to_string(path).map_err(|e| said(e.to_string()))?;
        Session::read(&text, &folder_of(path)?).map_err(said)
    }

    /// Writes it to `path`, whole or not at all.
    pub fn save(&self, path: &Path) -> Result<(), String> {
        let said = |e: std::io::Error| format!("{}: {e}", path.display());
        let text = self.text(&folder_of(path)?)?;
        let part = path.with_extension(format!("{EXTENSION}-{}", std::process::id()));
        let written = std::fs::write(&part, text).and_then(|()| std::fs::rename(&part, path));
        written.map_err(|e| {
            std::fs::remove_file(&part).ok();
            said(e)
        })
    }

    /// The entries of it that have to be fetched before it can be shown.
    pub fn missing(&self) -> Vec<Entry> {
        let files = self.state.arranged.each.iter();
        let files = files.filter_map(|shown| match &shown.from {
            Origin::File(files) if !files.structure.exists() => fetch::entry_at(&files.structure),
            _ => None,
        });
        files.collect()
    }

    /// Its file's text, where that is in `folder`; or why there can be none.
    fn text(&self, folder: &Path) -> Result<String, String> {
        let State { arranged, pose, .. } = &self.state;
        let mut text = format!(
            "# What gizmol showed, to be opened with it again.\n\
             gizmol = {VERSION} # this format's version\n\n\
             background = {}\n\
             frame = {}\n",
            quoted(pose.background.name()),
            pose.frame + 1,
        );
        let mut line = |args: std::fmt::Arguments| {
            text.write_fmt(args).expect("in memory");
            text.push('\n');
        };
        if arranged.superposed {
            line(format_args!("superpose = true"));
        }
        if pose.boxed {
            line(format_args!("box = true"));
        }
        let Finish {
            light,
            outlined,
            faded,
        } = pose.finish;
        if light != Light::default() {
            line(format_args!("light = {}", quoted(light.name())));
        }
        if outlined {
            line(format_args!("outlines = true"));
        }
        if faded {
            line(format_args!("depth-cue = true"));
        }
        let Page { paper, keyed } = pose.page;
        if let Some(paper) = paper {
            line(format_args!("picture = {}", quoted(&paper.to_string())));
        }
        if keyed {
            line(format_args!("key = true # to the colours"));
        }
        if !self.picked.is_empty() {
            line(format_args!("picked = {}", list(&self.picked)));
        }
        if let Some((of, frame)) = &self.state.chosen.said {
            line(format_args!("\n[selected]\nof = {}", quoted(of.text())));
            if *frame > 0 {
                line(format_args!("frame = {}", frame + 1));
            }
        }
        let Orbit {
            yaw,
            pitch,
            distance,
        } = pose.orbit;
        line(format_args!(
            "\n[view]\n\
             turned = [{yaw:?}, {pitch:?}] # about the vertical and over the horizon, radians\n\
             distance = {distance:?} # Å, to the point looked at\n\
             centre = {:?}",
            pose.centre
        ));
        for shown in &arranged.each {
            line(format_args!("\n[[structure]]"));
            let files = files(shown)?;
            line(format_args!("{}", place(&files.structure, folder)?));
            if !files.run.is_empty() {
                let run = files.run.iter().map(|path| file_in(path, folder));
                let run: Vec<String> = run.collect::<Result<_, _>>()?;
                line(format_args!("run = [{}]", run.join(", ")));
            }
            line(format_args!("called = {}", quoted(&shown.called)));
            if let Some(k) = shown.assembly {
                line(format_args!("assembly = {}", k + 1));
            }
            if files.conformations == Conformations::All {
                line(format_args!("conformations = \"all\""));
            }
            if !shown.whole {
                line(format_args!("whole = false"));
            }
            if let Some(Onto { frame, by }) = &shown.onto {
                line(format_args!("fit = {}", frame + 1));
                if !by.is_all() {
                    line(format_args!("fit_by = {}", quoted(by.text())));
                }
            }
            if shown.beside > 0 {
                line(format_args!("smooth = {}", 2 * shown.beside + 1));
            }
        }
        if pose.scene.parts.is_empty() {
            line(format_args!("\n# Nothing is drawn."));
        }
        for part in &pose.scene.parts {
            line(format_args!("\n[[part]]\nof = {}", quoted(part.of.text())));
            line(format_args!("as = {}", quoted(&part.role.text())));
            if part.frame > 0 {
                line(format_args!("frame = {}", part.frame + 1));
            }
            if !part.on {
                line(format_args!("on = false"));
            }
        }
        for Shown { which, contour } in &pose.maps {
            line(format_args!("\n[[map]]"));
            line(format_args!("file = {}", file_in(&which.file, folder)?));
            if which.number > 0 {
                line(format_args!("number = {}", which.number + 1));
            }
            line(format_args!("level = {:?}", contour.level));
            if contour.both {
                line(format_args!("both = true # under the level's negative too"));
            }
            line(format_args!("as = {}", quoted(contour.shape.name())));
            if let Some((of, frame)) = &contour.near {
                line(format_args!("near = {}", quoted(of.text())));
                if *frame > 0 {
                    line(format_args!("frame = {}", frame + 1));
                }
            }
            if let Some(scale) = contour.scale {
                line(format_args!(
                    "scale = {scale:?} # as far as a surface's colours by it go"
                ));
            }
            if !contour.on {
                line(format_args!("on = false"));
            }
        }
        for measured in &pose.scene.measures {
            line(format_args!("\n[[measurement]]"));
            line(format_args!("between = {}", list(&measured.between)));
            if !measured.on {
                line(format_args!("on = false"));
            }
        }
        Ok(text)
    }

    /// The session `text` is of, its files looked for from `folder`; or what is wrong with it.
    fn read(text: &str, folder: &Path) -> Result<Session, String> {
        let at_line = |e: toml::de::Error| {
            let before = e.span().map(|span| &text[..span.start]);
            let line = before.map_or(1, |before| before.matches('\n').count() + 1);
            format!("line {line}: {}", e.message())
        };
        // Its version before anything else: the rest of a newer one means nothing here.
        let version = toml::from_str::<Versioned>(text).map_err(at_line)?.gizmol;
        match version {
            None => return Err("not a session: it has no line `gizmol = 1`".into()),
            Some(VERSION) => {}
            Some(other) => {
                return Err(format!(
                    "a session of format {other}, and this gizmol reads {VERSION}: a newer one wrote it"
                ))
            }
        }
        let file: File = toml::from_str(text).map_err(at_line)?;

        let each = file.structure.into_iter().map(|s| s.shown(folder));
        let each: Vec<models::Shown> = each.collect::<Result<_, _>>()?;
        if each.is_empty() {
            return Err("it has no [[structure]]".into());
        }
        let parts = file.part.into_iter().map(PartOf::part);
        let measures = file.measurement.into_iter().map(|m| {
            let between = m.between.iter().map(|of| selection(of));
            let between: Vec<Selection> = between.collect::<Result<_, _>>()?;
            match between.len() {
                2..=4 => Ok(Measured { between, on: m.on }),
                n => Err(format!(
                    "a measurement is between two to four atoms, not {n}"
                )),
            }
        });
        let scene = Scene {
            parts: parts.collect::<Result<_, _>>()?,
            measures: measures.collect::<Result<_, String>>()?,
        };
        let maps = file.map.into_iter().map(|map| map.shown(folder));
        let background = Background::ALL
            .into_iter()
            .find(|b| b.name() == file.background);
        let [yaw, pitch] = file.view.turned;
        let pose = Pose {
            scene,
            background: background.ok_or_else(|| format!("no background {}", file.background))?,
            finish: Finish {
                light: file
                    .light
                    .as_deref()
                    .map_or(Ok(Light::default()), Light::named)?,
                outlined: file.outlines,
                faded: file.depth_cue,
            },
            page: Page {
                paper: file.picture.as_deref().map(Paper::read).transpose()?,
                keyed: file.key,
            },
            boxed: file.boxed,
            maps: maps.collect::<Result<_, _>>()?,
            frame: from_one(file.frame)?,
            orbit: Orbit {
                yaw,
                pitch,
                distance: file.view.distance,
            },
            centre: file.view.centre,
        };
        let said = file.selected.map(|said| {
            let frame = from_one(said.frame)?;
            Ok::<_, String>((selection(&said.of)?, frame))
        });
        let picked = file.picked.iter().map(|of| selection(of));
        Ok(Session {
            state: State {
                arranged: Arranged {
                    each,
                    superposed: file.superpose,
                },
                pose,
                chosen: Chosen {
                    said: said.transpose()?,
                    ..Chosen::default()
                },
                document: 0,
            },
            picked: picked.collect::<Result<_, _>>()?,
        })
    }
}

#[derive(Deserialize)]
struct Versioned {
    gizmol: Option<i64>,
}

/// The file, as it is written.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct File {
    #[allow(dead_code)]
    gizmol: i64,
    background: String,
    #[serde(default = "one")]
    frame: usize,
    #[serde(default)]
    superpose: bool,
    #[serde(default, rename = "box")]
    boxed: bool,
    light: Option<String>,
    #[serde(default)]
    outlines: bool,
    #[serde(default, rename = "depth-cue")]
    depth_cue: bool,
    picture: Option<String>,
    #[serde(default)]
    key: bool,
    #[serde(default)]
    picked: Vec<String>,
    selected: Option<Said>,
    view: Seen,
    #[serde(default)]
    structure: Vec<Structure>,
    #[serde(default)]
    part: Vec<PartOf>,
    #[serde(default)]
    map: Vec<MapOf>,
    #[serde(default)]
    measurement: Vec<Measurement>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Said {
    of: String,
    #[serde(default = "one")]
    frame: usize,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Seen {
    turned: [f32; 2],
    distance: f32,
    centre: [f64; 3],
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Structure {
    file: Option<String>,
    entry: Option<String>,
    #[serde(default)]
    run: Vec<String>,
    called: String,
    assembly: Option<usize>,
    conformations: Option<String>,
    #[serde(default = "yes")]
    whole: bool,
    fit: Option<usize>,
    fit_by: Option<String>,
    #[serde(default = "one")]
    smooth: usize,
}

impl Structure {
    fn shown(self, folder: &Path) -> Result<models::Shown, String> {
        let path = match (&self.file, &self.entry) {
            (Some(file), None) => find(file, folder),
            (None, Some(entry)) => {
                let found = Entry::parse(entry);
                fetch::path_of(&found.ok_or_else(|| format!("no entry is called {entry}"))?)
            }
            _ => {
                let called = &self.called;
                return Err(format!("{called}: give its `file`, or its `entry`"));
            }
        };
        let files = Files {
            structure: path,
            run: self.run.iter().map(|file| find(file, folder)).collect(),
            conformations: match self.conformations.as_deref() {
                None | Some("first") => Conformations::First,
                Some("all") if self.run.is_empty() => Conformations::All,
                said => {
                    let called = &self.called;
                    return Err(match said {
                        Some("all") => format!("{called}: a run is of one conformation"),
                        _ => format!("{called}: `conformations` is \"first\" or \"all\""),
                    });
                }
            },
        };
        let by = self.fit_by.as_deref().map(selection).transpose()?;
        let onto = match (self.fit, by) {
            (None, None) => None,
            (None, Some(_)) => {
                let called = &self.called;
                return Err(format!(
                    "{called}: `fit_by` is for a `fit`, the frame the others are laid over"
                ));
            }
            (Some(frame), by) => Some(Onto {
                frame: from_one(frame)?,
                by: by.unwrap_or_else(Selection::all),
            }),
        };
        let beside = models::beside_of(self.smooth).ok_or_else(|| {
            let called = &self.called;
            format!(
                "{called}: `smooth` is the number of frames each is drawn the mean of: 3, 5, 7…"
            )
        })?;
        Ok(models::Shown {
            onto,
            beside,
            name: files.name(),
            called: self.called,
            from: Origin::File(files),
            assembly: self.assembly.map(from_one).transpose()?,
            whole: self.whole,
        })
    }
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct PartOf {
    of: String,
    #[serde(rename = "as")]
    role: String,
    #[serde(default = "one")]
    frame: usize,
    #[serde(default = "yes")]
    on: bool,
}

impl PartOf {
    fn part(self) -> Result<Part, String> {
        let role = Role::read(&self.role).map_err(|e| format!("{}: {e}", self.of))?;
        let part = Part::new(selection(&self.of)?, role, from_one(self.frame)?);
        Ok(Part {
            on: self.on,
            ..part
        })
    }
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct MapOf {
    file: String,
    #[serde(default = "one")]
    number: usize,
    level: f64,
    #[serde(default)]
    both: bool,
    #[serde(rename = "as")]
    shape: String,
    near: Option<String>,
    #[serde(default = "one")]
    frame: usize,
    scale: Option<f64>,
    #[serde(default = "yes")]
    on: bool,
}

impl MapOf {
    fn shown(self, folder: &Path) -> Result<Shown, String> {
        let shape = Shape::named(&self.shape);
        let shape =
            shape.ok_or_else(|| format!("{}: no map is drawn as {}", self.file, self.shape));
        if !(self.level.is_finite() && self.level >= 0.0) {
            return Err(format!("{}: a level is not under 0", self.file));
        }
        if self.scale.is_some_and(|v| !(v.is_finite() && v > 0.0)) {
            return Err(format!("{}: a scale is over 0", self.file));
        }
        let near = self.near.as_deref().map(selection).transpose()?;
        let frame = from_one(self.frame)?;
        Ok(Shown {
            which: Which {
                file: find(&self.file, folder),
                number: from_one(self.number)?,
            },
            contour: Contour {
                level: self.level,
                both: self.both,
                shape: shape?,
                near: near.map(|of| (of, frame)),
                scale: self.scale,
                on: self.on,
            },
        })
    }
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Measurement {
    between: Vec<String>,
    #[serde(default = "yes")]
    on: bool,
}

fn one() -> usize {
    1
}

fn yes() -> bool {
    true
}

/// A number counted from one in the file, from 0 here.
fn from_one(number: usize) -> Result<usize, String> {
    let error = || "frames, assemblies and maps are counted from 1".to_string();
    number.checked_sub(1).ok_or_else(error)
}

fn selection(text: &str) -> Result<Selection, String> {
    Selection::parse(text).map_err(|e| format!("{text}: {e}"))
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

/// Where a structure's file is, as a line: an archive's entry by its name, another as
/// [`file_in`] says.
fn place(path: &Path, folder: &Path) -> Result<String, String> {
    if let Some(entry) = fetch::entry_at(path) {
        return Ok(format!("entry = {}", quoted(entry.id())));
    }
    Ok(format!("file = {}", file_in(path, folder)?))
}

/// A file as a session in `folder` names it: one there, or in a folder in it, from there, so that
/// they can be moved together; and another by its whole path.
fn file_in(path: &Path, folder: &Path) -> Result<String, String> {
    let whole = std::path::absolute(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let odd = || format!("{}: its name is not text", path.display());
    let file = match whole.strip_prefix(folder) {
        Ok(within) => {
            let steps = within.iter().map(|step| step.to_str());
            let steps: Option<Vec<&str>> = steps.collect();
            steps.ok_or_else(odd)?.join("/")
        }
        Err(_) => whole.to_str().ok_or_else(odd)?.into(),
    };
    Ok(quoted(&file))
}

/// The file a session in `folder` calls `file`: there, or, if it is not where it was, beside the
/// session, where someone who was sent both has it.
fn find(file: &str, folder: &Path) -> PathBuf {
    let path = folder.join(file);
    // Of a path as any system writes it.
    let name = file.rsplit(['/', '\\']).next().unwrap_or(file);
    let beside = folder.join(name);
    if !path.exists() && beside.exists() {
        beside
    } else {
        path
    }
}

/// The folder the file at `path` is in, its whole path.
fn folder_of(path: &Path) -> Result<PathBuf, String> {
    let whole = std::path::absolute(path).map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(whole.parent().unwrap_or(&whole).to_path_buf())
}

/// `text` as TOML has it.
fn quoted(text: &str) -> String {
    let mut out = String::from('"');
    for c in text.chars() {
        match c {
            '"' | '\\' => out.extend(['\\', c]),
            c if c.is_control() => out += &format!("\\u{:04X}", c as u32),
            c => out.push(c),
        }
    }
    out + "\""
}

fn list(selections: &[Selection]) -> String {
    let each = selections.iter().map(|of| quoted(of.text()));
    format!("[{}]", each.collect::<Vec<_>>().join(", "))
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
                    superposed: true,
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

    #[test]
    fn what_is_written_is_read_the_same() {
        let folder = folder("session");
        let mut session = session(&folder);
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
        let path = folder.join("figure.gizmol");
        session.save(&path).expect("it is written");
        let read = Session::open(&path).expect("it is read");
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
        let text = session.text(&folder).expect("it is written");
        let read = |text: &str| Session::read(text, &folder).map(|_| ());
        assert_eq!(read(&text), Ok(()));
        for (from, to, says) in [
            ("gizmol = 1", "gizmol = 2", "format 2"),
            ("gizmol = 1", "", "not a session"),
            ("gizmol = 1", "gizmol = ", "line 2"),
            ("frame = 7", "frame = 0", "counted from 1"),
            ("frame = 7", "frames = 7", "line 5: unknown field `frames`"),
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
