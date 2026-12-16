//! A session's file as it is read: its keys and tables, each checked and made into what the view
//! shows. What a file leaves out is as it usually is.

use super::*;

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
    superpose: Option<Superposed>,
    neighbours: Option<String>,
    frames: Option<String>,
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
    values: Option<ValuesOf>,
    #[serde(default)]
    structure: Vec<Structure>,
    #[serde(default)]
    part: Vec<PartOf>,
    #[serde(default)]
    map: Vec<MapOf>,
    #[serde(default)]
    measurement: Vec<Measurement>,
    #[serde(default)]
    kept: Vec<Kept>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Said {
    of: String,
    #[serde(default = "one")]
    frame: usize,
}

/// Whether the structures are laid over the first, by their chains; or what they are laid by.
#[derive(Deserialize)]
#[serde(untagged)]
enum Superposed {
    Whether(bool),
    By(String),
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct ValuesOf {
    file: String,
    column: Option<String>,
    ends: Option<[f32; 2]>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Seen {
    turned: [f32; 2],
    distance: f32,
    centre: [f64; 3],
}

impl Seen {
    /// The camera it places, or why it places none.
    fn placed(&self) -> Result<(Orbit, [f64; 3]), String> {
        let [yaw, pitch] = self.turned;
        Orbit::placed(yaw, pitch, self.distance, self.centre)
    }
}

/// A view kept. What it leaves out is as the session shows it.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Kept {
    called: String,
    way: Option<f32>,
    stay: Option<f32>,
    frame: Option<usize>,
    background: Option<String>,
    #[serde(rename = "box")]
    boxed: Option<bool>,
    light: Option<String>,
    outlines: Option<bool>,
    #[serde(rename = "depth-cue")]
    depth_cue: Option<bool>,
    key: Option<bool>,
    view: Seen,
    part: Option<Vec<PartOf>>,
    map: Option<Vec<MapOf>>,
    measurement: Option<Vec<Measurement>>,
}

impl Kept {
    /// The view it is of, in a session that shows `shown`, its files looked for from `folder`.
    fn stop(self, shown: &Pose, folder: &Path) -> Result<Stop, String> {
        let seconds = |given: Option<f32>, usual| match given.unwrap_or(usual) {
            seconds if (0.0..=3600.0).contains(&seconds) => Ok(seconds),
            seconds => Err(format!("{seconds} is no number of seconds, 0 to 3600")),
        };
        let shown = shown.clone();
        let background = self.background.as_deref().map(background_of);
        let light = self.light.as_deref().map(Light::named);
        let parts = self.part.map(parts_of).transpose()?;
        let measures = self.measurement.map(measurements_of).transpose()?;
        let maps = self.map.map(|maps| maps_of(maps, folder)).transpose()?;
        let (orbit, centre) = self.view.placed()?;
        let pose = Pose {
            scene: Scene {
                parts: parts.unwrap_or(shown.scene.parts),
                measures: measures.unwrap_or(shown.scene.measures),
            },
            background: background.unwrap_or(Ok(shown.background))?,
            finish: Finish {
                light: light.unwrap_or(Ok(shown.finish.light))?,
                outlined: self.outlines.unwrap_or(shown.finish.outlined),
                faded: self.depth_cue.unwrap_or(shown.finish.faded),
            },
            page: Page {
                paper: None,
                keyed: self.key.unwrap_or(shown.page.keyed),
            },
            boxed: self.boxed.unwrap_or(shown.boxed),
            maps: maps.unwrap_or(shown.maps),
            frame: self.frame.map_or(Ok(shown.frame), from_one)?,
            orbit,
            centre,
        };
        Ok(Stop {
            called: self.called,
            pose,
            way: seconds(self.way, tour::WAY)?,
            stay: seconds(self.stay, tour::STAY)?,
        })
    }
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

/// Where something is that is in `file`, seen from `folder`, or is an `entry` of an archive: one of these.
fn path_of(
    file: &Option<String>,
    entry: &Option<String>,
    folder: &Path,
) -> Result<PathBuf, String> {
    match (file, entry) {
        (Some(file), None) => Ok(find(file, folder)),
        (None, Some(entry)) => {
            let found = Entry::parse(entry);
            let found = found.ok_or_else(|| format!("no entry is called {entry}"))?;
            Ok(fetch::path_of(&found))
        }
        _ => Err("give its `file`, or its `entry`".into()),
    }
}

impl Structure {
    fn shown(self, folder: &Path) -> Result<models::Shown, String> {
        let path = path_of(&self.file, &self.entry, folder);
        let path = path.map_err(|why| format!("{}: {why}", self.called))?;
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
    file: Option<String>,
    entry: Option<String>,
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
        let file = path_of(&self.file, &self.entry, folder);
        let file = file.map_err(|why| format!("a map: {why}"))?;
        let called = self.file.or(self.entry).unwrap_or_default();
        let shape = Shape::named(&self.shape);
        let shape = shape.ok_or_else(|| format!("{called}: no map is drawn as {}", self.shape));
        if !(self.level.is_finite() && self.level >= 0.0) {
            return Err(format!("{called}: a level is not under 0"));
        }
        if self.scale.is_some_and(|v| !(v.is_finite() && v > 0.0)) {
            return Err(format!("{called}: a scale is over 0"));
        }
        let near = self.near.as_deref().map(selection).transpose()?;
        let frame = from_one(self.frame)?;
        Ok(Shown {
            which: Which {
                file,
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

fn parts_of(parts: Vec<PartOf>) -> Result<Vec<Part>, String> {
    parts.into_iter().map(PartOf::part).collect()
}

fn maps_of(maps: Vec<MapOf>, folder: &Path) -> Result<Vec<Shown>, String> {
    maps.into_iter().map(|map| map.shown(folder)).collect()
}

fn measurements_of(measurements: Vec<Measurement>) -> Result<Vec<Measured>, String> {
    let measured = measurements.into_iter().map(|m| {
        let between = m.between.iter().map(|of| selection(of));
        let between: Vec<Selection> = between.collect::<Result<_, _>>()?;
        match between.len() {
            2..=4 => Ok(Measured { between, on: m.on }),
            n => Err(format!(
                "a measurement is between two to four atoms, not {n}"
            )),
        }
    });
    measured.collect()
}

fn background_of(name: &str) -> Result<Background, String> {
    let background = Background::ALL.into_iter().find(|b| b.name() == name);
    background.ok_or_else(|| format!("no background {name}"))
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

impl Session {
    /// The session `text` is of, its files looked for from `folder`; or what is wrong with it.
    pub(super) fn read(text: &str, folder: &Path) -> Result<Session, String> {
        let at_line = |e: toml::de::Error| {
            let before = e.span().map(|span| &text[..span.start]);
            let line = before.map_or(1, |before| before.matches('\n').count() + 1);
            format!("line {line}: {}", e.message())
        };
        // Its version before anything else: the rest of a newer one means nothing here.
        let version = toml::from_str::<Versioned>(text).map_err(at_line)?.gizmol;
        match version {
            None => return Err("not a session: it has no line `gizmol = 1`".into()),
            Some(1..=VERSION) => {}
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
        let scene = Scene {
            parts: parts_of(file.part)?,
            measures: measurements_of(file.measurement)?,
        };
        let (orbit, centre) = file.view.placed().map_err(|e| format!("[view]: {e}"))?;
        let pose = Pose {
            scene,
            background: background_of(&file.background)?,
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
            maps: maps_of(file.map, folder)?,
            frame: from_one(file.frame)?,
            orbit,
            centre,
        };
        let said = file.selected.map(|said| {
            let frame = from_one(said.frame)?;
            Ok::<_, String>((selection(&said.of)?, frame))
        });
        let picked = file.picked.iter().map(|of| selection(of));
        let stops = file.kept.into_iter().map(|kept| {
            let called = kept.called.clone();
            let stop = kept.stop(&pose, folder);
            stop.map_err(|e| format!("{called}: {e}"))
        });
        let stops: Vec<Stop> = stops.collect::<Result<_, _>>()?;
        let superposed = match file.superpose {
            None | Some(Superposed::Whether(false)) => None,
            Some(Superposed::Whether(true)) => Some(By::Chains),
            Some(Superposed::By(of)) => Some(By::Selected(selection(&of)?)),
        };
        let around = file.neighbours.as_deref().map(Around::read).transpose()?;
        let ensemble = file.frames.as_deref().map(Ensemble::read).transpose()?;
        let values = file.values.map(|of| Given {
            file: find(&of.file, folder),
            column: of.column,
            ends: of.ends,
        });
        Ok(Session {
            state: State {
                arranged: Arranged {
                    each,
                    superposed,
                    around,
                    ensemble,
                    values,
                },
                pose,
                chosen: Chosen {
                    said: said.transpose()?,
                    ..Chosen::default()
                },
                stops: Arc::new(stops),
                document: 0,
            },
            picked: picked.collect::<Result<_, _>>()?,
        })
    }
}
