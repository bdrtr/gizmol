//! A session's file written: the keys that are not as they usually are, where it is seen from, and
//! a table for each part of the scene, map, measurement and view kept.

use super::*;

/// The lines of `pose` that are not those of `than`: how what it has is drawn.
fn keys(pose: &Pose, than: &Pose) -> String {
    let mut text = String::new();
    let mut key = |name: &str, value: String, is_same: bool| {
        if !is_same {
            text += &format!("{name} = {value}\n");
        }
    };
    let (finish, usual) = (pose.finish, than.finish);
    key("box", pose.boxed.to_string(), pose.boxed == than.boxed);
    let light = quoted(finish.light.name());
    key("light", light, finish.light == usual.light);
    let switches = [
        ("outlines", finish.outlined, usual.outlined),
        ("depth-cue", finish.faded, usual.faded),
        ("key", pose.page.keyed, than.page.keyed),
    ];
    for (name, on, usual) in switches {
        key(name, on.to_string(), on == usual);
    }
    text
}

/// The lines of where `pose` is seen from.
fn seen(pose: &Pose) -> String {
    let Orbit {
        yaw,
        pitch,
        distance,
    } = pose.orbit;
    format!(
        "turned = [{yaw:?}, {pitch:?}] # about the vertical and over the horizon, radians\n\
         distance = {distance:?} # Å, to the point looked at\n\
         centre = {:?}\n",
        pose.centre
    )
}

/// A table called `table` for each of `parts`.
fn parts(table: &str, parts: &[Part]) -> String {
    let mut text = String::new();
    for part in parts {
        let (of, role) = (quoted(part.of.text()), quoted(&part.role.text()));
        text += &format!("\n[[{table}]]\nof = {of}\nas = {role}\n");
        if part.frame > 0 {
            text += &format!("frame = {}\n", part.frame + 1);
        }
        if !part.on {
            text += "on = false\n";
        }
    }
    text
}

/// The same for maps, their files named from `folder`.
fn maps(table: &str, maps: &[Shown], folder: &Path) -> Result<String, String> {
    let mut text = String::new();
    for Shown { which, contour } in maps {
        let place = place(&which.file, folder)?;
        text += &format!("\n[[{table}]]\n{place}\n");
        if which.number > 0 {
            text += &format!("number = {}\n", which.number + 1);
        }
        text += &format!("level = {:?}\n", contour.level);
        if contour.both {
            text += "both = true # under the level's negative too\n";
        }
        text += &format!("as = {}\n", quoted(contour.shape.name()));
        if let Some((of, frame)) = &contour.near {
            text += &format!("near = {}\n", quoted(of.text()));
            if *frame > 0 {
                text += &format!("frame = {}\n", frame + 1);
            }
        }
        if let Some(scale) = contour.scale {
            text += &format!("scale = {scale:?} # as far as a surface's colours by it go\n");
        }
        if !contour.on {
            text += "on = false\n";
        }
    }
    Ok(text)
}

/// The same for measurements.
fn measurements(table: &str, measures: &[Measured]) -> String {
    let mut text = String::new();
    for measured in measures {
        let between = list(&measured.between);
        text += &format!("\n[[{table}]]\nbetween = {between}\n");
        if !measured.on {
            text += "on = false\n";
        }
    }
    text
}

/// The tables of a view kept, without what is as `shown` by the session itself.
fn kept(stop: &Stop, shown: &Pose, folder: &Path) -> Result<String, String> {
    let Stop {
        called,
        pose,
        way,
        stay,
    } = stop;
    let mut text = format!(
        "\n[[kept]]\n\
         called = {}\n\
         way = {way:?} # seconds, to it from the one before\n\
         stay = {stay:?}\n",
        quoted(called)
    );
    if pose.frame != shown.frame {
        text += &format!("frame = {}\n", pose.frame + 1);
    }
    if pose.background != shown.background {
        text += &format!("background = {}\n", quoted(pose.background.name()));
    }
    text += &keys(pose, shown);
    let (scene, usual) = (&pose.scene, &shown.scene);
    // (a list of nothing is one too, and before any table)
    let lists = [
        (
            "part",
            scene.parts == usual.parts,
            parts("kept.part", &scene.parts),
        ),
        (
            "map",
            pose.maps == shown.maps,
            maps("kept.map", &pose.maps, folder)?,
        ),
        (
            "measurement",
            scene.measures == usual.measures,
            measurements("kept.measurement", &scene.measures),
        ),
    ];
    let others = lists.into_iter().filter(|(_, is_same, _)| !is_same);
    let (none, some): (Vec<_>, Vec<_>) = others.partition(|(_, _, tables)| tables.is_empty());
    none.iter()
        .for_each(|(name, ..)| text += &format!("{name} = []\n"));
    text += &format!("\n[kept.view]\n{}", seen(pose));
    some.iter().for_each(|(_, _, tables)| text += tables);
    Ok(text)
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

impl Session {
    /// Its file's text, where that is in `folder`; or why there can be none.
    pub fn text(&self, folder: &Path) -> Result<String, String> {
        let State {
            arranged,
            pose,
            stops,
            ..
        } = &self.state;
        let mut text = format!(
            "# What gizmol showed, to be opened with it again.\n\
             gizmol = {VERSION} # this format's version\n\n\
             background = {}\n\
             frame = {}\n",
            quoted(pose.background.name()),
            pose.frame + 1,
        );
        match &arranged.superposed {
            Some(By::Chains) => text += "superpose = true\n",
            Some(By::Selected(of)) => {
                text += &format!("superpose = {} # by these\n", quoted(of.text()));
            }
            None => {}
        }
        if let Some(around) = &arranged.around {
            text += &format!("neighbours = {}\n", quoted(&around.to_string()));
        }
        if let Some(which) = &arranged.ensemble {
            text += &format!("frames = {}\n", quoted(&which.to_string()));
        }
        // (what is as usual is left out)
        text += &keys(pose, &Pose::default());
        if let Some(paper) = pose.page.paper {
            text += &format!("picture = {}\n", quoted(&paper.to_string()));
        }
        let mut line = |args: std::fmt::Arguments| {
            text.write_fmt(args).expect("in memory");
            text.push('\n');
        };
        if !self.picked.is_empty() {
            line(format_args!("picked = {}", list(&self.picked)));
        }
        if let Some((of, frame)) = &self.state.chosen.said {
            line(format_args!("\n[selected]\nof = {}", quoted(of.text())));
            if *frame > 0 {
                line(format_args!("frame = {}", frame + 1));
            }
        }
        line(format_args!("\n[view]\n{}", seen(pose)));
        if let Some(from) = &arranged.values {
            let file = file_in(&from.file, folder)?;
            line(format_args!("[values] # what residues are coloured by"));
            line(format_args!("file = {file}"));
            if let Some(column) = &from.column {
                line(format_args!("column = {}", quoted(column)));
            }
            if let Some(ends) = &from.ends {
                line(format_args!("ends = {ends:?} # of its colours"));
            }
        }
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
        text += &parts("part", &pose.scene.parts);
        text += &maps("map", &pose.maps, folder)?;
        text += &measurements("measurement", &pose.scene.measures);
        for stop in stops.iter() {
            text += &kept(stop, pose, folder)?;
        }
        Ok(text)
    }
}

/// Where a structure's file or a map's is, as a line: an archive's entry by its name, another as
/// [`file_in`] says.
fn place(path: &Path, folder: &Path) -> Result<String, String> {
    if let Some(entry) = fetch::entry_at(path) {
        return Ok(format!("entry = {}", quoted(&entry.id())));
    }
    Ok(format!("file = {}", file_in(path, folder)?))
}

/// A file as a session in `folder` names it: one there, or in a folder in it, from there, so that
/// they can be moved together; and another by its whole path.
fn file_in(path: &Path, folder: &Path) -> Result<String, String> {
    seen_from(path, folder).map(|file| quoted(&file))
}
