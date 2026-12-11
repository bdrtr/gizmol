//! Scripts: [commands](crate::command) one after another, each begun when the one before it is done, a
//! picture's drawing and an entry's fetching with it. The first that cannot be done ends them, and is
//! said with its file and line.
//!
//! In a window the view goes through them as it goes on being drawn; without one ([`without_a_window`])
//! nothing is drawn but the pictures and films they ask for.

use std::collections::VecDeque;
use std::io::{BufRead, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Duration;

use gizmo::prelude::World;

use crate::command::Command;
use crate::view::View;

/// How deep scripts may run others: one that runs itself would not end.
const DEEPEST: usize = 16;

/// A line to be done.
#[derive(Clone, Debug)]
struct Line {
    text: String,
    /// The file it is from, and which line of it; none for one that was typed.
    from: Option<(Arc<PathBuf>, usize)>,
    /// How many scripts ran one another to get to it.
    deep: usize,
}

/// What a command has to say once it is done.
#[derive(Clone, Debug, Default, PartialEq)]
pub enum Said {
    #[default]
    Nothing,
    /// What was done, for someone who looks on.
    Note(String),
    /// What was asked for.
    Answer(String),
}

/// What came of a line: what it has to say, or why it was not done.
pub type Outcome = Result<Said, String>;

/// Commands waiting to be done.
#[derive(Default)]
pub struct Script {
    waiting: VecDeque<Line>,
    /// The one begun and not done.
    under_way: Option<Line>,
}

impl Script {
    /// Has `line` done after those waiting.
    pub fn add(&mut self, line: impl Into<String>) {
        self.waiting.push_back(Line {
            text: line.into(),
            from: None,
            deep: 0,
        });
    }

    /// Whether there is nothing left to do.
    pub fn is_done(&self) -> bool {
        self.waiting.is_empty() && self.under_way.is_none()
    }

    /// Goes on with them in `view`: what came of the next, once it is done.
    pub fn go_on(&mut self, view: &mut View, world: &mut World) -> Option<Outcome> {
        if view.is_busy() {
            return None;
        }
        if let Some(line) = self.under_way.take() {
            let ended = view.take_end().unwrap_or(Ok(Said::Nothing));
            return Some(self.came_of(line, ended));
        }
        loop {
            let line = self.waiting.pop_front()?;
            let done = match Command::read(&line.text) {
                Ok(None) => continue,
                Ok(Some(Command::Run(path))) => self.put_before(&path, line.deep + 1),
                Ok(Some(command)) => view.run(world, &command),
                Err(why) => Err(why),
            };
            view.take_step();
            if done.is_ok() && view.is_busy() {
                self.under_way = Some(line);
                return None;
            }
            return Some(self.came_of(line, done));
        }
    }

    /// Has the lines of the script at `path` done before those waiting.
    fn put_before(&mut self, path: &Path, deep: usize) -> Outcome {
        if deep > DEEPEST {
            return Err(format!("{}: scripts that run one another", path.display()));
        }
        let text = match path.to_str() {
            Some("-") => std::io::read_to_string(std::io::stdin()),
            _ => std::fs::read_to_string(path),
        };
        let text = text.map_err(|e| format!("{}: {e}", path.display()))?;
        let file = Arc::new(path.to_path_buf());
        for (k, text) in text
            .lines()
            .enumerate()
            .collect::<Vec<_>>()
            .into_iter()
            .rev()
        {
            self.waiting.push_front(Line {
                text: text.into(),
                from: Some((file.clone(), k + 1)),
                deep,
            });
        }
        Ok(Said::Nothing)
    }

    /// What came of `line`. After one that was not done there are no others.
    fn came_of(&mut self, line: Line, done: Outcome) -> Outcome {
        if done.is_err() {
            self.waiting.clear();
        }
        done.map_err(|why| match &line.from {
            Some((file, number)) => format!("{}:{number}: {why}", file.display()),
            None => why,
        })
    }
}

/// Does all of the script of the view in `world`, where no window is drawn, and `then` this, and gives
/// `tell` what each line has to say; or the first error.
pub fn without_a_window(
    world: &mut World,
    then: Option<Command>,
    tell: impl FnMut(Said),
) -> Result<(), String> {
    let Some(mut view) = world.remove_resource::<View>() else {
        return Err("there is no view".into());
    };
    let mut script = std::mem::take(&mut view.script);
    then.iter().for_each(|then| script.add(then.to_string()));
    let done = all_of(&mut script, &mut view, world, tell);
    world.insert_resource(view);
    done
}

/// Does all of `script`, as [`without_a_window`] says.
fn all_of(
    script: &mut Script,
    view: &mut View,
    world: &mut World,
    mut tell: impl FnMut(Said),
) -> Result<(), String> {
    while !script.is_done() {
        if let Some(outcome) = script.go_on(view, world) {
            tell(outcome?);
            continue;
        }
        view.go_on();
        if view.is_busy() {
            std::thread::sleep(Duration::from_millis(2));
        }
    }
    Ok(())
}

/// Does what each line of `asks` says to the view in `world`, where no window is drawn, and answers each
/// with one line of JSON on `answers`: an object with what it has to say, as `answer` what was asked for
/// and as `note` what was done, or with the `error` that says why it was not done. One line before all
/// says which `gizmol` it is. The end of `asks` is the end.
pub fn answered(
    world: &mut World,
    asks: impl BufRead,
    mut answers: impl Write,
) -> Result<(), String> {
    let Some(mut view) = world.remove_resource::<View>() else {
        return Err("there is no view".into());
    };
    let mut answer = |reply: serde_json::Value| {
        let written = writeln!(answers, "{reply}").and_then(|()| answers.flush());
        written.map_err(|e| format!("no one reads the answers: {e}"))
    };
    let mut script = std::mem::take(&mut view.script);
    let begun = all_of(&mut script, &mut view, world, drop);
    begun?;
    answer(serde_json::json!({ "gizmol": env!("CARGO_PKG_VERSION") }))?;
    for line in asks.lines() {
        script.add(line.map_err(|e| format!("the commands end: {e}"))?);
        let [mut notes, mut said] = [const { Vec::new() }; 2];
        let done = all_of(&mut script, &mut view, world, |what| match what {
            Said::Nothing => {}
            Said::Note(note) => notes.push(note),
            Said::Answer(answer) => said.push(answer),
        });
        let mut reply = serde_json::Map::new();
        for (name, what) in [("answer", said), ("note", notes)] {
            if !what.is_empty() {
                reply.insert(name.into(), what.join("\n").into());
            }
        }
        if let Err(why) = done {
            reply.insert("error".into(), why.into());
        }
        answer(reply.into())?;
    }
    world.insert_resource(view);
    Ok(())
}
