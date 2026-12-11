//! What a window shows, kept every few seconds in a session of its own: for someone who closes it before
//! saving that, or whose computer goes off. The next time gizmol is started it is there to be opened.

use std::path::{Path, PathBuf};

use crate::session::{Session, EXTENSION};

/// How often it is looked at, seconds.
const EVERY: f32 = 3.0;

/// Where what is shown is kept, and what was the time before.
pub struct Last {
    /// This time's session.
    now: PathBuf,
    /// The last time's, if anything was shown then.
    before: PathBuf,
    /// Since it was last looked at, seconds.
    since: f32,
    /// What `now` holds, once that was written.
    text: String,
}

impl Last {
    /// Begins to keep what is shown in `folder`, where what was kept the last time becomes what was before.
    pub fn begin(folder: &Path) -> Last {
        let [now, before] =
            ["now", "before"].map(|name| folder.join(name).with_extension(EXTENSION));
        // (there is none where the last time nothing was opened: then that before it stays)
        std::fs::rename(&now, &before).ok();
        Last {
            now,
            before,
            since: 0.0,
            text: String::new(),
        }
    }

    /// The session of what was shown the last time, if there is one.
    pub fn before(&self) -> Option<&Path> {
        Some(&*self.before).filter(|path| path.exists())
    }

    /// Whether `path` is that session: none that someone saved, and not to be written over.
    pub fn is_before(&self, path: &Path) -> bool {
        self.before == path
    }

    /// Whether it is time to look at what is shown, `dt` seconds after this was last asked.
    pub fn is_due(&mut self, dt: f32) -> bool {
        self.since += dt;
        let is_due = self.since >= EVERY;
        if is_due {
            self.since = 0.0;
        }
        is_due
    }

    /// Keeps `session`, if that is not what is kept already.
    pub fn keep(&mut self, session: &Session) -> Result<(), String> {
        // (of some things there is no session, such as of what came through a pipe)
        let folder = self.now.parent().unwrap_or(Path::new(""));
        let Ok(text) = session.text(folder) else {
            return Ok(());
        };
        if text == self.text {
            return Ok(());
        }
        std::fs::create_dir_all(folder).map_err(|e| format!("{}: {e}", folder.display()))?;
        session.save(&self.now)?;
        self.text = text;
        Ok(())
    }
}
