//! What gizmol asks of what it runs on: a computer, or a browser (ROADMAP 1.3), which has no files of
//! its own and starts no threads.
//!
//! Work that would keep the window from drawing is a [`Pending`]: a surface made, an entry fetched, a
//! picture drawn, a run measured. The view asks each frame whether it is done, and takes what came of
//! it then. On a computer it goes on on a thread of its own. In a browser, which starts none, it is
//! done as the browser gets to it, where it waits on the browser (the network, its file dialog, the
//! GPU, a worker of the page's: [`surface`], [`map_surface`]); a few frames at a time between the
//! page's, where it is measured over a run; and otherwise at once, for now.
//!
//! A browser's files are those it was given (`gizmol_core::files`): dropped on the page, chosen in
//! its dialog, or fetched. What gizmol writes there is downloaded ([`write()`]). All else of it is
//! in `host/browser.rs`.

use std::any::Any;
use std::path::{Path, PathBuf};

use std::sync::Arc;

use gizmol_core::map::{Cut, Map, Shown};
use gizmol_core::mesh::TriMesh;
use gizmol_core::surface::Sphere;
use rusty_h264_common::YuvFrame;

#[cfg(target_arch = "wasm32")]
pub mod browser;

/// Work going on behind the window, and what comes of it.
pub struct Pending<T>(Under<T>);

#[cfg(not(target_arch = "wasm32"))]
type Under<T> = std::thread::JoinHandle<T>;

/// What came of it, as soon as there is anything.
#[cfg(target_arch = "wasm32")]
type Under<T> = std::sync::Arc<std::sync::Mutex<Option<T>>>;

/// Why there is nothing of some work: what it panicked with.
pub type Stopped = Box<dyn Any + Send + 'static>;

impl<T: Send + 'static> Pending<T> {
    /// `work`, done on a thread of its own; in a browser, done now.
    pub fn work(work: impl FnOnce() -> T + Send + 'static) -> Pending<T> {
        #[cfg(not(target_arch = "wasm32"))]
        return Pending(std::thread::spawn(work));
        #[cfg(target_arch = "wasm32")]
        return Pending(std::sync::Arc::new(std::sync::Mutex::new(Some(work()))));
    }

    /// What `future` comes to, as the browser gets to it: what waits on the browser itself.
    #[cfg(target_arch = "wasm32")]
    pub fn wait_for(future: impl std::future::Future<Output = T> + 'static) -> Pending<T> {
        let came = std::sync::Arc::new(std::sync::Mutex::new(None));
        let into = came.clone();
        wasm_bindgen_futures::spawn_local(async move {
            let done = future.await;
            *into
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner) = Some(done);
        });
        Pending(came)
    }

    /// What the future `begin` makes comes to: on a computer, made and waited for on a thread of its
    /// own; in a browser, as the browser gets to it, between the window's frames. For work that waits
    /// on the GPU, which a browser answers only once it has its turn.
    pub fn awaiting<F>(begin: impl FnOnce() -> F + Send + 'static) -> Pending<T>
    where
        F: std::future::Future<Output = T> + 'static,
    {
        #[cfg(not(target_arch = "wasm32"))]
        return Pending::work(move || pollster::block_on(begin()));
        #[cfg(target_arch = "wasm32")]
        return Pending::wait_for(begin());
    }

    /// Whether it is done.
    pub fn is_done(&self) -> bool {
        #[cfg(not(target_arch = "wasm32"))]
        return self.0.is_finished();
        #[cfg(target_arch = "wasm32")]
        return self.0.lock().is_ok_and(|came| came.is_some());
    }

    /// What came of it, or what stopped it: it is waited for, where something can wait. A browser
    /// cannot: there it is to be asked for only when it is done, and is otherwise stopped.
    pub fn finish(self) -> Result<T, Stopped> {
        #[cfg(not(target_arch = "wasm32"))]
        return self.0.join();
        #[cfg(target_arch = "wasm32")]
        return match self.0.lock().ok().and_then(|mut came| came.take()) {
            Some(came) => Ok(came),
            None => Err(Box::new("it was asked for before it was done")),
        };
    }
}

/// The surface round `spheres` (`gizmol_core::surface::around`). In a browser it is made by a worker
/// of the page's, while the page goes on drawing; by the page itself where no worker can.
pub async fn surface(spheres: &[Sphere], origin: [f64; 3], spacing: f64) -> TriMesh {
    #[cfg(target_arch = "wasm32")]
    if let Ok(made) = browser::around(spheres, origin, spacing).await {
        return made;
    }
    gizmol_core::surface::around(spheres, origin, spacing)
}

/// The surface of `map` at `cut` (`Map::surface`): in a browser, as [`surface`] is made.
pub async fn map_surface(map: &Arc<Map>, cut: &Cut<'_>) -> Shown<TriMesh> {
    #[cfg(target_arch = "wasm32")]
    if let Ok(made) = browser::map_surface(map, cut).await {
        return made;
    }
    map.surface(cut)
}

/// `pictures` of `size`, a second of a film or less, coded as H.264 (`video::code`): in a browser, as
/// [`surface`] is made.
pub async fn code(pictures: Vec<YuvFrame>, size: (u32, u32)) -> Result<Vec<Vec<u8>>, String> {
    #[cfg(target_arch = "wasm32")]
    if let Ok(coded) = browser::code(&pictures, size).await {
        return Ok(coded);
    }
    crate::video::code(&pictures, size)
}

/// The lines of `map` at `cut` (`Map::lines`): in a browser, as [`surface`] is made.
pub async fn map_lines(map: &Arc<Map>, cut: &Cut<'_>) -> Shown<Vec<[[f32; 3]; 2]>> {
    #[cfg(target_arch = "wasm32")]
    if let Ok(made) = browser::map_lines(map, cut).await {
        return made;
    }
    map.lines(cut)
}

/// Lets `time` go by: on a computer the thread waits; in a browser what awaits it, while the page goes
/// on.
pub async fn pause(time: std::time::Duration) {
    #[cfg(not(target_arch = "wasm32"))]
    std::thread::sleep(time);
    #[cfg(target_arch = "wasm32")]
    browser::pause(time).await;
}

/// Whether there is a file at `path`: on the disk, or given (`gizmol_core::files`).
pub fn is_there(path: &Path) -> bool {
    gizmol_core::files::is_there(path).is_ok()
}

/// `path` from the top of the files there are: the current folder's whole path before a relative one.
/// A browser's files are in no folder, and have no other path than their own.
pub fn absolute(path: &Path) -> std::io::Result<PathBuf> {
    #[cfg(not(target_arch = "wasm32"))]
    return std::path::absolute(path);
    #[cfg(target_arch = "wasm32")]
    return Ok(path.to_path_buf());
}

/// Where a person's settings, and what was shown last, are kept: `gizmol` in the platform's folder
/// for settings. A browser keeps none from one visit to the next.
pub fn settings_folder() -> Option<PathBuf> {
    #[cfg(not(target_arch = "wasm32"))]
    return dirs::config_dir().map(|folder| folder.join("gizmol"));
    #[cfg(target_arch = "wasm32")]
    return None;
}

/// Where what is fetched is kept: `gizmol` in the platform's folder for files that can be had again
/// (`~/.cache`, `~/Library/Caches`, `%LOCALAPPDATA%`), or in the temporary one. In a browser, what
/// is fetched is given under this folder's name, until the page is closed.
pub fn fetched_folder() -> PathBuf {
    #[cfg(not(target_arch = "wasm32"))]
    return dirs::cache_dir()
        .unwrap_or_else(std::env::temp_dir)
        .join("gizmol");
    #[cfg(target_arch = "wasm32")]
    return PathBuf::from("fetched");
}

/// The person's folder for pictures, else their home: none in a browser, whose downloads go where it
/// puts them.
pub fn pictures_folder() -> Option<PathBuf> {
    #[cfg(not(target_arch = "wasm32"))]
    return dirs::picture_dir().or_else(dirs::home_dir);
    #[cfg(target_arch = "wasm32")]
    return None;
}

/// Writes `bytes` into the file at `path`, whole or not at all: under another name until they are all
/// there. A browser downloads them, as a file of the same name.
pub fn write(path: &Path, bytes: &[u8]) -> Result<(), String> {
    let said = |e: std::io::Error| format!("{}: {e}", path.display());
    #[cfg(target_arch = "wasm32")]
    return browser::download(path, bytes).map_err(said);
    #[cfg(not(target_arch = "wasm32"))]
    {
        let name = path.file_name().unwrap_or_default().to_string_lossy();
        let part = path.with_file_name(format!(".{name}-{}", std::process::id()));
        let written = std::fs::write(&part, bytes).and_then(|()| std::fs::rename(&part, path));
        if written.is_err() {
            std::fs::remove_file(&part).ok();
        }
        written.map_err(said)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn work_is_done_and_what_came_of_it_is_taken() {
        let pending = Pending::work(|| 6 * 7);
        while !pending.is_done() {
            std::thread::yield_now();
        }
        assert_eq!(pending.finish().ok(), Some(42));
        let stopped = Pending::work(|| -> u8 { panic!("on purpose, in a test") });
        assert!(stopped.finish().is_err());
    }

    #[test]
    fn a_file_is_written_whole_in_its_place() {
        let folder = std::env::temp_dir().join(format!("gizmol-host-{}", std::process::id()));
        std::fs::create_dir_all(&folder).expect("a folder");
        let path = folder.join("written.txt");
        write(&path, b"first").expect("written");
        write(&path, b"second").expect("written again");
        assert_eq!(std::fs::read(&path).expect("there"), b"second");
        let names: Vec<_> = std::fs::read_dir(&folder)
            .expect("listed")
            .flatten()
            .collect();
        assert_eq!(names.len(), 1, "nothing else is left");
        assert!(write(&folder.join("no such folder").join("x"), b"x").is_err());
        std::fs::remove_dir_all(&folder).ok();
    }
}
