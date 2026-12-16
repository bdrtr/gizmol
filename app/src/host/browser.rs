//! What gizmol asks of a browser: the network, its file dialog, the files dropped on the page, a
//! download for each file written, and what the page's address asks to be shown (`?open=4hhb`).
//!
//! The files it has are those it was given (`gizmol_core::files`), under their own names, as the
//! page has them: read whole; but a run larger than a page should keep ([`WHOLE`]), whose frames a
//! worker of the page's reads as they are asked for. Another makes surfaces, while the page goes on
//! (`host/browser/worker.rs`).

use std::io;
use std::path::{Path, PathBuf};
use std::sync::{Mutex, PoisonError};

use js_sys::{Array, Promise, Uint8Array};
use wasm_bindgen::prelude::*;
use wasm_bindgen::JsCast;
use wasm_bindgen_futures::JsFuture;
use web_sys::{Blob, Document, File, FileList, HtmlAnchorElement, HtmlInputElement, Response, Url};

mod worker;

pub use worker::{around, code, is_worker, map_lines, map_surface, serve};

/// The most bytes a run's file is read whole of, onto the page: a larger one is read a frame at a time
/// by the page's worker. A browser lets a page have a few gigabytes; the frames shown, and what is
/// worked out of them, take the more.
const WHOLE: f64 = 256.0 * 1024.0 * 1024.0;

/// Why a server sent nothing.
pub enum Failed {
    /// It answered with this status.
    Status(u16),
    /// It could not be asked, or did not answer: the network, or a server that does not let pages of
    /// other sites ask it (CORS).
    Unasked(String),
}

/// Lets `time` go by, for what awaits it.
pub async fn pause(time: std::time::Duration) {
    let mut after = |done: js_sys::Function, _: js_sys::Function| {
        let set = web_sys::window().map(|window| {
            let ms = time.as_millis().min(i32::MAX as u128) as i32;
            window.set_timeout_with_callback_and_timeout_and_arguments_0(&done, ms)
        });
        if !matches!(set, Some(Ok(_))) {
            let _ = done.call0(&JsValue::NULL);
        }
    };
    let _ = JsFuture::from(Promise::new(&mut after)).await;
}

/// What the server at `address` sends.
pub async fn get(address: &str) -> Result<Vec<u8>, Failed> {
    let unasked = |e: JsValue| Failed::Unasked(said(&e));
    let window = web_sys::window().ok_or_else(|| Failed::Unasked("no window".into()))?;
    let answer = JsFuture::from(window.fetch_with_str(address)).await;
    let answer: Response = answer.map_err(unasked)?.dyn_into().map_err(unasked)?;
    if !answer.ok() {
        return Err(Failed::Status(answer.status()));
    }
    let body = JsFuture::from(answer.array_buffer().map_err(unasked)?).await;
    Ok(Uint8Array::new(&body.map_err(unasked)?).to_vec())
}

/// How many bytes there are at `address`, or 0 where its server does not say.
pub async fn size(address: &str) -> Result<u64, Failed> {
    let unasked = |e: JsValue| Failed::Unasked(said(&e));
    let window = web_sys::window().ok_or_else(|| Failed::Unasked("no window".into()))?;
    let asked = web_sys::RequestInit::new();
    asked.set_method("HEAD");
    let answer = JsFuture::from(window.fetch_with_str_and_init(address, &asked)).await;
    let answer: Response = answer.map_err(unasked)?.dyn_into().map_err(unasked)?;
    if !answer.ok() {
        return Err(Failed::Status(answer.status()));
    }
    let length = answer.headers().get("content-length").ok().flatten();
    Ok(length.and_then(|length| length.parse().ok()).unwrap_or(0))
}

/// The files chosen in the browser's dialog, given to gizmol under their names; none if it was
/// closed. Several, if `several`.
pub async fn choose(several: bool) -> Option<Vec<PathBuf>> {
    let document = document()?;
    let input: HtmlInputElement = document.create_element("input").ok()?.dyn_into().ok()?;
    input.set_type("file");
    input.set_multiple(several);
    input.style().set_property("display", "none").ok()?;
    document.body()?.append_child(&input).ok()?;
    // Either is the end of it: a file chosen, or the dialog closed.
    let closed = Promise::new(&mut |done, _| {
        input.add_event_listener_with_callback("change", &done).ok();
        input.add_event_listener_with_callback("cancel", &done).ok();
    });
    input.click();
    JsFuture::from(closed).await.ok();
    input.remove();
    let chosen = given(input.files()?).await;
    (!chosen.is_empty()).then_some(chosen)
}

/// Files dropped on the page, given to gizmol, until they are asked for.
static ARRIVED: Mutex<Vec<PathBuf>> = Mutex::new(Vec::new());

/// Has the files dropped on the page from now on given to gizmol, for [`arrived`] to have them.
pub fn take_drops() {
    let Some(document) = document() else {
        return;
    };
    // A page takes what is dropped only where it said, while it was dragged over it, that it would.
    let over = Closure::<dyn FnMut(web_sys::DragEvent)>::new(|event: web_sys::DragEvent| {
        event.prevent_default()
    });
    let dropped = Closure::<dyn FnMut(web_sys::DragEvent)>::new(|event: web_sys::DragEvent| {
        event.prevent_default();
        let Some(files) = event.data_transfer().and_then(|moved| moved.files()) else {
            return;
        };
        wasm_bindgen_futures::spawn_local(async move {
            let paths = given(files).await;
            ARRIVED
                .lock()
                .unwrap_or_else(PoisonError::into_inner)
                .extend(paths);
        });
    });
    document
        .add_event_listener_with_callback("dragover", over.as_ref().unchecked_ref())
        .ok();
    document
        .add_event_listener_with_callback("drop", dropped.as_ref().unchecked_ref())
        .ok();
    // (for as long as the page is open)
    over.forget();
    dropped.forget();
}

/// The files dropped on the page since it was last asked, if some were.
pub fn arrived() -> Option<Vec<PathBuf>> {
    let mut arrived = ARRIVED.lock().unwrap_or_else(PoisonError::into_inner);
    (!arrived.is_empty()).then(|| std::mem::take(&mut *arrived))
}

/// What the page's address asks to be shown: each `open=` of it, `4hhb` in `?open=4hhb`.
pub fn asked_to_open() -> Vec<String> {
    let search = web_sys::window().and_then(|window| window.location().search().ok());
    let search = search.unwrap_or_default();
    let asked = search.trim_start_matches('?').split('&');
    let asked = asked.filter_map(|pair| pair.strip_prefix("open="));
    asked
        .filter(|id| !id.is_empty())
        .map(String::from)
        .collect()
}

/// Has the browser download `bytes` as a file of the name of the one at `path`.
pub fn download(path: &Path, bytes: &[u8]) -> io::Result<()> {
    let failed = |e: JsValue| io::Error::other(said(&e));
    let name = path.file_name().unwrap_or_default().to_string_lossy();
    let document = document().ok_or_else(|| io::Error::other("no page"))?;
    let blob =
        Blob::new_with_u8_array_sequence(&Array::of1(&Uint8Array::from(bytes))).map_err(failed)?;
    let address = Url::create_object_url_with_blob(&blob).map_err(failed)?;
    let link: HtmlAnchorElement = document
        .create_element("a")
        .map_err(failed)?
        .unchecked_into();
    link.set_href(&address);
    link.set_download(&name);
    link.click();
    // Let go of the bytes once the download has them: a minute is long enough.
    let let_go = Closure::once_into_js(move || {
        Url::revoke_object_url(&address).ok();
    });
    let window = web_sys::window().ok_or_else(|| io::Error::other("no window"))?;
    window
        .set_timeout_with_callback_and_timeout_and_arguments_0(let_go.unchecked_ref(), 60_000)
        .map_err(failed)?;
    Ok(())
}

/// The page's document.
fn document() -> Option<Document> {
    web_sys::window()?.document()
}

/// `files`, each given to gizmol under its name: the paths they can be read at.
async fn given(files: FileList) -> Vec<PathBuf> {
    let mut paths = Vec::new();
    for k in 0..files.length() {
        let Some(file) = files.get(k) else {
            continue;
        };
        let path = PathBuf::from(file.name());
        if is_read_elsewhere(&path, &file) {
            worker::open_run(&path, file).await;
            paths.push(path);
            continue;
        }
        let Ok(bytes) = JsFuture::from(file.array_buffer()).await else {
            continue;
        };
        gizmol_core::files::give(path.clone(), Uint8Array::new(&bytes).to_vec());
        paths.push(path);
    }
    paths
}

/// Whether the run in `file`, given as `path`, is read by the page's worker: one larger than
/// [`WHOLE`], of a format whose frames are read where they are, as a gzipped file's are not.
fn is_read_elsewhere(path: &Path, file: &File) -> bool {
    let gzipped = path
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("gz"));
    file.size() > WHOLE && !gzipped && gizmol_core::formats::motion_for_path(path).is_some()
}

/// What a browser's error says.
fn said(e: &JsValue) -> String {
    match e.dyn_ref::<js_sys::Error>() {
        Some(e) => e.message().into(),
        None => e.as_string().unwrap_or_else(|| format!("{e:?}")),
    }
}
