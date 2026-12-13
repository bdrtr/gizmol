//! A run too large for the page, read by a worker of the page's: the same program, started again
//! where a browser lets one read a file a piece at a time (`FileReaderSync`), which a page cannot.
//! Each frame the page asks for is read there, by the reader a computer would read it with, and
//! sent to the page, whose frames have it once it is there (`gizmol_core::frames::Source::is_there`).
//!
//! The page asks ([`open_run`], [`Elsewhere`]); the worker answers ([`serve`]). What they say to each
//! other is a JavaScript object with its `kind`:
//!
//! - `open` (`id`, `path`, `file`): the worker opens the run in the file, as gizmol opens one at
//!   that path, and says `opened` (`id`, `count`, `atoms`, `first`), or `failed` (`id`, `why`);
//! - `frame` (`id`, `k`): it reads frame `k`, and says `frame` (`id`, `k`, and `frame` or `why`).

use std::cell::RefCell;
use std::collections::{HashMap, VecDeque};
use std::io;
use std::path::Path;
use std::sync::atomic::{AtomicU32, Ordering};
use std::sync::{Arc, Mutex, MutexGuard, PoisonError};

use gizmol_core::files::{self, ReadAt};
use gizmol_core::formats::{self, Run};
use gizmol_core::frames::Source;
use gizmol_core::{Filling, Frame, UnitCell};
use js_sys::{Float64Array, Function, Object, Promise, Reflect, Uint8Array};
use wasm_bindgen::prelude::*;
use wasm_bindgen::JsCast;
use wasm_bindgen_futures::JsFuture;
use web_sys::{
    DedicatedWorkerGlobalScope, File, FileReaderSync, MessageEvent, Worker, WorkerOptions,
    WorkerType,
};

use super::said;

/// The bytes of positions sent and not had yet, at most, though never fewer than [`FEWEST`] frames:
/// those read ahead, those a plot's measuring asked for, and some asked for and passed by.
const SENT: usize = 64 << 20;
const FEWEST: usize = 4;

thread_local! {
    /// The page's worker, once it is begun.
    static WORKER: RefCell<Option<Worker>> = const { RefCell::new(None) };
    /// What is told the answer to each run being opened.
    static OPENING: RefCell<HashMap<u32, Function>> = RefCell::new(HashMap::new());
}

/// A frame the worker sent, by its run's number and its own: or why it could not be read.
type Sent = ((u32, usize), Result<Frame, String>);

/// The frames the worker sent, by run and frame: until they are had, or a few more are sent.
static SENT_FRAMES: Mutex<VecDeque<Sent>> = Mutex::new(VecDeque::new());
/// The frames asked for and not sent yet.
static ASKED: Mutex<Vec<(u32, usize)>> = Mutex::new(Vec::new());
/// The number of the next run opened.
static NEXT: AtomicU32 = AtomicU32::new(1);

/// Whether this is the worker, and not the page.
pub fn is_worker() -> bool {
    js_sys::global().is_instance_of::<DedicatedWorkerGlobalScope>()
}

/// Has the worker open the run in `file`, as gizmol opens the file at `path`, and has gizmol open
/// it so from now on: its frames read by the worker ([`Elsewhere`]). Or why it cannot be, which gizmol
/// says when it is opened.
pub async fn open_run(path: &Path, file: File) {
    let opened = opened(path, file).await;
    let open: files::Opens = match opened {
        Ok((id, count, atoms, first)) => Arc::new(move || {
            let first = first.clone();
            let frames = Box::new(Elsewhere { id, count, first });
            Ok(Run { atoms, frames })
        }),
        Err(why) => Arc::new(move || Err(why.clone())),
    };
    files::give_run(path, open);
}

/// The worker's answer to opening `file` as `path`: the run's number, how many frames and atoms it
/// has, and its first frame.
async fn opened(path: &Path, file: File) -> Result<(u32, usize, usize, Frame), String> {
    let id = NEXT.fetch_add(1, Ordering::Relaxed);
    let told = Promise::new(&mut |answer, _| {
        OPENING.with(|opening| opening.borrow_mut().insert(id, answer));
    });
    let path = path.to_str().ok_or("its name is not text")?;
    tell(&message(
        "open",
        id,
        &[("path", path.into()), ("file", file.into())],
    ))?;
    let answer = JsFuture::from(told).await.map_err(|e| said(&e))?;
    if let Some(why) = get(&answer, "why").as_string() {
        return Err(why);
    }
    let number = |key| get(&answer, key).as_f64().map(|n| n as usize);
    let (count, atoms) = number("count")
        .zip(number("atoms"))
        .ok_or("the worker said nothing")?;
    let first = frame_of(&get(&answer, "first")).ok_or("the worker sent no first frame")?;
    Ok((id, count.max(1), atoms, first))
}

/// The frames of a run the worker reads: each there once it is sent.
struct Elsewhere {
    id: u32,
    count: usize,
    first: Frame,
}

impl Source for Elsewhere {
    fn count(&self) -> usize {
        self.count
    }

    fn read(&self, k: usize) -> Result<Frame, String> {
        if k == 0 {
            return Ok(self.first.clone());
        }
        let mut sent = sent();
        match sent.iter().position(|(of, _)| *of == (self.id, k)) {
            Some(at) => sent.remove(at).expect("it is there").1,
            None => Err(format!("frame {} is being read", k + 1)),
        }
    }

    fn is_there(&self, k: usize) -> bool {
        k == 0 || sent().iter().any(|(of, _)| *of == (self.id, k))
    }

    fn ask_for(&self, k: usize) {
        let mut waiting = asked();
        if self.is_there(k) || waiting.contains(&(self.id, k)) {
            return;
        }
        waiting.push((self.id, k));
        drop(waiting);
        if tell(&message("frame", self.id, &[("k", (k as f64).into())])).is_err() {
            asked().retain(|of| *of != (self.id, k));
        }
    }
}

fn sent() -> MutexGuard<'static, VecDeque<Sent>> {
    SENT_FRAMES.lock().unwrap_or_else(PoisonError::into_inner)
}

fn asked() -> MutexGuard<'static, Vec<(u32, usize)>> {
    ASKED.lock().unwrap_or_else(PoisonError::into_inner)
}

/// Tells the worker `what`, beginning it if it is not yet.
fn tell(what: &JsValue) -> Result<(), String> {
    WORKER.with(|worker| {
        let mut worker = worker.borrow_mut();
        if worker.is_none() {
            let options = WorkerOptions::new();
            options.set_type(WorkerType::Module);
            let begun = Worker::new_with_options("worker.js", &options).map_err(|e| said(&e))?;
            let heard =
                Closure::<dyn FnMut(MessageEvent)>::new(|event: MessageEvent| heard(&event.data()));
            begun.set_onmessage(Some(heard.as_ref().unchecked_ref()));
            // (for as long as the page is open)
            heard.forget();
            *worker = Some(begun);
        }
        let worker = worker.as_ref().expect("begun");
        worker.post_message(what).map_err(|e| said(&e))
    })
}

/// What the worker said, to the page.
fn heard(said: &JsValue) {
    let id = get(said, "id").as_f64().unwrap_or(0.0) as u32;
    match get(said, "kind").as_string().as_deref() {
        Some("opened" | "failed") => {
            let answer = OPENING.with(|opening| opening.borrow_mut().remove(&id));
            if let Some(answer) = answer {
                answer.call1(&JsValue::NULL, said).ok();
            }
        }
        Some("frame") => {
            let k = get(said, "k").as_f64().unwrap_or(0.0) as usize;
            let frame = match get(said, "why").as_string() {
                Some(why) => Err(why),
                None => frame_of(&get(said, "frame"))
                    .ok_or_else(|| "the worker sent no frame".to_string()),
            };
            asked().retain(|of| *of != (id, k));
            let mut sent = sent();
            sent.push_back(((id, k), frame));
            let bytes =
                |(_, frame): &Sent| frame.as_ref().map_or(0, |f| size_of_val(&f.positions[..]));
            while sent.len() > FEWEST && sent.iter().map(bytes).sum::<usize>() > SENT {
                sent.pop_front();
            }
        }
        _ => {}
    }
}

thread_local! {
    /// The files the page gave the worker, by the number of their run.
    static FILES: RefCell<HashMap<u32, File>> = RefCell::new(HashMap::new());
    /// The runs the worker opened, by their number.
    static RUNS: RefCell<HashMap<u32, Box<dyn Source>>> = RefCell::new(HashMap::new());
}

/// Has the worker answer the page from now on: called where the program begins, in the worker.
pub fn serve() {
    let scope: DedicatedWorkerGlobalScope = js_sys::global().unchecked_into();
    let asked =
        Closure::<dyn FnMut(MessageEvent)>::new(|event: MessageEvent| answer(&event.data()));
    scope.set_onmessage(Some(asked.as_ref().unchecked_ref()));
    // (for as long as the worker is)
    asked.forget();
}

/// The worker's answer to what the page asked.
fn answer(asked: &JsValue) {
    let id = get(asked, "id").as_f64().unwrap_or(0.0) as u32;
    let said = match get(asked, "kind").as_string().as_deref() {
        Some("open") => match open(id, asked) {
            Ok(said) => said,
            Err(why) => message("failed", id, &[("why", why.into())]),
        },
        Some("frame") => {
            let k = get(asked, "k").as_f64().unwrap_or(0.0) as usize;
            let read = RUNS.with(|runs| match runs.borrow().get(&id) {
                Some(run) if k < run.count() => run.read(k),
                _ => Err(format!("there is no frame {}", k + 1)),
            });
            let (key, value) = match read {
                Ok(frame) => ("frame", frame_js(&frame)),
                Err(why) => ("why", why.into()),
            };
            message("frame", id, &[("k", (k as f64).into()), (key, value)])
        }
        _ => return,
    };
    let scope: DedicatedWorkerGlobalScope = js_sys::global().unchecked_into();
    scope.post_message(&said).ok();
}

/// Opens the run the page asked for as `id`, and what to tell it.
fn open(id: u32, asked: &JsValue) -> Result<JsValue, String> {
    let path = get(asked, "path").as_string().ok_or("no path")?;
    let file: File = get(asked, "file").dyn_into().map_err(|_| "no file")?;
    let size = file.size() as u64;
    FILES.with(|files| files.borrow_mut().insert(id, file));
    files::give_reader(&path, Arc::new(Piece { id, size }));
    let run = formats::run(Path::new(&path)).map_err(|e| e.to_string())?;
    let first = run.frames.read(0)?;
    let said = message(
        "opened",
        id,
        &[
            ("count", (run.frames.count() as f64).into()),
            ("atoms", (run.atoms as f64).into()),
            ("first", frame_js(&first)),
        ],
    );
    RUNS.with(|runs| runs.borrow_mut().insert(id, run.frames));
    Ok(said)
}

/// A file the page gave the worker, read a piece at a time.
struct Piece {
    id: u32,
    size: u64,
}

impl ReadAt for Piece {
    fn size(&self) -> u64 {
        self.size
    }

    fn read_at(&self, start: u64, piece: &mut [u8]) -> io::Result<()> {
        let failed = |e: JsValue| io::Error::other(said(&e));
        let file = FILES.with(|files| files.borrow().get(&self.id).cloned());
        let file = file.ok_or_else(|| io::Error::other("the file is gone"))?;
        let end = start + piece.len() as u64;
        let blob = file
            .slice_with_f64_and_f64(start as f64, end as f64)
            .map_err(failed)?;
        let bytes = FileReaderSync::new()
            .map_err(failed)?
            .read_as_array_buffer(&blob)
            .map_err(failed)?;
        let bytes = Uint8Array::new(&bytes);
        if bytes.length() as usize != piece.len() {
            return Err(io::ErrorKind::UnexpectedEof.into());
        }
        bytes.copy_to(piece);
        Ok(())
    }
}

/// A message of `kind` about run `id`, with `more`.
fn message(kind: &str, id: u32, more: &[(&str, JsValue)]) -> JsValue {
    let said = Object::new();
    set(&said, "kind", &kind.into());
    set(&said, "id", &(id as f64).into());
    for (key, value) in more {
        set(&said, key, value);
    }
    said.into()
}

fn set(on: &Object, key: &str, value: &JsValue) {
    Reflect::set(on, &key.into(), value).ok();
}

fn get(of: &JsValue, key: &str) -> JsValue {
    Reflect::get(of, &key.into()).unwrap_or(JsValue::UNDEFINED)
}

/// `frame`, as it is sent.
fn frame_js(frame: &Frame) -> JsValue {
    let sent = Object::new();
    set(&sent, "comment", &frame.comment.as_str().into());
    set(
        &sent,
        "positions",
        &Float64Array::from(frame.positions.as_flattened()).into(),
    );
    if let Some(time) = frame.time {
        set(&sent, "time", &time.into());
    }
    if let Some(cell) = frame.cell {
        let numbers: Vec<f64> = cell
            .edges
            .iter()
            .flatten()
            .chain(&cell.corner)
            .copied()
            .collect();
        set(&sent, "cell", &Float64Array::from(&numbers[..]).into());
        let filling = match cell.filling {
            Filling::Box => "box",
            Filling::Compact => "compact",
            Filling::Crystal => "crystal",
        };
        set(&sent, "filling", &filling.into());
    }
    if let Some(unsmoothed) = &frame.unsmoothed {
        set(
            &sent,
            "unsmoothed",
            &Float64Array::from(unsmoothed.as_flattened()).into(),
        );
    }
    sent.into()
}

/// The frame `sent` is.
fn frame_of(sent: &JsValue) -> Option<Frame> {
    let places = |key| -> Option<Vec<[f64; 3]>> {
        let numbers: Float64Array = get(sent, key).dyn_into().ok()?;
        let numbers = numbers.to_vec();
        Some(numbers.as_chunks::<3>().0.to_vec())
    };
    let cell = get(sent, "cell")
        .dyn_into::<Float64Array>()
        .ok()
        .map(|n| n.to_vec());
    let cell = cell.filter(|n| n.len() == 12).map(|n| UnitCell {
        edges: [[n[0], n[1], n[2]], [n[3], n[4], n[5]], [n[6], n[7], n[8]]],
        corner: [n[9], n[10], n[11]],
        filling: match get(sent, "filling").as_string().as_deref() {
            Some("compact") => Filling::Compact,
            Some("crystal") => Filling::Crystal,
            _ => Filling::Box,
        },
    });
    Some(Frame {
        comment: get(sent, "comment").as_string().unwrap_or_default(),
        positions: places("positions")?,
        time: get(sent, "time").as_f64(),
        cell,
        unsmoothed: places("unsmoothed"),
    })
}
