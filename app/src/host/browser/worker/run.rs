//! A run too large for the page, read by the page's reader: a worker, where a browser lets one read a
//! file a piece at a time (`FileReaderSync`), which a page cannot. Each frame the page asks for is
//! read there, by the reader a computer would read it with, and sent to the page, whose frames have it
//! once it is there (`gizmol_core::frames::Source::is_there`).
//!
//! - `open` (`id`, `path`, `file`): the worker opens the run in the file, as gizmol opens one at that
//!   path, and says `opened` (`id`, `count`, `atoms`, `first`);
//! - `frame` (`id`, `k`): it reads frame `k`, and says `frame` (`id`, `k`, and `frame` or `why`).

use std::cell::RefCell;
use std::collections::{HashMap, VecDeque};
use std::io;
use std::path::Path;
use std::sync::{Arc, Mutex, MutexGuard, PoisonError};

use gizmol_core::files::{self, ReadAt};
use gizmol_core::formats::{self, Run};
use gizmol_core::frames::Source;
use gizmol_core::{Filling, Frame, UnitCell};
use js_sys::{Float64Array, Object, Uint8Array};
use wasm_bindgen::prelude::*;
use wasm_bindgen::JsCast;
use web_sys::{File, FileReaderSync};

use super::{ask, get, message, number, said, set, tell, Answer, Which};

/// The bytes of positions sent and not had yet, at most, though never fewer than [`FEWEST`] frames:
/// those read ahead, those a plot's measuring asked for, and some asked for and passed by.
const SENT: usize = 64 << 20;
const FEWEST: usize = 4;

/// A frame the reader sent, by its run's number and its own: or why it could not be read.
type Sent = ((u32, usize), Result<Frame, String>);

/// The frames the reader sent, by run and frame: until they are had, or a few more are sent.
static SENT_FRAMES: Mutex<VecDeque<Sent>> = Mutex::new(VecDeque::new());
/// The frames asked for and not sent yet.
static ASKED: Mutex<Vec<(u32, usize)>> = Mutex::new(Vec::new());

/// Has the reader open the run in `file`, as gizmol opens the file at `path`, and has gizmol open
/// it so from now on: its frames read by the reader ([`Elsewhere`]). Or why it cannot be, which gizmol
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

/// The reader's answer to opening `file` as `path`: the run's number, how many frames and atoms it
/// has, and its first frame.
async fn opened(path: &Path, file: File) -> Result<(u32, usize, usize, Frame), String> {
    let id = number();
    let path = path.to_str().ok_or("its name is not text")?;
    let more = [("path", path.into()), ("file", file.into())];
    let answer = ask(Which::Reader, id, "open", &more).await?;
    let number = |key| get(&answer, key).as_f64().map(|n| n as usize);
    let (count, atoms) = number("count")
        .zip(number("atoms"))
        .ok_or("the worker said nothing")?;
    let first = frame_of(&get(&answer, "first")).ok_or("the worker sent no first frame")?;
    Ok((id, count.max(1), atoms, first))
}

/// The frames of a run the reader reads: each there once it is sent.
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
        let mut kept = kept();
        match kept.iter().position(|(of, _)| *of == (self.id, k)) {
            Some(at) => kept.remove(at).expect("it is there").1,
            None => Err(format!("frame {} is being read", k + 1)),
        }
    }

    fn is_there(&self, k: usize) -> bool {
        k == 0 || kept().iter().any(|(of, _)| *of == (self.id, k))
    }

    fn ask_for(&self, k: usize) {
        let mut waiting = asked();
        if self.is_there(k) || waiting.contains(&(self.id, k)) {
            return;
        }
        waiting.push((self.id, k));
        drop(waiting);
        let what = message("frame", self.id, &[("k", (k as f64).into())]);
        if tell(Which::Reader, &what).is_err() {
            asked().retain(|of| *of != (self.id, k));
        }
    }
}

fn kept() -> MutexGuard<'static, VecDeque<Sent>> {
    SENT_FRAMES.lock().unwrap_or_else(PoisonError::into_inner)
}

fn asked() -> MutexGuard<'static, Vec<(u32, usize)>> {
    ASKED.lock().unwrap_or_else(PoisonError::into_inner)
}

/// The reader broke: what was asked of it is asked again of the next, which says it has no such run.
pub(super) fn broke() {
    asked().clear();
}

/// A frame of run `id` the reader `said`, to the page.
pub(super) fn sent(id: u32, said: &JsValue) {
    let k = get(said, "k").as_f64().unwrap_or(0.0) as usize;
    let frame = match get(said, "why").as_string() {
        Some(why) => Err(why),
        None => frame_of(&get(said, "frame")).ok_or_else(|| "the worker sent no frame".to_string()),
    };
    asked().retain(|of| *of != (id, k));
    let mut kept = kept();
    kept.push_back(((id, k), frame));
    let bytes = |(_, frame): &Sent| frame.as_ref().map_or(0, |f| size_of_val(&f.positions[..]));
    while kept.len() > FEWEST && kept.iter().map(bytes).sum::<usize>() > SENT {
        kept.pop_front();
    }
}

thread_local! {
    /// The files the page gave the reader, by the number of their run.
    static FILES: RefCell<HashMap<u32, File>> = RefCell::new(HashMap::new());
    /// The runs the reader opened, by their number.
    static RUNS: RefCell<HashMap<u32, Box<dyn Source>>> = RefCell::new(HashMap::new());
}

/// Opens the run the page asked for as `id`, in the reader.
pub(super) fn open(id: u32, asked: &JsValue) -> Answer {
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

/// Reads the frame of run `id` the page asked for, in the reader.
pub(super) fn frame(id: u32, asked: &JsValue) -> Answer {
    let k = get(asked, "k").as_f64().unwrap_or(0.0) as usize;
    let read = RUNS.with(|runs| match runs.borrow().get(&id) {
        Some(run) if k < run.count() => run.read(k),
        _ => Err(format!("there is no frame {}", k + 1)),
    });
    let (key, value) = match read {
        Ok(frame) => ("frame", frame_js(&frame)),
        Err(why) => ("why", why.into()),
    };
    Ok(message(
        "frame",
        id,
        &[("k", (k as f64).into()), (key, value)],
    ))
}

/// A file the page gave the reader, read a piece at a time.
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
