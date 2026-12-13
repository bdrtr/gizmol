//! The page's workers: the same program, started again where a browser lets it do what a page cannot,
//! or should not while it draws. One reads a run too large for the page, a piece at a time
//! ([`run`]); another makes what takes long, while the page goes on: surfaces, and a film's coding
//! ([`making`]).
//!
//! The page asks ([`ask`]); a worker answers ([`serve`]). What they say to each other is a JavaScript
//! object with its `kind` and the `id` of what it is about; each module lists its own. The arrays in
//! it are handed over, not copied ([`handed`]). A worker that cannot be begun, or breaks, answers
//! what was asked of it with `failed` (`id`, `why`), and is begun again when it is asked something
//! next.

mod making;
mod run;

use std::cell::RefCell;
use std::collections::HashMap;
use std::sync::atomic::{AtomicU32, Ordering};

use js_sys::{Array, ArrayBuffer, Function, Object, Promise, Reflect};
use wasm_bindgen::prelude::*;
use wasm_bindgen::JsCast;
use wasm_bindgen_futures::JsFuture;
use web_sys::{
    DedicatedWorkerGlobalScope, ErrorEvent, MessageEvent, Worker, WorkerOptions, WorkerType,
};

use super::said;

pub use making::{around, code, map_lines, map_surface};
pub use run::open_run;

/// Which of the page's workers.
#[derive(Clone, Copy, PartialEq)]
enum Which {
    /// The one that reads runs, and does nothing else: the frames it sends are not kept waiting.
    Reader,
    /// The one that makes what takes long.
    Maker,
}

thread_local! {
    /// The page's workers, once they are begun.
    static WORKERS: RefCell<[Option<Worker>; 2]> = const { RefCell::new([None, None]) };
    /// What is told the answer to each question asked, and which worker was asked it.
    static ANSWERS: RefCell<HashMap<u32, (Which, Function)>> = RefCell::new(HashMap::new());
}

/// The number of the next question asked, or run opened.
static NEXT: AtomicU32 = AtomicU32::new(1);

/// Whether this is a worker, and not the page.
pub fn is_worker() -> bool {
    js_sys::global().is_instance_of::<DedicatedWorkerGlobalScope>()
}

/// A number for what is asked that no other has.
fn number() -> u32 {
    NEXT.fetch_add(1, Ordering::Relaxed)
}

/// Asks worker `which` what `kind` with `more`, about `id`, and waits for the answer: what the worker
/// said, or why it said nothing.
async fn ask(
    which: Which,
    id: u32,
    kind: &str,
    more: &[(&str, JsValue)],
) -> Result<JsValue, String> {
    let told = Promise::new(&mut |answer, _| {
        ANSWERS.with(|answers| answers.borrow_mut().insert(id, (which, answer)));
    });
    if let Err(why) = tell(which, &message(kind, id, more)) {
        ANSWERS.with(|answers| answers.borrow_mut().remove(&id));
        return Err(why);
    }
    let answer = JsFuture::from(told).await.map_err(|e| said(&e))?;
    match get(&answer, "why").as_string() {
        Some(why) => Err(why),
        None => Ok(answer),
    }
}

/// Tells worker `which` `what`, beginning it if it is not yet.
fn tell(which: Which, what: &JsValue) -> Result<(), String> {
    WORKERS.with(|workers| {
        let mut workers = workers.borrow_mut();
        let worker = &mut workers[which as usize];
        if worker.is_none() {
            *worker = Some(begin(which)?);
        }
        let worker = worker.as_ref().expect("begun");
        worker
            .post_message_with_transfer(what, &handed(what))
            .map_err(|e| said(&e))
    })
}

/// What a message hands over: the buffers of the arrays in it, which are then the receiver's and no
/// longer the sender's. Each is made for the message, a copy of what it holds; never this program's
/// own memory, which is not given away.
fn handed(said: &JsValue) -> Array {
    let own = wasm_bindgen::memory()
        .unchecked_into::<js_sys::WebAssembly::Memory>()
        .buffer();
    let values = Object::values(said.unchecked_ref());
    let arrays = values.iter().filter(ArrayBuffer::is_view);
    let buffers = arrays.map(|array| get(&array, "buffer"));
    let is_handed =
        |buffer: &JsValue| buffer.is_instance_of::<ArrayBuffer>() && !Object::is(buffer, &own);
    buffers.filter(is_handed).collect()
}

/// Worker `which`, begun: `worker.js` beside the page, which starts the program again.
fn begin(which: Which) -> Result<Worker, String> {
    let options = WorkerOptions::new();
    options.set_type(WorkerType::Module);
    let begun = Worker::new_with_options("worker.js", &options).map_err(|e| said(&e))?;
    let heard = Closure::<dyn FnMut(MessageEvent)>::new(|event: MessageEvent| heard(&event.data()));
    begun.set_onmessage(Some(heard.as_ref().unchecked_ref()));
    let broke = Closure::<dyn FnMut(ErrorEvent)>::new(move |event: ErrorEvent| {
        broke(which, format!("the worker broke: {}", event.message()));
    });
    begun.set_onerror(Some(broke.as_ref().unchecked_ref()));
    // (for as long as the page is open)
    heard.forget();
    broke.forget();
    Ok(begun)
}

/// What a worker said, to the page.
fn heard(said: &JsValue) {
    let id = get(said, "id").as_f64().unwrap_or(0.0) as u32;
    if get(said, "kind").as_string().as_deref() == Some("frame") {
        return run::sent(id, said);
    }
    let answer = ANSWERS.with(|answers| answers.borrow_mut().remove(&id));
    if let Some((_, answer)) = answer {
        answer.call1(&JsValue::NULL, said).ok();
    }
}

/// Worker `which` broke, or could not be begun, for `why`: what it was asked is answered so, and it is
/// begun again when it is asked something next.
fn broke(which: Which, why: String) {
    WORKERS.with(|workers| {
        if let Some(worker) = workers.borrow_mut()[which as usize].take() {
            worker.terminate();
        }
    });
    match which {
        Which::Reader => run::broke(),
        Which::Maker => making::broke(),
    }
    let asked: Vec<(u32, Function)> = ANSWERS.with(|answers| {
        let mut answers = answers.borrow_mut();
        let of_it: Vec<u32> = answers
            .iter()
            .filter(|(_, (w, _))| *w == which)
            .map(|(id, _)| *id)
            .collect();
        of_it
            .into_iter()
            .filter_map(|id| Some((id, answers.remove(&id)?.1)))
            .collect()
    });
    for (id, answer) in asked {
        let failed = message("failed", id, &[("why", why.as_str().into())]);
        answer.call1(&JsValue::NULL, &failed).ok();
    }
}

/// Has the worker answer the page from now on: called where the program begins, in a worker.
pub fn serve() {
    let scope: DedicatedWorkerGlobalScope = js_sys::global().unchecked_into();
    let asked =
        Closure::<dyn FnMut(MessageEvent)>::new(|event: MessageEvent| answer(&event.data()));
    scope.set_onmessage(Some(asked.as_ref().unchecked_ref()));
    // (for as long as the worker is)
    asked.forget();
}

/// A worker's answer to what the page asked, or why there is none.
type Answer = Result<JsValue, String>;

/// A worker's answer to what the page `asked`.
fn answer(asked: &JsValue) {
    let id = get(asked, "id").as_f64().unwrap_or(0.0) as u32;
    let answered = match get(asked, "kind").as_string().as_deref() {
        Some("open") => run::open(id, asked),
        Some("frame") => run::frame(id, asked),
        Some("around") => making::make_around(id, asked),
        Some("map") => return making::keep_map(id, asked),
        Some("forget") => return making::forget_map(id),
        Some("contour") => making::make_contour(id, asked),
        Some("code") => making::make_code(id, asked),
        _ => return,
    };
    let said = answered.unwrap_or_else(|why| message("failed", id, &[("why", why.into())]));
    let scope: DedicatedWorkerGlobalScope = js_sys::global().unchecked_into();
    scope.post_message_with_transfer(&said, &handed(&said)).ok();
}

/// A message of `kind` about `id`, with `more`, whose keys are others.
fn message(kind: &str, id: u32, more: &[(&str, JsValue)]) -> JsValue {
    debug_assert!(more.iter().all(|(key, _)| !["kind", "id"].contains(key)));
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
