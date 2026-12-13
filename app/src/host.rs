//! What gizmol asks of what it runs on: a computer, or a browser (ROADMAP 1.3), which has no files of
//! its own and starts no threads.
//!
//! Work that would keep the window from drawing is a [`Pending`]: a surface made, an entry fetched, a
//! picture drawn, a run measured. The view asks each frame whether it is done, and takes what came of
//! it then. On a computer it goes on on a thread of its own; in a browser it is done at once, for now.

use std::any::Any;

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
}
