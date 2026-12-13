//! Work shared among the machine's threads.

use std::sync::atomic::{AtomicUsize, Ordering};

/// `work` of each of `0..count`, in order, shared among the machine's threads: each takes the next
/// few when it is done with its last.
pub(crate) fn in_parallel<T: Send>(count: usize, work: impl Fn(usize) -> T + Sync) -> Vec<T> {
    in_parallel_on(threads(), count, work)
}

/// The same shared among `threads` of them, for work that goes on behind what someone looks at.
pub(crate) fn in_parallel_on<T: Send>(
    threads: usize,
    count: usize,
    work: impl Fn(usize) -> T + Sync,
) -> Vec<T> {
    let threads = threads.min(count).max(1);
    // (by this thread alone, where there is one: no other is started, and a browser starts none)
    if threads == 1 {
        return (0..count).map(work).collect();
    }
    let few = (count / (threads * 8)).max(1);
    let next = AtomicUsize::new(0);
    let take = || {
        let mut done = Vec::new();
        loop {
            let first = next.fetch_add(few, Ordering::Relaxed);
            if first >= count {
                return done;
            }
            let made: Vec<T> = (first..(first + few).min(count)).map(&work).collect();
            done.push((first, made));
        }
    };
    let mut parts: Vec<(usize, Vec<T>)> = std::thread::scope(|scope| {
        let threads: Vec<_> = (0..threads).map(|_| scope.spawn(take)).collect();
        threads
            .into_iter()
            .flat_map(|thread| match thread.join() {
                Ok(done) => done,
                Err(panic) => std::panic::resume_unwind(panic),
            })
            .collect()
    });
    parts.sort_by_key(|&(first, _)| first);
    parts.into_iter().flat_map(|(_, made)| made).collect()
}

/// How many threads the machine runs at once: one in a browser, which does not say.
pub(crate) fn threads() -> usize {
    std::thread::available_parallelism().map_or(1, usize::from)
}
