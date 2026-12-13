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

/// `work` done by each of the machine's threads at once, which share what there is to do between them;
/// by this one alone where there is one: a browser starts none.
pub(crate) fn on_each_thread(work: impl Fn() + Sync) {
    match threads() {
        1 => work(),
        threads => std::thread::scope(|scope| {
            for _ in 0..threads {
                scope.spawn(&work);
            }
        }),
    }
}

/// How many threads the machine runs at once: one in a browser, which does not say.
pub(crate) fn threads() -> usize {
    std::thread::available_parallelism().map_or(1, usize::from)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn each_thread_works_and_what_there_is_is_done_once() {
        let (next, began) = (AtomicUsize::new(0), AtomicUsize::new(0));
        let done: Vec<AtomicUsize> = (0..1000).map(|_| AtomicUsize::new(0)).collect();
        on_each_thread(|| {
            began.fetch_add(1, Ordering::Relaxed);
            while let Some(one) = done.get(next.fetch_add(1, Ordering::Relaxed)) {
                one.fetch_add(1, Ordering::Relaxed);
            }
        });
        assert_eq!(began.into_inner(), threads());
        assert!(done.iter().all(|one| one.load(Ordering::Relaxed) == 1));
    }
}
