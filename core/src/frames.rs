//! A trajectory's frames: held in memory, as a small file's are, or read from where they are when
//! one is asked for, as the gigabytes a simulation writes have to be.
//!
//! Whoever wants a frame asks [`Frames::at`] for it and cannot tell which it was. What is made of
//! frames — several structures as one, a biological assembly — is frames again ([`Frames::map`],
//! [`Frames::made`]), made when they are asked for where those they are made of are read.
//!
//! In a browser, a run too large for the page is read by another program, a worker of the page's,
//! which sends each frame when it is asked for ([`Source::ask_for`]): until then it cannot be had
//! ([`Frames::is_ready`]), and what shows one waits for it.

use std::collections::VecDeque;
use std::fmt;
use std::sync::{Arc, Condvar, Mutex, MutexGuard, PoisonError};

use crate::Frame;

/// How much of the frames read is kept, bytes, so that the last few are there to be gone back to and
/// drawn in part again; but never fewer than [`FEWEST`].
const KEPT: usize = 64 << 20;
/// The fewest frames kept: the one shown, the one [read ahead](Frames::ahead), and a few to go back
/// to.
const FEWEST: usize = 6;

/// Where frames are read from: a file, or others they are made of.
pub trait Source: Send + Sync {
    /// How many there are: one at least.
    fn count(&self) -> usize;

    /// Reads frame `k`, which there is; or says why it cannot be.
    fn read(&self, k: usize) -> Result<Frame, String>;

    /// Whether frame `k` can be read now: always, but where another program reads the frames (a
    /// page's worker) and has not sent it yet.
    fn is_there(&self, _k: usize) -> bool {
        true
    }

    /// Has frame `k` sent, where another program reads the frames, for [`read`](Self::read) to have it
    /// once it [is there](Self::is_there).
    fn ask_for(&self, _k: usize) {}
}

/// The frames of a trajectory, one at least. A copy of it is the same frames, not others.
#[derive(Clone)]
pub struct Frames(Kind);

#[derive(Clone)]
enum Kind {
    Held(Arc<Vec<Arc<Frame>>>),
    Read(Arc<Reading>),
}

/// Frames read when they are asked for.
struct Reading {
    source: Box<dyn Source>,
    first: Arc<Frame>,
    /// See [`Frames::at_hand`].
    at_hand: Vec<Arc<Frame>>,
    kept: Mutex<Kept>,
    /// Told whenever a frame under way was read, or could not be.
    read: Condvar,
}

#[derive(Default)]
struct Kept {
    /// The frames read last, the latest at the end.
    frames: VecDeque<(usize, Arc<Frame>)>,
    /// Those being read now, by this thread or that.
    under_way: Vec<usize>,
    /// Why a frame asked for could not be read, if one could not.
    fault: Option<String>,
}

impl Frames {
    /// Frames held in memory.
    ///
    /// # Panics
    ///
    /// If there is none.
    pub fn held(frames: Vec<Frame>) -> Frames {
        assert!(!frames.is_empty(), "a trajectory has at least one frame");
        Frames(Kind::Held(Arc::new(
            frames.into_iter().map(Arc::new).collect(),
        )))
    }

    /// Frames read from `source` when they are asked for; or why its first cannot be.
    pub fn read(source: Box<dyn Source>) -> Result<Frames, String> {
        Frames::reading(source, None)
    }

    /// The same, of frames that are each near one of `those`.
    pub(crate) fn read_near(source: Box<dyn Source>, those: &Frames) -> Result<Frames, String> {
        Frames::reading(source, Some(those.at_hand()))
    }

    fn reading(
        source: Box<dyn Source>,
        at_hand: Option<Vec<Arc<Frame>>>,
    ) -> Result<Frames, String> {
        let first = Arc::new(source.read(0)?);
        Ok(Frames(Kind::Read(Arc::new(Reading {
            source,
            at_hand: at_hand.unwrap_or_else(|| vec![first.clone()]),
            first,
            kept: Mutex::default(),
            read: Condvar::new(),
        }))))
    }

    /// How many there are.
    pub fn count(&self) -> usize {
        match &self.0 {
            Kind::Held(frames) => frames.len(),
            Kind::Read(reading) => reading.source.count(),
        }
    }

    /// Frame `k`, read if it is not at hand; or why it cannot be.
    ///
    /// # Panics
    ///
    /// If there is no such frame.
    pub fn get(&self, k: usize) -> Result<Arc<Frame>, String> {
        let reading = match &self.0 {
            Kind::Held(frames) => return Ok(frames[k].clone()),
            Kind::Read(reading) => reading,
        };
        assert!(k < reading.source.count(), "frame {k} is past the last");
        if k == 0 {
            return Ok(reading.first.clone());
        }
        let mut kept = reading.kept();
        loop {
            if let Some(at) = kept.frames.iter().position(|(of, _)| *of == k) {
                let frame = kept.frames.remove(at).expect("it is there");
                kept.frames.push_back(frame.clone());
                return Ok(frame.1);
            }
            if !kept.under_way.contains(&k) {
                break;
            }
            kept = reading
                .read
                .wait(kept)
                .unwrap_or_else(PoisonError::into_inner);
        }
        kept.under_way.push(k);
        // Read with the others free to be had meanwhile: one is drawn while the next is read.
        drop(kept);
        let under_way = UnderWay { reading, k };
        let frame = Arc::new(reading.source.read(k)?);
        let mut kept = reading.kept();
        kept.frames.push_back((k, frame.clone()));
        let size = std::mem::size_of_val(&frame.positions[..]).max(1);
        while kept.frames.len() > (KEPT / size).max(FEWEST) {
            kept.frames.pop_front();
        }
        drop(kept);
        drop(under_way);
        Ok(frame)
    }

    /// Has frame `k` read on a thread of its own, unless it is there or being read: the next of a
    /// run that plays, for [`get`](Self::get) to find it. Where another program reads the frames, it
    /// is asked for it.
    ///
    /// # Panics
    ///
    /// If there is no such frame.
    pub fn ahead(&self, k: usize) {
        assert!(k < self.count(), "frame {k} is past the last");
        let is_wanted = match &self.0 {
            Kind::Held(_) => false,
            Kind::Read(reading) => !self.has(k) && !reading.kept().under_way.contains(&k),
        };
        if is_wanted {
            self.ask_for(k);
        }
        // (in a browser, where gizmol starts no thread, it is read when it is asked for)
        if is_wanted && cfg!(not(target_arch = "wasm32")) {
            let frames = self.clone();
            // (one that cannot be read says so when it is asked for)
            std::thread::spawn(move || drop(frames.get(k)));
        }
    }

    /// Frame `k`, not kept if it has to be read: for what is made of it, which is kept instead.
    ///
    /// # Panics
    ///
    /// If there is no such frame.
    pub(crate) fn once(&self, k: usize) -> Result<Arc<Frame>, String> {
        match &self.0 {
            Kind::Read(reading) if !self.has(k) => {
                assert!(k < reading.source.count(), "frame {k} is past the last");
                reading.source.read(k).map(Arc::new)
            }
            _ => self.get(k),
        }
    }

    /// Frame `k`; where it cannot be read the first, and [`fault`](Self::fault) says why. For what
    /// is drawn of a frame that [`get`](Self::get) had.
    ///
    /// # Panics
    ///
    /// If there is no such frame.
    pub fn at(&self, k: usize) -> Arc<Frame> {
        let first = |why| {
            if let Kind::Read(reading) = &self.0 {
                reading.kept().fault = Some(why);
            }
            self.first()
        };
        self.get(k).unwrap_or_else(first)
    }

    /// The first frame.
    pub fn first(&self) -> Arc<Frame> {
        match &self.0 {
            Kind::Held(frames) => frames[0].clone(),
            Kind::Read(reading) => reading.first.clone(),
        }
    }

    /// Why a frame [`at`](Self::at) was asked for could not be read, if one could not.
    pub fn fault(&self) -> Option<String> {
        match &self.0 {
            Kind::Held(_) => None,
            Kind::Read(reading) => reading.kept().fault.clone(),
        }
    }

    /// Whether frame `k` can be had now: it is there, or can be read without waiting for another
    /// program, which all can but a run a page's worker reads ([`Source::is_there`]).
    ///
    /// # Panics
    ///
    /// If there is no such frame.
    pub fn is_ready(&self, k: usize) -> bool {
        match &self.0 {
            Kind::Held(_) => true,
            Kind::Read(reading) => self.has(k) || reading.source.is_there(k),
        }
    }

    /// Asks for frame `k` where another program reads the frames, unless it is there
    /// ([`Source::ask_for`]).
    pub fn ask_for(&self, k: usize) {
        if let Kind::Read(reading) = &self.0 {
            if !self.has(k) {
                reading.source.ask_for(k);
            }
        }
    }

    /// Whether frame `k` is there without being read.
    pub fn has(&self, k: usize) -> bool {
        match &self.0 {
            Kind::Held(frames) => k < frames.len(),
            Kind::Read(reading) => k == 0 || reading.kept().frames.iter().any(|(of, _)| *of == k),
        }
    }

    /// Whether they are all in memory.
    pub fn are_held(&self) -> bool {
        matches!(self.0, Kind::Held(_))
    }

    /// Those that can be looked through at once, for how far they reach: all that are held, or of
    /// those read the first.
    pub fn at_hand(&self) -> Vec<Arc<Frame>> {
        match &self.0 {
            Kind::Held(frames) => frames.to_vec(),
            Kind::Read(reading) => reading.at_hand.clone(),
        }
    }

    /// These with `make` done to each: at once where they are held, else as each is read.
    pub fn map(&self, make: impl Fn(&Frame) -> Frame + Send + Sync + 'static) -> Frames {
        let of = self.clone();
        Frames::made(std::slice::from_ref(self), self.count(), move |k| {
            Ok(make(&*of.once(k)?))
        })
    }

    /// `count` frames that `make` makes of the frames of `from`: at once where all of those are
    /// held, else when one is asked for.
    ///
    /// # Panics
    ///
    /// If `count` is 0.
    pub fn made(
        from: &[Frames],
        count: usize,
        make: impl Fn(usize) -> Result<Frame, String> + Send + Sync + 'static,
    ) -> Frames {
        let made = Made {
            count,
            make,
            from: from.to_vec(),
        };
        if !from.iter().all(Frames::are_held) {
            if let Ok(frames) = Frames::read(Box::new(made)) {
                return frames;
            }
            unreachable!("the first frame of each is at hand");
        }
        let frames: Result<Vec<Frame>, String> = (0..count).map(|k| made.read(k)).collect();
        Frames::held(frames.expect("frames held are not read"))
    }

    /// Frame `k` of those held, to be changed for a test.
    #[cfg(test)]
    pub(crate) fn edit(&mut self, k: usize) -> &mut Frame {
        let Kind::Held(frames) = &mut self.0 else {
            panic!("these are read");
        };
        Arc::make_mut(&mut Arc::make_mut(frames)[k])
    }

    /// Adds `frame` to those held, for a test.
    #[cfg(test)]
    pub(crate) fn push(&mut self, frame: Frame) {
        let Kind::Held(frames) = &mut self.0 else {
            panic!("these are read");
        };
        Arc::make_mut(frames).push(Arc::new(frame));
    }
}

/// Frame `k` being read: no more once this is dropped, however the reading ended.
struct UnderWay<'a> {
    reading: &'a Reading,
    k: usize,
}

impl Drop for UnderWay<'_> {
    fn drop(&mut self) {
        self.reading.kept().under_way.retain(|&k| k != self.k);
        self.reading.read.notify_all();
    }
}

impl Reading {
    fn kept(&self) -> MutexGuard<'_, Kept> {
        // A thread that died reading left no frame half kept.
        self.kept.lock().unwrap_or_else(PoisonError::into_inner)
    }
}

/// The frames of several sources, one after another: a run written in parts.
pub struct Joined(Vec<Box<dyn Source>>);

impl Joined {
    /// Those of `parts`, in their order.
    pub fn of(parts: Vec<Box<dyn Source>>) -> Joined {
        Joined(parts)
    }
}

impl Source for Joined {
    fn count(&self) -> usize {
        self.0.iter().map(|part| part.count()).sum()
    }

    fn read(&self, mut k: usize) -> Result<Frame, String> {
        match self.part(&mut k) {
            Some(part) => part.read(k),
            None => Err("there is no such frame".into()),
        }
    }

    fn is_there(&self, mut k: usize) -> bool {
        self.part(&mut k).is_none_or(|part| part.is_there(k))
    }

    fn ask_for(&self, mut k: usize) {
        if let Some(part) = self.part(&mut k) {
            part.ask_for(k);
        }
    }
}

impl Joined {
    /// The part frame `k` of them is in, and `k` made its frame in it.
    fn part(&self, k: &mut usize) -> Option<&dyn Source> {
        for part in &self.0 {
            match k.checked_sub(part.count()) {
                Some(after) => *k = after,
                None => return Some(&**part),
            }
        }
        None
    }
}

struct Made<F> {
    count: usize,
    make: F,
    /// What they are made of: frame `k` of each, or its last.
    from: Vec<Frames>,
}

impl<F: Fn(usize) -> Result<Frame, String> + Send + Sync> Source for Made<F> {
    fn count(&self) -> usize {
        self.count
    }

    fn read(&self, k: usize) -> Result<Frame, String> {
        (self.make)(k)
    }

    fn is_there(&self, k: usize) -> bool {
        self.from
            .iter()
            .all(|of| of.is_ready(k.min(of.count() - 1)))
    }

    fn ask_for(&self, k: usize) {
        self.from
            .iter()
            .for_each(|of| of.ask_for(k.min(of.count() - 1)));
    }
}

impl PartialEq for Frames {
    /// Whether they are the same frames: those held if they say the same, those read if they are
    /// read from the same.
    fn eq(&self, other: &Frames) -> bool {
        match (&self.0, &other.0) {
            (Kind::Held(a), Kind::Held(b)) => a == b,
            (Kind::Read(a), Kind::Read(b)) => Arc::ptr_eq(a, b),
            _ => false,
        }
    }
}

impl fmt::Debug for Frames {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match &self.0 {
            Kind::Held(frames) => f.debug_list().entries(frames.iter()).finish(),
            Kind::Read(reading) => write!(f, "{} frames read", reading.source.count()),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicUsize, Ordering};

    /// Frames of `atoms` atoms, each at its frame's number; the fifth cannot be read.
    struct Numbered {
        atoms: usize,
        read: Arc<AtomicUsize>,
    }

    impl Source for Numbered {
        fn count(&self) -> usize {
            1000
        }

        fn read(&self, k: usize) -> Result<Frame, String> {
            self.read.fetch_add(1, Ordering::Relaxed);
            match k {
                5 => Err("the file ends".into()),
                _ => Ok(frame(k, self.atoms)),
            }
        }
    }

    fn frame(k: usize, atoms: usize) -> Frame {
        Frame {
            comment: format!("{k}"),
            positions: vec![[k as f64, 0.0, 0.0]; atoms],
            ..Frame::default()
        }
    }

    fn numbered(atoms: usize) -> (Frames, impl Fn() -> usize) {
        let read = Arc::new(AtomicUsize::new(0));
        let source = Numbered {
            atoms,
            read: read.clone(),
        };
        let frames = Frames::read(Box::new(source)).expect("the first can be read");
        (frames, move || read.load(Ordering::Relaxed))
    }

    #[test]
    fn a_frame_is_read_once_while_it_is_kept_and_few_are() {
        // Of a megabyte each: as many as the bytes allow.
        let (frames, read) = numbered((1 << 20) / 24);
        assert_eq!((frames.count(), read()), (1000, 1));
        for k in [7, 8, 7, 0, 8] {
            assert_eq!(frames.at(k).positions[0][0], k as f64);
        }
        assert_eq!(read(), 3);
        assert!(frames.has(7) && frames.has(0) && !frames.has(9));
        for k in 100..200 {
            frames.at(k);
        }
        let kept = (100..200).filter(|&k| frames.has(k)).count();
        assert_eq!(kept, 64);
        assert!(frames.has(199) && frames.has(0) && !frames.has(7));
        // Larger than all that may be kept: still the few that are needed at once.
        let (frames, _) = numbered((32 << 20) / 24);
        (1..10).filter(|&k| k != 5).for_each(|k| drop(frames.at(k)));
        assert_eq!((1..10).filter(|&k| frames.has(k)).count(), FEWEST);
    }

    #[test]
    fn a_frame_read_ahead_is_waited_for_and_not_read_twice() {
        let (frames, read) = numbered(1000);
        for k in (10..200).filter(|k| k % 2 == 0) {
            frames.ahead(k);
            frames.ahead(k);
            assert_eq!(frames.at(k).positions[0][0], k as f64);
        }
        assert_eq!(read(), 1 + 95);
        // By many at once: one reads it, and all have it.
        std::thread::scope(|scope| {
            for _ in 0..8 {
                scope.spawn(|| assert_eq!(frames.at(301).positions[0][0], 301.0));
            }
        });
        assert_eq!(read(), 1 + 95 + 1);
        // One that cannot be read is waited for no longer than it takes to find that out.
        frames.ahead(5);
        assert_eq!(frames.get(5), Err("the file ends".into()));
    }

    #[test]
    fn a_frame_that_cannot_be_read_is_said() {
        let (frames, _) = numbered(1);
        assert_eq!(frames.get(5), Err("the file ends".into()));
        assert_eq!(frames.fault(), None);
        assert_eq!(frames.at(5), frames.first());
        assert_eq!(frames.fault().as_deref(), Some("the file ends"));
    }

    #[test]
    fn what_is_made_of_frames_read_is_made_as_it_is_asked_for() {
        let moved = |frame: &Frame| Frame {
            positions: frame.positions.iter().map(|p| [p[0], 1.0, 0.0]).collect(),
            ..frame.clone()
        };
        let (frames, read) = numbered(2);
        let made = frames.map(moved);
        assert_eq!((made.count(), read(), made.are_held()), (1000, 1, false));
        assert_eq!(made.at(9).positions, [[9.0, 1.0, 0.0]; 2]);
        assert_eq!(made.at(9), made.at(9));
        // Kept once, as what it was made into.
        assert_eq!((read(), made.has(9), frames.has(9)), (2, true, false));
        assert!(made.get(5).is_err());
        assert_eq!(made.at_hand().len(), 1);
        let held = Frames::held(vec![frame(0, 1), frame(1, 1)]);
        let made = held.map(moved);
        assert!(made.are_held());
        assert_eq!(made.at_hand()[1].positions, [[1.0, 1.0, 0.0]]);
        assert_ne!(made, held);
        assert_eq!(made, held.map(moved));
    }
}
