//! A run read elsewhere, as a browser has to: a file a piece at a time, from what a page's worker reads
//! of it ([`files::give_reader`]), and its frames on the page, sent by that worker when they are asked
//! for ([`files::give_run`]). Both are made here of CHARMM's trp-cage run (`tests/data/charmm/`).

use std::collections::HashSet;
use std::io;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

use gizmol_core::files::{self, ReadAt};
use gizmol_core::formats::{self, read_over, Run};
use gizmol_core::frames::Source;
use gizmol_core::Frame;

fn file(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/charmm")
        .join(name)
}

/// A file's bytes, read a piece at a time; how many it was asked for at most at once.
struct Pieces {
    bytes: Vec<u8>,
    most: AtomicUsize,
}

impl ReadAt for Pieces {
    fn size(&self) -> u64 {
        self.bytes.len() as u64
    }

    fn read_at(&self, start: u64, piece: &mut [u8]) -> io::Result<()> {
        self.most.fetch_max(piece.len(), Ordering::Relaxed);
        let from = self
            .bytes
            .get(start as usize..)
            .ok_or(io::ErrorKind::UnexpectedEof)?;
        let from = from
            .get(..piece.len())
            .ok_or(io::ErrorKind::UnexpectedEof)?;
        piece.copy_from_slice(from);
        Ok(())
    }
}

#[test]
fn a_file_read_a_piece_at_a_time_is_the_file() {
    let bytes = std::fs::read(file("trp-cage.dcd")).expect("the run");
    let size = bytes.len();
    let pieces = Arc::new(Pieces {
        bytes,
        most: AtomicUsize::new(0),
    });
    let given = Path::new("elsewhere: trp-cage, a piece at a time.dcd");
    files::give_reader(given, pieces.clone());
    assert!(files::is_there(given).is_ok());
    let [there, here] =
        [given, &file("trp-cage.dcd")].map(|path| formats::run(path).expect("read"));
    assert_eq!(
        (there.atoms, there.frames.count()),
        (here.atoms, here.frames.count())
    );
    for k in [0, 1, here.frames.count() - 1] {
        let [there, here] = [&there, &here].map(|run| run.frames.read(k).expect("a frame"));
        assert_eq!(there.positions, here.positions);
    }
    let most = pieces.most.load(Ordering::Relaxed);
    assert!(most < size / 4, "{most} of {size} bytes at once");
}

/// A run's frames as a page has them: the first, and those its worker has sent; what was asked for.
struct Sent {
    run: Run,
    sent: Arc<Mutex<HashSet<usize>>>,
    asked: Arc<Mutex<Vec<usize>>>,
}

impl Source for Sent {
    fn count(&self) -> usize {
        self.run.frames.count()
    }

    fn read(&self, k: usize) -> Result<Frame, String> {
        match self.is_there(k) {
            true => self.run.frames.read(k),
            false => Err(format!("frame {} is not here yet", k + 1)),
        }
    }

    fn is_there(&self, k: usize) -> bool {
        k == 0 || self.sent.lock().expect("sent").contains(&k)
    }

    fn ask_for(&self, k: usize) {
        self.asked.lock().expect("asked").push(k);
    }
}

#[test]
fn a_run_read_elsewhere_is_opened_over_its_structure_and_waited_for() {
    let (sent, asked) = <(Arc<Mutex<HashSet<usize>>>, Arc<Mutex<Vec<usize>>>)>::default();
    let given = PathBuf::from("elsewhere: trp-cage, sent.dcd");
    let (to, of) = (sent.clone(), asked.clone());
    files::give_run(
        &given,
        Arc::new(move || {
            let run = formats::run(&file("trp-cage.dcd")).map_err(|e| e.to_string())?;
            let (sent, asked) = (to.clone(), of.clone());
            let atoms = run.atoms;
            let frames = Box::new(Sent { run, sent, asked });
            Ok(Run { atoms, frames })
        }),
    );
    let read = |run: &Path| {
        read_over(&file("trp-cage.psf.gz"), &[run.to_path_buf()]).unwrap_or_else(|e| panic!("{e}"))
    };
    let (t, on_disk) = (read(&given), read(&file("trp-cage.dcd")));
    let count = on_disk.frames.count();
    assert!(count >= 5 && t.frames.count() == count);
    assert!(t.frames.is_ready(0) && !t.frames.is_ready(3));
    // Asked for through what is made of it: its atoms placed in its structure's order, its parts one
    // after another.
    t.frames.ahead(3);
    assert_eq!(*asked.lock().expect("asked"), [3]);
    sent.lock().expect("sent").insert(3);
    assert!(t.frames.is_ready(3));
    let [there, here] = [&t, &on_disk].map(|t| t.frames.get(3).expect("a frame"));
    assert_eq!(there.positions, here.positions);

    // A mean is of the frames beside it too: it waits for them all, and asks for those not there.
    let smoothed = t.smoothed(1);
    asked.lock().expect("asked").clear();
    assert!(!smoothed.frames.is_ready(2));
    smoothed.frames.ask_for(2);
    assert_eq!(*asked.lock().expect("asked"), [1, 2]);
    sent.lock().expect("sent").extend([1, 2]);
    assert!(smoothed.frames.is_ready(2));
    // And what is made of each frame, as each is.
    let moved = t.frames.map(|frame| frame.clone());
    assert!(moved.is_ready(2) && !moved.is_ready(4));
}
