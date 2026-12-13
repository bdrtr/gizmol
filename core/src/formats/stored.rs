//! What the readers of binary trajectories share: a file read a piece at a time, the numbers in a
//! piece, and where each frame of one begins.

use std::fs::File;
use std::io;
use std::ops::Range;
use std::path::Path;
use std::sync::Arc;

use crate::parallel::in_parallel;

/// A file, or its bytes, read from where one asks: by several threads at once, if they do.
pub struct Stored {
    bytes: Bytes,
    size: u64,
}

enum Bytes {
    File(File),
    Held(Arc<[u8]>),
    /// A file a page has, read by its worker ([`crate::files::give_reader`]).
    Given(Arc<dyn crate::files::ReadAt>),
}

impl Stored {
    /// The file at `path`, open: the bytes given as it, if they were ([`crate::files`]).
    pub fn open(path: &Path) -> io::Result<Stored> {
        if let Some(reader) = crate::files::given_reader(path) {
            return Ok(Stored {
                size: reader.size(),
                bytes: Bytes::Given(reader),
            });
        }
        if let Some(bytes) = crate::files::given(path) {
            return Ok(Stored {
                size: bytes.len() as u64,
                bytes: Bytes::Held(bytes),
            });
        }
        let file = File::open(path)?;
        Ok(Stored {
            size: file.metadata()?.len(),
            bytes: Bytes::File(file),
        })
    }

    /// These bytes as if a file held them: what was in a gzipped one, or a test's.
    pub fn held(bytes: Vec<u8>) -> Stored {
        Stored {
            size: bytes.len() as u64,
            bytes: Bytes::Held(bytes.into()),
        }
    }

    /// How many bytes it has, or had when it was opened.
    pub fn size(&self) -> u64 {
        self.size
    }

    /// The `count` bytes from `start`.
    pub fn at(&self, start: u64, count: usize) -> Result<Vec<u8>, String> {
        // (asked first, so that a number misread is not an allocation)
        if start + count as u64 > self.size {
            return Err("the file ends early".into());
        }
        let mut piece = vec![0; count];
        let read = match &self.bytes {
            Bytes::File(file) => read_at(file, start, &mut piece),
            Bytes::Held(bytes) => {
                piece.copy_from_slice(&bytes[start as usize..][..count]);
                Ok(())
            }
            Bytes::Given(reader) => reader.read_at(start, &mut piece),
        };
        read.map_err(|e| e.to_string())?;
        Ok(piece)
    }
}

/// Fills `piece` with the bytes of `file` from `start`, wherever others are reading it.
#[cfg(unix)]
fn read_at(file: &File, start: u64, piece: &mut [u8]) -> io::Result<()> {
    std::os::unix::fs::FileExt::read_exact_at(file, piece, start)
}

/// Fills `piece` with the bytes of `file` from `start`, wherever others are reading it.
#[cfg(windows)]
fn read_at(file: &File, mut start: u64, mut piece: &mut [u8]) -> io::Result<()> {
    while !piece.is_empty() {
        match std::os::windows::fs::FileExt::seek_read(file, piece, start) {
            Ok(0) => return Err(io::ErrorKind::UnexpectedEof.into()),
            Ok(read) => {
                piece = &mut piece[read..];
                start += read as u64;
            }
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(())
}

/// Where there are no files to read from where one asks, as in a browser: never called there, as no
/// file is opened.
#[cfg(not(any(unix, windows)))]
fn read_at(_: &File, _: u64, _: &mut [u8]) -> io::Result<()> {
    Err(io::ErrorKind::Unsupported.into())
}

/// The numbers in some bytes, one after another.
pub struct Numbers<'a> {
    bytes: &'a [u8],
    at: usize,
    /// Whether a number's first byte is its most significant.
    big: bool,
}

impl<'a> Numbers<'a> {
    /// Those in `bytes`, whose first byte is the most significant, as XDR's are.
    pub fn big(bytes: &'a [u8]) -> Numbers<'a> {
        Numbers {
            bytes,
            at: 0,
            big: true,
        }
    }

    /// Those in `bytes`, whose first byte is the most significant if `big`.
    pub fn new(bytes: &'a [u8], big: bool) -> Numbers<'a> {
        Numbers { bytes, at: 0, big }
    }

    /// How many bytes were gone through.
    pub fn at(&self) -> usize {
        self.at
    }

    /// The next `count` bytes.
    pub fn take(&mut self, count: usize) -> Result<&'a [u8], String> {
        let rest = &self.bytes[self.at..];
        let taken = rest.get(..count).ok_or("it ends early")?;
        self.at += count;
        Ok(taken)
    }

    fn word<const N: usize>(&mut self) -> Result<[u8; N], String> {
        let mut word: [u8; N] = self.take(N)?.try_into().expect("as many as taken");
        if !self.big {
            word.reverse();
        }
        Ok(word)
    }

    pub fn i32(&mut self) -> Result<i32, String> {
        self.word().map(i32::from_be_bytes)
    }

    pub fn i64(&mut self) -> Result<i64, String> {
        self.word().map(i64::from_be_bytes)
    }

    pub fn f32(&mut self) -> Result<f32, String> {
        self.word().map(f32::from_be_bytes)
    }

    pub fn f64(&mut self) -> Result<f64, String> {
        self.word().map(f64::from_be_bytes)
    }

    /// The next `f32`, or `f64` where the file is of `double` precision.
    pub fn real(&mut self, double: bool) -> Result<f64, String> {
        match double {
            true => self.f64(),
            false => self.f32().map(f64::from),
        }
    }

    /// The next three, each as [`real`](Self::real).
    pub fn three(&mut self, double: bool) -> Result<[f64; 3], String> {
        Ok([self.real(double)?, self.real(double)?, self.real(double)?])
    }
}

/// What a frame says of itself before its positions.
pub struct Head {
    /// How many atoms it is of.
    pub atoms: usize,
    /// How many bytes it has, these first ones among them.
    pub bytes: u64,
    /// Whether it has positions; one of velocities alone is passed over.
    pub placed: bool,
}

/// Where the first frame after byte `from` begins, whose head is like the `first`'s and is followed
/// by another's: none where none is found within a few frames.
fn next_head(
    stored: &Stored,
    longest: usize,
    head: &impl Fn(&[u8]) -> Result<Head, String>,
    from: u64,
    first: &Head,
) -> Option<u64> {
    let is_one = |bytes: &[u8]| head(bytes).ok().filter(|found| found.atoms == first.atoms);
    // Every number in these files takes four bytes or eight, so every frame begins at a fourth.
    let from = from.next_multiple_of(4);
    let count = (4 * first.bytes).min(stored.size() - from) as usize;
    let bytes = stored.at(from, count).ok()?;
    let begins = (0..bytes.len().checked_sub(longest)?).step_by(4);
    let mut begins = begins.filter_map(|k| {
        let found = is_one(&bytes[k..k + longest])?;
        let at = from + k as u64;
        let next = stored.at(at.checked_add(found.bytes)?, longest).ok()?;
        is_one(&next).map(|_| at)
    });
    begins.next()
}

/// Where the frames of a file begin whose every frame says how long it is.
pub struct Index {
    /// How many atoms each is of.
    pub atoms: usize,
    /// The first byte of each frame that has positions: of one at least.
    pub starts: Vec<u64>,
}

impl Index {
    /// Goes through `stored` from head to head, each read by `head` from the `longest` bytes at a
    /// frame's start or as many as there are. A last frame that is not whole is left out, as one
    /// being written is, or the last of a run that was stopped.
    ///
    /// A large file is gone through in many places at once: from its first head, and from the first
    /// found after each of as many bytes. Where those ways do not meet, from its start alone.
    pub fn of(
        stored: &Stored,
        longest: usize,
        head: impl Fn(&[u8]) -> Result<Head, String> + Sync,
    ) -> Result<Index, String> {
        /// How large each part is, bytes: of more than a few, the reading is what takes long.
        const PART: u64 = 64 << 20;
        Index::in_parts(stored, longest, &head, PART)
    }

    fn in_parts(
        stored: &Stored,
        longest: usize,
        head: &(impl Fn(&[u8]) -> Result<Head, String> + Sync),
        part: u64,
    ) -> Result<Index, String> {
        let all = || Ok(Index::from_to(stored, longest, head, 0..stored.size())?.0);
        let parts = stored.size() / part;
        let Some(first) = stored.at(0, longest).ok().filter(|_| parts > 1) else {
            return all();
        };
        let Ok(first) = head(&first) else {
            return all();
        };
        let begins = in_parallel(parts as usize, |k| match k {
            0 => Some(0),
            _ => next_head(stored, longest, head, k as u64 * part, &first),
        });
        let Some(begins) = begins.into_iter().collect::<Option<Vec<u64>>>() else {
            return all();
        };
        let end = |k: usize| begins.get(k + 1).copied().unwrap_or(stored.size());
        let found = in_parallel(begins.len(), |k| {
            let (index, at) = Index::from_to(stored, longest, head, begins[k]..end(k)).ok()?;
            let meets = k + 1 == begins.len() || at == end(k);
            (meets && index.atoms == first.atoms).then_some(index.starts)
        });
        match found.into_iter().collect::<Option<Vec<Vec<u64>>>>() {
            Some(starts) => Ok(Index {
                atoms: first.atoms,
                starts: starts.concat(),
            }),
            None => all(),
        }
    }

    /// The frames that begin in `range`, the first at its start; and where the last of them ends, or
    /// begins if it is not whole.
    fn from_to(
        stored: &Stored,
        longest: usize,
        head: &impl Fn(&[u8]) -> Result<Head, String>,
        range: Range<u64>,
    ) -> Result<(Index, u64), String> {
        /// How much is read at once where the frames are short.
        const PIECE: u64 = 1 << 16;
        let mut index = Index {
            atoms: 0,
            starts: Vec::new(),
        };
        let mut at = range.start;
        let mut short = false;
        let (mut piece, mut piece_at) = (Vec::new(), 0);
        while at < range.end {
            let left = stored.size() - at;
            let needed = left.min(longest as u64);
            if at < piece_at || at + needed > piece_at + piece.len() as u64 {
                let count = if short { left.min(PIECE) } else { needed };
                (piece, piece_at) = (stored.at(at, count as usize)?, at);
            }
            let from = (at - piece_at) as usize;
            let read = match head(&piece[from..from + needed as usize]) {
                Ok(read) => read,
                Err(_) if needed < longest as u64 && at > 0 => break,
                Err(why) if at == 0 => return Err(why),
                Err(why) => return Err(format!("damaged at byte {at}: {why}")),
            };
            if read.bytes > left {
                break;
            }
            if index.starts.is_empty() {
                index.atoms = read.atoms;
            } else if read.placed && read.atoms != index.atoms {
                let (first, now) = (index.atoms, read.atoms);
                return Err(format!(
                    "the frame at byte {at} is of {now} atoms and the first of {first}"
                ));
            }
            if read.placed {
                index.starts.push(at);
            }
            short = read.bytes < PIECE / 8;
            at += read.bytes;
        }
        match index.starts.is_empty() {
            true => Err("it has no whole frame with positions".into()),
            false => Ok((index, at)),
        }
    }

    /// The bytes of frame `k`.
    pub fn frame(&self, stored: &Stored, k: usize) -> Result<Vec<u8>, String> {
        // Up to the next one's: those of velocities alone between them do no harm.
        let end = self.starts.get(k + 1).copied().unwrap_or(stored.size());
        stored.at(self.starts[k], (end - self.starts[k]) as usize)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const MAGIC: i32 = 1995;
    const LONGEST: usize = 12;

    /// A frame of a format of its own: a number every one begins with, its atoms, its size.
    fn head(bytes: &[u8]) -> Result<Head, String> {
        let mut numbers = Numbers::big(bytes);
        if numbers.i32()? != MAGIC {
            return Err("no frame".into());
        }
        let (atoms, bytes) = (numbers.i32()?, numbers.i32()?);
        Ok(Head {
            atoms: atoms as usize,
            bytes: bytes as u64,
            placed: true,
        })
    }

    /// `frames` of them, of sizes that differ, their bodies full of what looks like another's head.
    fn written(frames: i32) -> Vec<u8> {
        let frame = |k: i32| {
            let decoys = (k * 7 % 5 + 1) as usize;
            let body = [MAGIC, 3, 40].repeat(decoys);
            let size = 4 * (3 + body.len() as i32);
            [MAGIC, 3, size].into_iter().chain(body)
        };
        (0..frames)
            .flat_map(frame)
            .flat_map(i32::to_be_bytes)
            .collect()
    }

    #[test]
    fn frames_are_found_the_same_in_parts_as_one_after_another() {
        let whole = written(500);
        let by_hand: Vec<u64> = (0..500)
            .scan(0, |at, k| {
                let this = *at;
                *at += 12 * (k * 7 % 5 + 2);
                Some(this)
            })
            .collect();
        let found = |bytes: &[u8], part: u64| {
            let stored = Stored::held(bytes.to_vec());
            Index::in_parts(&stored, LONGEST, &head, part).map(|index| index.starts)
        };
        for part in [50, 100, 1000, 4096, 1 << 20] {
            assert_eq!(
                found(&whole, part).as_ref(),
                Ok(&by_hand),
                "parts of {part}"
            );
            // The last frame not whole, and then not even its head.
            for cut in [4, 20] {
                let cut = found(&whole[..whole.len() - cut], part).expect("the others are");
                assert_eq!(cut, by_hand[..499], "parts of {part}");
            }
            let mut damaged = whole.clone();
            damaged[by_hand[250] as usize] = 1;
            let why = found(&damaged, part).expect_err("it is damaged");
            assert_eq!(why, format!("damaged at byte {}: no frame", by_hand[250]));
        }
    }

    #[test]
    fn a_file_is_read_by_several_at_once() {
        let path = std::env::temp_dir().join(format!("gizmol-stored-{}", std::process::id()));
        let bytes: Vec<u8> = (0..100_000_u32).flat_map(u32::to_be_bytes).collect();
        std::fs::write(&path, bytes).expect("it is written");
        let stored = Stored::open(&path).expect("it opens");
        let read = in_parallel(1000, |k| {
            let bytes = stored.at(400 * k as u64, 400).expect("it is there");
            let mut numbers = Numbers::big(&bytes);
            (0..100).all(|i| numbers.i32() == Ok((100 * k + i) as i32))
        });
        assert!(read.into_iter().all(|right| right));
        assert_eq!(stored.size(), 400_000);
        assert!(stored.at(399_999, 2).is_err());
        drop(stored);
        std::fs::remove_file(&path).ok();
    }
}
