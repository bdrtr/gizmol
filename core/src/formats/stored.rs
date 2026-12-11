//! What the readers of binary trajectories share: a file read a piece at a time, the numbers in a
//! piece, and where each frame of one begins.

use std::io::{self, Read, Seek, SeekFrom};
use std::path::Path;
use std::sync::{Mutex, PoisonError};

/// A file, or its bytes, read from where one asks.
pub struct Stored {
    bytes: Mutex<Box<dyn ReadSeek>>,
    size: u64,
}

trait ReadSeek: Read + Seek + Send {}

impl<T: Read + Seek + Send> ReadSeek for T {}

impl Stored {
    /// The file at `path`, open.
    pub fn open(path: &Path) -> io::Result<Stored> {
        Stored::of(std::fs::File::open(path)?)
    }

    fn of(mut bytes: impl ReadSeek + 'static) -> io::Result<Stored> {
        let size = bytes.seek(SeekFrom::End(0))?;
        Ok(Stored {
            bytes: Mutex::new(Box::new(bytes)),
            size,
        })
    }

    /// These bytes as if a file held them, for a test.
    #[cfg(test)]
    pub fn held(bytes: Vec<u8>) -> Stored {
        Stored::of(io::Cursor::new(bytes)).expect("bytes are read")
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
        // A thread that died reading left nothing half done: each read says where it is from.
        let mut bytes = self.bytes.lock().unwrap_or_else(PoisonError::into_inner);
        let read = bytes.seek(SeekFrom::Start(start));
        let read = read.and_then(|_| bytes.read_exact(&mut piece));
        read.map_err(|e| e.to_string())?;
        Ok(piece)
    }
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
    pub fn of(
        stored: &Stored,
        longest: usize,
        head: impl Fn(&[u8]) -> Result<Head, String>,
    ) -> Result<Index, String> {
        /// How much is read at once where the frames are short.
        const PIECE: u64 = 1 << 16;
        let mut index = Index {
            atoms: 0,
            starts: Vec::new(),
        };
        let mut at = 0;
        let mut short = false;
        let (mut piece, mut piece_at) = (Vec::new(), 0);
        while at < stored.size() {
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
            false => Ok(index),
        }
    }

    /// The bytes of frame `k`.
    pub fn frame(&self, stored: &Stored, k: usize) -> Result<Vec<u8>, String> {
        // Up to the next one's: those of velocities alone between them do no harm.
        let end = self.starts.get(k + 1).copied().unwrap_or(stored.size());
        stored.at(self.starts[k], (end - self.starts[k]) as usize)
    }
}
