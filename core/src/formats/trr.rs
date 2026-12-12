//! TRR, GROMACS' trajectories of full precision: each frame's box, positions, velocities and
//! forces, any of them left out where the run was told not to write it. The positions are read, and
//! frames without them passed over.
//!
//! Lengths are in nanometres and times in picoseconds; numbers are XDR's, most significant byte
//! first, of 32 bits or of 64 as the run was compiled.

use crate::frames::Source;
use crate::{Frame, UnitCell};

use super::stored::{Head, Index, Numbers, Stored};
use super::Run;

const MAGIC: i32 = 1993;
/// The bytes before a frame's box, at most.
const HEAD: usize = 92;

/// The frames of a TRR file.
struct Trr {
    stored: Stored,
    index: Index,
}

/// The frames of `stored`, once each is found.
pub(super) fn open(stored: Stored) -> Result<Run, String> {
    let index = Index::of(&stored, HEAD, |bytes| Ok(read_head(bytes)?.0))?;
    Ok(Run {
        atoms: index.atoms,
        frames: Box::new(Trr { stored, index }),
    })
}

impl Source for Trr {
    fn count(&self) -> usize {
        self.index.starts.len()
    }

    fn read(&self, k: usize) -> Result<Frame, String> {
        let bytes = self.index.frame(&self.stored, k)?;
        frame(&bytes).map_err(|e| format!("frame {}: {e}", k + 1))
    }
}

/// What is written before a frame's numbers.
struct Opening {
    step: i32,
    time: f64,
    double: bool,
    /// Where its box is, if it has one, and its positions.
    cell: Option<usize>,
    positions: usize,
}

/// The head of the frame at the start of `bytes`.
fn read_head(bytes: &[u8]) -> Result<(Head, Opening), String> {
    let mut numbers = Numbers::big(bytes);
    let magic = numbers.i32()?;
    if magic != MAGIC {
        return Err(format!("no TRR frame begins with {magic}"));
    }
    // The length of the writer's name with its end, then the name as XDR writes a text.
    numbers.i32()?;
    let name = numbers.i32()?;
    if !(0..=16).contains(&name) {
        return Err("its writer is not named".into());
    }
    numbers.take((name as usize).div_ceil(4) * 4)?;
    let mut size = || u64::try_from(numbers.i32()?).map_err(|_| "a size is below 0".to_string());
    // (two of the run's input and energies, of old; and two of its topology and symbols)
    let [_, _, cell, virial, pressure, _, _, positions, velocities, forces] = [
        size()?,
        size()?,
        size()?,
        size()?,
        size()?,
        size()?,
        size()?,
        size()?,
        size()?,
        size()?,
    ];
    let atoms = size()? as usize;
    let step = numbers.i32()?;
    numbers.i32()?;
    let double = match (cell, atoms as u64) {
        (72, _) => true,
        (0, atoms) => [positions, velocities, forces].contains(&(atoms * 24)) && atoms > 0,
        _ => false,
    };
    let of_each = if double { 24 } else { 12 };
    if positions != 0 && positions != atoms as u64 * of_each {
        return Err(format!("{positions} bytes are not {atoms} positions"));
    }
    let time = numbers.real(double)?;
    numbers.real(double)?;
    let start = numbers.at() as u64;
    let before = start + cell + virial + pressure;
    let head = Head {
        atoms,
        bytes: before + positions + velocities + forces,
        placed: positions > 0,
    };
    let opening = Opening {
        step,
        time,
        double,
        cell: (cell > 0).then_some(start as usize),
        positions: before as usize,
    };
    Ok((head, opening))
}

/// The frame whose bytes these are.
fn frame(bytes: &[u8]) -> Result<Frame, String> {
    let (head, opening) = read_head(bytes)?;
    let threes = |from: usize, count: usize| {
        let mut numbers = Numbers::big(bytes.get(from..).unwrap_or(&[]));
        let three = |_| Ok(numbers.three(opening.double)?.map(|v| v * 10.0));
        (0..count).map(three).collect::<Result<Vec<_>, String>>()
    };
    let edges = match opening.cell {
        Some(from) => threes(from, 3)?,
        None => vec![[0.0; 3]; 3],
    };
    Ok(Frame {
        comment: format!("step {}", opening.step),
        positions: threes(opening.positions, head.atoms)?,
        time: Some(opening.time),
        cell: UnitCell::new([edges[0], edges[1], edges[2]]),
        ..Frame::default()
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A frame of two atoms, at `x` nm and beyond, of 64 bits a number if `double`; without
    /// positions if `x` is not a number.
    fn written(step: i32, x: f64, double: bool) -> Vec<u8> {
        let real = |v: f64| match double {
            true => v.to_be_bytes().to_vec(),
            false => (v as f32).to_be_bytes().to_vec(),
        };
        let wide = if double { 8 } else { 4 };
        let positions = if x.is_nan() { 0 } else { 6 * wide };
        let mut bytes = Vec::new();
        for number in [MAGIC, 13, 12] {
            bytes.extend(number.to_be_bytes());
        }
        bytes.extend(b"GMX_trn_file");
        for number in [
            0,
            0,
            9 * wide,
            0,
            0,
            0,
            0,
            positions,
            6 * wide,
            0,
            2,
            step,
            0,
        ] {
            bytes.extend(number.to_be_bytes());
        }
        let cell = [3.0, 0.0, 0.0, 0.0, 3.0, 0.0, 0.0, 0.0, 3.0];
        let mut numbers = vec![f64::from(step) * 2.0, 0.0];
        numbers.extend(cell);
        if positions > 0 {
            numbers.extend([x, 0.25, 0.5, x + 0.125, 0.25, 0.5]);
        }
        numbers.extend([9.0; 6]);
        bytes.extend(numbers.into_iter().flat_map(real));
        bytes
    }

    #[test]
    fn positions_are_read_in_either_precision_and_the_rest_passed_over() {
        for double in [false, true] {
            let frames = [
                written(0, 1.0, double),
                written(5, f64::NAN, double),
                written(10, 2.0, double),
            ];
            let run = open(Stored::held(frames.concat()))
                .expect("it reads")
                .frames;
            assert_eq!(run.count(), 2, "the second has velocities alone");
            let last = run.read(1).expect("it reads");
            assert_eq!(last.positions, [[20.0, 2.5, 5.0], [21.25, 2.5, 5.0]]);
            assert_eq!((last.comment.as_str(), last.time), ("step 10", Some(20.0)));
            assert_eq!(last.cell.expect("a box").edges[1], [0.0, 30.0, 0.0]);
        }
    }

    #[test]
    fn a_frame_of_a_run_that_blew_up_is_refused_and_says_where() {
        let dir = std::env::temp_dir().join(format!("gizmol-blown-{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("a temporary directory");
        let (structure, run) = (dir.join("two.xyz"), dir.join("two.trr"));
        std::fs::write(&structure, "2\nc\nAr 0 0 0\nAr 4 0 0\n").expect("written");
        let frames = [
            written(0, 1.0, false),
            written(1, f64::INFINITY, false),
            written(2, 1e8, false),
        ];
        std::fs::write(&run, frames.concat()).expect("written");
        let t = crate::formats::read_over(&structure, &[run]).expect("its first frame is read");
        let why = |k: usize| t.frames.get(k).expect_err("it is refused");
        assert_eq!(
            why(1),
            "frame 2: atom #1 is at (inf, 2.500, 5.000) Å: a place that is no number"
        );
        assert!(
            why(2).starts_with(
                "frame 3: atom #1 is at (1.000e9, 2.500, 5.000) Å: farther than a millimetre"
            ),
            "{}",
            why(2)
        );
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn a_run_stopped_as_it_wrote_is_read_up_to_there() {
        let whole = [written(0, 1.0, false), written(1, 2.0, false)].concat();
        let one = whole.len() / 2;
        for cut in [1, 20, one - 1] {
            let run = open(Stored::held(whole[..one + cut].to_vec()))
                .expect("the first is whole")
                .frames;
            assert_eq!(run.count(), 1);
        }
        assert!(open(Stored::held(whole[..one - 1].to_vec())).is_err());
        // Not at its end: something else is wrong with it.
        let mut damaged = [whole.clone(), whole].concat();
        damaged[2 * one + 3] = 0;
        let why = open(Stored::held(damaged)).err().expect("it is damaged");
        assert!(
            why.starts_with(&format!("damaged at byte {}", 2 * one)),
            "{why}"
        );
    }
}
