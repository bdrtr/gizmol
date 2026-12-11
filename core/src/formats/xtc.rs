//! XTC, GROMACS' compressed trajectories: where the atoms are, to a thousandth of a nanometre or
//! as finely as the writer asked, and nothing of who they are.
//!
//! A frame is its step, its time, its box and its positions, in nanometres, as whole numbers of the
//! precision. They are packed into bits: each atom's place in the box around all of them, followed,
//! where the next few atoms are near it, by how far each is from the one before in fewer bits. A
//! molecule of water is three atoms near one another, and most of a simulation is water.
//!
//! The format is GROMACS' `xdr3dfcoord`; numbers are XDR's, most significant byte first. Files of
//! more than 298 million atoms, whose size takes 64 bits, have another first number.

use crate::frames::Source;
use crate::{Frame, UnitCell};

use super::stored::{Head, Index, Numbers, Stored};
use super::Run;

const MAGIC: i32 = 1995;
/// The first number of a frame whose positions' size is written in 64 bits.
const WIDE: i32 = 2023;
/// The bytes before the packed positions, at most.
const HEAD: usize = 96;
/// The most atoms whose positions are written plainly.
const PLAIN: usize = 9;

/// The numbers of places along each axis that a small step may take: each is about a third of a bit
/// more than the one before, and the number at `k` cubed fits in `k` bits. None is fewer than 8.
#[rustfmt::skip]
const PLACES: [u32; 73] = [
    0, 0, 0, 0, 0, 0, 0, 0, 0, 8, 10, 12, 16, 20, 25, 32, 40, 50, 64, 80, 101, 128, 161, 203, 256,
    322, 406, 512, 645, 812, 1024, 1290, 1625, 2048, 2580, 3250, 4096, 5060, 6501, 8192, 10321,
    13003, 16384, 20642, 26007, 32768, 41285, 52015, 65536, 82570, 104031, 131072, 165140, 208063,
    262144, 330280, 416127, 524287, 660561, 832255, 1048576, 1321122, 1664510, 2097152, 2642245,
    3329021, 4194304, 5284491, 6658042, 8388607, 10568983, 13316085, 16777216,
];

/// The frames of an XTC file.
struct Xtc {
    stored: Stored,
    index: Index,
}

/// The frames of `stored`, once each is found.
pub(super) fn open(stored: Stored) -> Result<Run, String> {
    let index = Index::of(&stored, HEAD, |bytes| Ok(read_head(bytes)?.0))?;
    Ok(Run {
        atoms: index.atoms,
        frames: Box::new(Xtc { stored, index }),
    })
}

impl Source for Xtc {
    fn count(&self) -> usize {
        self.index.starts.len()
    }

    fn read(&self, k: usize) -> Result<Frame, String> {
        let bytes = self.index.frame(&self.stored, k)?;
        frame(&bytes).map_err(|e| format!("frame {}: {e}", k + 1))
    }
}

/// What is written before a frame's positions.
struct Opening {
    step: i32,
    time: f32,
    edges: [[f64; 3]; 3],
    packing: Option<Packing>,
}

/// How a frame's positions are packed.
struct Packing {
    precision: f64,
    least: [i32; 3],
    most: [i32; 3],
    /// Which of [`PLACES`] the small steps begin with.
    small: usize,
    bytes: usize,
}

/// The head of the frame at the start of `bytes`, and where its positions begin.
fn read_head(bytes: &[u8]) -> Result<(Head, Opening, usize), String> {
    let mut numbers = Numbers::big(bytes);
    let magic = numbers.i32()?;
    if magic != MAGIC && magic != WIDE {
        return Err(format!("no XTC frame begins with {magic}"));
    }
    let atoms = numbers.i32()?;
    let (step, time) = (numbers.i32()?, numbers.f32()?);
    let mut edges = [[0.0; 3]; 3];
    for edge in &mut edges {
        *edge = numbers.three(false)?.map(|v| v * 10.0);
    }
    if numbers.i32()? != atoms || atoms < 0 {
        return Err("its numbers of atoms are not the same".into());
    }
    let atoms = atoms as usize;
    let (packing, size) = if atoms <= PLAIN {
        (None, 12 * atoms as u64)
    } else {
        let precision = f64::from(numbers.f32()?);
        let mut three = || Ok::<_, String>([numbers.i32()?, numbers.i32()?, numbers.i32()?]);
        let (least, most) = (three()?, three()?);
        let small = numbers.i32()?;
        let bytes = match magic == WIDE {
            true => numbers.i64()?,
            false => i64::from(numbers.i32()?),
        };
        let bytes = u64::try_from(bytes).map_err(|_| "its size is below 0")?;
        let packing = Packing {
            precision,
            least,
            most,
            small: usize::try_from(small).unwrap_or(0),
            bytes: usize::try_from(bytes).map_err(|_| "it is too large for this machine")?,
        };
        // (XDR fills its last four bytes)
        (Some(packing), bytes.div_ceil(4).saturating_mul(4))
    };
    let head = Head {
        atoms,
        bytes: size.saturating_add(numbers.at() as u64),
        placed: true,
    };
    let opening = Opening {
        step,
        time,
        edges,
        packing,
    };
    Ok((head, opening, numbers.at()))
}

/// The frame whose bytes these are.
fn frame(bytes: &[u8]) -> Result<Frame, String> {
    let (head, opening, start) = read_head(bytes)?;
    let positions = match &opening.packing {
        Some(packing) => {
            let packed = bytes[start..].get(..packing.bytes);
            unpacked(packed.ok_or("it ends early")?, packing, head.atoms)?
        }
        None => {
            let mut numbers = Numbers::big(&bytes[start..]);
            let place = |_| Ok(numbers.three(false)?.map(|v| v * 10.0));
            (0..head.atoms).map(place).collect::<Result<_, String>>()?
        }
    };
    Ok(Frame {
        comment: format!("step {}", opening.step),
        positions,
        time: Some(f64::from(opening.time)),
        cell: UnitCell::new(opening.edges),
        ..Frame::default()
    })
}

/// The positions of `count` atoms, Å.
fn unpacked(bytes: &[u8], packing: &Packing, count: usize) -> Result<Vec<[f64; 3]>, String> {
    const DAMAGED: &str = "its positions are damaged";
    let Packing {
        precision,
        least,
        most,
        mut small,
        ..
    } = *packing;
    if !(precision.is_finite() && precision > 0.0) {
        return Err(format!("its precision is {precision}"));
    }
    // How many places the box around the atoms has along each axis.
    let mut sizes = [0; 3];
    for k in 0..3 {
        let size = i64::from(most[k]) - i64::from(least[k]) + 1;
        sizes[k] = u32::try_from(size).map_err(|_| DAMAGED)?;
    }
    if sizes.contains(&0) {
        return Err(DAMAGED.into());
    }
    // Each coordinate in bits of its own where the box is large, else the three as one number.
    let apart = sizes.iter().any(|&s| s > 0xff_ffff);
    let whole = sizes.iter().map(|&s| u128::from(s)).product::<u128>();
    let whole = u128::BITS - whole.leading_zeros();

    let places = |small: usize| PLACES.get(small).filter(|&&p| p > 0).ok_or(DAMAGED);
    let mut steps = *places(small)?;
    let mut bits = Bits { bytes, at: 0 };
    let to_angstrom = 10.0 / precision;
    let place = |at: [i64; 3]| at.map(|v| v as f64 * to_angstrom);
    let mut positions: Vec<[f64; 3]> = Vec::with_capacity(count);
    // How many atoms follow one by small steps: as many as after the one before, until it is said.
    let mut follow = 0;
    while positions.len() < count {
        let mut first = match apart {
            true => sizes.map(|s| bits.take(u32::BITS - s.leading_zeros())),
            false => bits.three(whole, sizes),
        }
        .map(|v| v as i64);
        for k in 0..3 {
            first[k] += i64::from(least[k]);
        }
        // Whether the next small steps are of fewer or of more places.
        let mut change = 0;
        if bits.take(1) == 1 {
            let said = bits.take(5) as usize;
            change = said as isize % 3 - 1;
            follow = said / 3;
        }
        if positions.len() + 1 + follow > count {
            return Err(DAMAGED.into());
        }
        let half = i64::from(steps / 2);
        let mut last = first;
        for k in 0..follow {
            let step = bits.three(small as u32, [steps; 3]);
            let at = [0, 1, 2].map(|i| last[i] + step[i] as i64 - half);
            positions.push(place(at));
            if k == 0 {
                // The first two are written the other way about, so that a water's oxygen, which
                // both its hydrogens are near, is between them.
                positions.push(place(first));
            }
            last = at;
        }
        if follow == 0 {
            positions.push(place(first));
        }
        small = small.checked_add_signed(change).ok_or(DAMAGED)?;
        if change != 0 {
            steps = *places(small)?;
        }
    }
    match bits.at <= bytes.len() * 8 {
        true => Ok(positions),
        false => Err(DAMAGED.into()),
    }
}

/// Bytes read some bits at a time, the most significant of each first.
struct Bits<'a> {
    bytes: &'a [u8],
    /// How many bits were read; past the end they are 0.
    at: usize,
}

impl Bits<'_> {
    /// The next `count` bits, 56 at most, as a number.
    fn take(&mut self, count: u32) -> u64 {
        if count == 0 {
            return 0;
        }
        let from = self.at / 8;
        let word = match self.bytes.get(from..from + 8) {
            Some(word) => u64::from_be_bytes(word.try_into().expect("eight of them")),
            None => {
                let mut word = [0; 8];
                let rest = self.bytes.get(from..).unwrap_or(&[]);
                word[..rest.len()].copy_from_slice(rest);
                u64::from_be_bytes(word)
            }
        };
        let taken = word << (self.at % 8) >> (u64::BITS - count);
        self.at += count as usize;
        taken
    }

    /// The next `count` bits as three numbers below `sizes`, written as one number, its least
    /// significant eight bits first.
    fn three(&mut self, count: u32, sizes: [u32; 3]) -> [u64; 3] {
        let [_, b, c] = sizes.map(u64::from);
        if count > 56 {
            let mut one = 0;
            for byte in 0..count / 8 {
                one |= u128::from(self.take(8)) << (8 * byte);
            }
            one |= u128::from(self.take(count % 8)) << (count / 8 * 8);
            let (b, c) = (u128::from(b), u128::from(c));
            return [one / c / b, one / c % b, one % c].map(|v| v as u64);
        }
        let whole = count / 8 * 8;
        let mut one = self.take(count);
        if count >= 8 {
            let (bytes, rest) = (one >> (count - whole), one & ((1 << (count - whole)) - 1));
            one = (bytes << (u64::BITS - whole)).swap_bytes() | rest << whole;
        }
        let (rest, third) = (one / c, one % c);
        [rest / b, rest % b, third]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Bits written one number after another, as [`Bits`] reads them.
    #[derive(Default)]
    struct Written(Vec<bool>);

    impl Written {
        fn put(&mut self, number: u128, count: u32) {
            let bits = (0..count).rev().map(|k| number >> k & 1 == 1);
            self.0.extend(bits);
        }

        /// Three numbers below `sizes` as one of `count` bits.
        fn three(&mut self, at: [i64; 3], sizes: [i64; 3], count: u32) {
            let fits = at
                .iter()
                .zip(sizes)
                .all(|(&v, size)| (0..size).contains(&v));
            assert!(fits, "{at:?} in {sizes:?}");
            let one = at
                .iter()
                .zip(sizes)
                .fold(0, |one, (&v, s)| one * s as u128 + v as u128);
            for byte in 0..count / 8 {
                self.put(one >> (8 * byte) & 0xff, 8);
            }
            self.put(one >> (count / 8 * 8), count % 8);
        }
    }

    /// Positions, whole numbers of a thousandth of a nanometre, packed: molecules of `each` atoms,
    /// the first two the other way about and all but one by small steps, which after every molecule
    /// are of more places or of fewer. What the packing must give back.
    fn packed(places: &[[i32; 3]], each: usize) -> (Packing, Vec<u8>) {
        let of = |pick: fn(i32, i32) -> i32| {
            [0, 1, 2].map(|k| places.iter().map(|p| p[k]).reduce(pick).expect("atoms"))
        };
        let (least, most) = (of(i32::min), of(i32::max));
        let sizes = [0, 1, 2].map(|k| i64::from(most[k]) - i64::from(least[k]) + 1);
        let whole: u128 = sizes.iter().map(|&s| s as u128).product();
        let mut small = 20;
        let mut bits = Written::default();
        for (molecule, atoms) in places.chunks(each).enumerate() {
            let from =
                |p: [i32; 3], q: [i32; 3]| [0, 1, 2].map(|k| i64::from(p[k]) - i64::from(q[k]));
            let mut order = atoms.to_vec();
            if each > 1 {
                order.swap(0, 1);
            }
            let first = from(order[0], least);
            if sizes.iter().any(|&s| s > 0xff_ffff) {
                for k in 0..3 {
                    bits.put(first[k] as u128, 64 - sizes[k].leading_zeros());
                }
            } else {
                bits.three(first, sizes, 128 - whole.leading_zeros());
            }
            // How many follow is said where it changes: at first, and here at every other one.
            let change = if each > 1 {
                [1, 0, -1, 0][molecule % 4]
            } else {
                0
            };
            let says = each > 1 && (molecule == 0 || change != 0);
            bits.put(says.into(), 1);
            if says {
                bits.put((3 * (each as i32 - 1) + change + 1) as u128, 5);
            }
            let steps = i64::from(PLACES[small]);
            for pair in order.windows(2) {
                let step = from(pair[1], pair[0]).map(|v| v + steps / 2);
                bits.three(step, [steps; 3], small as u32);
            }
            small = small
                .checked_add_signed(change as isize)
                .expect("among them");
        }
        let byte = |bits: &[bool]| {
            let of = bits.iter().enumerate();
            of.map(|(k, &bit)| u8::from(bit) << (7 - k)).sum()
        };
        let bytes: Vec<u8> = bits.0.chunks(8).map(byte).collect();
        let packing = Packing {
            precision: 1000.0,
            least,
            most,
            small: 20,
            bytes: bytes.len(),
        };
        (packing, bytes)
    }

    /// `molecules` of `each` atoms within `reach` of one another, and within `far` of the middle.
    fn strewn(molecules: usize, each: usize, far: i64, reach: i64) -> Vec<[i32; 3]> {
        let mut seed = 7_u32;
        let mut next = |reach: i64| {
            seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            i64::from(seed >> 1) * 2 * reach / i64::from(i32::MAX) - reach
        };
        let mut places = Vec::new();
        for _ in 0..molecules {
            let middle = [next(far), next(far), next(far)];
            let mut atom = || middle.map(|v| (v + next(reach)) as i32);
            places.extend((0..each).map(|_| atom()));
        }
        places
    }

    #[test]
    fn positions_come_back_as_they_were_packed() {
        // In boxes whose three sizes fit in few bits, in more than 56, and each in its own; each
        // atom alone, and in molecules.
        for far in [40, 3_000, 900_000, 2_000_000_000] {
            for each in [1, 2, 3, 5] {
                let places = strewn(40, each, far, 24);
                let (packing, bytes) = packed(&places, each);
                let back = unpacked(&bytes, &packing, places.len()).expect("it is whole");
                let places = places.iter().map(|p| p.map(|v| f64::from(v) * 0.01));
                assert_eq!(back, places.collect::<Vec<_>>(), "{each} within {far}");
                let half = &bytes[..bytes.len() / 2];
                assert!(unpacked(half, &packing, back.len()).is_err());
            }
        }
    }

    #[test]
    fn a_file_is_its_frames_and_the_last_not_whole_is_left_out() {
        let written = |step: i32, magic: i32| {
            let places = strewn(10, 3, 1_000 + i64::from(step), 24);
            let (packing, bytes) = packed(&places, 3);
            let mut file = Vec::new();
            let mut ints =
                |numbers: &[i32]| file.extend(numbers.iter().flat_map(|n| n.to_be_bytes()));
            let real = |v: f32| v.to_bits() as i32;
            ints(&[magic, 30, step, real(step as f32 * 0.5)]);
            ints(&[3.0, 0.0, 0.0, 0.0, 3.0, 0.0, 0.0, 0.0, 4.0].map(real));
            ints(&[30, real(1000.0)]);
            ints(&packing.least);
            ints(&packing.most);
            ints(&[packing.small as i32]);
            if magic == WIDE {
                ints(&[0]);
            }
            ints(&[bytes.len() as i32]);
            file.extend(bytes);
            file.resize(file.len().div_ceil(4) * 4, 0);
            (file, places)
        };
        for magic in [MAGIC, WIDE] {
            let frames = [0, 10, 20].map(|step| written(step, magic));
            let file = frames
                .iter()
                .flat_map(|(file, _)| file.clone())
                .collect::<Vec<u8>>();
            let run = open(Stored::held(file.clone())).expect("it reads");
            assert_eq!((run.atoms, run.frames.count()), (30, 3));
            let last = run.frames.read(2).expect("it reads");
            assert_eq!((last.comment.as_str(), last.time), ("step 20", Some(10.0)));
            assert_eq!(
                last.positions[29],
                frames[2].1[29].map(|v| f64::from(v) * 0.01)
            );
            assert_eq!(last.cell.expect("a box").edges[2], [0.0, 0.0, 40.0]);
            for cut in [1, frames[2].0.len() - 5] {
                let cut = file[..file.len() - cut].to_vec();
                let run = open(Stored::held(cut)).expect("two are whole");
                assert_eq!(run.frames.count(), 2);
            }
        }
    }

    #[test]
    fn what_is_damaged_is_refused_and_not_drawn() {
        let places = [[0; 3], [100, 200, 300], [7, 8, 9]];
        let (packing, bytes) = packed(&places, 1);
        let refused = |packing: Packing| unpacked(&bytes, &packing, 3).is_err();
        assert!(!refused(Packing { ..packing }));
        assert!(refused(Packing {
            precision: 0.0,
            ..packing
        }));
        assert!(refused(Packing {
            most: [-1, 0, 0],
            ..packing
        }));
        assert!(refused(Packing {
            small: 3,
            ..packing
        }));
        assert!(refused(Packing {
            small: 99,
            ..packing
        }));
        assert!(open(Stored::held(b"not a trajectory at all".to_vec())).is_err());
        assert!(open(Stored::held(Vec::new())).is_err());
    }
}
