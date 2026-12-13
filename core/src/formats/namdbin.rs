//! NAMD's binary coordinates (`.coor`), as NAMD writes them at a run's end and for its restarts,
//! and psfgen as it builds a system: one frame, where the atoms are and not who they are, which a
//! PSF says ([`super::psf`]).
//!
//! The file is how many atoms there are, a 32-bit integer, then each atom's x, y and z, Å, as 64-bit
//! numbers, in the byte order of the machine that wrote it: the count says which, as only one of
//! the two orders gives the file's size. The box is in a file of its own (`.xsc`), and is not read.

use super::stored::{Numbers, Stored};
use super::Run;
use crate::frames::Source;
use crate::Frame;

/// The frame of `stored`.
pub(super) fn open(stored: Stored) -> Result<Run, String> {
    let size = stored.size();
    let head = stored
        .at(0, 4)
        .map_err(|_| "it is shorter than its count of atoms")?;
    let fits = |count: i32| u64::try_from(count).is_ok_and(|n| n > 0 && 4 + 24 * n == size);
    let count = |big: bool| {
        Numbers::new(&head, big)
            .i32()
            .expect("four bytes were read")
    };
    let big = match (fits(count(false)), fits(count(true))) {
        (true, _) => false,
        (false, true) => true,
        (false, false) => {
            return Err(format!(
                "it is of {size} bytes, and not of 4 and 24 to each of {} atoms",
                count(false)
            ))
        }
    };
    let atoms = count(big) as usize;
    let bytes = stored.at(4, 24 * atoms)?;
    let mut numbers = Numbers::new(&bytes, big);
    let positions = (0..atoms)
        .map(|_| numbers.three(true))
        .collect::<Result<Vec<_>, _>>()?;
    Ok(Run {
        atoms,
        frames: Box::new(Held(Frame {
            positions,
            ..Frame::default()
        })),
    })
}

/// The file's one frame.
struct Held(Frame);

impl Source for Held {
    fn count(&self) -> usize {
        1
    }

    fn read(&self, _: usize) -> Result<Frame, String> {
        Ok(self.0.clone())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn written(places: &[[f64; 3]], big: bool) -> Vec<u8> {
        let count = places.len() as i32;
        let mut bytes = match big {
            true => count.to_be_bytes().to_vec(),
            false => count.to_le_bytes().to_vec(),
        };
        for v in places.iter().flatten() {
            bytes.extend(match big {
                true => v.to_be_bytes(),
                false => v.to_le_bytes(),
            });
        }
        bytes
    }

    #[test]
    fn its_atoms_are_where_it_says_in_either_order_of_bytes() {
        let places = [[1.5, -2.25, 3.0], [100.125, 0.0, -7.5]];
        for big in [false, true] {
            let run = open(Stored::held(written(&places, big))).expect("read");
            assert_eq!(run.atoms, 2);
            assert_eq!(run.frames.read(0).expect("its frame").positions, places);
        }
    }

    #[test]
    fn a_file_not_as_long_as_its_count_says_is_refused() {
        let mut bytes = written(&[[1.0, 2.0, 3.0]], false);
        bytes.pop();
        assert!(open(Stored::held(bytes)).is_err());
        assert!(open(Stored::held(vec![1, 0])).is_err());
    }
}
