//! DCD, the trajectories of CHARMM, NAMD, OpenMM and others: where the atoms are, in ångström, and
//! nothing of who they are.
//!
//! The file is what a Fortran program writes: records, each between two copies of its length, of 32
//! bits or, by some compilers, 64; in the order of bytes of the machine that wrote it. First the
//! numbers of the run, its title and how many atoms there are. Then every frame: its box, if it has
//! one, and all x, all y and all z. If some atoms were held fixed, only the first frame has them.

use crate::frames::Source;
use crate::vector::{add, length, scale, sub};
use crate::{Frame, UnitCell};

use super::stored::{Numbers, Stored};
use super::Run;

/// CHARMM's unit of time in picoseconds.
const AKMA: f64 = 0.048_888_212_9;

/// The frames of a DCD file.
struct Dcd {
    stored: Stored,
    layout: Layout,
    atoms: usize,
    /// Where the first frame begins, and how many bytes it has and each other one.
    start: u64,
    first: u64,
    each: u64,
    count: usize,
    has_cell: bool,
    /// Whether its box has its middle at the origin, as CHARMM and NAMD have it, and not a corner:
    /// the file does not say, and the atoms do.
    is_about_origin: bool,
    /// The first frame's step, and how many lie between two.
    steps: (i32, i32),
    /// How long a step is, ps, if the file says.
    step: Option<f64>,
    /// Where some atoms were held fixed: those that move, and where the first frame has them all.
    fixed: Option<(Vec<usize>, Vec<[f64; 3]>)>,
}

/// How the machine wrote its records.
#[derive(Clone, Copy)]
struct Layout {
    big: bool,
    /// The bytes of a record's length.
    mark: usize,
}

impl Layout {
    /// That of a file that begins with these bytes: a record of 84, whose first four are `CORD`.
    fn of(opening: &[u8]) -> Option<Layout> {
        let ways = [(false, 4), (true, 4), (false, 8), (true, 8)];
        ways.map(|(big, mark)| Layout { big, mark })
            .into_iter()
            .find(|layout| {
                let mut numbers = Numbers::new(opening, layout.big);
                layout.length(&mut numbers) == Ok(84)
                    && matches!(numbers.take(4), Ok(b"CORD" | b"VELD"))
            })
    }

    fn length(self, numbers: &mut Numbers) -> Result<u64, String> {
        let length = match self.mark {
            4 => i64::from(numbers.i32()?),
            _ => numbers.i64()?,
        };
        u64::try_from(length).map_err(|_| "a record's length is below 0".into())
    }

    /// The bytes of a record of `length`, with its length before and after.
    fn around(self, length: u64) -> u64 {
        length + 2 * self.mark as u64
    }

    /// The record that `numbers` are at, which has to be of `length` bytes.
    fn record<'a>(self, numbers: &mut Numbers<'a>, length: u64) -> Result<Numbers<'a>, String> {
        let before = self.length(numbers)?;
        if before != length {
            return Err(format!("a record is of {before} bytes and not {length}"));
        }
        let record = numbers.take(length as usize)?;
        match self.length(numbers)? == length {
            true => Ok(Numbers::new(record, self.big)),
            false => Err("a record does not end where it says".into()),
        }
    }
}

/// The frames of `stored`.
pub(super) fn open(stored: Stored) -> Result<Run, String> {
    let opening = stored.at(0, stored.size().min(100) as usize)?;
    let layout = Layout::of(&opening).ok_or("it does not begin as a DCD file does")?;
    let mut at = layout.around(84);
    let mut head = Numbers::new(&opening, layout.big);
    let mut head = layout.record(&mut head, 84)?;
    if head.take(4)? == b"VELD" {
        return Err("it has velocities, and no positions".into());
    }
    let mut run = [0; 20];
    for number in &mut run[..9] {
        *number = head.i32()?;
    }
    // CHARMM, and those that write as it does, say their version last; X-PLOR says 0, has the
    // length of a step in 64 bits and no box.
    let timestep = head.take(8)?;
    for number in &mut run[11..] {
        *number = head.i32()?;
    }
    let is_charmm = run[19] != 0;
    let mut of_time = Numbers::new(timestep, layout.big);
    let timestep = of_time.real(!is_charmm)?;
    let has_cell = is_charmm && of_time.i32()? != 0;
    let has_fourth = is_charmm && run[11] != 0;

    // The title, whatever is in it.
    let mark = stored.at(at, layout.mark)?;
    at += layout.around(layout.length(&mut Numbers::new(&mark, layout.big))?);
    let mut record = |length: u64| {
        let whole = layout.around(length);
        let bytes = stored.at(at, usize::try_from(whole).map_err(|_| "it is too large")?)?;
        at += whole;
        layout.record(&mut Numbers::new(&bytes, layout.big), length)?;
        Ok::<_, String>(bytes[layout.mark..layout.mark + length as usize].to_vec())
    };
    let count = |number: i32| usize::try_from(number).map_err(|_| "a count is below 0".to_string());
    let atoms = count(Numbers::new(&record(4)?, layout.big).i32()?)?;
    if atoms == 0 {
        return Err("it is of no atoms".into());
    }
    let held = count(run[8])?;
    let moving = match held {
        0 => None,
        _ => {
            let free = atoms
                .checked_sub(held)
                .ok_or("more atoms are fixed than there are")?;
            let listed = record(4 * free as u64)?;
            let mut numbers = Numbers::new(&listed, layout.big);
            let one = |_| match count(numbers.i32()?)? {
                atom if (1..=atoms).contains(&atom) => Ok(atom - 1),
                atom => Err(format!("atom {atom} moves, and there are {atoms}")),
            };
            Some((0..free).map(one).collect::<Result<Vec<usize>, String>>()?)
        }
    };

    let cell = if has_cell { layout.around(48) } else { 0 };
    let axes = if has_fourth { 4 } else { 3 };
    let of = |atoms: usize| cell + axes * layout.around(4 * atoms as u64);
    let first = of(atoms);
    let each = moving.as_ref().map_or(first, |moving| of(moving.len()));
    let left = stored.size().saturating_sub(at);
    if left < first {
        return Err("it has no whole frame".into());
    }
    // As many as there are: the count at the head is as old as the run's beginning in a file that
    // is being written, and some write none.
    let count = 1 + usize::try_from((left - first) / each).map_err(|_| "it is too large")?;
    let (from, between) = (run[1], run[2]);
    // VMD and others that know nothing of the steps write them as 1 of 1.
    let says = timestep > 0.0 && timestep.is_finite() && between > 0;
    let is_said = says && !(timestep == 1.0 && between == 1);
    let mut dcd = Dcd {
        stored,
        layout,
        atoms,
        start: at,
        first,
        each,
        count,
        has_cell,
        steps: (from, between),
        step: is_said.then_some(timestep * AKMA),
        fixed: None,
        is_about_origin: false,
    };
    if let Some(moving) = moving {
        dcd.fixed = Some((moving, dcd.read(0)?.positions));
    }
    dcd.is_about_origin = dcd.is_first_about_origin()?;
    Ok(Run {
        atoms,
        frames: Box::new(dcd),
    })
}

impl Source for Dcd {
    fn count(&self) -> usize {
        self.count
    }

    fn read(&self, k: usize) -> Result<Frame, String> {
        self.frame(k).map_err(|e| format!("frame {}: {e}", k + 1))
    }
}

impl Dcd {
    /// Whether the first frame's atoms are more about the origin than about the middle of a box that
    /// has a corner there.
    fn is_first_about_origin(&self) -> Result<bool, String> {
        let first = self.frame(0)?;
        let sum = first.positions.iter().fold([0.0; 3], |sum, p| add(sum, *p));
        let centre = scale(sum, 1.0 / self.atoms.max(1) as f64);
        let middle = first.cell.map(|cell| cell.middle());
        Ok(middle.is_some_and(|middle| length(centre) < length(sub(centre, middle))))
    }

    fn frame(&self, k: usize) -> Result<Frame, String> {
        let (start, size) = match k {
            0 => (self.start, self.first),
            _ => (
                self.start + self.first + (k as u64 - 1) * self.each,
                self.each,
            ),
        };
        let bytes = self.stored.at(start, size as usize)?;
        let mut numbers = Numbers::new(&bytes, self.layout.big);
        let cell = match self.has_cell {
            true => {
                let mut record = self.layout.record(&mut numbers, 48)?;
                let mut six = [0.0; 6];
                for number in &mut six {
                    *number = record.f64()?;
                }
                cell(six).map(|cell| match self.is_about_origin {
                    true => cell.about([0.0; 3]),
                    false => cell,
                })
            }
            false => None,
        };
        let moving = self.fixed.as_ref().filter(|_| k > 0);
        let listed = moving.map_or(self.atoms, |(moving, _)| moving.len());
        let mut read = vec![[0.0; 3]; listed];
        for axis in 0..3 {
            let mut record = self.layout.record(&mut numbers, 4 * listed as u64)?;
            for position in &mut read {
                position[axis] = f64::from(record.f32()?);
            }
        }
        let positions = match moving {
            None => read,
            Some((moving, first)) => {
                let mut all = first.clone();
                for (&atom, position) in moving.iter().zip(read) {
                    all[atom] = position;
                }
                all
            }
        };
        let step = i64::from(self.steps.0) + k as i64 * i64::from(self.steps.1);
        Ok(Frame {
            comment: self
                .step
                .map_or_else(String::new, |_| format!("step {step}")),
            positions,
            time: self.step.map(|ps| ps * step as f64),
            cell,
            ..Frame::default()
        })
    }
}

/// The box that a frame's six numbers are: a, γ, b, β, α and c, the angles in degrees or as their
/// cosines. Or, from CHARMM's later versions, the box as a symmetric matrix: xx, xy, yy, xz, yz, zz.
fn cell(six: [f64; 6]) -> Option<UnitCell> {
    let [a, gamma, b, beta, alpha, c] = six;
    let angles = [alpha, beta, gamma];
    if angles.iter().all(|v| v.abs() <= 1.0) {
        // (the right angles of those that write cosines are often 0.00000001 off)
        let degrees = angles.map(|v| 90.0 - v.asin().to_degrees());
        return UnitCell::of_sides([a, b, c], degrees);
    }
    let is_of_sides = six.iter().all(|&v| v >= 0.0) && angles.iter().all(|&v| v <= 180.0);
    match UnitCell::of_sides([a, b, c], angles).filter(|_| is_of_sides) {
        Some(cell) => Some(cell),
        None => UnitCell::new([[a, gamma, beta], [gamma, b, alpha], [beta, alpha, c]]),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A file of `atoms` atoms and `frames` frames, atom `i` of frame `k` at (i, k, 0.5), as a
    /// machine writes it, with the atoms `fixed` (from 1) as the first frame has them.
    fn written(layout: Layout, atoms: i32, frames: i32, fixed: &[i32]) -> Vec<u8> {
        written_from(0.0, layout, atoms, frames, fixed)
    }

    /// The same with every atom `from` farther along each axis.
    fn written_from(from: f32, layout: Layout, atoms: i32, frames: i32, fixed: &[i32]) -> Vec<u8> {
        let int = |v: i32| match layout.big {
            true => v.to_be_bytes(),
            false => v.to_le_bytes(),
        };
        let real = |v: f32| int(v.to_bits() as i32);
        let record = |bytes: Vec<u8>| {
            let mut mark = int(bytes.len() as i32).to_vec();
            let zeros = vec![0; layout.mark - 4];
            mark = if layout.big {
                [zeros, mark].concat()
            } else {
                [mark, zeros].concat()
            };
            [mark.clone(), bytes, mark].concat()
        };
        let mut head = b"CORD".to_vec();
        for k in 0..20 {
            head.extend(match k {
                1 => int(100),
                2 => int(50),
                8 => int(fixed.len() as i32),
                9 => real(0.04),
                10 => int(1),
                19 => int(24),
                _ => int(0),
            });
        }
        let mut title = int(1).to_vec();
        title.extend([b' '; 80]);
        let mut file = [record(head), record(title), record(int(atoms).to_vec())].concat();
        let moving: Vec<i32> = (1..=atoms).filter(|a| !fixed.contains(a)).collect();
        if !fixed.is_empty() {
            file.extend(record(moving.iter().flat_map(|&a| int(a)).collect()));
        }
        for k in 0..frames {
            let six = [30.0_f64, 90.0, 40.0, 90.0, 90.0, 50.0];
            let six = six.map(|v| {
                if layout.big {
                    v.to_be_bytes()
                } else {
                    v.to_le_bytes()
                }
            });
            file.extend(record(six.concat()));
            let listed: Vec<i32> = if k == 0 {
                (1..=atoms).collect()
            } else {
                moving.clone()
            };
            for axis in 0..3 {
                let one = |&a: &i32| real([(a - 1) as f32, k as f32, 0.5][axis] + from);
                file.extend(record(listed.iter().flat_map(one).collect()));
            }
        }
        file
    }

    #[test]
    fn every_machines_records_are_read() {
        for (big, mark) in [(false, 4), (true, 4), (false, 8), (true, 8)] {
            let bytes = written(Layout { big, mark }, 5, 3, &[]);
            let run = open(Stored::held(bytes.clone())).expect("it reads").frames;
            assert_eq!(run.count(), 3);
            let last = run.read(2).expect("it reads");
            assert_eq!(last.positions[4], [4.0, 2.0, 0.5]);
            assert_eq!(last.cell.expect("a box").edges[2], [0.0, 0.0, 50.0]);
            assert_eq!(last.comment, "step 200");
            let time = last.time.expect("the file says");
            assert!((time - 200.0 * f64::from(0.04_f32) * AKMA).abs() < 1e-9);
            // The last frame not whole: left out.
            let cut = bytes[..bytes.len() - 3].to_vec();
            assert_eq!(
                open(Stored::held(cut))
                    .expect("two are whole")
                    .frames
                    .count(),
                2
            );
            let cut = bytes[..bytes.len() / 4].to_vec();
            assert!(open(Stored::held(cut)).is_err());
        }
        assert!(open(Stored::held(b"PK not one".to_vec())).is_err());
    }

    #[test]
    fn atoms_held_fixed_are_where_the_first_frame_has_them() {
        let layout = Layout {
            big: false,
            mark: 4,
        };
        let run = open(Stored::held(written(layout, 4, 3, &[2, 3])))
            .expect("it reads")
            .frames;
        assert_eq!(run.count(), 3);
        let ys: Vec<f64> = run
            .read(2)
            .expect("it reads")
            .positions
            .iter()
            .map(|p| p[1])
            .collect();
        assert_eq!(ys, [2.0, 0.0, 0.0, 2.0]);
    }

    #[test]
    fn the_box_is_where_the_atoms_are() {
        let layout = Layout {
            big: false,
            mark: 4,
        };
        // A box of 30 by 40 by 50 about the origin, or with a corner there.
        for (from, middle) in [(0.0, [0.0; 3]), (18.0, [15.0, 20.0, 25.0])] {
            let file = written_from(from, layout, 4, 2, &[]);
            let run = open(Stored::held(file)).expect("it reads").frames;
            for k in 0..2 {
                let cell = run.read(k).expect("it reads").cell.expect("a box");
                assert_eq!(cell.middle(), middle);
            }
        }
    }

    #[test]
    fn a_box_is_read_however_it_is_written() {
        let of = |six| cell(six).expect("a box").edges;
        let square = [[30.0, 0.0, 0.0], [0.0, 40.0, 0.0], [0.0, 0.0, 50.0]];
        assert_eq!(of([30.0, 90.0, 40.0, 90.0, 90.0, 50.0]), square);
        assert_eq!(of([30.0, 0.0, 40.0, 0.0, 0.0, 50.0]), square);
        // A matrix, by a number that is no angle.
        let matrix = of([30.0, -2.0, 40.0, 1.5, 1.0, 50.0]);
        assert_eq!(
            matrix,
            [[30.0, -2.0, 1.5], [-2.0, 40.0, 1.0], [1.5, 1.0, 50.0]]
        );
        assert_eq!(cell([0.0; 6]), None);
    }
}
