//! Where atoms are found through a run: how many there are on average at each place, as a map
//! ([`Kind::Presence`]). Of the water round a protein it shows the places that hold one in frame after frame; of
//! ions and ligands, where they stay.
//!
//! Space is cut into cells, and in each the atoms of every frame are counted: the number at a cell's middle is
//! how many it held on average, by its volume, per Å³. That says something only where the frames are laid over one another,
//! and the molecules whole: else what stands still by the protein is everywhere.
//!
//! The same cells count in how many of the frames there is a pocket at each place ([`Kind::Room`]): the room
//! that the pockets of a frame have ([`crate::pockets::room`]), each cell of it once.

use std::collections::HashMap;

use crate::map::{Grid, Kind, Map};
use crate::polymer::is_water;
use crate::{Element, Trajectory};

/// How wide a cell is unless it is said, Å.
pub const USUAL: f64 = 1.0;

/// The narrowest and the widest, Å.
pub const CELLS: [f64; 2] = [0.1, 10.0];

/// How many water molecules there are in an Å³ of water, at 25 °C.
pub const WATER: f64 = 0.0333;

/// The most cells a map has: of so many the file is half a gigabyte.
const MOST: usize = 1 << 26;

/// How many cells there are along each side of a [`Counts`]' block.
const SIDE: i32 = 8;

/// The atoms of `trajectory` that are counted of those `marked`: neither hydrogens, which stand by atoms that
/// are, unless there is nothing else, nor sites that are no atoms, such as a water model's fourth; and whether they
/// are all the oxygens of water.
pub fn counted(trajectory: &Trajectory, marked: &[bool]) -> (Vec<u32>, bool) {
    let of = |is_one: &dyn Fn(usize) -> bool| -> Vec<u32> {
        let atoms = (0..marked.len()).filter(|&i| marked[i] && is_one(i));
        atoms.map(|i| i as u32).collect()
    };
    let is_heavy = |i: usize| match trajectory.elements[i] {
        Element::H => false,
        Element::UNKNOWN => trajectory.bead(i).is_some(),
        _ => true,
    };
    let heavy = of(&is_heavy);
    let atoms = match heavy.is_empty() {
        true => of(&|i| !trajectory.is_massless(i)),
        false => heavy,
    };
    let is_of_water = |&i: &u32| {
        let i = i as usize;
        let residue = trajectory.labels.get(i);
        // (a bead of water is of several molecules, and of no element)
        trajectory.elements[i] == Element::O && residue.is_some_and(|l| is_water(&l.residue))
    };
    let is_water = !atoms.is_empty() && atoms.iter().all(is_of_water);
    (atoms, is_water)
}

/// How many atoms were found in each cell, in the frames counted so far.
#[doc(alias("histogram", "volmap", "DensityAnalysis"))]
#[derive(Clone, Debug)]
pub struct Counts {
    /// How wide a cell is, Å. One's middle is at the origin.
    cell: f64,
    /// Those of the cells where any was found, by blocks of [`SIDE`] cells each way.
    blocks: HashMap<[i32; 3], Vec<u32>>,
    frames: usize,
}

impl Counts {
    /// Of no frame yet, in cells as wide as `cell` says, Å; or why there are none such.
    pub fn new(cell: f64) -> Result<Counts, String> {
        let [least, most] = CELLS;
        if !(least..=most).contains(&cell) {
            return Err(format!("cells are from {least} to {most} Å wide"));
        }
        Ok(Counts {
            cell,
            blocks: HashMap::new(),
            frames: 0,
        })
    }

    /// How many frames were counted.
    pub fn frames(&self) -> usize {
        self.frames
    }

    /// Counts `atoms` in `frames` of `run`, with `share` of the machine's threads. A frame that cannot be read is
    /// none, and an atom that is not in one is nowhere.
    pub fn count(&mut self, run: &Trajectory, atoms: &[u32], frames: &[usize], share: f64) {
        self.count_by(run, frames, share, |counts, at| counts.add(at, atoms));
    }

    /// Counts in each of `frames` of `run` the cells that the pockets between `atoms` have room in, each once.
    /// A frame whose pockets cannot be looked for is none.
    pub fn count_rooms(&mut self, run: &Trajectory, atoms: &[u32], frames: &[usize], share: f64) {
        let cell = self.cell;
        self.count_by(run, frames, share, |counts, at| {
            if let Ok(pockets) = crate::pockets::of(run, at, atoms) {
                counts.add_cells(crate::pockets::room(&pockets, cell));
            }
        });
    }

    /// Counts what `add` does of each of `frames` of `run`, where the atoms are in it, with `share` of the
    /// machine's threads.
    fn count_by(
        &mut self,
        run: &Trajectory,
        frames: &[usize],
        share: f64,
        add: impl Fn(&mut Counts, &[[f64; 3]]) + Sync,
    ) {
        let threads = (crate::parallel::threads() as f64 * share).round() as usize;
        let some = frames.len().div_ceil(threads.max(1)).max(1);
        let parts: Vec<&[usize]> = frames.chunks(some).collect();
        let count = |k: usize| {
            let mut counts = Counts {
                blocks: HashMap::new(),
                frames: 0,
                ..*self
            };
            for &frame in parts[k] {
                if let Ok(frame) = run.frames.once(frame) {
                    add(&mut counts, frame.exact());
                }
            }
            counts
        };
        let counted = crate::parallel::in_parallel_on(threads, parts.len(), count);
        counted.into_iter().for_each(|counts| self.take_in(counts));
    }

    /// Counts `atoms` of one frame, which are `at` these places.
    fn add(&mut self, at: &[[f64; 3]], atoms: &[u32]) {
        let places = atoms.iter().map(|&atom| at[atom as usize]);
        let there = places.filter(|place| place.iter().all(|v| v.is_finite()));
        let cell = self.cell;
        self.add_cells(there.map(|place| place.map(|v| (v / cell + 0.5).floor() as i32)));
    }

    /// Counts one more in each of `cells` of one frame; a cell's middle is where its numbers are, by its width.
    fn add_cells(&mut self, cells: impl IntoIterator<Item = [i32; 3]>) {
        self.frames += 1;
        for cell in cells {
            let block = cell.map(|k| k.div_euclid(SIDE));
            let [x, y, z] = cell.map(|k| k.rem_euclid(SIDE));
            let empty = || vec![0; (SIDE * SIDE * SIDE) as usize];
            let counts = self.blocks.entry(block).or_insert_with(empty);
            counts[((z * SIDE + y) * SIDE + x) as usize] += 1;
        }
    }

    fn take_in(&mut self, other: Counts) {
        self.frames += other.frames;
        for (block, counts) in other.blocks {
            match self.blocks.entry(block) {
                std::collections::hash_map::Entry::Vacant(entry) => {
                    entry.insert(counts);
                }
                std::collections::hash_map::Entry::Occupied(mut entry) => {
                    let mine = entry.get_mut().iter_mut();
                    mine.zip(counts).for_each(|(mine, more)| *mine += more);
                }
            }
        }
    }

    /// The map of it, with an empty cell all round; `is_water` is whether it is of water's oxygens. Or why there is none.
    pub fn map(&self, is_water: bool) -> Result<Map, String> {
        let each = 1.0 / (self.frames as f64 * self.cell.powi(3));
        self.map_as(Kind::Presence { is_water }, each)
    }

    /// The map of the [rooms counted](Self::count_rooms): in how many of the frames each cell had some, in
    /// percent. Or why there is none.
    pub fn map_of_rooms(&self) -> Result<Map, String> {
        self.map_as(Kind::Room, 100.0 / self.frames as f64)
    }

    /// The map of it as `kind`, each count times `each`.
    fn map_as(&self, kind: Kind, each: f64) -> Result<Map, String> {
        let mut low = [i32::MAX; 3];
        let mut high = [i32::MIN; 3];
        let mut found = Vec::new();
        for (block, counts) in &self.blocks {
            let cells = (0..).zip(counts).filter(|(_, &count)| count > 0);
            for (k, &count) in cells {
                let within = [k % SIDE, k / SIDE % SIDE, k / (SIDE * SIDE)];
                let cell: [i32; 3] = std::array::from_fn(|axis| block[axis] * SIDE + within[axis]);
                for axis in 0..3 {
                    low[axis] = low[axis].min(cell[axis]);
                    high[axis] = high[axis].max(cell[axis]);
                }
                found.push((cell, count));
            }
        }
        if found.is_empty() {
            return Err("none of it is in any frame".into());
        }
        let size: [usize; 3] =
            std::array::from_fn(|axis| (i64::from(high[axis]) - i64::from(low[axis]) + 3) as usize);
        let all = size[0].checked_mul(size[1]);
        let all = all.and_then(|n| n.checked_mul(size[2]));
        let Some(all) = all.filter(|&all| all <= MOST) else {
            let [x, y, z] = size.map(|n| n as f64 * self.cell);
            return Err(format!(
                "it is all over {x:.0} × {y:.0} × {z:.0} Å: too many cells of {} Å",
                self.cell
            ));
        };
        let mut values = vec![0.0f32; all];
        for (cell, count) in found {
            let [x, y, z]: [usize; 3] =
                std::array::from_fn(|axis| (cell[axis] - low[axis] + 1) as usize);
            values[(z * size[1] + y) * size[0] + x] = (f64::from(count) * each) as f32;
        }
        let along = |axis: usize| std::array::from_fn(|k| if k == axis { self.cell } else { 0.0 });
        let grid = Grid {
            size,
            origin: low.map(|k| f64::from(k - 1) * self.cell),
            steps: [along(0), along(1), along(2)],
        };
        Map::new(kind, grid, values, false)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats::gro;

    /// A water whose oxygen is at each of `places` in turn, its hydrogens beside it, and an ion that stands still.
    fn run(places: &[[f64; 3]]) -> Trajectory {
        let frame = |&[x, y, z]: &[f64; 3]| {
            let atoms = [
                ("    1SOL     OW    1", [x, y, z]),
                ("    1SOL    HW1    2", [x + 0.9, y, z]),
                ("    1SOL    HW2    3", [x, y + 0.9, z]),
                ("    2NA      NA    4", [5.0; 3]),
            ];
            let lines = atoms.map(|(name, place)| {
                let [x, y, z] = place.map(|v| v / 10.0);
                format!("{name}{x:8.3}{y:8.3}{z:8.3}\n")
            });
            format!("made\n    4\n{}   5.0   5.0   5.0\n", lines.concat())
        };
        let frames: Vec<String> = places.iter().map(frame).collect();
        gro::parse(&frames.concat()).expect("it reads")
    }

    fn map_of(run: &Trajectory, marked: [bool; 4], cell: f64) -> Map {
        let (atoms, is_water) = counted(run, &marked);
        let mut counts = Counts::new(cell).expect("a cell");
        // (some at a time, as a window does)
        let all: Vec<usize> = (0..run.frames.count()).collect();
        for some in all.chunks(3) {
            counts.count(run, &atoms, some, 1.0);
        }
        counts.map(is_water).expect("a map")
    }

    #[test]
    fn a_cell_has_how_many_atoms_are_in_it_on_average_by_its_volume() {
        let run = run(&[
            [0.0; 3],
            [0.2, 0.0, -0.2],
            [-9.0, 0.0, 0.0],
            [0.0, 0.4, 0.0],
        ]);
        let map = map_of(&run, [true, true, true, false], 1.0);
        assert_eq!(map.kind, Kind::Presence { is_water: true });
        assert_eq!(map.at([0.0; 3]), Some(0.75));
        assert_eq!(map.at([-9.0, 0.0, 0.0]), Some(0.25));
        assert_eq!(map.at([-4.0, 0.0, 0.0]), Some(0.0));
        // All of them in one frame, whatever the cells: the hydrogens are not counted.
        for cell in [0.5, 1.0, 2.0] {
            let map = map_of(&run, [true, true, true, false], cell);
            let sum: f64 = map.values().iter().map(|&v| f64::from(v)).sum();
            assert!((sum * cell.powi(3) - 1.0).abs() < 1e-6, "{cell}");
        }
    }

    #[test]
    fn a_site_that_is_no_atom_is_not_counted() {
        let mut run = run(&[[0.0; 3]]);
        run.elements[2] = Element::UNKNOWN;
        assert_eq!(counted(&run, &[true; 4]), (vec![0, 3], false));
        assert_eq!(counted(&run, &[true, true, true, false]), (vec![0], true));
        assert_eq!(counted(&run, &[false, true, true, false]), (vec![1], false));
    }

    #[test]
    fn it_ends_in_an_empty_cell_all_round() {
        let run = run(&[[0.0; 3], [3.0, 0.0, 0.0]]);
        let map = map_of(&run, [true, false, false, true], 1.0);
        assert_eq!(map.kind, Kind::Presence { is_water: false });
        assert_eq!((map.grid().size, map.grid().origin), ([8; 3], [-1.0; 3]));
        assert_eq!(map.at([5.0; 3]), Some(1.0));
    }

    #[test]
    fn what_cannot_be_is_said() {
        assert!(Counts::new(0.0).is_err());
        assert!(Counts::new(f64::NAN).is_err());
        let mut run = run(&[[0.0; 3], [0.0; 3]]);
        run.frames.edit(1).positions[0] = [f64::NAN; 3];
        let mut counts = Counts::new(0.1).expect("a cell");
        let why = counts.map(true).expect_err("nothing yet");
        assert!(why.contains("in any frame"));
        counts.count(&run, &[0], &[0, 1], 1.0);
        assert_eq!(counts.frames(), 2);
        counts.map(true).expect("the atom is in one of the two");
        counts.add(&[[900.0; 3]], &[0]);
        let why = counts.map(true).expect_err("too far apart");
        assert!(why.contains("too many cells of 0.1 Å"), "{why}");
    }
}
