//! How a system moves: its frames laid over one of them, how far each is from that one (RMSD), and
//! how much each atom moves about its mean place (RMSF).
//!
//! A simulated molecule drifts and tumbles, which says nothing of its shape; laid over one frame by
//! some of its atoms ([`Fit`]), what is left is how the shape changes. The fit is the least squares of
//! those atoms' distances ([`superpose::fit`]), each atom counting as much as another.
//!
//! - **RMSD** of a frame: the root of the mean of the squared distances of the atoms measured from
//!   where the frame it is laid over has them.
//! - **RMSF** of an atom: the root of the mean over the frames of its squared distance from its mean
//!   place, the frames laid so.
//!
//! What stands for a protein, DNA or RNA there is one atom of each residue ([`representatives`]): its
//! alpha carbon or its C4′.

use std::fmt;
use std::sync::Arc;

use crate::assembly::Operation;
use crate::parallel::{in_parallel_on, threads};
use crate::polymer::{is_water, Polymer};
use crate::superpose;
use crate::vector::{add, dot, sub};
use crate::{Element, Frame, Trajectory};

/// The fewest atoms that fix how a frame is turned: two leave the turn about them open.
const FEWEST: usize = 3;

/// Atoms that stand for what they are of.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Representatives {
    /// They, in order.
    pub atoms: Vec<u32>,
    /// What they are.
    pub kind: Kind,
}

/// What [`Representatives`] are.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// The alpha carbons of amino acids.
    AlphaCarbons,
    /// The C4′s of nucleotides.
    Sugars,
    /// Both.
    AlphaCarbonsAndSugars,
    /// Atoms, hydrogens left out.
    Atoms,
}

impl fmt::Display for Representatives {
    /// `214 alpha carbons`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let what = match self.kind {
            Kind::AlphaCarbons => "alpha carbons",
            Kind::Sugars => "C4′s",
            Kind::AlphaCarbonsAndSugars => "alpha carbons and C4′s",
            Kind::Atoms => "atoms",
        };
        write!(f, "{} {what}", self.atoms.len())
    }
}

/// What stands for the atoms of `trajectory` that are `among`: of proteins, DNA and RNA, one atom of
/// each residue, its alpha carbon or C4′. Where those are too few to lay a frame by, every atom but
/// hydrogens; and of those, where they are not all that there is to choose from, water and ions are
/// left out, which go their own ways.
pub fn representatives(
    trajectory: &Trajectory,
    polymer: &Polymer,
    among: impl Fn(u32) -> bool,
) -> Representatives {
    let amino = polymer.residue_count();
    let traces = polymer.monomers().enumerate();
    let traces = traces.filter(|(_, (_, trace))| among(*trace));
    let (mut atoms, mut sugars) = (Vec::new(), 0);
    for (k, (_, trace)) in traces {
        atoms.push(trace);
        sugars += usize::from(k >= amino);
    }
    if atoms.len() >= FEWEST {
        let kind = match sugars {
            0 => Kind::AlphaCarbons,
            all if all == atoms.len() => Kind::Sugars,
            _ => Kind::AlphaCarbonsAndSugars,
        };
        atoms.sort_unstable();
        return Representatives { atoms, kind };
    }
    let is_heavy = |atom: &u32| {
        let element = trajectory.elements[*atom as usize];
        element != Element::H && element != Element::UNKNOWN
    };
    let all = (0..trajectory.elements.len() as u32).filter(|&atom| among(atom));
    let heavy: Vec<u32> = all.filter(is_heavy).collect();
    // (alone in its residue, as an ion is: of a file that names none, no atom is)
    let mut stays = vec![true; trajectory.elements.len()];
    if trajectory.labels.len() == trajectory.elements.len() {
        for residue in trajectory.residues() {
            let label = &trajectory.labels[residue.start as usize];
            if is_water(&label.residue) || residue.len() == 1 && !label.is_blank() {
                residue.for_each(|atom| stays[atom as usize] = false);
            }
        }
    }
    let staying = heavy.iter().copied().filter(|&atom| stays[atom as usize]);
    let staying: Vec<u32> = staying.collect();
    Representatives {
        atoms: match staying.len() < FEWEST {
            true => heavy,
            false => staying,
        },
        kind: Kind::Atoms,
    }
}

/// How every frame is laid over one of them.
#[derive(Clone, Debug, PartialEq)]
pub struct Fit {
    /// The atoms that are brought as near as they go, and where.
    atoms: Arc<[(u32, [f64; 3])]>,
}

impl Fit {
    /// Over frame `onto` of `trajectory` by `atoms`; or why not.
    pub fn new(trajectory: &Trajectory, atoms: &[u32], onto: usize) -> Result<Fit, String> {
        if atoms.len() < FEWEST {
            return Err(format!(
                "a frame is laid over another by {FEWEST} atoms or more, not {}",
                atoms.len()
            ));
        }
        let onto = trajectory.frames.get(onto)?;
        let atoms = atoms.iter().map(|&a| (a, onto.positions[a as usize]));
        Ok(Fit {
            atoms: atoms.collect(),
        })
    }

    /// Where `frame` goes to lie over it.
    pub fn of(&self, frame: &Frame) -> Operation {
        let (from, to): (Vec<[f64; 3]>, Vec<[f64; 3]>) = self
            .atoms
            .iter()
            .map(|&(atom, to)| (frame.positions[atom as usize], to))
            .unzip();
        superpose::fit(&from, &to)
    }

    /// `frame`, laid so, and its box with it.
    fn laid(&self, frame: &Frame) -> Frame {
        let operation = self.of(frame);
        let positions = frame.positions.iter().map(|p| operation.apply(*p));
        Frame {
            positions: positions.collect(),
            cell: frame.cell.map(|cell| cell.moved(&operation)),
            ..frame.clone()
        }
    }
}

impl Trajectory {
    /// The same with every frame laid as `fit` says.
    pub fn fitted(&self, fit: &Fit) -> Trajectory {
        let fit = fit.clone();
        Trajectory {
            frames: self.frames.map(move |frame| fit.laid(frame)),
            ..self.clone()
        }
    }
}

/// The measuring of a run, frame after frame: in any order, each once.
pub struct Measuring {
    trajectory: Trajectory,
    fit: Fit,
    /// The atoms measured, and where the frame laid over has them.
    of: Vec<(u32, [f64; 3])>,
    rmsd: Vec<f64>,
    times: Vec<Option<f64>>,
    /// How many frames are measured, and over them, of each atom the sum of its ways from where the
    /// frame laid over has it, and of their squares.
    count: usize,
    sums: Vec<([f64; 3], f64)>,
}

impl Measuring {
    /// Of `atoms` in the frames of `trajectory`, laid over frame `onto` as `fit` says; or why not.
    pub fn new(
        trajectory: &Trajectory,
        fit: Fit,
        atoms: &[u32],
        onto: usize,
    ) -> Result<Measuring, String> {
        // Where that frame lies itself, should it have been laid elsewhere since.
        let onto = fit.laid(&*trajectory.frames.get(onto)?);
        let of = atoms.iter().map(|&a| (a, onto.positions[a as usize]));
        Ok(Measuring {
            of: of.collect(),
            rmsd: vec![f64::NAN; trajectory.frames.count()],
            times: vec![None; trajectory.frames.count()],
            count: 0,
            sums: vec![([0.0; 3], 0.0); atoms.len()],
            trajectory: trajectory.clone(),
            fit,
        })
    }

    /// Measures `frames`, on a `share` of the machine's threads, 1 being all of them; those that cannot
    /// be read stay unmeasured.
    pub fn measure(&mut self, frames: &[usize], share: f64) {
        let ways = |k: usize| {
            let frame = self.trajectory.frames.once(frames[k]).ok()?;
            let operation = self.fit.of(&frame);
            let way = |(atom, from): &(u32, [f64; 3])| {
                sub(operation.apply(frame.positions[*atom as usize]), *from)
            };
            let ways: Vec<[f64; 3]> = self.of.iter().map(way).collect();
            Some((frame.time, ways))
        };
        let threads = (threads() as f64 * share).round() as usize;
        let measured = in_parallel_on(threads, frames.len(), ways);
        for (&k, ways) in frames.iter().zip(measured) {
            let Some((time, ways)) = ways else {
                continue;
            };
            self.times[k] = time;
            let squares = ways.iter().map(|way| dot(*way, *way));
            self.rmsd[k] = (squares.sum::<f64>() / ways.len() as f64).sqrt();
            self.count += 1;
            for ((sum, squares), way) in self.sums.iter_mut().zip(ways) {
                *sum = add(*sum, way);
                *squares += dot(way, way);
            }
        }
    }

    /// Each frame's RMSD, Å; not a number where it is not measured.
    pub fn rmsd(&self) -> &[f64] {
        &self.rmsd
    }

    /// When each frame measured is, ps, where its file says.
    pub fn times(&self) -> &[Option<f64>] {
        &self.times
    }

    /// Each atom's RMSF, Å, over the frames measured; none before the first.
    pub fn rmsf(&self) -> Vec<f64> {
        if self.count == 0 {
            return Vec::new();
        }
        let count = self.count as f64;
        let each = self.sums.iter().map(|(sum, squares)| {
            let mean = sum.map(|v| v / count);
            // (rounding may leave what does not move a little under nothing)
            (squares / count - dot(mean, mean)).max(0.0).sqrt()
        });
        each.collect()
    }
}

/// When the frames of a run are, ps, where they are evenly apart in time: the first, and how long after
/// it each next is. `times` are those known; none where they are not so, as of files put one after
/// another, or where fewer than two are known.
pub fn evenly_apart(times: &[Option<f64>]) -> Option<(f64, f64)> {
    let mut known = times
        .iter()
        .enumerate()
        .filter_map(|(k, t)| Some((k, (*t)?)));
    let (first, start) = known.next()?;
    let (last, end) = known.next_back()?;
    let each = (end - start) / (last - first) as f64;
    let from = start - each * first as f64;
    // Files have them in 32 bits, and steps of 2 fs are written to fewer digits still.
    let near = |(k, t): (usize, f64)| (from + each * k as f64 - t).abs() < 0.1 * each;
    (each > 0.0 && known.all(near)).then_some((from, each))
}

/// The table of each frame's RMSD, as CSV: the frames from 1, and when each is where `times` says.
pub fn rmsd_table(rmsd: &[f64], times: &[Option<f64>]) -> String {
    let timed = times.iter().any(Option::is_some);
    let mut table = String::from(match timed {
        true => "frame,time (ps),RMSD (Å)\n",
        false => "frame,RMSD (Å)\n",
    });
    for (k, rmsd) in rmsd.iter().enumerate().filter(|(_, rmsd)| !rmsd.is_nan()) {
        let time = times.get(k).copied().flatten();
        let time = match (timed, time) {
            (true, Some(time)) => format!("{time},"),
            (true, None) => ",".into(),
            (false, _) => String::new(),
        };
        table += &format!("{},{time}{rmsd:.4}\n", k + 1);
    }
    table
}

/// The table of the RMSF of `atoms` of `trajectory`, as CSV: the number of each, from 1, and who it
/// is where the file says.
pub fn rmsf_table(rmsf: &[f64], atoms: &[u32], trajectory: &Trajectory) -> String {
    let named = trajectory.labels.len() == trajectory.elements.len();
    let mut table = String::from(match named {
        true => "chain,residue,number,atom,index,RMSF (Å)\n",
        false => "index,RMSF (Å)\n",
    });
    // (a name with a comma or a quotation mark in it, which an mmCIF file may have)
    let field = |text: &str| match text.contains([',', '"']) {
        true => format!("\"{}\"", text.replace('"', "\"\"")),
        false => text.to_string(),
    };
    for (&atom, rmsf) in atoms.iter().zip(rmsf) {
        if named {
            let label = &trajectory.labels[atom as usize];
            for part in [&label.chain, &label.residue, &label.number, &label.name] {
                table += &field(part);
                table.push(',');
            }
        }
        let number = trajectory.number_of(atom as usize);
        table += &format!("{number},{rmsf:.4}\n");
    }
    table
}

/// The frames of `count` in the order a run is measured in: every so many over the whole of it, then
/// those between, so that its course is seen long before all of it is read.
pub fn coarse_to_fine(count: usize) -> Vec<usize> {
    let mut order = Vec::with_capacity(count);
    let mut step = count.next_power_of_two();
    // A hundred or so first; then four times as many each time.
    while count / step < 100 && step > 1 {
        step /= 2;
    }
    let mut last = 0;
    loop {
        order.extend(
            (0..count)
                .step_by(step)
                .filter(|k| last == 0 || k % last != 0),
        );
        if step == 1 {
            return order;
        }
        (last, step) = (step, (step / 4).max(1));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats::pdb;
    use crate::frames::Frames;
    use crate::model::distance;
    use crate::{Filling, UnitCell};

    fn crambin() -> (Trajectory, Polymer) {
        let t = pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("it reads");
        let polymer = Polymer::of(&t);
        (t, polymer)
    }

    /// A turn about x and z, and a shift.
    fn turn(angle: f64) -> Operation {
        let (s, c) = angle.sin_cos();
        let about_x = Operation {
            rotation: [[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]],
            translation: [3.0, -7.0, 40.0 * angle],
        };
        let about_z = Operation {
            rotation: [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]],
            translation: [-1.0, 2.0, 0.5],
        };
        about_z.after(&about_x)
    }

    /// Crambin in frames that tumble, with the last of its atoms, a residue's, moved by `off` in
    /// each.
    fn tumbling(off: &[[f64; 3]]) -> (Trajectory, Polymer, u32) {
        let (t, polymer) = crambin();
        let first = t.frames.first();
        let last = polymer.monomers().last().expect("it has one").1;
        let frames = off.iter().enumerate().map(|(k, off)| {
            let operation = turn(0.7 * k as f64);
            let mut frame = (*first).clone();
            let atom = &mut frame.positions[last as usize];
            *atom = add(*atom, *off);
            for p in &mut frame.positions {
                *p = operation.apply(*p);
            }
            frame
        });
        let frames = Frames::held(frames.collect());
        (Trajectory { frames, ..t }, polymer, last)
    }

    #[test]
    fn frames_that_tumble_are_laid_where_the_one_is() {
        let (t, polymer, _) = tumbling(&[[0.0; 3]; 4]);
        let by = representatives(&t, &polymer, |_| true);
        assert_eq!(by.to_string(), "46 alpha carbons");
        let fit = Fit::new(&t, &by.atoms, 2).expect("there are enough");
        let laid = t.fitted(&fit);
        let onto = t.frames.at(2);
        for k in 0..4 {
            let frame = laid.frames.at(k);
            let pairs = frame.positions.iter().zip(&onto.positions);
            assert!(pairs.map(|(a, b)| distance(*a, *b)).all(|d| d < 1e-9));
        }
        assert!(Fit::new(&t, &by.atoms[..2], 0).is_err());
    }

    #[test]
    fn a_box_is_turned_with_its_frame() {
        let (mut t, polymer, _) = tumbling(&[[0.0; 3]; 2]);
        let cell = UnitCell::of_sides([40.0, 50.0, 60.0], [90.0, 80.0, 70.0]).expect("a box");
        let cell = cell.about([5.0; 3]).filled(Filling::Crystal);
        for k in 0..2 {
            t.frames.edit(k).cell = Some(cell.moved(&turn(0.7 * k as f64)));
        }
        let by = representatives(&t, &polymer, |_| true);
        let laid = t.fitted(&Fit::new(&t, &by.atoms, 0).expect("there are enough"));
        let [one, other] = [0, 1].map(|k| laid.frames.at(k).cell.expect("a box"));
        assert_eq!(other.filling, Filling::Crystal);
        assert!(distance(one.corner, other.corner) < 1e-9);
        for (a, b) in one.edges.iter().zip(&other.edges) {
            assert!(distance(*a, *b) < 1e-9);
        }
    }

    #[test]
    fn what_moves_is_measured_once_its_tumbling_is_taken_out() {
        // Fitted by what does not move, so that the numbers are known.
        let off = [[0.0; 3], [3.0, 0.0, 0.0], [0.0, 4.0, 0.0], [-3.0, 0.0, 0.0]];
        let (t, polymer, moved) = tumbling(&off);
        let all = representatives(&t, &polymer, |_| true).atoms;
        let still = representatives(&t, &polymer, |atom| atom != moved).atoms;
        assert_eq!((all.len(), still.len()), (46, 45));
        let fit = Fit::new(&t, &still, 0).expect("there are enough");
        let mut measuring = Measuring::new(&t, fit.clone(), &all, 0).expect("it reads");
        assert!(measuring.rmsf().is_empty());
        measuring.measure(&[2, 0], 1.0);
        assert!(measuring.rmsd()[1].is_nan() && (measuring.rmsd()[0]).abs() < 1e-9);
        measuring.measure(&[1, 3], 1.0);
        for (rmsd, off) in measuring.rmsd().iter().zip([0.0, 3.0, 4.0, 3.0]) {
            assert!((rmsd - off / 46.0_f64.sqrt()).abs() < 1e-9);
        }
        // About its mean place, (0, 1, 0): √((1 + 10 + 9 + 10) / 4).
        let rmsf = measuring.rmsf();
        assert!(rmsf[..45].iter().all(|v| *v < 1e-6));
        assert!((rmsf[45] - 7.5_f64.sqrt()).abs() < 1e-9);

        // The same of frames that are laid already.
        let laid = t.fitted(&Fit::new(&t, &still, 2).expect("there are enough"));
        let fit = Fit::new(&laid, &still, 0).expect("there are enough");
        let mut again = Measuring::new(&laid, fit, &all, 0).expect("it reads");
        again.measure(&[0, 1, 2, 3], 1.0);
        let pairs = again.rmsd().iter().zip(measuring.rmsd());
        assert!(pairs.map(|(a, b)| (a - b).abs()).all(|d| d < 1e-9));
        let pairs = again.rmsf().into_iter().zip(rmsf);
        assert!(pairs.map(|(a, b)| (a - b).abs()).all(|d| d < 1e-6));
    }

    #[test]
    fn what_stands_for_a_selection() {
        let of = |text: &str, among: &dyn Fn(u32) -> bool| {
            let t = pdb::parse(text).expect("it reads");
            representatives(&t, &Polymer::of(&t), among)
        };
        let dna = include_str!("../tests/data/1bna.pdb");
        assert_eq!(of(dna, &|_| true).to_string(), "24 C4′s");
        // Two residues: too few alpha carbons, so all their atoms.
        let crambin = include_str!("../tests/data/1crn.pdb");
        assert_eq!(of(crambin, &|atom| atom < 14).to_string(), "14 atoms");
        // Water goes its own way, unless it is all there is to lay by.
        let water = pdb::parse(dna).expect("it reads");
        let is_water = |&atom: &u32| is_water(&water.labels[atom as usize].residue);
        let first = (0..water.elements.len() as u32).find(is_water);
        let first = first.expect("there is water");
        let beside = of(dna, &|atom| atom < 4 || atom >= first);
        assert_eq!(beside.to_string(), "4 atoms");
        assert_eq!(of(dna, &|atom| atom >= first).atoms.len(), 80);
    }

    #[test]
    fn a_run_is_measured_all_over_first() {
        for count in [1, 2, 99, 100, 101, 4096, 8739] {
            let order = coarse_to_fine(count);
            let mut each = order.clone();
            each.sort_unstable();
            assert!(each.into_iter().eq(0..count));
            // The first hundred of many reach from end to end, evenly.
            if count > 1000 {
                let start = &order[..100];
                let step = start[1] - start[0];
                assert!(start.windows(2).all(|w| w[1] - w[0] == step));
                assert!(start[99] + 2 * step > count / 2);
            }
        }
    }

    #[test]
    fn frames_evenly_apart_in_time_are_known_from_some_of_them() {
        let every = |k: usize| Some(1000.0 + 20.0 * k as f64);
        let all: Vec<_> = (0..50).map(every).collect();
        assert_eq!(evenly_apart(&all), Some((1000.0, 20.0)));
        let some: Vec<_> = (0..50).map(|k| every(k).filter(|_| k % 7 == 3)).collect();
        assert_eq!(evenly_apart(&some), Some((1000.0, 20.0)));
        // The next part of a run that began at nought again; and none, or one, that says when it is.
        let again: Vec<_> = (0..50).map(|k| every(k % 25)).collect();
        assert_eq!(evenly_apart(&again), None);
        assert_eq!(evenly_apart(&[None, None]), None);
        assert_eq!(evenly_apart(&[Some(1.0), None]), None);
        assert_eq!(evenly_apart(&[Some(1.0), Some(1.0)]), None);
    }

    #[test]
    fn the_tables_name_what_the_file_does() {
        let rmsd = [0.0, f64::NAN, 1.234_56];
        assert_eq!(
            rmsd_table(&rmsd, &[Some(0.0), None, Some(2.5)]),
            "frame,time (ps),RMSD (Å)\n1,0,0.0000\n3,2.5,1.2346\n"
        );
        assert_eq!(
            rmsd_table(&rmsd, &[None; 3]),
            "frame,RMSD (Å)\n1,0.0000\n3,1.2346\n"
        );
        let (mut crambin, polymer) = crambin();
        crambin.labels[1].chain = "A,\"1\"".into();
        let of = representatives(&crambin, &polymer, |_| true);
        let table = rmsf_table(&[0.5, 0.25], &of.atoms[..2], &crambin);
        assert_eq!(
            table,
            "chain,residue,number,atom,index,RMSF (Å)\n\
             \"A,\"\"1\"\"\",THR,1,CA,2,0.5000\nA,THR,2,CA,9,0.2500\n"
        );
        crambin.labels.clear();
        let table = rmsf_table(&[0.5], &[6], &crambin);
        assert_eq!(table, "index,RMSF (Å)\n7,0.5000\n");
    }
}
