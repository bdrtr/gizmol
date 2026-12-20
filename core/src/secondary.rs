//! Secondary structure: which amino acids are in a helix, which in a strand of a sheet, and which
//! in neither — as the file states it, or, for a file that states none (a simulation's, a
//! predicted model), as the backbone's hydrogen bonds show it in the frame drawn.
//!
//! The hydrogen bonds are found as DSSP finds them (Kabsch and Sander, *Biopolymers* 22, 2577,
//! 1983): an electrostatic energy between each carbonyl and each amide group near it, a bond below
//! −0.5 kcal/mol. From the bonds, simplified from DSSP's eight classes to the three a cartoon
//! draws:
//!
//! - **helix**: two consecutive turns, `i - 1 → i + 3` and `i → i + 4`, make residues `i` to
//!   `i + 3` helical (DSSP's α-helix, `H`; its 3₁₀ and π helices are left as coil);
//! - **strand**: two or more residues in a row bridged to as many of another chain or a distant part
//!   of their own, in parallel or antiparallel, and what bulges between two such stretches (DSSP's
//!   ladders, `E`; an isolated bridge stays coil);
//! - a helix wins where both apply.
//!
//! A coarse-grained protein has no hydrogen bonds to find: only the trace of its backbone beads,
//! which stand where their amino acids' backbones are, as an alpha carbon nearly does. The same
//! rules are kept, with the trace's shapes for the bonds. A turn `i → i + 4` is where the trace
//! winds as an α-helix's does, `i` to `i + 3` and `i + 4` near and the twist right-handed. Two amino
//! acids are bridged where both are in a stretched stretch of trace and they lie side by side: near,
//! or between two pairs that are, along the two strands in opposite directions; near, and beside
//! another pair that is, in the same direction. Its 3₁₀ helices cannot be told from α-helices.

use std::collections::{HashMap, HashSet};

use crate::cells::Cells;
use crate::measure::Measure;
use crate::model::{distance, ChainOf};
use crate::polymer::Polymer;
use crate::Trajectory;

/// What an amino acid's stretch of backbone is folded into.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Secondary {
    /// A helix.
    Helix,
    /// A strand of a β sheet.
    Sheet,
    /// Neither: loops, turns, and the ends of chains.
    Coil,
}

impl Secondary {
    /// Its name, for a viewer to show.
    pub fn name(self) -> &'static str {
        match self {
            Secondary::Helix => "helix",
            Secondary::Sheet => "sheet",
            Secondary::Coil => "coil",
        }
    }

    /// Its colour, sRGB 0–1: Jmol's `structure` scheme for helices and strands, as the elements'
    /// colours are Jmol's; a light grey for the rest, Jmol's white being the paper's in a figure.
    pub fn colour(self) -> [f32; 3] {
        match self {
            Secondary::Helix => [1.0, 0.0, 128.0 / 255.0],
            Secondary::Sheet => [1.0, 200.0 / 255.0, 0.0],
            Secondary::Coil => [0.75, 0.75, 0.75],
        }
    }
}

/// A helix or a strand as a file states it: residues `first` to `last` of chain `chain`, numbered
/// as [`AtomLabel::number`](crate::AtomLabel::number) numbers them (the authors' numbers, with
/// insertion codes).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Span {
    /// [`Secondary::Helix`] or [`Secondary::Sheet`].
    pub kind: Secondary,
    /// Which of the system's structures it is in, from 0.
    pub structure: usize,
    /// The chain.
    pub chain: String,
    /// The first residue's number.
    pub first: String,
    /// The last residue's number.
    pub last: String,
}

/// Each amino acid's structure in frame `frame`, backbone by backbone in `polymer`'s order: as
/// the trajectory's file states it, if it states any ([`Trajectory::secondary`]), else from the
/// hydrogen bonds. Of several structures, each as its own file has it.
pub fn assign(trajectory: &Trajectory, polymer: &Polymer, frame: usize) -> Vec<Vec<Secondary>> {
    let stated = stated(trajectory);
    if !stated.contains(&false) {
        return from_spans(trajectory, polymer, &trajectory.secondary);
    }
    // (a system of coarse-grained proteins has no hydrogen bonds to find)
    let beads = polymer.backbones.iter().all(|b| b.residues[0].is_bead());
    let mut out = match beads {
        true => from_trace(trajectory, polymer, frame),
        false => from_hydrogen_bonds(trajectory, polymer, frame),
    };
    if stated.contains(&true) {
        let spans = from_spans(trajectory, polymer, &trajectory.secondary);
        for ((own, spans), backbone) in out.iter_mut().zip(spans).zip(&polymer.backbones) {
            if stated[trajectory.structure_of(backbone.residues[0].ca as usize)] {
                *own = spans;
            }
        }
    }
    out
}

/// Each amino acid's structure in each of `frames` of `trajectory`, in their order, one amino acid after
/// another as [`Polymer::monomers`] has them, and when each frame is where its file says: from where the
/// atoms are in that frame, whatever a file states, which is of one frame alone. On a `share` of the machine's
/// threads; none of a frame that cannot be read.
pub fn followed_in(
    trajectory: &Trajectory,
    polymer: &Polymer,
    frames: &[usize],
    share: f64,
) -> Vec<Option<(Vec<Secondary>, Option<f64>)>> {
    let beads = polymer.backbones.iter().all(|b| b.residues[0].is_bead());
    let found = |k: usize| {
        let frame = trajectory.frames.once(frames[k]).ok()?;
        let each = match beads {
            true => trace_at(trajectory, polymer, frame.exact()),
            false => hydrogen_bonds_at(trajectory, polymer, frame.exact()),
        };
        Some((each.concat(), frame.time))
    };
    let threads = (crate::parallel::threads() as f64 * share).round() as usize;
    crate::parallel::in_parallel_on(threads, frames.len(), found)
}

/// Whether the file of each of the system's structures states helices and strands.
pub fn stated(trajectory: &Trajectory) -> Vec<bool> {
    let mut stated = vec![false; trajectory.structures.len().max(1)];
    for span in &trajectory.secondary {
        stated[span.structure] = true;
    }
    stated
}

/// Each amino acid's structure as `spans` state it. A span whose first or last residue is not in
/// one chain of `polymer`, in that order, is passed over.
pub fn from_spans(
    trajectory: &Trajectory,
    polymer: &Polymer,
    spans: &[Span],
) -> Vec<Vec<Secondary>> {
    let mut out = coil(polymer);
    // Every amino acid in order, by backbone and place, and who it is.
    let order: Vec<(usize, usize)> = polymer
        .backbones
        .iter()
        .enumerate()
        .flat_map(|(b, backbone)| (0..backbone.residues.len()).map(move |r| (b, r)))
        .collect();
    let who = |(b, r): (usize, usize)| {
        let label = &trajectory.labels[polymer.backbones[b].residues[r].ca as usize];
        let structure = trajectory.structure_of(polymer.backbones[b].residues[r].ca as usize);
        ((structure, label.chain.as_str()), label.number.as_str())
    };
    let mut place: HashMap<(ChainOf, &str), usize> = HashMap::new();
    for (k, &at) in order.iter().enumerate() {
        place.entry(who(at)).or_insert(k);
    }
    for span in spans {
        let chain = (span.structure, span.chain.as_str());
        let Some(&from) = place.get(&(chain, span.first.as_str())) else {
            continue;
        };
        let Some(to) = (from..order.len())
            .take_while(|&k| who(order[k]).0 == chain)
            .find(|&k| who(order[k]).1 == span.last)
        else {
            continue;
        };
        for &(b, r) in &order[from..=to] {
            out[b][r] = span.kind;
        }
    }
    out
}

/// Every amino acid coil.
fn coil(polymer: &Polymer) -> Vec<Vec<Secondary>> {
    polymer
        .backbones
        .iter()
        .map(|b| vec![Secondary::Coil; b.residues.len()])
        .collect()
}

/// Below this energy, kcal/mol, an amide and a carbonyl are hydrogen-bonded (DSSP's cut-off).
const BOND_ENERGY: f64 = -0.5;
/// DSSP's constant: the partial charges (0.42 e on C and O, 0.20 e on N and H) times 332, the
/// Coulomb factor in kcal Å / mol e².
const COULOMB: f64 = 0.084 * 332.0;
/// The amide hydrogen's distance from its nitrogen, Å, where a file gives no hydrogens.
const N_H: f64 = 1.0;
/// Amino acids whose alpha carbons are farther apart than this, Å, are not looked at for a bond
/// (DSSP's cut-off).
const NEAR: f64 = 9.0;

/// One amino acid's backbone, where the hydrogen bonds are found.
struct Amide {
    n: [f64; 3],
    ca: [f64; 3],
    c: [f64; 3],
    o: Option<[f64; 3]>,
    /// The amide hydrogen, placed opposite the previous carbonyl's oxygen; none for a chain's first
    /// amino acid and for prolines.
    h: Option<[f64; 3]>,
}

/// The energy, kcal/mol, of the bond from `donor`'s N–H to `acceptor`'s C=O.
fn energy(acceptor: &Amide, donor: &Amide) -> Option<f64> {
    let (o, h) = (acceptor.o?, donor.h?);
    let (c, n) = (acceptor.c, donor.n);
    let inverse = |a, b| 1.0 / distance(a, b).max(0.5);
    let energy = COULOMB * (inverse(o, n) + inverse(c, h) - inverse(o, h) - inverse(c, n));
    // (DSSP rounds it to a thousandth before it looks whether it is enough)
    Some((energy * 1000.0).round() / 1000.0)
}

/// Two stretches of backbone side by side in a sheet, held by bridges.
struct Ladder {
    /// Whether they run the same way.
    is_parallel: bool,
    /// The first and the last amino acid of the one that comes first.
    one: (usize, usize),
    /// Those of the other.
    other: (usize, usize),
    /// How many bridges there are.
    rungs: usize,
}

/// The ladders that `bridges` make: pairs of amino acids, the lesser first, and whether they are
/// parallel, in order. Those in a row are one ladder, and so are two ladders with no more than a
/// bulge between them, as DSSP has it: up to one amino acid more on one side and four on the other.
fn ladders(bridges: &[(usize, usize, bool)], backbone_of: &[usize]) -> Vec<Ladder> {
    let mut ladders: Vec<Ladder> = Vec::new();
    // Which ladder a bridge would go on with.
    let mut going_on: HashMap<(usize, usize, bool), usize> = HashMap::new();
    for &(i, j, is_parallel) in bridges {
        let of_one_backbone = |ladder: &Ladder| {
            backbone_of[ladder.one.1] == backbone_of[i]
                && backbone_of[ladder.other.1] == backbone_of[j]
        };
        let known = going_on.remove(&(i, j, is_parallel));
        let k = match known.filter(|&k| of_one_backbone(&ladders[k])) {
            Some(k) => {
                let ladder = &mut ladders[k];
                ladder.one.1 = i;
                if is_parallel {
                    ladder.other.1 = j;
                } else {
                    ladder.other.0 = j;
                }
                ladder.rungs += 1;
                k
            }
            None => {
                ladders.push(Ladder {
                    is_parallel,
                    one: (i, i),
                    other: (j, j),
                    rungs: 1,
                });
                ladders.len() - 1
            }
        };
        let next = if is_parallel {
            Some(j + 1)
        } else {
            j.checked_sub(1)
        };
        if let Some(next) = next {
            going_on.insert((i + 1, next, is_parallel), k);
        }
    }

    ladders.sort_by_key(|ladder| (ladder.one.0, ladder.other.0));
    let mut whole: Vec<Ladder> = Vec::new();
    let mut is_taken = vec![false; ladders.len()];
    for k in 0..ladders.len() {
        if is_taken[k] {
            continue;
        }
        let Ladder {
            is_parallel,
            mut one,
            mut other,
            mut rungs,
        } = ladders[k];
        for (next, is_taken) in ladders.iter().zip(&mut is_taken).skip(k + 1) {
            if next.one.0 >= one.1 + 6 || backbone_of[next.one.0] != backbone_of[one.1] {
                break;
            }
            // How far it is from the end of this one to the start of that, on either side.
            let here = next.one.0.checked_sub(one.1).filter(|&far| far > 0);
            let there = if is_parallel {
                next.other.0.checked_sub(other.1)
            } else {
                other.0.checked_sub(next.other.1)
            };
            let (Some(here), Some(there)) = (here, there) else {
                continue;
            };
            let is_bulge = (there < 6 && here < 3) || there < 3;
            if *is_taken
                || next.is_parallel != is_parallel
                || backbone_of[next.other.0] != backbone_of[other.0]
                || !is_bulge
            {
                continue;
            }
            *is_taken = true;
            one.1 = next.one.1;
            if is_parallel {
                other.1 = next.other.1;
            } else {
                other.0 = next.other.0;
            }
            rungs += next.rungs;
        }
        whole.push(Ladder {
            is_parallel,
            one,
            other,
            rungs,
        });
    }
    whole
}

/// How far a coarse-grained helix's bead `i` is from `i + 3`, Å: 4.8 in Martini's α-helices.
const HELIX_3: std::ops::Range<f64> = 4.2..5.6;
/// How far its bead `i` is from `i + 4`, Å: 6.2, and nearer at the helix's end.
const HELIX_4: std::ops::Range<f64> = 4.0..7.0;
/// How its trace twists over beads `i` to `i + 3`, degrees: 60, right-handed.
const HELIX_TWIST: std::ops::Range<f64> = 25.0..95.0;
/// How far a strand's bead `i - 1` is from `i + 1` at least, Å: 6.2 to 7 in a sheet, 4.6 in a helix.
const STRETCHED: f64 = 5.6;
/// How near two beads of strands side by side are, Å: 3.5 to 5.5, as they alternate.
const SIDE_BY_SIDE: f64 = 5.6;
/// How many bridges a ladder of a trace has at least: one more than of hydrogen bonds, as a trace
/// bridges a pair beside each that DSSP would.
const TRACED_RUNGS: usize = 3;

/// Each amino acid's structure from the trace of its backbone beads in frame `frame`, as this
/// module's description says, for coarse-grained proteins.
pub fn from_trace(trajectory: &Trajectory, polymer: &Polymer, frame: usize) -> Vec<Vec<Secondary>> {
    let now = trajectory.frames.at(frame);
    trace_at(trajectory, polymer, now.exact())
}

/// The same where the atoms are at `p`.
fn trace_at(trajectory: &Trajectory, polymer: &Polymer, p: &[[f64; 3]]) -> Vec<Vec<Secondary>> {
    let mut beads: Vec<[f64; 3]> = Vec::new();
    let (mut start, mut backbone_of) = (Vec::new(), Vec::new());
    for (b, backbone) in polymer.backbones.iter().enumerate() {
        start.push(beads.len());
        beads.extend(backbone.residues.iter().map(|r| p[r.ca as usize]));
        backbone_of.extend(std::iter::repeat_n(b, backbone.residues.len()));
    }
    let count = beads.len();
    let along = |i: usize, step: isize| -> Option<usize> {
        let j = i.checked_add_signed(step)?;
        (j < count && backbone_of[j] == backbone_of[i]).then_some(j)
    };
    let apart = |i: usize, j: usize| distance(beads[i], beads[j]);
    let turn = |i: usize| {
        let (Some(third), Some(fourth)) = (along(i, 3), along(i, 4)) else {
            return false;
        };
        let twist = match Measure::of(&beads[i..=third]) {
            Some(Measure::Dihedral(twist)) => twist,
            _ => return false,
        };
        HELIX_3.contains(&apart(i, third))
            && HELIX_4.contains(&apart(i, fourth))
            && HELIX_TWIST.contains(&twist)
    };
    let stretched = |i: usize| match (along(i, -1), along(i, 1)) {
        (Some(before), Some(after)) => apart(before, after) > STRETCHED,
        _ => false,
    };
    let beside = |a: Option<usize>, b: Option<usize>| matches!((a, b), (Some(a), Some(b)) if apart(a, b) < SIDE_BY_SIDE);

    let structure_of = |i: usize| {
        trajectory.structure_of(polymer.backbones[backbone_of[i]].residues[0].ca as usize)
    };
    let several = trajectory.structures.len() > 1;
    let cells = Cells::new(beads.iter().copied(), NEAR);
    let mut near: Vec<(usize, usize)> = Vec::new();
    for (i, &bead) in beads.iter().enumerate() {
        for j in cells.near(bead).map(|j| j as usize) {
            let is_neighbour = along(i, 1) == Some(j) || along(i, 2) == Some(j);
            if j > i
                && !is_neighbour
                && apart(i, j) < NEAR
                && (!several || structure_of(i) == structure_of(j))
            {
                near.push((i, j));
            }
        }
    }
    near.sort_unstable();
    let mut bridges = Vec::new();
    let (before, after) = (|k: usize| along(k, -1), |k: usize| along(k, 1));
    for &(i, j) in near.iter().filter(|&&(i, j)| stretched(i) && stretched(j)) {
        let here = apart(i, j) < SIDE_BY_SIDE;
        if here || beside(before(i), after(j)) && beside(after(i), before(j)) {
            bridges.push((i, j, false));
        }
        if here && (beside(before(i), before(j)) || beside(after(i), after(j))) {
            bridges.push((i, j, true));
        }
    }
    let kind = structure(count, &bridges, &backbone_of, TRACED_RUNGS, turn, along);
    polymer
        .backbones
        .iter()
        .zip(&start)
        .map(|(backbone, &s)| kind[s..s + backbone.residues.len()].to_vec())
        .collect()
}

/// The structure of `count` amino acids, backbone after backbone (`backbone_of`), from their
/// `bridges` and the amino acids where a turn `i → i + 4` begins: strands where ladders of `rungs`
/// bridges or more are, helices where two turns begin one after the other.
fn structure(
    count: usize,
    bridges: &[(usize, usize, bool)],
    backbone_of: &[usize],
    rungs: usize,
    turn: impl Fn(usize) -> bool,
    along: impl Fn(usize, isize) -> Option<usize>,
) -> Vec<Secondary> {
    let mut kind = vec![Secondary::Coil; count];
    for ladder in ladders(bridges, backbone_of) {
        if ladder.rungs >= rungs {
            kind[ladder.one.0..=ladder.one.1].fill(Secondary::Sheet);
            kind[ladder.other.0..=ladder.other.1].fill(Secondary::Sheet);
        }
    }
    let turn = |i: usize| along(i, 4).is_some() && turn(i);
    for i in 1..count {
        if along(i, -1).is_some() && turn(i - 1) && turn(i) {
            kind[i..=i + 3].fill(Secondary::Helix);
        }
    }
    kind
}

/// Each amino acid's structure from the hydrogen bonds in frame `frame`, as this module's
/// description says.
pub fn from_hydrogen_bonds(
    trajectory: &Trajectory,
    polymer: &Polymer,
    frame: usize,
) -> Vec<Vec<Secondary>> {
    let now = trajectory.frames.at(frame);
    hydrogen_bonds_at(trajectory, polymer, now.exact())
}

/// The same where the atoms are at `p`.
fn hydrogen_bonds_at(
    trajectory: &Trajectory,
    polymer: &Polymer,
    p: &[[f64; 3]],
) -> Vec<Vec<Secondary>> {
    let at = |i: u32| p[i as usize];
    // Every amino acid, backbone after backbone; `start[b]` is backbone `b`'s first.
    let mut amides: Vec<Amide> = Vec::new();
    let mut start = Vec::new();
    let mut backbone_of = Vec::new();
    for (b, backbone) in polymer.backbones.iter().enumerate() {
        start.push(amides.len());
        for (r, residue) in backbone.residues.iter().enumerate() {
            let previous = r.checked_sub(1).map(|q| &backbone.residues[q]);
            let h = previous.filter(|_| !residue.proline).and_then(|q| {
                let (c, o) = (at(q.c), at(q.o?));
                let away = [0, 1, 2].map(|k| c[k] - o[k]);
                let length = distance(c, o);
                let n = at(residue.n);
                (length > 0.0).then(|| [0, 1, 2].map(|k| n[k] + away[k] / length * N_H))
            });
            amides.push(Amide {
                n: at(residue.n),
                ca: at(residue.ca),
                c: at(residue.c),
                o: residue.o.map(at),
                h,
            });
            backbone_of.push(b);
        }
    }
    let count = amides.len();
    // `i`'s neighbour `step` places along its own backbone, if it has one there.
    let along = |i: usize, step: isize| -> Option<usize> {
        let j = i.checked_add_signed(step)?;
        (j < count && backbone_of[j] == backbone_of[i]).then_some(j)
    };

    // Pairs of amino acids of one structure whose alpha carbons are near, from a grid of cells that
    // wide.
    let structure_of = |i: usize| {
        let backbone = &polymer.backbones[backbone_of[i]];
        trajectory.structure_of(backbone.residues[0].ca as usize)
    };
    let several = trajectory.structures.len() > 1;
    let together = |i, j| !several || structure_of(i) == structure_of(j);
    let cells = Cells::new(amides.iter().map(|a| a.ca), NEAR);
    let mut near: Vec<(usize, usize)> = Vec::new();
    for (i, a) in amides.iter().enumerate() {
        for j in cells.near(a.ca).map(|j| j as usize) {
            if j > i && distance(a.ca, amides[j].ca) < NEAR && together(i, j) {
                near.push((i, j));
            }
        }
    }

    // `(i, j)`: `i`'s C=O is bonded to `j`'s N–H — DSSP's Hbond(i, j). Not between neighbours.
    let mut bonded: HashSet<(usize, usize)> = HashSet::new();
    for &(i, j) in &near {
        if along(i, 1) == Some(j) {
            continue;
        }
        for (acceptor, donor) in [(i, j), (j, i)] {
            if energy(&amides[acceptor], &amides[donor]).is_some_and(|e| e < BOND_ENERGY) {
                bonded.insert((acceptor, donor));
            }
        }
    }
    let hb = |i: usize, j: usize| bonded.contains(&(i, j));

    // Bridges, each between two amino acids with a neighbour on either side.
    near.sort_unstable();
    let mut bridges = Vec::new();
    for &(i, j) in &near {
        if along(i, 1) == Some(j) || along(i, 2) == Some(j) {
            continue;
        }
        let (Some(before_i), Some(after_i)) = (along(i, -1), along(i, 1)) else {
            continue;
        };
        let (Some(before_j), Some(after_j)) = (along(j, -1), along(j, 1)) else {
            continue;
        };
        if (hb(before_i, j) && hb(j, after_i)) || (hb(before_j, i) && hb(i, after_j)) {
            bridges.push((i, j, true));
        } else if (hb(i, j) && hb(j, i)) || (hb(before_i, after_j) && hb(before_j, after_i)) {
            bridges.push((i, j, false));
        }
    }
    // Helices: turns `i → i + 4` at two consecutive amino acids.
    let turn = |i: usize| along(i, 4).is_some_and(|j| hb(i, j));
    let kind = structure(count, &bridges, &backbone_of, 2, turn, along);
    polymer
        .backbones
        .iter()
        .zip(&start)
        .map(|(backbone, &s)| kind[s..s + backbone.residues.len()].to_vec())
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats::{mmcif, pdb};
    use crate::vector::{cross, normalised, sub};
    use crate::{AtomLabel, Element};

    fn crambin() -> Trajectory {
        pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("crambin reads")
    }

    /// Each backbone's structure as one line: `H` helix, `E` strand, `-` coil.
    fn line(kinds: &[Vec<Secondary>]) -> Vec<String> {
        let code = |k: &Secondary| match k {
            Secondary::Helix => 'H',
            Secondary::Sheet => 'E',
            Secondary::Coil => '-',
        };
        kinds.iter().map(|b| b.iter().map(code).collect()).collect()
    }

    /// The atom `bond` Å from `c`, at `angle` degrees b–c–new, with the torsion a–b–c–new
    /// `torsion` degrees (NeRF: Parsons et al., *J. Comput. Chem.* 26, 1063, 2005).
    fn place(
        a: [f64; 3],
        b: [f64; 3],
        c: [f64; 3],
        bond: f64,
        angle: f64,
        torsion: f64,
    ) -> [f64; 3] {
        let bc = normalised(sub(c, b));
        let n = normalised(cross(sub(b, a), bc));
        let m = cross(n, bc);
        let (angle, torsion) = (angle.to_radians(), torsion.to_radians());
        let d = [
            -bond * angle.cos(),
            bond * angle.sin() * torsion.cos(),
            bond * angle.sin() * torsion.sin(),
        ];
        [0, 1, 2].map(|k| c[k] + bc[k] * d[0] + m[k] * d[1] + n[k] * d[2])
    }

    /// Poly-alanine's backbone (N, CA, C, O), `n` amino acids with every φ and ψ the same, from
    /// Engh and Huber's bond lengths and angles, the peptide bonds trans.
    fn peptide(n: usize, phi: f64, psi: f64) -> Trajectory {
        let mut atoms: Vec<(Element, &str, [f64; 3])> = Vec::new();
        let (mut nn, mut ca) = ([0.0, 0.0, 0.0], [1.458, 0.0, 0.0]);
        let mut c = place([0.0, 1.0, 0.0], nn, ca, 1.525, 111.2, -60.0);
        for k in 0..n {
            let next_n = place(nn, ca, c, 1.329, 116.2, psi);
            let o = place(nn, ca, c, 1.231, 120.5, psi + 180.0);
            atoms.extend([
                (Element::N, "N", nn),
                (Element::C, "CA", ca),
                (Element::C, "C", c),
                (Element::O, "O", o),
            ]);
            if k + 1 < n {
                let next_ca = place(ca, c, next_n, 1.458, 121.7, 180.0);
                let next_c = place(c, next_n, next_ca, 1.525, 111.2, phi);
                (nn, ca, c) = (next_n, next_ca, next_c);
            }
        }
        let mut t = Trajectory::single(
            "",
            atoms.iter().map(|a| a.0).collect(),
            atoms.iter().map(|a| a.2).collect(),
        );
        t.labels = atoms
            .iter()
            .enumerate()
            .map(|(i, a)| AtomLabel {
                name: a.1.into(),
                residue: "ALA".into(),
                number: (i / 4 + 1).to_string().into(),
                chain: "A".into(),
                alternate: None,
            })
            .collect();
        t
    }

    #[test]
    fn the_peptide_builder_gives_the_torsions_asked_for() {
        let t = peptide(4, -57.0, -47.0);
        let now = t.frames.at(0);
        let p = &now.positions;
        // C(1)–N(2)–CA(2)–C(2) is φ; N(1)–CA(1)–C(1)–N(2) is ψ.
        let phi = Measure::of(&[p[2], p[4], p[5], p[6]]);
        let psi = Measure::of(&[p[0], p[1], p[2], p[4]]);
        assert!(
            matches!(phi, Some(Measure::Dihedral(a)) if (a + 57.0).abs() < 1e-6),
            "{phi:?}"
        );
        assert!(
            matches!(psi, Some(Measure::Dihedral(a)) if (a + 47.0).abs() < 1e-6),
            "{psi:?}"
        );
    }

    type Ends = (usize, usize);

    /// The ladders of `bridges` between two backbones of 20, the second from 20 on: where each is on
    /// either side, and its rungs.
    fn between(bridges: &[(usize, usize, bool)]) -> Vec<(Ends, Ends, usize)> {
        let backbone_of: Vec<usize> = (0..40).map(|i| i / 20).collect();
        ladders(bridges, &backbone_of)
            .iter()
            .map(|ladder| (ladder.one, ladder.other, ladder.rungs))
            .collect()
    }

    #[test]
    fn bridges_in_a_row_are_a_ladder() {
        let parallel = [(3, 25, true), (4, 26, true), (5, 27, true)];
        assert_eq!(between(&parallel), [((3, 5), (25, 27), 3)]);
        let antiparallel = [(3, 27, false), (4, 26, false)];
        assert_eq!(between(&antiparallel), [((3, 4), (26, 27), 2)]);
        // Not those of two kinds, nor one that leads the other way.
        let mixed = [(3, 25, true), (4, 26, false), (5, 27, false)];
        assert!(between(&mixed).iter().all(|ladder| ladder.2 == 1));
    }

    #[test]
    fn a_ladder_goes_on_past_a_bulge_and_not_past_a_loop() {
        // One more here and four more there, the most there may be.
        assert_eq!(
            between(&[(3, 25, true), (5, 30, true)]),
            [((3, 5), (25, 30), 2)]
        );
        assert_eq!(
            between(&[(3, 30, false), (5, 25, false)]),
            [((3, 5), (25, 30), 2)]
        );
        // As many more here, and one there.
        assert_eq!(
            between(&[(3, 25, true), (8, 27, true)]),
            [((3, 8), (25, 27), 2)]
        );
        // More than that, on one side or on both.
        for far in [
            [(3, 25, true), (5, 31, true)],
            [(3, 25, true), (9, 27, true)],
            [(3, 25, true), (6, 28, true)],
        ] {
            assert_eq!(between(&far).len(), 2, "{far:?}");
        }
        // Two bulges, one after another, are one strand still.
        assert_eq!(
            between(&[(3, 25, true), (5, 26, true), (7, 27, true)]),
            [((3, 7), (25, 27), 3)]
        );
    }

    #[test]
    fn a_ladder_ends_with_its_chain() {
        // 19 is the last of the first backbone and 20 the first of the second.
        let backbone_of: Vec<usize> = (0..60).map(|i| i / 20).collect();
        let on = |bridges: &[(usize, usize, bool)]| ladders(bridges, &backbone_of).len();
        assert_eq!(on(&[(18, 45, true), (19, 46, true)]), 1);
        assert_eq!(on(&[(19, 45, true), (20, 46, true)]), 2);
        assert_eq!(on(&[(5, 39, true), (6, 40, true)]), 2);
    }

    #[test]
    fn an_ideal_alpha_helix_is_helix_but_at_its_ends() {
        let t = peptide(14, -57.0, -47.0);
        let polymer = Polymer::of(&t);
        assert_eq!(
            line(&from_hydrogen_bonds(&t, &polymer, 0)),
            ["-HHHHHHHHHHHH-"]
        );
        // The same chain stretched out has no bonds along it: coil.
        let strand = peptide(14, -120.0, 130.0);
        let polymer = Polymer::of(&strand);
        assert_eq!(
            line(&from_hydrogen_bonds(&strand, &polymer, 0)),
            ["-".repeat(14)]
        );
    }

    #[test]
    fn crambin_s_helices_and_strands_as_its_files_state_them() {
        let want = [
            ("H", "A", "7", "19"),
            ("H", "A", "23", "30"),
            ("E", "A", "1", "4"),
            ("E", "A", "32", "35"),
        ];
        let from_cif = mmcif::parse(include_str!("../tests/data/1crn.cif")).expect("crambin reads");
        for t in [crambin(), from_cif] {
            let spans: Vec<_> = t
                .secondary
                .iter()
                .map(|s| {
                    let kind = if s.kind == Secondary::Helix { "H" } else { "E" };
                    (kind, s.chain.as_str(), s.first.as_str(), s.last.as_str())
                })
                .collect();
            assert_eq!(spans, want);
            let polymer = Polymer::of(&t);
            assert_eq!(
                line(&assign(&t, &polymer, 0)),
                ["EEEE--HHHHHHHHHHHHH---HHHHHHHH-EEEE-----------"]
            );
        }
    }

    #[test]
    fn crambin_s_hydrogen_bonds_find_what_its_file_states() {
        let t = crambin();
        let polymer = Polymer::of(&t);
        let stated = from_spans(&t, &polymer, &t.secondary);
        let found = from_hydrogen_bonds(&t, &polymer, 0);
        // Both helices and the two strands of its little sheet, give or take a residue at the
        // ends: DSSP's own result for 1CRN (its version 4.6.1).
        assert_eq!(
            line(&found),
            ["-EE---HHHHHHHHHHH-----HHHHHHHH--EE------------"]
        );
        let agree = stated[0]
            .iter()
            .zip(&found[0])
            .filter(|(a, b)| a == b)
            .count();
        assert!(agree >= 40, "{agree} of 46");
    }

    #[test]
    fn a_span_the_chain_does_not_have_is_passed_over() {
        let t = crambin();
        let polymer = Polymer::of(&t);
        let span = |chain: &str, first: &str, last: &str| Span {
            structure: 0,
            kind: Secondary::Helix,
            chain: chain.into(),
            first: first.into(),
            last: last.into(),
        };
        let spans = [
            span("B", "7", "19"),
            span("A", "7", "99"),
            span("A", "40", "42"),
        ];
        assert_eq!(
            line(&from_spans(&t, &polymer, &spans)),
            ["-".repeat(39) + "HHH----"]
        );
    }
}
