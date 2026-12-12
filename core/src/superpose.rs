//! One structure laid over another: the turn and the shift that bring the atoms they have in common
//! nearest each other, and how near that is — the root of the mean of the squared distances, RMSD.
//!
//! Which atoms those are is found as ChimeraX's *matchmaker* finds them. The two chains whose
//! sequences align best ([`align`]) give the pairs: the alpha carbons, or C4′s, of residues aligned
//! with each other, alike or not. All of them are fitted, and those that stay farther than
//! [`REACH`] apart are then left out a few at a time, the farthest first, and the rest fitted again:
//! a loop that moved does not pull the rest away from where it agrees. Both distances are told, over
//! the pairs kept and over all. Structures without chains in common are laid over each other atom
//! on atom, where they have the same ones in the same order.

use crate::assembly::Operation;
use crate::model::distance;
use crate::polymer::Polymer;
use crate::sequence::{self, Chain};
use crate::Trajectory;

/// How far apart, Å, the two atoms of a pair may stay to be kept in the fit: matchmaker's 2.0.
pub const REACH: f64 = 2.0;

/// The fewest pairs a fit is made of: two fix a line, and leave the turn about it open.
const FEWEST: usize = 3;

/// How one structure lies over another.
#[derive(Clone, Debug, PartialEq)]
pub struct Laid {
    /// Where the one that moved goes.
    pub operation: Operation,
    /// What was paired.
    pub pairs: Pairs,
    /// How many pairs there were.
    pub all: usize,
    /// How many were kept: those that ended within [`REACH`] of each other.
    pub kept: usize,
    /// The RMSD over those, Å.
    pub rmsd: f64,
    /// The RMSD over all, Å.
    pub rmsd_all: f64,
}

/// The atoms paired to lay one structure over another.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Pairs {
    /// The alpha carbons or C4′s of these two chains, of the one that moved and of the other, where
    /// their sequences align.
    Chains(String, String),
    /// Every atom with the one in its place.
    Atoms,
}

impl std::fmt::Display for Laid {
    /// `RMSD 0.42 Å over 139 of 141 residues (chain A on A), 0.71 Å over all`.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let what = match self.pairs {
            Pairs::Chains(..) => "residues",
            Pairs::Atoms => "atoms",
        };
        write!(f, "RMSD {:.2} Å over ", self.rmsd)?;
        if self.kept < self.all {
            write!(f, "{} of ", self.kept)?;
        }
        write!(f, "{} {what}", self.all)?;
        if let Pairs::Chains(moved, onto) = &self.pairs {
            write!(f, " (chain {moved} on {onto})")?;
        }
        if self.kept < self.all {
            write!(f, ", {:.2} Å over all", self.rmsd_all)?;
        }
        Ok(())
    }
}

/// A structure in one of its frames.
#[derive(Clone, Copy)]
pub struct Posed<'a> {
    /// The structure.
    pub trajectory: &'a Trajectory,
    /// Its proteins, DNA and RNA.
    pub polymer: &'a Polymer,
    /// The frame.
    pub frame: usize,
}

impl Posed<'_> {
    fn at(&self, atom: u32) -> [f64; 3] {
        self.trajectory.frames.at(self.frame).positions[atom as usize]
    }
}

/// Lays `moved` over `onto`. An error says why there is nothing to lay it by.
pub fn lay(moved: Posed, onto: Posed) -> Result<Laid, String> {
    let (pairs, paired) = paired(moved, onto)?;
    let (from, to): (Vec<[f64; 3]>, Vec<[f64; 3]>) = paired
        .iter()
        .map(|&(a, b)| (moved.at(a), onto.at(b)))
        .unzip();
    let mut kept: Vec<usize> = (0..from.len()).collect();
    loop {
        let of = |points: &[[f64; 3]]| kept.iter().map(|&k| points[k]).collect::<Vec<_>>();
        let operation = fit(&of(&from), &of(&to));
        let apart = |k: usize| distance(operation.apply(from[k]), to[k]);
        let mut far: Vec<(usize, f64)> = kept.iter().map(|&k| (k, apart(k))).collect();
        far.sort_by(|a, b| b.1.total_cmp(&a.1));
        let beyond = far.iter().filter(|(_, d)| *d > REACH).count();
        // Matchmaker's pace: a tenth of all the pairs, or half of those too far if that is fewer.
        let dropped = (kept.len() / 10).min(beyond / 2).max(1);
        if beyond == 0 || kept.len() - dropped < FEWEST {
            let mean = |pairs: &mut dyn Iterator<Item = usize>| {
                let squared: Vec<f64> = pairs.map(|k| apart(k).powi(2)).collect();
                (squared.iter().sum::<f64>() / squared.len() as f64).sqrt()
            };
            return Ok(Laid {
                operation,
                pairs,
                all: from.len(),
                kept: kept.len(),
                rmsd: mean(&mut kept.iter().copied()),
                rmsd_all: mean(&mut (0..from.len())),
            });
        }
        kept = far[dropped..].iter().map(|f| f.0).collect();
        kept.sort_unstable();
    }
}

/// The atoms of `moved` and of `onto` that are to lie on each other.
fn paired(moved: Posed, onto: Posed) -> Result<(Pairs, Vec<(u32, u32)>), String> {
    let chains = |p: Posed| -> Vec<(Chain, Vec<Letter>)> {
        let amino = p.polymer.residue_count();
        let chains = sequence::chains(p.trajectory, p.polymer).into_iter();
        chains
            .map(|chain| {
                let letters = chain.monomers.iter();
                let letters = letters.map(|m| Letter::new(m.letter, m.index >= amino));
                (letters.collect(), chain)
            })
            .map(|(letters, chain)| (chain, letters))
            .collect()
    };
    let (ours, theirs) = (chains(moved), chains(onto));
    let mut best: Option<(i32, usize, usize)> = None;
    for (i, (_, a)) in ours.iter().enumerate() {
        for (j, (_, b)) in theirs.iter().enumerate() {
            let score = score(a, b);
            if best.is_none_or(|(best, ..)| score > best) {
                best = Some((score, i, j));
            }
        }
    }
    if let Some((_, i, j)) = best.filter(|(score, ..)| *score > 0) {
        let ((ours, a), (theirs, b)) = (&ours[i], &theirs[j]);
        let aligned = align(a, b).into_iter();
        let trace = |chain: &Chain, k: usize| chain.monomers[k].trace;
        let atoms = aligned.map(|(x, y)| (trace(ours, x), trace(theirs, y)));
        let atoms: Vec<(u32, u32)> = atoms.collect();
        if atoms.len() >= FEWEST {
            let pairs = Pairs::Chains(ours.name.clone(), theirs.name.clone());
            return Ok((pairs, atoms));
        }
    }
    let (a, b) = (&moved.trajectory.elements, &onto.trajectory.elements);
    if a == b && a.len() >= FEWEST {
        return Ok((Pairs::Atoms, (0..a.len() as u32).map(|i| (i, i)).collect()));
    }
    Err("they have neither a chain alike nor the same atoms".into())
}

/// The turn and shift that bring `from` nearest `to`, point on point, in the least squares of their
/// distances: Horn's, by the greatest eigenvalue's vector of a 4 × 4 matrix (*J. Opt. Soc. Am. A* 4,
/// 629, 1987). Never a mirror image.
///
/// # Panics
///
/// If there are not as many of one as of the other.
pub fn fit(from: &[[f64; 3]], to: &[[f64; 3]]) -> Operation {
    assert_eq!(from.len(), to.len(), "a point for each point");
    if from.is_empty() {
        return Operation::IDENTITY;
    }
    let middle = |points: &[[f64; 3]]| {
        let sum = |k: usize| points.iter().map(|p| p[k]).sum::<f64>();
        [0, 1, 2].map(|k| sum(k) / points.len() as f64)
    };
    let (a, b) = (middle(from), middle(to));
    let mut s = [[0.0; 3]; 3];
    for (p, q) in from.iter().zip(to) {
        for (i, row) in s.iter_mut().enumerate() {
            for (j, sum) in row.iter_mut().enumerate() {
                *sum += (p[i] - a[i]) * (q[j] - b[j]);
            }
        }
    }
    let [[xx, xy, xz], [yx, yy, yz], [zx, zy, zz]] = s;
    let [w, x, y, z] = greatest([
        [xx + yy + zz, yz - zy, zx - xz, xy - yx],
        [yz - zy, xx - yy - zz, xy + yx, zx + xz],
        [zx - xz, xy + yx, yy - xx - zz, yz + zy],
        [xy - yx, zx + xz, yz + zy, zz - xx - yy],
    ]);
    let rotation = [
        [
            w * w + x * x - y * y - z * z,
            2.0 * (x * y - w * z),
            2.0 * (x * z + w * y),
        ],
        [
            2.0 * (y * x + w * z),
            w * w - x * x + y * y - z * z,
            2.0 * (y * z - w * x),
        ],
        [
            2.0 * (z * x - w * y),
            2.0 * (z * y + w * x),
            w * w - x * x - y * y + z * z,
        ],
    ];
    let turn = Operation {
        rotation,
        translation: [0.0; 3],
    };
    let turned = turn.apply(a);
    Operation {
        rotation,
        translation: [0, 1, 2].map(|k| b[k] - turned[k]),
    }
}

/// The unit eigenvector of the greatest eigenvalue of a symmetric matrix, by Jacobi's rotations.
fn greatest(mut m: [[f64; 4]; 4]) -> [f64; 4] {
    let mut vectors = [[0.0; 4]; 4];
    (0..4).for_each(|i| vectors[i][i] = 1.0);
    let size = m.iter().flatten().map(|v| v * v).sum::<f64>();
    // Each sweep squares what is left off the diagonal: a few are enough, and 50 never needed.
    for _ in 0..50 {
        let off: f64 = (0..4)
            .map(|i| (0..i).map(|j| m[i][j].powi(2)).sum::<f64>())
            .sum();
        if off <= size * 1e-30 {
            break;
        }
        for p in 0..3 {
            for q in p + 1..4 {
                if m[p][q] == 0.0 {
                    continue;
                }
                let theta = (m[q][q] - m[p][p]) / (2.0 * m[p][q]);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for row in &mut m {
                    (row[p], row[q]) = (c * row[p] - s * row[q], s * row[p] + c * row[q]);
                }
                let (row_p, row_q) = (m[p], m[q]);
                m[p] = std::array::from_fn(|k| c * row_p[k] - s * row_q[k]);
                m[q] = std::array::from_fn(|k| s * row_p[k] + c * row_q[k]);
                for row in &mut vectors {
                    (row[p], row[q]) = (c * row[p] - s * row[q], s * row[p] + c * row[q]);
                }
            }
        }
    }
    let first = (0..4).max_by(|&i, &j| m[i][i].total_cmp(&m[j][j]));
    let first = first.expect("four of them");
    [0, 1, 2, 3].map(|k| vectors[k][first])
}

/// An amino acid or a nucleotide, as sequences are aligned.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Letter {
    /// An amino acid, by its place in BLOSUM62's table.
    Amino(u8),
    /// A nucleotide, by its one-letter code, U as T.
    Nucleotide(char),
}

impl Letter {
    /// What [`sequence::letter`] gives for an amino acid, or for a nucleotide.
    pub fn new(letter: char, nucleotide: bool) -> Letter {
        if nucleotide {
            return Letter::Nucleotide(if letter == 'U' { 'T' } else { letter });
        }
        // Selenocysteine as cysteine, pyrrolysine as lysine; any other as X.
        let letter = match letter {
            'U' => 'C',
            'O' => 'K',
            letter => letter,
        };
        let place = AMINO.iter().position(|&a| a == letter as u8);
        Letter::Amino(place.unwrap_or(AMINO.len() - 1) as u8)
    }

    /// What it counts to have this one aligned with `other`.
    fn against(self, other: Letter) -> i32 {
        match (self, other) {
            (Letter::Amino(a), Letter::Amino(b)) => i32::from(BLOSUM62[a as usize][b as usize]),
            (Letter::Nucleotide('N'), _) | (_, Letter::Nucleotide('N')) => -2,
            (Letter::Nucleotide(a), Letter::Nucleotide(b)) if a == b => 5,
            (Letter::Nucleotide(_), Letter::Nucleotide(_)) => -4,
            _ => -20,
        }
    }
}

/// The amino acids in [`BLOSUM62`]'s order; `X`, any, is last.
const AMINO: &[u8; 21] = b"ARNDCQEGHILKMFPSTWYVX";

/// How often one amino acid stands for another in proteins of one family, in half bits: Henikoff and
/// Henikoff's BLOSUM62 (*PNAS* 89, 10915, 1992), as BLAST has it.
#[rustfmt::skip]
const BLOSUM62: [[i8; 21]; 21] = [
    [ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0, 0],
    [-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3,-1],
    [-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3,-1],
    [-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3,-1],
    [ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1,-2],
    [-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2,-1],
    [-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2,-1],
    [ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3,-1],
    [-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3,-1],
    [-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3,-1],
    [-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1,-1],
    [-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2,-1],
    [-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1,-1],
    [-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1,-1],
    [-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2,-2],
    [ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2, 0],
    [ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0, 0],
    [-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3,-2],
    [-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1,-1],
    [ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4,-1],
    [ 0,-1,-1,-1,-2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-2, 0, 0,-2,-1,-1,-1],
];

/// What a gap in an alignment costs, and what each letter in it: BLAST's, for BLOSUM62. One at
/// either end costs nothing, so a part is aligned with the whole it is of.
const OPEN: i32 = 11;
const EXTEND: i32 = 1;

/// What a place in an alignment's table that nothing leads to counts: less than anything, and far
/// from the least number there is.
const NEVER: i32 = i32::MIN / 2;

/// What the best alignment of `a` with `b` counts ([`align`]).
pub fn score(a: &[Letter], b: &[Letter]) -> i32 {
    table(a, b, |_, _, _| {})
}

/// The letters of `a` and of `b` aligned with each other, in order, by their places: Needleman and
/// Wunsch's alignment with Gotoh's gaps, by BLOSUM62 (nucleotides: 5 for
/// the same, −4 for another) and a gap's cost of 11 and 1 a letter; none at either end.
pub fn align(a: &[Letter], b: &[Letter]) -> Vec<(usize, usize)> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let width = b.len() + 1;
    let mut steps = vec![Step::default(); (a.len() + 1) * width];
    table(a, b, |i, j, step| steps[i * width + j] = step);
    let (mut i, mut j) = (a.len(), b.len());
    let mut state = State::Pair;
    let mut aligned = Vec::new();
    while i > 0 && j > 0 {
        let step = steps[i * width + j];
        match state {
            State::Pair => match step.best {
                State::Pair => {
                    aligned.push((i - 1, j - 1));
                    (i, j) = (i - 1, j - 1);
                }
                gap => state = gap,
            },
            State::GapInB => {
                state = if step.opened_in_b { State::Pair } else { state };
                i -= 1;
            }
            State::GapInA => {
                state = if step.opened_in_a { State::Pair } else { state };
                j -= 1;
            }
        }
    }
    aligned.reverse();
    aligned
}

/// How a place in an alignment's table is best come to.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum State {
    /// The two letters aligned with each other.
    #[default]
    Pair,
    /// The first sequence's letter against a gap in the second.
    GapInB,
    /// The second's against a gap in the first.
    GapInA,
}

/// How a place in the table was come to, for the way back.
#[derive(Clone, Copy, Debug, Default)]
struct Step {
    best: State,
    /// Whether the gap that ends here begins here.
    opened_in_b: bool,
    opened_in_a: bool,
}

/// Fills the table of the alignment of `a` with `b`, telling `step` how each place is come to: what
/// the best alignment counts.
fn table(a: &[Letter], b: &[Letter], mut step: impl FnMut(usize, usize, Step)) -> i32 {
    // The row above and the row being filled: the best that ends at each place, and of those that
    // end in a gap in `b`.
    let mut above = vec![0; b.len() + 1];
    let mut in_b = vec![NEVER; b.len() + 1];
    for (i, &letter) in a.iter().enumerate() {
        let i = i + 1;
        let last_row = i == a.len();
        let mut row = vec![0; b.len() + 1];
        let mut in_a = NEVER;
        for (j, &other) in b.iter().enumerate() {
            let j = j + 1;
            // A gap that runs to either end costs nothing.
            let (open, extend) = if j == b.len() { (0, 0) } else { (OPEN, EXTEND) };
            let (opened, longer) = (above[j] - open - extend, in_b[j] - extend);
            let opened_in_b = opened >= longer;
            in_b[j] = opened.max(longer);
            let (open, extend) = if last_row { (0, 0) } else { (OPEN, EXTEND) };
            let (opened, longer) = (row[j - 1] - open - extend, in_a - extend);
            let opened_in_a = opened >= longer;
            in_a = opened.max(longer);
            let pair = above[j - 1] + letter.against(other);
            let best = pair.max(in_b[j]).max(in_a);
            row[j] = best;
            step(
                i,
                j,
                Step {
                    best: match best {
                        best if best == pair => State::Pair,
                        best if best == in_b[j] => State::GapInB,
                        _ => State::GapInA,
                    },
                    opened_in_b,
                    opened_in_a,
                },
            );
        }
        above = row;
    }
    above[b.len()]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats::pdb;
    use crate::{samples, Element};

    fn crambin() -> (Trajectory, Polymer) {
        let t = pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("crambin reads");
        let polymer = Polymer::of(&t);
        (t, polymer)
    }

    fn posed((trajectory, polymer): &(Trajectory, Polymer)) -> Posed<'_> {
        Posed {
            trajectory,
            polymer,
            frame: 0,
        }
    }

    /// A turn of `degrees` about an axis that is none of the frame's, and a shift.
    fn turn(degrees: f64) -> Operation {
        let [x, y, z] = [2.0 / 7.0, 3.0 / 7.0, 6.0 / 7.0];
        let (s, c) = degrees.to_radians().sin_cos();
        let d = 1.0 - c;
        Operation {
            rotation: [
                [c + x * x * d, x * y * d - z * s, x * z * d + y * s],
                [y * x * d + z * s, c + y * y * d, y * z * d - x * s],
                [z * x * d - y * s, z * y * d + x * s, c + z * z * d],
            ],
            translation: [31.0, -4.5, 12.25],
        }
    }

    fn moved(t: &Trajectory, by: &Operation) -> Trajectory {
        let mut t = t.clone();
        for p in &mut t.frames.edit(0).positions {
            *p = by.apply(*p);
        }
        t
    }

    #[test]
    fn a_structure_turned_and_moved_is_laid_back_where_it_was() {
        let there = crambin();
        for degrees in [0.0, 1.0, 73.0, 180.0, 291.0] {
            let aside = (moved(&there.0, &turn(degrees)), there.1.clone());
            let laid = lay(posed(&aside), posed(&there)).expect("the same chain");
            assert_eq!((laid.all, laid.kept), (46, 46));
            assert!(
                laid.rmsd < 1e-9 && laid.rmsd_all < 1e-9,
                "{degrees}: {laid:?}"
            );
            let now = aside.0.frames.at(0);
            let positions = &now.positions;
            for (p, q) in positions.iter().zip(&there.0.frames.at(0).positions) {
                assert!(distance(laid.operation.apply(*p), *q) < 1e-9);
            }
        }
    }

    #[test]
    fn an_rmsd_is_what_numpy_has() {
        // The backbone of crambin's residues 19–27 in two crystals, and the RMSD that numpy's singular
        // value decomposition gives for it.
        let backbone = |text: &str| -> Vec<[f64; 3]> {
            let t = pdb::parse(text).expect("it reads");
            let is_in = |label: &crate::AtomLabel| {
                let number: i32 = label.number.parse().expect("a number");
                (19..=27).contains(&number) && ["N", "CA", "C", "O"].contains(&label.name.as_str())
            };
            let frame = t.frames.at(0);
            let atoms = (0..t.elements.len()).filter(|&i| is_in(&t.labels[i]));
            atoms.map(|i| frame.positions[i]).collect()
        };
        let one = backbone(include_str!("../tests/data/1crn.pdb"));
        let other = backbone(include_str!("../tests/data/1ejg_19-27.pdb"));
        assert_eq!((one.len(), other.len()), (36, 36));
        let laid = fit(&one, &other);
        let off = |(a, b): (&[f64; 3], &[f64; 3])| distance(laid.apply(*a), *b).powi(2);
        let rmsd = (one.iter().zip(&other).map(off).sum::<f64>() / 36.0).sqrt();
        assert!((rmsd - 0.057_846_831_413).abs() < 1e-9, "{rmsd}");
    }

    #[test]
    fn a_mirror_image_is_not_turned_into_the_other() {
        // A chiral centre: four points with no plane of symmetry, and their image.
        let hand = [
            [1.0, 0.0, 0.0],
            [0.0, 2.0, 0.0],
            [0.0, 0.0, 3.0],
            [-1.0, -1.0, -1.0],
        ];
        let image = hand.map(|[x, y, z]| [-x, y, z]);
        let Operation { rotation: r, .. } = fit(&hand, &image);
        let minor = |i: usize, j: usize| r[1][i] * r[2][j] - r[1][j] * r[2][i];
        let determinant = r[0][0] * minor(1, 2) - r[0][1] * minor(0, 2) + r[0][2] * minor(0, 1);
        assert!((determinant - 1.0).abs() < 1e-12, "{determinant}");
    }

    #[test]
    fn what_moved_is_left_out_and_told() {
        // The last ten residues swung away: the other 36 lie on each other as before.
        let there = crambin();
        let mut t = moved(&there.0, &turn(120.0));
        let swung = there.1.backbones[0].residues[36].atoms.start as usize;
        for p in &mut t.frames.edit(0).positions[swung..] {
            p[0] += 15.0;
        }
        let laid = lay(posed(&(t, there.1.clone())), posed(&there)).expect("the same chain");
        // (One beside them goes too: it was among the farthest while the swung ones still pulled.)
        assert_eq!(laid.all, 46);
        assert!((34..=36).contains(&laid.kept), "{laid:?}");
        assert!(laid.rmsd < 1e-9, "{laid:?}");
        // Ten of 46 pairs 15 Å apart.
        let all = (10.0 * 15.0f64.powi(2) / 46.0).sqrt();
        assert!((laid.rmsd_all - all).abs() < 1e-9, "{laid:?}");
        let said = format!(
            "RMSD 0.00 Å over {} of 46 residues (chain A on A), 6.99 Å over all",
            laid.kept
        );
        assert_eq!(laid.to_string(), said);
    }

    #[test]
    fn the_best_chain_is_found_whatever_its_name_and_order() {
        // Crambin after a chain of twelve alanines-in-name, as chain Q.
        let there = crambin();
        let (mut other, _) = crambin();
        let twelve = there.1.backbones[0].residues[12].atoms.start as usize;
        other.labels[..twelve]
            .iter_mut()
            .for_each(|l| l.residue = "ALA".into());
        other.labels[..twelve]
            .iter_mut()
            .for_each(|l| l.chain = "Z".into());
        other.labels[twelve..]
            .iter_mut()
            .for_each(|l| l.chain = "Q".into());
        let polymer = Polymer::of(&other);
        assert_eq!(polymer.backbones.len(), 2);
        let laid = lay(posed(&(other, polymer)), posed(&there)).expect("a chain alike");
        assert_eq!(laid.pairs, Pairs::Chains("Q".into(), "A".into()));
        assert_eq!((laid.all, laid.kept), (34, 34));
        assert!(laid.rmsd < 1e-9);
    }

    #[test]
    fn small_molecules_are_laid_atom_on_atom() {
        let benzene = samples::benzene();
        let turned = moved(&benzene, &turn(40.0));
        let none = Polymer::default();
        let of = |t| Posed {
            trajectory: t,
            polymer: &none,
            frame: 0,
        };
        let laid = lay(of(&turned), of(&benzene)).expect("the same atoms");
        assert_eq!((laid.pairs.clone(), laid.all), (Pairs::Atoms, 12));
        assert!(laid.rmsd < 1e-9);
        assert_eq!(laid.to_string(), "RMSD 0.00 Å over 12 atoms");
        let water = samples::water();
        assert!(lay(of(&water), of(&benzene)).is_err());
        // Two atoms leave a turn open.
        let two = Trajectory::single("", vec![Element::C; 2], vec![[0.0; 3], [1.0, 0.0, 0.0]]);
        assert!(lay(of(&two), of(&two)).is_err());
    }

    fn letters(text: &str) -> Vec<Letter> {
        text.chars().map(|c| Letter::new(c, false)).collect()
    }

    /// `a` and `b` as their alignment has them, one over the other.
    fn shown(a: &str, b: &str) -> [String; 2] {
        let (x, y): (Vec<char>, Vec<char>) = (a.chars().collect(), b.chars().collect());
        let mut lines = [String::new(), String::new()];
        let (mut i, mut j) = (0, 0);
        let ends = [(x.len(), y.len())];
        for (p, q) in align(&letters(a), &letters(b)).into_iter().chain(ends) {
            while i < p {
                lines[0].push(x[i]);
                lines[1].push('-');
                i += 1;
            }
            while j < q {
                lines[0].push('-');
                lines[1].push(y[j]);
                j += 1;
            }
            if p < x.len() && q < y.len() {
                lines[0].push(x[p]);
                lines[1].push(y[q]);
                (i, j) = (p + 1, q + 1);
            }
        }
        lines
    }

    #[test]
    fn sequences_are_aligned_with_their_gaps_where_they_cost_least() {
        let same = "TTCCPSIVARSNFNVCRLPG";
        assert_eq!(shown(same, same), [same, same]);
        // A piece missing, and a part of the whole.
        let [a, b] = shown("MKTAYIAKQRQISFVKSHFSRQ", "MKTAYIAKSFVKSHFSRQ");
        assert_eq!(
            (a.as_str(), b.as_str()),
            ("MKTAYIAKQRQISFVKSHFSRQ", "MKTAYIAK----SFVKSHFSRQ")
        );
        let [a, b] = shown("ISFVKSHF", "MKTAYIAKQRQISFVKSHFSRQ");
        assert_eq!(
            (a.as_str(), b.as_str()),
            ("-----------ISFVKSHF---", "MKTAYIAKQRQISFVKSHFSRQ")
        );
        assert_eq!(align(&letters(""), &letters("MK")), []);
    }

    #[test]
    fn an_alignment_counts_what_trying_every_one_finds() {
        /// The best of every alignment, the plain way: `gap` is the side the last letter was
        /// against a gap on.
        fn best(a: &[Letter], b: &[Letter], first: bool, gap: u8) -> i32 {
            // What is left of one when the other has ended costs nothing, nor does what comes
            // before one begins.
            if a.is_empty() || b.is_empty() {
                return 0;
            }
            let pair = a[0].against(b[0]) + best(&a[1..], &b[1..], false, 0);
            let leads = |side: u8| first && (gap == 0 || gap == side);
            let cost = |side: u8| match (leads(side), gap == side) {
                (true, _) => 0,
                (_, true) => EXTEND,
                _ => OPEN + EXTEND,
            };
            let in_b = best(&a[1..], b, leads(1), 1) - cost(1);
            let in_a = best(a, &b[1..], leads(2), 2) - cost(2);
            pair.max(in_b).max(in_a)
        }
        for (a, b) in [
            ("MKTAY", "KTA"),
            ("WWCW", "WCCCW"),
            ("ACDEF", "GHIKL"),
            ("HEAGAW", "PAWHEA"),
            ("CWWWC", "CC"),
        ] {
            let (x, y) = (letters(a), letters(b));
            assert_eq!(score(&x, &y), best(&x, &y, true, 0), "{a} with {b}");
        }
    }

    #[test]
    fn blosum62_is_the_table_of_the_paper() {
        for (i, row) in BLOSUM62.iter().enumerate() {
            for (j, &value) in row.iter().enumerate() {
                assert_eq!(value, BLOSUM62[j][i], "{i}, {j}");
            }
        }
        let of = |a: char, b: char| Letter::new(a, false).against(Letter::new(b, false));
        // Read off the paper's table, across it.
        for (a, b, value) in [
            ('W', 'W', 11),
            ('C', 'C', 9),
            ('I', 'V', 3),
            ('D', 'E', 2),
            ('F', 'Y', 3),
            ('G', 'I', -4),
            ('K', 'R', 2),
            ('H', 'Y', 2),
            ('P', 'W', -4),
            ('S', 'T', 1),
            ('U', 'C', 9),
        ] {
            assert_eq!(of(a, b), value, "{a}{b}");
        }
    }
}
