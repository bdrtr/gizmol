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
//!
//! Or they are laid by what someone selected ([`lay_by`]): a pocket on a pocket, a domain on a domain, a
//! ligand on a ligand. The residues are those selected in the one that stays or, where none of it is, in
//! the one that moves; each is paired with the one its sequence is aligned with. Where they are of several
//! chains, as a pocket between two, each chain goes on the one alike that lies nearest once the first is
//! laid: which of two alike that is, their places say and their names do not. Of fewer than three
//! residues, and of ligands, the atoms of the same names are paired.

use std::ops::Range;

use crate::assembly::Operation;
use crate::model::distance;
use crate::polymer::Polymer;
use crate::select::Selection;
use crate::sequence::{self, Chain};
use crate::{Element, Trajectory};

/// How far apart, Å, the two atoms of a pair may stay to be kept in the fit: matchmaker's 2.0.
pub const REACH: f64 = 2.0;

/// The fewest pairs a fit is made of: two fix a line, and leave the turn about it open.
const FEWEST: usize = 3;

/// What structures are laid over another by.
#[derive(Clone, Debug, PartialEq)]
pub enum By {
    /// The two chains most alike ([`lay`]).
    Chains,
    /// What is selected of them ([`lay_by`]).
    Selected(Selection),
}

impl By {
    /// Lays `moved` over `onto` by it.
    pub fn lay(&self, moved: Posed, onto: Posed) -> Result<Laid, String> {
        match self {
            By::Chains => lay(moved, onto),
            By::Selected(of) => lay_by(moved, onto, of),
        }
    }
}

/// How one structure lies over another.
#[derive(Clone, Debug, PartialEq)]
pub struct Laid {
    /// Where the one that moved goes.
    pub operation: Operation,
    /// What was paired.
    pub pairs: Pairs,
    /// The atoms paired, of the one that moved and of the other.
    pub atoms: Vec<(u32, u32)>,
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
    /// The alpha carbons or C4′s of these chains, each of the one that moved and of the other, where
    /// their sequences align.
    Chains(Vec<(String, String)>),
    /// The atoms with the same names of these residues, each of the one that moved and of the other.
    Residues(Vec<(String, String)>),
    /// Every atom with the one in its place.
    Atoms,
}

impl std::fmt::Display for Laid {
    /// `RMSD 0.42 Å over 139 of 141 residues (chain A on A), 0.71 Å over all`.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let what = match self.pairs {
            Pairs::Chains(_) => "residues",
            Pairs::Residues(_) | Pairs::Atoms => "atoms",
        };
        write!(f, "RMSD {:.2} Å over ", self.rmsd)?;
        if self.kept < self.all {
            write!(f, "{} of ", self.kept)?;
        }
        write!(f, "{} {what}", self.all)?;
        let on = |each: &[(String, String)]| {
            let each = each
                .iter()
                .map(|(moved, onto)| format!("{moved} on {onto}"));
            each.collect::<Vec<_>>().join(", ")
        };
        match &self.pairs {
            Pairs::Chains(chains) if chains.len() == 1 => write!(f, " (chain {})", on(chains))?,
            Pairs::Chains(chains) => write!(f, " (chains {})", on(chains))?,
            Pairs::Residues(residues) => write!(f, " ({})", on(residues))?,
            Pairs::Atoms => {}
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
    Ok(laid(moved, onto, pairs, paired))
}

/// Lays `moved` over `onto` by what is `selected` of them. An error says why it is nothing to lay it by.
pub fn lay_by(moved: Posed, onto: Posed, selected: &Selection) -> Result<Laid, String> {
    let (pairs, paired) = paired_by(moved, onto, selected)?;
    Ok(laid(moved, onto, pairs, paired))
}

/// Lays `moved` over `onto` by the atoms `paired`, at least [`FEWEST`].
fn laid(moved: Posed, onto: Posed, pairs: Pairs, paired: Vec<(u32, u32)>) -> Laid {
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
            return Laid {
                operation,
                pairs,
                atoms: paired,
                all: from.len(),
                kept: kept.len(),
                rmsd: mean(&mut kept.iter().copied()),
                rmsd_all: mean(&mut (0..from.len())),
            };
        }
        kept = far[dropped..].iter().map(|f| f.0).collect();
        kept.sort_unstable();
    }
}

/// The atoms of `moved` and of `onto` that are to lie on each other.
fn paired(moved: Posed, onto: Posed) -> Result<(Pairs, Vec<(u32, u32)>), String> {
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
            let pairs = Pairs::Chains(vec![(ours.name.clone(), theirs.name.clone())]);
            return Ok((pairs, atoms));
        }
    }
    let (a, b) = (&moved.trajectory.elements, &onto.trajectory.elements);
    if a == b && a.len() >= FEWEST {
        return Ok((Pairs::Atoms, (0..a.len() as u32).map(|i| (i, i)).collect()));
    }
    Err("they have neither a chain alike nor the same atoms".into())
}

/// The chains of a structure, with their letters as they are aligned.
fn chains(p: Posed) -> Vec<(Chain, Vec<Letter>)> {
    letters(sequence::chains(p.trajectory, p.polymer), p.polymer)
}

/// `chains`, those of `polymer`, with their letters as they are aligned.
pub(crate) fn letters(chains: Vec<Chain>, polymer: &Polymer) -> Vec<(Chain, Vec<Letter>)> {
    let amino = polymer.residue_count();
    let lettered = chains.into_iter().map(|chain| {
        let letters = chain.monomers.iter();
        let letters = letters.map(|m| Letter::new(m.letter, m.index >= amino));
        (letters.collect(), chain)
    });
    lettered.map(|(letters, chain)| (chain, letters)).collect()
}

/// How far off, Å, root mean square, another chain of a selection may lie once the first is laid, to be one
/// of those that go together: farther, and the two structures have them arranged in other ways.
const TOGETHER: f64 = 10.0;

/// A chain with some of it selected, on one that is alike.
struct Match {
    /// Their places among the chains of the one that leads and of the other.
    chains: (usize, usize),
    /// The places in them of the residues selected, and of those aligned with them.
    aligned: Vec<(usize, usize)>,
    score: i32,
}

/// The atoms of `moved` and of `onto` that are to lie on each other, of what is `selected`.
fn paired_by(
    moved: Posed,
    onto: Posed,
    selected: &Selection,
) -> Result<(Pairs, Vec<(u32, u32)>), String> {
    let marked = |p: Posed| {
        let marked = selected.atoms(p.trajectory, p.polymer, p.frame);
        marked.unwrap_or_else(|_| vec![false; p.trajectory.elements.len()])
    };
    let (marked_moved, marked_onto) = (marked(moved), marked(onto));
    let is_empty = |marked: &[bool]| !marked.contains(&true);
    if is_empty(&marked_moved) && is_empty(&marked_onto) {
        return Err(format!("nothing in either is {}", selected.text()));
    }
    // Of atoms that no file names, those in the same places.
    let is_nameless = |p: Posed| p.trajectory.labels.is_empty();
    if is_nameless(moved)
        && is_nameless(onto)
        && moved.trajectory.elements == onto.trajectory.elements
    {
        let atoms = (0..).zip(&marked_onto).filter(|(_, &is)| is);
        let atoms: Vec<(u32, u32)> = atoms.map(|(atom, _)| (atom, atom)).collect();
        if atoms.len() >= FEWEST {
            return Ok((Pairs::Atoms, atoms));
        }
    }
    // Which of them says what is paired: the one that stays, unless nothing of it is selected.
    let leads = !is_empty(&marked_onto);
    let (lead, other, marked, also) = match leads {
        true => (onto, moved, marked_onto, marked_moved),
        false => (moved, onto, marked_moved, marked_onto),
    };
    let (ours, theirs) = (chains(lead), chains(other));
    let matches = together(lead, other, &ours, &theirs, &marked, &also);
    let way = |(a, b): (u32, u32)| if leads { (b, a) } else { (a, b) };
    let named = |(a, b): (String, String)| if leads { (b, a) } else { (a, b) };
    let of = |m: &Match| {
        let (ours, theirs) = (&ours[m.chains.0].0, &theirs[m.chains.1].0);
        let aligned = m.aligned.iter();
        let each = aligned.map(|&(x, y)| (ours.monomers[x].clone(), theirs.monomers[y].clone()));
        each.collect::<Vec<_>>()
    };
    let residues: Vec<_> = matches.iter().flat_map(of).collect();
    if residues.len() >= FEWEST {
        let name = |m: &Match| {
            let (ours, theirs) = (&ours[m.chains.0].0, &theirs[m.chains.1].0);
            named((ours.name.clone(), theirs.name.clone()))
        };
        let atoms = residues.iter().map(|(a, b)| way((a.trace, b.trace)));
        return Ok((
            Pairs::Chains(matches.iter().map(name).collect()),
            atoms.collect(),
        ));
    }
    // Too few of those: atom on atom, of them and of a ligand.
    let mut both: Vec<(Range<u32>, Range<u32>)> = residues
        .into_iter()
        .map(|(a, b)| (a.atoms, b.atoms))
        .collect();
    both.extend(ligand(lead, other, &marked, &also));
    let mut atoms = Vec::new();
    let mut names = Vec::new();
    for (a, b) in both {
        let on = same_names(lead.trajectory, other.trajectory, &a, &b);
        if !on.is_empty() {
            let called = |p: Posed, of: &Range<u32>| {
                let label = &p.trajectory.labels[of.start as usize];
                let parts = [&label.residue, &label.number, &label.chain];
                let parts = parts.into_iter().filter(|part| !part.is_empty());
                parts
                    .map(|part| part.as_str())
                    .collect::<Vec<_>>()
                    .join(" ")
            };
            names.push(named((called(lead, &a), called(other, &b))));
            atoms.extend(on.into_iter().map(way));
        }
    }
    match atoms.len() < FEWEST {
        true => Err(format!(
            "what is {} in the one has too little that is alike in the other",
            selected.text()
        )),
        false => Ok((Pairs::Residues(names), atoms)),
    }
}

/// The chains of `ours`, those of `lead`, with some of them `marked`, each with the one of `theirs` that it
/// goes on: with those that are `also` marked first. All of one turn, as far as they go together.
fn together(
    lead: Posed,
    other: Posed,
    ours: &[(Chain, Vec<Letter>)],
    theirs: &[(Chain, Vec<Letter>)],
    marked: &[bool],
    also: &[bool],
) -> Vec<Match> {
    let is_marked = |chain: &Chain, k: usize, marked: &[bool]| {
        let mut atoms = chain.monomers[k].atoms.clone();
        atoms.any(|atom| marked[atom as usize])
    };
    let has_some = |chain: &Chain, marked: &[bool]| {
        (0..chain.monomers.len()).any(|k| is_marked(chain, k, marked))
    };
    // What each marked chain can go on: those marked too, if there are any like it.
    let mut each: Vec<Vec<Match>> = Vec::new();
    for (i, (chain, a)) in ours.iter().enumerate() {
        if !has_some(chain, marked) {
            continue;
        }
        let on = |(j, (_, b)): (usize, &(Chain, Vec<Letter>))| {
            let aligned = align(a, b).into_iter();
            let aligned = aligned.filter(|&(x, _)| is_marked(chain, x, marked));
            Match {
                chains: (i, j),
                aligned: aligned.collect(),
                score: score(a, b),
            }
        };
        let alike = theirs.iter().enumerate().map(on);
        let mut alike: Vec<Match> = alike
            .filter(|m| m.score > 0 && !m.aligned.is_empty())
            .collect();
        if alike.iter().any(|m| has_some(&theirs[m.chains.1].0, also)) {
            alike.retain(|m| has_some(&theirs[m.chains.1].0, also));
        }
        // (in their order where they are as alike)
        alike.sort_by_key(|m| std::cmp::Reverse(m.score));
        if !alike.is_empty() {
            each.push(alike);
        }
    }
    each.sort_by_key(|alike| std::cmp::Reverse(alike[0].aligned.len()));
    let Some((first, rest)) = each.split_first() else {
        return Vec::new();
    };
    let points = |chosen: &[&Match]| -> (Vec<[f64; 3]>, Vec<[f64; 3]>) {
        let pairs = chosen.iter().flat_map(|m| {
            let (ours, theirs) = (&ours[m.chains.0].0, &theirs[m.chains.1].0);
            let trace = |chain: &Chain, k: usize| chain.monomers[k].trace;
            let aligned = m.aligned.iter();
            aligned.map(move |&(x, y)| (other.at(trace(theirs, y)), lead.at(trace(ours, x))))
        });
        pairs.unzip()
    };
    let off = |operation: &Operation, m: &Match| {
        let (from, to) = points(&[m]);
        let both = from.iter().zip(&to);
        let squared = both.map(|(p, q)| distance(operation.apply(*p), *q).powi(2));
        (squared.sum::<f64>() / from.len() as f64).sqrt()
    };
    // Each that the first can go on as well as on the best begins a way to lay them.
    let begins = first.iter().filter(|m| m.score * 10 >= first[0].score * 9);
    let ways = begins.map(|begin| {
        let mut chosen = vec![begin];
        for alike in rest {
            let (from, to) = points(&chosen);
            let operation = fit(&from, &to);
            let is_free = |m: &&Match| !chosen.iter().any(|c| c.chains.1 == m.chains.1);
            let free = alike.iter().filter(is_free);
            let free = free.filter(|m| m.score * 10 >= alike[0].score * 9);
            let nearest = free.map(|m| (off(&operation, m), m));
            let nearest = nearest.min_by(|a, b| a.0.total_cmp(&b.0));
            chosen.extend(nearest.filter(|(off, _)| *off <= TOGETHER).map(|(_, m)| m));
        }
        let (from, to) = points(&chosen);
        let operation = fit(&from, &to);
        let squared = chosen
            .iter()
            .map(|m| off(&operation, m).powi(2) * m.aligned.len() as f64);
        (from.len(), squared.sum::<f64>() / from.len() as f64, chosen)
    });
    let best = ways.reduce(|a, b| {
        let is_better = b.0 > a.0 || b.0 == a.0 && b.1 < a.1 - 1e-9;
        if is_better {
            b
        } else {
            a
        }
    });
    let chosen = best.map(|(_, _, chosen)| chosen).unwrap_or_default();
    let taken = chosen.into_iter().map(|m| Match {
        chains: m.chains,
        aligned: m.aligned.clone(),
        score: m.score,
    });
    taken.collect()
}

/// The first ligand of `lead` that is `marked` and that `other` has too, with the first of those there, or of
/// those that are `also` marked. One alone: how two lie to each other may be another in another structure,
/// and which of two alike is which would be a guess.
fn ligand(
    lead: Posed,
    other: Posed,
    marked: &[bool],
    also: &[bool],
) -> Option<(Range<u32>, Range<u32>)> {
    let of = |p: Posed| -> Vec<Range<u32>> {
        let mut is_chain = vec![false; p.trajectory.elements.len()];
        for atom in p.polymer.monomers().flat_map(|(atoms, _)| atoms) {
            is_chain[atom as usize] = true;
        }
        let is_one = |residue: &Range<u32>| {
            let first = residue.start as usize;
            let is_named = !p.trajectory.labels[first].residue.is_empty();
            is_named && residue.len() >= FEWEST && !is_chain[first] && !p.trajectory.is_water(first)
        };
        p.trajectory.residues().filter(is_one).collect()
    };
    let has_some = |residue: &Range<u32>, marked: &[bool]| {
        marked[residue.start as usize..residue.end as usize].contains(&true)
    };
    let name = |p: Posed, residue: &Range<u32>| p.trajectory.labels[residue.start as usize].residue;
    let theirs = of(other);
    let wanted = of(lead)
        .into_iter()
        .filter(|residue| has_some(residue, marked));
    let mut found = wanted.filter_map(|residue| {
        let alike = || {
            theirs
                .iter()
                .filter(|r| name(other, r) == name(lead, &residue))
        };
        let found = alike()
            .find(|r| has_some(r, also))
            .or_else(|| alike().next())?;
        Some((residue, found.clone()))
    });
    found.next()
}

/// The atoms of `a` and of `b` that have one name, but for hydrogens.
fn same_names(
    of_a: &Trajectory,
    of_b: &Trajectory,
    a: &Range<u32>,
    b: &Range<u32>,
) -> Vec<(u32, u32)> {
    let is_heavy = |atom: &u32| of_a.elements[*atom as usize] != Element::H;
    let name = |t: &Trajectory, atom: u32| t.labels[atom as usize].name;
    let mut pairs: Vec<(u32, u32)> = Vec::new();
    for atom in a.clone().filter(is_heavy) {
        let is_free = |other: &u32| !pairs.iter().any(|(_, taken)| taken == other);
        let same = |other: &u32| name(of_b, *other) == name(of_a, atom) && is_free(other);
        if let Some(other) = b
            .clone()
            .find(same)
            .filter(|_| !name(of_a, atom).is_empty())
        {
            pairs.push((atom, other));
        }
    }
    pairs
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
    let rotation = rotation(turn(s));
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

/// The turn, as a unit quaternion, that brings vectors nearest others: `s` has the sum over them of each
/// part of the one by each of the other. Horn's, as [`fit`] goes by it.
pub(crate) fn turn(s: [[f64; 3]; 3]) -> [f64; 4] {
    let [[xx, xy, xz], [yx, yy, yz], [zx, zy, zz]] = s;
    greatest([
        [xx + yy + zz, yz - zy, zx - xz, xy - yx],
        [yz - zy, xx - yy - zz, xy + yx, zx + xz],
        [zx - xz, xy + yx, yy - xx - zz, yz + zy],
        [xy - yx, zx + xz, yz + zy, zz - xx - yy],
    ])
}

/// The matrix of a turn given as a unit quaternion.
fn rotation([w, x, y, z]: [f64; 4]) -> [[f64; 3]; 3] {
    [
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
    ]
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
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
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
    use crate::samples;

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
        assert_eq!(laid.pairs, Pairs::Chains(vec![("Q".into(), "A".into())]));
        assert_eq!((laid.all, laid.kept), (34, 34));
        assert!(laid.rmsd < 1e-9);
    }

    /// Crambin with a second chain, `B`, of it somewhere beside it.
    fn pair(second: &Operation) -> (Trajectory, Polymer) {
        let (one, _) = crambin();
        let mut other = moved(&one, second);
        other.labels.iter_mut().for_each(|l| l.chain = "B".into());
        let both =
            Trajectory::together(&[(&one, Operation::IDENTITY), (&other, Operation::IDENTITY)]);
        // (as one file has them)
        let mut both = both.named("pair");
        both.frames = crate::frames::Frames::held(vec![(*both.frames.at(0)).clone()]);
        let polymer = Polymer::of(&both);
        (both, polymer)
    }

    fn by(text: &str) -> Selection {
        Selection::parse(text).expect(text)
    }

    #[test]
    fn what_is_selected_is_laid_on_what_is_like_it_and_the_rest_goes_along() {
        // Residues 1–20 of crambin elsewhere than the rest, which a whole chain's fit goes by.
        let there = crambin();
        let mut t = moved(&there.0, &turn(120.0));
        let swung = there.1.backbones[0].residues[20].atoms.start as usize;
        for p in &mut t.frames.edit(0).positions[..swung] {
            p[0] += 15.0;
        }
        let t = (t, there.1.clone());
        let whole = lay(posed(&t), posed(&there)).expect("the same chain");
        assert!(whole.kept < 30);
        let laid = lay_by(posed(&t), posed(&there), &by("1-20")).expect("it has them");
        assert_eq!((laid.all, laid.kept), (20, 20));
        assert!(laid.rmsd_all < 1e-9, "{laid:?}");
        assert_eq!(
            laid.to_string(),
            "RMSD 0.00 Å over 20 residues (chain A on A)"
        );

        // Numbered another way, it is the one that stays whose numbers are meant; of one that only the
        // other has, that one's.
        let mut other = t.clone();
        for label in &mut other.0.labels {
            let number: i32 = label.number.parse().expect("a number");
            label.number = (number + 100).to_string().into();
            label.chain = "X".into();
        }
        let laid = lay_by(posed(&other), posed(&there), &by("1-20")).expect("it has them");
        assert!(laid.all == 20 && laid.rmsd_all < 1e-9, "{laid:?}");
        let laid = lay_by(posed(&other), posed(&there), &by("101-120")).expect("it has them");
        assert!(laid.all == 20 && laid.rmsd_all < 1e-9, "{laid:?}");
        let none = lay_by(posed(&other), posed(&there), &by("chain Q")).expect_err("neither has");
        assert_eq!(none, "nothing in either is chain Q");

        // Of two residues, their atoms.
        let laid = lay_by(posed(&t), posed(&there), &by("7-8")).expect("it has them");
        let atoms = there
            .0
            .labels
            .iter()
            .filter(|l| ["7", "8"].contains(&l.number.as_str()));
        assert_eq!(laid.all, atoms.count());
        let said = "(ILE 7 A on ILE 7 A, VAL 8 A on VAL 8 A)";
        assert!(
            laid.rmsd_all < 1e-9 && laid.to_string().contains(said),
            "{laid}"
        );
    }

    #[test]
    fn a_site_between_two_chains_goes_on_the_chains_that_lie_so() {
        let aside = turn(130.0);
        let there = pair(&aside);
        // The same pair, whose chains a file names and lists the other way round.
        let mut t = moved(&there.0, &turn(50.0));
        for label in &mut t.labels {
            label.chain = if label.chain == "A" { "B" } else { "A" }.into();
        }
        let other = (t, there.1.clone());
        let laid = lay_by(posed(&other), posed(&there), &by("10-19")).expect("both have them");
        assert_eq!((laid.all, laid.kept), (20, 20));
        assert!(laid.rmsd_all < 1e-9, "{laid:?}");
        assert!(
            laid.to_string().contains("(chains B on A, A on B)"),
            "{laid}"
        );
        // Said of which chain in each, it is that one, though another is as alike.
        let one = by("chain A and 1-40");
        let laid = lay_by(posed(&there), posed(&there), &one).expect("it has them");
        assert_eq!(laid.pairs, Pairs::Chains(vec![("A".into(), "A".into())]));
        // One of them elsewhere does not go with the first.
        let far = pair(&Operation {
            translation: [90.0, 0.0, 0.0],
            ..turn(10.0)
        });
        let laid = lay_by(posed(&far), posed(&there), &by("10-19")).expect("both have them");
        assert!(laid.all == 10 && laid.rmsd_all < 1e-9, "{laid:?}");
    }

    #[test]
    fn a_ligand_goes_on_the_same_ligand() {
        let there = crambin();
        let mut t = there.0.clone();
        // (its last residues are a ligand of a name it has once)
        let last = there.1.backbones[0].residues[43].atoms.clone();
        for label in &mut t.labels[last.start as usize..last.end as usize] {
            (label.residue, label.name) = ("LIG".into(), format!("{}1", label.name).into());
        }
        let one = (t.clone(), Polymer::of(&t));
        let mut other = moved(&t, &turn(75.0));
        // Listed in another order.
        other.labels[last.start as usize..last.end as usize].reverse();
        other.frames.edit(0).positions[last.start as usize..last.end as usize].reverse();
        other.elements[last.start as usize..last.end as usize].reverse();
        let other = (other.clone(), Polymer::of(&other));
        let laid = lay_by(posed(&other), posed(&one), &by("LIG")).expect("both have it");
        assert!(laid.all == last.len() && laid.rmsd_all < 1e-9, "{laid:?}");
        assert!(
            laid.to_string().contains("atoms (LIG 44 A on LIG 44 A)"),
            "{laid}"
        );
        let error = lay_by(posed(&there), posed(&one), &by("LIG")).expect_err("one has none");
        assert!(error.contains("too little that is alike"), "{error}");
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
        let part = lay_by(of(&turned), of(&benzene), &by("#1-4")).map(|laid| laid.all);
        assert_eq!(part, Ok(4));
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
