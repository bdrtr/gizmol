//! How far each residue lies from its like in the structure that the others are laid over: what moved when a
//! ligand bound, or where a mutant is another than its wild type.
//!
//! The chains of the others are each paired with the one of the first that is most alike and, of several as
//! much alike, lies nearest; their residues as their sequences are aligned ([`crate::superpose::align`]),
//! however they are numbered. Between the two it is the distance of the alpha carbons, or of the C4′s, which
//! means something only once the structures are laid over one another, or were solved in one place.

use std::collections::HashMap;
use std::ops::Range;

use crate::model::distance;
use crate::polymer::Polymer;
use crate::sequence::{self, Chain};
use crate::superpose::{align, letters, score, Letter};
use crate::values::Values;
use crate::Trajectory;

/// What residues are coloured by between, Å. The same for every two structures, so that two pictures can be
/// held side by side.
const ENDS: [f32; 2] = [0.0, 5.0];

/// What the distances are called.
pub const NAME: &str = "displacement (Å)";

/// What the alignment of two chains counts for each residue of the shorter, at least, for them to be alike:
/// those of one family have more, and any two that are not have next to nothing.
const ALIKE: f64 = 0.25;

/// How much less alike than the most alike another chain may be, to be as good a one.
const AS_GOOD: f64 = 0.9;

/// A residue, and its like in the first structure.
#[derive(Clone, Debug, PartialEq)]
pub struct Like {
    /// The atoms of the residue and of its like.
    pub atoms: [Range<u32>; 2],
    /// The atom of each that it is measured between.
    pub traces: [u32; 2],
}

impl Like {
    /// How far apart the two are in frame `frame`, Å; not a number where that has not both.
    pub fn apart(&self, at: &[[f64; 3]]) -> f64 {
        let [a, b] = self.traces.map(|atom| at[atom as usize]);
        distance(a, b)
    }
}

/// The residues of every structure of `trajectory` but the first that have one like them there. Chains that
/// are alike are told apart by where they lie in the first frame.
pub fn likes(trajectory: &Trajectory, polymer: &Polymer) -> Vec<Like> {
    let count = trajectory.wholes().len();
    let mut each: Vec<Vec<Lettered>> = (0..count).map(|_| Vec::new()).collect();
    let mut kinds: HashMap<Vec<Letter>, usize> = HashMap::new();
    for (chain, letters) in letters(sequence::chains(trajectory, polymer), polymer) {
        let next = kinds.len();
        let kind = *kinds.entry(letters.clone()).or_insert(next);
        each[chain.structure].push(Lettered {
            chain,
            letters,
            kind,
        });
    }
    let Some((first, others)) = each.split_first() else {
        return Vec::new();
    };
    let first_frame = trajectory.frames.first();
    let at = first_frame.exact();
    let mut aligned = Aligned::default();
    let mut likes = Vec::new();
    for other in others {
        for (i, j) in pairs(other, first, at, &mut aligned) {
            let (ours, theirs) = (&other[i], &first[j]);
            let residues = aligned.of(ours, theirs).places.iter().map(|&(x, y)| {
                let (a, b) = (&ours.chain.monomers[x], &theirs.chain.monomers[y]);
                Like {
                    atoms: [a.atoms.clone(), b.atoms.clone()],
                    traces: [a.trace, b.trace],
                }
            });
            likes.extend(residues);
        }
    }
    likes
}

/// A chain with its letters, and which of the sequences it has: chains of one have one alignment.
struct Lettered {
    chain: Chain,
    letters: Vec<Letter>,
    kind: usize,
}

/// Two sequences aligned.
struct Alignment {
    /// What it counts for each residue of the shorter.
    score: f64,
    /// The places in the two that go together.
    places: Vec<(usize, usize)>,
}

/// The sequences aligned so far, by which they are.
#[derive(Default)]
struct Aligned(HashMap<(usize, usize), Alignment>);

impl Aligned {
    fn of(&mut self, a: &Lettered, b: &Lettered) -> &Alignment {
        self.0.entry((a.kind, b.kind)).or_insert_with(|| {
            let (a, b) = (&a.letters, &b.letters);
            let shorter = a.len().min(b.len()) as f64;
            Alignment {
                score: f64::from(score(a, b)) / shorter,
                places: match a == b {
                    true => (0..a.len()).map(|k| (k, k)).collect(),
                    false => align(a, b),
                },
            }
        })
    }
}

/// Which chain of `ours` goes with which of `theirs`, each with one at most: those most alike, and of them
/// the nearest two first, by the middles of what is aligned.
fn pairs(
    ours: &[Lettered],
    theirs: &[Lettered],
    at: &[[f64; 3]],
    aligned: &mut Aligned,
) -> Vec<(usize, usize)> {
    let mut all: Vec<(f64, usize, usize)> = Vec::new();
    for (i, a) in ours.iter().enumerate() {
        let scores: Vec<f64> = theirs.iter().map(|b| aligned.of(a, b).score).collect();
        let best = scores.iter().copied().fold(ALIKE, f64::max);
        for (j, b) in theirs.iter().enumerate() {
            if scores[j] < AS_GOOD * best || scores[j] < ALIKE {
                continue;
            }
            let places = &aligned.of(a, b).places;
            let middle = |of: &Chain, k: fn(&(usize, usize)) -> usize| {
                let traces = places.iter().map(|p| at[of.monomers[k(p)].trace as usize]);
                let there = traces.filter(|p| p[0].is_finite());
                let (sum, count) = there.fold(([0.0; 3], 0.0), |(sum, count), p| {
                    ([sum[0] + p[0], sum[1] + p[1], sum[2] + p[2]], count + 1.0)
                });
                sum.map(|s: f64| s / count)
            };
            let apart = distance(middle(&a.chain, |p| p.0), middle(&b.chain, |p| p.1));
            all.push((if apart.is_nan() { f64::MAX } else { apart }, i, j));
        }
    }
    // (in their order where they lie in one place)
    all.sort_by(|a, b| a.0.total_cmp(&b.0).then((a.1, a.2).cmp(&(b.1, b.2))));
    let (mut taken, mut chosen) = ([vec![false; ours.len()], vec![false; theirs.len()]], vec![]);
    for (_, i, j) in all {
        if !taken[0][i] && !taken[1][j] {
            (taken[0][i], taken[1][j]) = (true, true);
            chosen.push((i, j));
        }
    }
    chosen.sort_unstable();
    chosen
}

/// How far `likes` are apart in frame `frame` of `trajectory`, as their residues are coloured by it: the
/// first structure's by the farthest of those like it.
pub fn as_values(trajectory: &Trajectory, likes: &[Like], frame: usize) -> Values {
    let now = trajectory.frames.at(frame);
    let at = now.exact();
    let mut atoms = vec![f32::NAN; trajectory.elements.len()];
    for like in likes {
        let apart = like.apart(at) as f32;
        for residue in &like.atoms {
            for atom in residue.clone() {
                // (the greater of the two, and the one that is a number)
                atoms[atom as usize] = atoms[atom as usize].max(apart);
            }
        }
    }
    let (of, ends) = (NAME.into(), ENDS);
    Values { of, ends, atoms }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::assembly::Operation;
    use crate::formats;

    const CRAMBIN: &str = include_str!("../tests/data/1crn.pdb");
    const DNA: &str = include_str!("../tests/data/1bna.pdb");

    fn read(text: &str) -> Trajectory {
        formats::pdb::parse(text).expect("a structure")
    }

    /// `text` with every atom's place as `to` has it, by its residue's number.
    fn moved(text: &str, to: impl Fn(i32, [f64; 3]) -> [f64; 3]) -> String {
        let line = |line: &str| {
            if !line.starts_with("ATOM") {
                return line.to_string();
            }
            let number = line[22..26].trim().parse().expect("a number");
            let place = [30..38, 38..46, 46..54].map(|r| line[r].trim().parse().expect("a place"));
            let [x, y, z] = to(number, place);
            format!("{}{x:8.3}{y:8.3}{z:8.3}{}", &line[..30], &line[54..])
        };
        text.lines().map(|l| line(l) + "\n").collect()
    }

    fn as_one(each: &[&Trajectory]) -> Trajectory {
        let each = each.iter().map(|t| (*t, Operation::IDENTITY));
        Trajectory::together(&each.collect::<Vec<_>>())
    }

    fn both(a: &str, b: &str) -> (Trajectory, Vec<Like>) {
        let t = as_one(&[&read(a), &read(b)]);
        let likes = likes(&t, &Polymer::of(&t));
        (t, likes)
    }

    fn of_residue(t: &Trajectory, values: &Values, structure: usize, number: &str) -> f32 {
        let mut atoms = 0..t.labels.len();
        let is_it = |&i: &usize| t.structure_of(i) == structure && t.labels[i].number == *number;
        values.atoms[atoms.find(is_it).expect("a residue")]
    }

    #[test]
    fn what_moved_is_told_from_what_stayed_in_both_structures() {
        let other = moved(CRAMBIN, |n, [x, y, z]| match n {
            20..=25 => [x + 3.0, y, z + 4.0],
            _ => [x, y, z],
        });
        let (t, likes) = both(CRAMBIN, &other);
        assert_eq!(likes.len(), 46);
        let values = as_values(&t, &likes, 0);
        for structure in [0, 1] {
            assert_eq!(of_residue(&t, &values, structure, "19"), 0.0);
            assert!((of_residue(&t, &values, structure, "22") - 5.0).abs() < 1e-3);
        }
    }

    #[test]
    fn residues_are_paired_by_sequence_and_what_one_lacks_has_no_like() {
        // Without its first five and numbered from a hundred on.
        let cut = CRAMBIN.lines().filter(|line| {
            let number = line.get(22..26).and_then(|n| n.trim().parse::<i32>().ok());
            !line.starts_with("ATOM") || number.is_some_and(|n| n > 5)
        });
        let renumbered = cut.map(|line| match line.starts_with("ATOM") {
            true => {
                let number: i32 = line[22..26].trim().parse().expect("a number");
                format!("{}{:4}{}\n", &line[..22], number + 94, &line[26..])
            }
            false => format!("{line}\n"),
        });
        let (t, likes) = both(CRAMBIN, &renumbered.collect::<String>());
        assert_eq!(likes.len(), 41);
        let values = as_values(&t, &likes, 0);
        assert_eq!(of_residue(&t, &values, 1, "100"), 0.0);
        assert!(of_residue(&t, &values, 0, "5").is_nan());
        assert_eq!(of_residue(&t, &values, 0, "6"), 0.0);
    }

    #[test]
    fn of_chains_alike_each_goes_with_the_nearest_and_unlike_ones_with_none() {
        // 1BNA's two strands have one sequence: with their names the other way round they are still each
        // beside its own.
        let swapped: String = DNA
            .lines()
            .map(|line| match line.get(21..22) {
                Some("A") if line.starts_with("ATOM") => {
                    format!("{}B{}\n", &line[..21], &line[22..])
                }
                Some("B") if line.starts_with("ATOM") => {
                    format!("{}A{}\n", &line[..21], &line[22..])
                }
                _ => format!("{line}\n"),
            })
            .collect();
        let (t, likes) = both(DNA, &swapped);
        assert_eq!(likes.len(), 24);
        let values = as_values(&t, &likes, 0);
        assert!(values.atoms.iter().all(|v| v.is_nan() || *v == 0.0));
        assert!(both(CRAMBIN, DNA).1.is_empty());
    }

    #[test]
    fn the_first_structure_has_the_farthest_of_those_like_it() {
        let by = |far: f64| moved(CRAMBIN, move |_, [x, y, z]| [x + far, y, z]);
        let [near, far] = [1.0, 2.0].map(|far| read(&by(far)));
        let t = as_one(&[&read(CRAMBIN), &far, &near]);
        let values = as_values(&t, &likes(&t, &Polymer::of(&t)), 0);
        let of = [0, 1, 2].map(|structure| of_residue(&t, &values, structure, "7"));
        for (is, should) in of.into_iter().zip([2.0, 2.0, 1.0]) {
            assert!((is - should).abs() < 1e-3, "{of:?}");
        }
    }
}
