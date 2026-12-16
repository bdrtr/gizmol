//! Which residues are near which: the contact map of a structure, and what differs between those of two that
//! are alike.
//!
//! Two residues touch where an atom of the one is within [`WITHIN`] of one of the other, hydrogens aside.
//! Those next to one another in a chain, or next but one, always do, and are left out. A helix is a line
//! beside the diagonal of such a map, two strands side by side a line along it or across it, and what holds
//! two domains or two chains together is away from it.
//!
//! Of two structures it has the residues of the first that have one like them in the second
//! ([`crate::displaced`]), and of each two that touch in either whether they do in both. A distance changes a
//! little from one crystal to the next, so that those that touch in one are said to be apart in the other only
//! where they are [`PARTED`] farther from one another there than would do.

use std::ops::Range;
use std::sync::Arc;

use crate::cells::Cells;
use crate::displaced::Like;
use crate::model::distance;
use crate::parallel::in_parallel;
use crate::polymer::Polymer;
use crate::{Element, Trajectory};

/// How near the nearest atoms of two residues that touch are, Å.
pub const WITHIN: f64 = 4.5;

/// How much farther than that they are where two that touch in another structure do not, Å.
pub const PARTED: f64 = 1.0;

/// How many pixels wide at least what differs is in a picture.
const SEEN: usize = 3;

/// How far from one another along a chain residues are that are not next to each other.
const BESIDE: usize = 3;

/// A residue of the map.
#[derive(Clone, Debug, PartialEq)]
pub struct Row {
    /// Its atoms.
    pub atoms: Range<u32>,
    /// The atom that stands for it: its alpha carbon, or its C4′.
    pub trace: u32,
    /// The same of the one like it in the second structure, if the map is of two.
    pub like: Option<(Range<u32>, u32)>,
}

/// The amino acids and nucleotides of structure `k` of `trajectory`, in the order of its file.
pub fn rows_of(trajectory: &Trajectory, polymer: &Polymer, k: usize) -> Vec<Row> {
    let Some(whole) = trajectory.wholes().get(k).cloned() else {
        return Vec::new();
    };
    let its = (polymer.monomers()).filter(|(atoms, _)| whole.contains(&atoms.start));
    let mut rows: Vec<Row> = its
        .map(|(atoms, trace)| Row {
            atoms,
            trace,
            like: None,
        })
        .collect();
    rows.sort_by_key(|row| row.atoms.start);
    rows
}

/// The residues of the first structure of `trajectory` that have one like them in structure `k`, of `likes`:
/// in the order of the first one's file.
pub fn rows_of_two(trajectory: &Trajectory, likes: &[Like], k: usize) -> Vec<Row> {
    let Some(whole) = trajectory.wholes().get(k).cloned() else {
        return Vec::new();
    };
    let of_it = (likes.iter()).filter(|like| whole.contains(&like.atoms[0].start));
    let mut rows: Vec<Row> = of_it
        .map(|like| {
            let [second, first] = like.atoms.clone();
            Row {
                atoms: first,
                trace: like.traces[1],
                like: Some((second, like.traces[0])),
            }
        })
        .collect();
    rows.sort_by_key(|row| row.atoms.start);
    rows
}

/// Where two residues touch, of two structures.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Where {
    /// In both, or in the one that the map is of.
    Both,
    /// In the first, and not in the second.
    First,
    /// In the second, and not in the first.
    Second,
}

/// Two residues that touch.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Touch {
    /// Their places among the map's rows, the lower first.
    pub rows: [usize; 2],
    /// How far apart their nearest atoms are, Å: in the first structure, and in the second.
    pub apart: [f64; 2],
    /// Where they touch.
    pub at: Where,
}

/// Which residues touch which, in one frame.
#[derive(Clone, Debug)]
pub struct ContactMap {
    /// Its residues, along it and down it.
    pub rows: Arc<Vec<Row>>,
    /// Every two that touch, the lower row first, in the order of the rows.
    pub touches: Vec<Touch>,
}

impl ContactMap {
    /// That of `rows` of `trajectory`, its atoms `at` these places.
    pub fn new(trajectory: &Trajectory, rows: Arc<Vec<Row>>, at: &[[f64; 3]]) -> ContactMap {
        let first = touching(trajectory, &rows, at, |row| Some(&row.atoms));
        let touch = |rows: [usize; 2], apart: [f64; 2], at| Touch { rows, apart, at };
        if !rows.iter().any(|row| row.like.is_some()) {
            let touches = first.into_iter();
            let touches = touches.map(|(of, apart)| touch(of, [apart; 2], Where::Both));
            return ContactMap {
                touches: touches.collect(),
                rows,
            };
        }
        let of_second = |row: &Row| row.like.as_ref().map(|(atoms, _)| atoms.clone());
        let second = touching(trajectory, &rows, at, |row| {
            row.like.as_ref().map(|(atoms, _)| atoms)
        });
        let is_parted = |apart: f64| apart.is_nan() || apart > WITHIN + PARTED;
        let mut touches = Vec::new();
        let (mut ours, mut theirs) = (first.into_iter().peekable(), second.into_iter().peekable());
        loop {
            let next = match (ours.peek(), theirs.peek()) {
                (Some(a), Some(b)) => a.0.cmp(&b.0),
                (Some(_), None) => std::cmp::Ordering::Less,
                (None, Some(_)) => std::cmp::Ordering::Greater,
                (None, None) => break,
            };
            // Of one that does in one of them only, how far apart it is in the other.
            let (a, b) = match next {
                std::cmp::Ordering::Less => (ours.next(), None),
                std::cmp::Ordering::Equal => (ours.next(), theirs.next()),
                std::cmp::Ordering::Greater => (None, theirs.next()),
            };
            let Some((of, _)) = a.or(b) else {
                break;
            };
            let here = |atoms: [Option<Range<u32>>; 2]| match atoms {
                [Some(a), Some(b)] => nearest(trajectory, [&a, &b], at),
                _ => f64::NAN,
            };
            let in_first = match a {
                Some((_, apart)) => apart,
                None => here(of.map(|k| Some(rows[k].atoms.clone()))),
            };
            let in_second = match b {
                Some((_, apart)) => apart,
                None => here(of.map(|k| of_second(&rows[k]))),
            };
            let is_at = match (a, b) {
                (Some(_), None) if is_parted(in_second) => Where::First,
                (None, Some(_)) if is_parted(in_first) => Where::Second,
                _ => Where::Both,
            };
            touches.push(touch(of, [in_first, in_second], is_at));
        }
        ContactMap { rows, touches }
    }

    /// Whether it is of two structures.
    pub fn is_of_two(&self) -> bool {
        self.rows.first().is_some_and(|row| row.like.is_some())
    }

    /// How many touch in both structures, in the first alone and in the second alone, of those with a row
    /// among `a` and the other among `b`.
    pub fn counts(&self, a: Range<usize>, b: Range<usize>) -> [usize; 3] {
        let mut counts = [0; 3];
        for touch in &self.touches {
            let [i, j] = touch.rows;
            if a.contains(&i) && b.contains(&j) || a.contains(&j) && b.contains(&i) {
                counts[touch.at as usize] += 1;
            }
        }
        counts
    }

    /// How far apart the nearest atoms of rows `a` and `b` are, Å, `at` these places: in the first structure
    /// and, if it is of two, in the second.
    pub fn apart(
        &self,
        trajectory: &Trajectory,
        a: usize,
        b: usize,
        at: &[[f64; 3]],
    ) -> (f64, Option<f64>) {
        let [a, b] = [&self.rows[a], &self.rows[b]];
        let second = a.like.as_ref().zip(b.like.as_ref());
        (
            nearest(trajectory, [&a.atoms, &b.atoms], at),
            second.map(|((a, _), (b, _))| nearest(trajectory, [a, b], at)),
        )
    }

    /// It as a picture, `side` pixels wide and high, sRGB with no transparency, the first row along the top
    /// and down the left: `ground` where none touch, and else what `colours` has for it, in the order of
    /// [`Where`]. What differs is over what does not, and at least three pixels wide: it is little, and
    /// what is looked for.
    pub fn picture(&self, side: usize, ground: [u8; 3], colours: [[u8; 3]; 3]) -> Vec<u8> {
        let mut picture = [ground[0], ground[1], ground[2], 255].repeat(side * side);
        let count = self.rows.len().max(1);
        let pixels = |row: usize, least: usize| {
            let (from, to) = (row * side / count, (row + 1) * side / count);
            let wide = (to - from).max(least).min(side);
            let from = (from + to).saturating_sub(wide) / 2;
            let from = from.min(side - wide);
            from..from + wide
        };
        for now in [Where::Both, Where::First, Where::Second] {
            let least = if now == Where::Both { 1 } else { SEEN };
            for touch in self.touches.iter().filter(|touch| touch.at == now) {
                let [a, b] = touch.rows;
                for (a, b) in [(a, b), (b, a)] {
                    for y in pixels(a, least) {
                        for x in pixels(b, least) {
                            let at = (y * side + x) * 4;
                            picture[at..at + 3].copy_from_slice(&colours[now as usize]);
                        }
                    }
                }
            }
        }
        picture
    }
}

/// Whether `atom` counts for how near its residue is: it is no hydrogen.
fn is_heavy(trajectory: &Trajectory, atom: u32) -> bool {
    trajectory.elements[atom as usize] != Element::H
}

/// Every two of `rows` that touch, the lower first, by the atoms that `of` has of each; and how far apart
/// their nearest are.
fn touching<'a>(
    trajectory: &Trajectory,
    rows: &'a [Row],
    at: &[[f64; 3]],
    of: impl Fn(&'a Row) -> Option<&'a Range<u32>> + Sync,
) -> Vec<([usize; 2], f64)> {
    let heavy = |row: &'a Row| {
        let atoms = of(row).cloned().into_iter().flatten();
        atoms.filter(|&atom| is_heavy(trajectory, atom))
    };
    let atoms: Vec<(usize, u32)> = (rows.iter().enumerate())
        .flat_map(|(k, row)| heavy(row).map(move |atom| (k, atom)))
        .collect();
    let cells = Cells::new(atoms.iter().map(|&(_, atom)| at[atom as usize]), WITHIN);
    let chain = |k: usize| trajectory.chain_of(rows[k].trace as usize);
    let of_row = |k: usize| {
        let mut near: Vec<(usize, f64)> = Vec::new();
        for atom in heavy(&rows[k]) {
            let place = at[atom as usize];
            for i in cells.near(place) {
                let (other, its) = atoms[i as usize];
                if other <= k {
                    continue;
                }
                let apart = distance(place, at[its as usize]);
                if apart <= WITHIN {
                    near.push((other, apart));
                }
            }
        }
        near.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));
        near.dedup_by_key(|(other, _)| *other);
        near.retain(|&(other, _)| other >= k + BESIDE || chain(other) != chain(k));
        near
    };
    let each = in_parallel(rows.len(), of_row).into_iter().enumerate();
    each.flat_map(|(k, near)| {
        let pairs = near.into_iter();
        pairs.map(move |(other, apart)| ([k, other], apart))
    })
    .collect()
}

/// How far apart the nearest two of the atoms `of` two residues are, Å; not a number where one has none.
fn nearest(trajectory: &Trajectory, of: [&Range<u32>; 2], at: &[[f64; 3]]) -> f64 {
    let [a, b] = of.map(|atoms| {
        let heavy = atoms.clone().filter(|&atom| is_heavy(trajectory, atom));
        let places = heavy.map(|atom| at[atom as usize]);
        places.collect::<Vec<[f64; 3]>>()
    });
    let each = a.iter().flat_map(|p| b.iter().map(|q| distance(*p, *q)));
    // (what is not a number is never the least)
    each.fold(f64::NAN, f64::min)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::assembly::Operation;
    use crate::{displaced, formats};

    const CRAMBIN: &str = include_str!("../tests/data/1crn.pdb");

    fn read(text: &str) -> Trajectory {
        formats::pdb::parse(text).expect("a structure")
    }

    /// The residues of crambin that [`with_some_away`] moves.
    const MOVED: Range<usize> = 27..32;

    /// Crambin with those [`MOVED`] as far up as `by`, Å.
    fn with_some_away(by: f64) -> String {
        let number = |line: &str| line.get(22..26)?.trim().parse::<usize>().ok();
        let line = |line: &str| match number(line) {
            Some(number) if line.starts_with("ATOM") && MOVED.contains(&(number - 1)) => {
                let z: f64 = line[46..54].trim().parse().expect("a number");
                format!("{}{:8.3}{}\n", &line[..46], z + by, &line[54..])
            }
            _ => format!("{line}\n"),
        };
        CRAMBIN.lines().map(line).collect()
    }

    fn of_one(trajectory: &Trajectory) -> ContactMap {
        let rows = rows_of(trajectory, &Polymer::of(trajectory), 0);
        ContactMap::new(
            trajectory,
            Arc::new(rows),
            &trajectory.frames.first().positions,
        )
    }

    /// The system of crambin and `other`, and the map of both.
    fn of_two(other: &str) -> (Trajectory, ContactMap) {
        let (first, second) = (read(CRAMBIN), read(other));
        let still = Operation::IDENTITY;
        let system = Trajectory::together(&[(&first, still), (&second, still)]);
        let likes = displaced::likes(&system, &Polymer::of(&system));
        let rows = Arc::new(rows_of_two(&system, &likes, 1));
        let map = ContactMap::new(&system, rows, &system.frames.first().positions);
        (system, map)
    }

    #[test]
    fn residues_touch_where_two_of_their_atoms_are_near_as_every_two_measured_say() {
        let crambin = read(CRAMBIN);
        let at = &crambin.frames.first().positions;
        let map = of_one(&crambin);
        assert_eq!(map.rows.len(), 46);
        let mut want = Vec::new();
        for i in 0..46 {
            for j in i + 3..46 {
                let apart = map.apart(&crambin, i, j, at);
                assert_eq!(apart.1, None);
                if apart.0 <= WITHIN {
                    want.push(([i, j], apart.0));
                }
            }
        }
        let found = map.touches.iter().map(|t| (t.rows, t.apart[0]));
        assert_eq!(found.collect::<Vec<_>>(), want);
        assert!(!map.is_of_two() && map.touches.iter().all(|t| t.at == Where::Both));
        // The disulphide bond between residues 3 and 40.
        let bonded = map.touches.iter().find(|t| t.rows == [2, 39]);
        assert!(bonded.is_some_and(|t| t.apart[0] < 2.2));
        assert_eq!(map.counts(0..46, 0..46), [want.len(), 0, 0]);
        assert_eq!(map.counts(2..3, 39..40), [1, 0, 0]);
        assert_eq!(map.counts(39..40, 2..3), [1, 0, 0]);
    }

    #[test]
    fn hydrogens_bring_no_residues_nearer() {
        let crambin = read(CRAMBIN);
        let mut other = crambin.clone();
        let touching = of_one(&crambin).touches;
        let near = touching[0].rows[0];
        let row = rows_of(&other, &Polymer::of(&other), 0)[near].clone();
        let carbon = (row.atoms.clone()).find(|&atom| {
            other.labels[atom as usize].name == "CB" && other.elements[atom as usize] == Element::C
        });
        other.elements[carbon.expect("a side chain") as usize] = Element::H;
        let fewer = of_one(&other).touches;
        assert!(fewer.len() <= touching.len());
        assert!(fewer
            .iter()
            .all(|t| touching.iter().any(|of| of.rows == t.rows)));
    }

    #[test]
    fn two_structures_differ_where_residues_are_parted_and_not_where_they_waver() {
        let (_, same) = of_two(CRAMBIN);
        assert!(same.is_of_two());
        assert!(same.touches.iter().all(|t| t.at == Where::Both));
        assert_eq!(same.touches.len(), of_one(&read(CRAMBIN)).touches.len());

        let (_, waver) = of_two(&with_some_away(0.5));
        assert!(waver.touches.iter().all(|t| t.at == Where::Both));

        let (_, away) = of_two(&with_some_away(40.0));
        let [both, first, second] = away.counts(0..46, 0..46);
        assert!(first > 0 && second == 0 && both + first == same.touches.len());
        for touch in &away.touches {
            let [a, b] = touch.rows.map(|k| MOVED.contains(&k));
            assert_eq!(touch.at == Where::First, a != b, "{touch:?}");
            assert_eq!(touch.apart[1] > WITHIN + PARTED, a != b);
        }
    }

    #[test]
    fn a_picture_has_each_touch_on_both_sides_of_the_diagonal_and_what_differs_wide() {
        let (_, map) = of_two(&with_some_away(40.0));
        let (ground, colours) = ([0; 3], [[1; 3], [2; 3], [3; 3]]);
        let side = 46;
        let picture = map.picture(side, ground, colours);
        assert_eq!(picture.len(), side * side * 4);
        let at = |x: usize, y: usize| picture[(y * side + x) * 4];
        for touch in &map.touches {
            let [a, b] = touch.rows;
            assert_eq!(at(a, b), at(b, a));
            if touch.at == Where::First {
                assert_eq!((at(a, b), at(a - 1, b)), (2, 2));
            }
        }
        // Where there are more rows than pixels, and where there are many pixels to a row.
        for side in [1, 2, 7, 45, 47, 300] {
            let picture = map.picture(side, ground, colours);
            assert_eq!(picture.len(), side * side * 4);
            assert!(picture.chunks(4).any(|pixel| pixel[0] == 2));
        }
    }
}
