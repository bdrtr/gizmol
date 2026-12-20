//! A crystal's symmetry, and what it puts beside a molecule.
//!
//! A crystal's file has what is different in it, once. Its space group's operations, each also moved by
//! any number of its cell's edges, make the rest: the molecules that a surface loop leans on, or that close
//! a pocket. [`Trajectory::neighbours`] finds those near some atoms, and [`Trajectory::made_of`] puts them
//! beside these.

use std::collections::{BTreeMap, HashMap};
use std::fmt;
use std::ops::Range;

use crate::assembly::{Operation, Part};
use crate::cells::Cells;
use crate::polymer::Polymer;
use crate::select::Selection;
use crate::vector::{add, cross, dot, length, scale, sub};
use crate::{Filling, Name, Trajectory, UnitCell};

/// What each space group is made by.
const GROUPS: &str = include_str!("crystal/groups.txt");

/// How near an atom of a copy is to its own place elsewhere where it is there, Å: one on an axis, which
/// the crystal has once.
const SAME: f64 = 0.5;

/// The farthest that neighbours are looked for, Å.
pub const FARTHEST: f64 = 100.0;

/// An operation of a crystal's symmetry, on parts of its cell's edges.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Symmetry {
    pub(crate) turn: [[i32; 3]; 3],
    pub(crate) by: [f64; 3],
}

impl Symmetry {
    /// What leaves everything where it is.
    pub(crate) const IDENTITY: Symmetry = Symmetry {
        turn: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        by: [0.0; 3],
    };

    /// `-X, Y+1/2, -Z`; none where it is not such.
    pub(crate) fn parse(text: &str) -> Option<Symmetry> {
        let mut rows = text.split(',');
        let mut turn = [[0; 3]; 3];
        let mut by = [0.0; 3];
        for k in 0..3 {
            let row: String = rows.next()?.split_whitespace().collect();
            let mut rest = row.as_str();
            while !rest.is_empty() {
                let sign = if rest.starts_with('-') { -1 } else { 1 };
                rest = rest.trim_start_matches(['+', '-']);
                let end = rest.find(['+', '-']).unwrap_or(rest.len());
                let (term, after) = rest.split_at(end);
                match term.to_ascii_lowercase().as_str() {
                    "x" => turn[k][0] += sign,
                    "y" => turn[k][1] += sign,
                    "z" => turn[k][2] += sign,
                    number => {
                        let value = match number.split_once('/') {
                            Some((a, b)) => a.parse::<f64>().ok()? / b.parse::<f64>().ok()?,
                            None => number.parse().ok()?,
                        };
                        by[k] += f64::from(sign) * value;
                    }
                }
                rest = after;
            }
            if turn[k] == [0; 3] {
                return None;
            }
        }
        rows.next().is_none().then_some(Symmetry { turn, by })
    }

    /// `first`, then this, its moves within a cell.
    fn after(&self, first: &Symmetry) -> Symmetry {
        let entry = |i: usize, j: usize| (0..3).map(|k| self.turn[i][k] * first.turn[k][j]).sum();
        let by = |i: usize| {
            let turned = (0..3).map(|k| f64::from(self.turn[i][k]) * first.by[k]);
            // (a twenty-fourth is the least there is)
            ((turned.sum::<f64>() + self.by[i]) * 24.0)
                .round()
                .rem_euclid(24.0)
                / 24.0
        };
        Symmetry {
            turn: [0, 1, 2].map(|i| [0, 1, 2].map(|j| entry(i, j))),
            by: [0, 1, 2].map(by),
        }
    }

    /// What it does to a point of `cell`, Å.
    fn in_cell(&self, cell: &UnitCell) -> Operation {
        let along = Along::of(cell);
        let rotation = [0, 1, 2].map(|i| {
            [0, 1, 2].map(|j| {
                let turned = |k: usize| {
                    let row = (0..3).map(|l| f64::from(self.turn[k][l]) * along.rows[l][j]);
                    cell.edges[k][i] * row.sum::<f64>()
                };
                turned(0) + turned(1) + turned(2)
            })
        });
        let turned = Operation {
            rotation,
            translation: [0.0; 3],
        };
        let moved = sub(cell.corner, turned.apply(cell.corner));
        let by = (0..3).fold(moved, |at, k| add(at, scale(cell.edges[k], self.by[k])));
        Operation {
            translation: by,
            ..turned
        }
    }
}

impl fmt::Display for Symmetry {
    /// `-x,y+1/2,-z`, as files write it.
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        for k in 0..3 {
            let mut row = String::new();
            for (axis, turn) in ["x", "y", "z"].iter().zip(self.turn[k]) {
                match turn {
                    0 => {}
                    -1 => row += &format!("-{axis}"),
                    _ if row.is_empty() => row += axis,
                    _ => row += &format!("+{axis}"),
                }
            }
            if self.by[k] != 0.0 {
                let parts = [1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 24.0];
                let is_whole =
                    |of: &f64| (self.by[k] * of - (self.by[k] * of).round()).abs() < 1e-6;
                let of = parts.into_iter().find(is_whole).unwrap_or(24.0);
                let count = (self.by[k] * of).round();
                row += &match of == 1.0 {
                    true => format!("{count:+}"),
                    false => format!("{count:+}/{of}"),
                };
            }
            let comma = if k > 0 { "," } else { "" };
            write!(f, "{comma}{row}")?;
        }
        Ok(())
    }
}

/// What tells how far along each of a cell's edges a point is.
struct Along {
    rows: [[f64; 3]; 3],
    corner: [f64; 3],
}

impl Along {
    fn of(cell: &UnitCell) -> Along {
        let [a, b, c] = cell.edges;
        let volume = dot(cross(a, b), c);
        Along {
            rows: [cross(b, c), cross(c, a), cross(a, b)].map(|row| scale(row, 1.0 / volume)),
            corner: cell.corner,
        }
    }

    fn at(&self, point: [f64; 3]) -> [f64; 3] {
        let from_corner = sub(point, self.corner);
        self.rows.map(|row| dot(row, from_corner))
    }
}

/// The symmetry of a crystal.
#[derive(Clone, Debug, PartialEq)]
pub struct Crystal {
    /// Its space group, as the file calls it: `P 21 21 21`.
    pub group: String,
    /// The group's operations but for whole edges of the cell, the one that moves nothing first; none
    /// where the group is not known.
    operations: Vec<Symmetry>,
    /// Whether the atoms are on the axes that files put the cell on: a few old ones have their own, and
    /// the cell's corner elsewhere.
    is_usual: bool,
}

impl Crystal {
    /// The group's operations but for whole edges of the cell; none where the group is not known.
    pub(crate) fn operations(&self) -> &[Symmetry] {
        &self.operations
    }

    /// The one a file states by its space group and cell; none where it names no group, or where the cell
    /// is a simulation's box. `along` is what the file says tells how far along the cell's edges a point
    /// is: three rows, each with what is added to it.
    pub(crate) fn stated(
        group: &str,
        cell: Option<UnitCell>,
        along: Option<[[f64; 4]; 3]>,
    ) -> Option<Crystal> {
        let cell = cell.filter(|cell| cell.filling == Filling::Crystal)?;
        if matches!(group.trim(), "" | "?" | ".") {
            return None;
        }
        let is_usual = along.is_none_or(|rows| {
            (0..3).all(|k| {
                let [x, y, z, by] = rows[k];
                let off = |j: usize| dot([x, y, z], cell.edges[j]) - f64::from(u8::from(j == k));
                // (the numbers have six decimals, and an edge a few hundred ångströms)
                by.abs() < 5e-3 && (0..3).all(|j| off(j).abs() < 5e-3)
            })
        });
        Some(Crystal {
            is_usual,
            ..Crystal::of(group, cell.sides().1)
        })
    }

    /// The one of space group `group`, by its Hermann–Mauguin symbol, in a cell of these `angles`; with
    /// no operations where the group is not known.
    pub fn of(group: &str, angles: [f64; 3]) -> Crystal {
        let same = |text: &str| text.replace(' ', "").to_ascii_lowercase();
        let asked = same(group);
        let find = |name: &str| {
            let lines = GROUPS.lines().filter(|line| !line.starts_with('#'));
            let mut named = lines.filter_map(|line| line.split_once(':'));
            named.find(|(is, _)| same(is) == name).map(|(_, by)| by)
        };
        // An R on hexagonal axes is called H in the Protein Data Bank, and was not always.
        let hexagonal = (angles[2] - 120.0).abs() < 1.0;
        let as_h = asked.strip_prefix('r').filter(|_| hexagonal);
        let found = as_h.and_then(|rest| find(&format!("h{rest}")));
        // `P 21` is `P 1 21 1`.
        let found = found.or_else(|| find(&asked)).or_else(|| {
            let (lattice, rest) = asked.split_at_checked(1)?;
            find(&format!("{lattice}1{rest}1"))
        });
        let makers = found.map(|by| by.split(';').filter_map(Symmetry::parse));
        let operations = makers.map_or(Vec::new(), |makers| made_by(&makers.collect::<Vec<_>>()));
        Crystal {
            group: group.trim().into(),
            operations,
            is_usual: true,
        }
    }
}

/// Every operation of the group that `makers` make.
fn made_by(makers: &[Symmetry]) -> Vec<Symmetry> {
    let mut all = vec![Symmetry::IDENTITY];
    let mut next = 0;
    while let Some(one) = all.get(next).copied() {
        for maker in makers {
            let made = maker.after(&one);
            if !all.contains(&made) {
                all.push(made);
            }
        }
        next += 1;
    }
    all
}

/// Which of a crystal's molecules are shown beside those of its file: those that come within so many Å of
/// some atoms.
#[derive(Clone, Debug, PartialEq)]
pub struct Around {
    /// How near, Å.
    pub within: f64,
    /// Of what.
    pub of: Selection,
}

impl Around {
    /// `within 5 of ligand`.
    pub fn read(text: &str) -> Result<Around, String> {
        let said = text.trim().strip_prefix("within ");
        let said = said.and_then(|rest| rest.split_once(" of "));
        let (within, of) = said.ok_or("say how near, and of what, as in `within 5 of ligand`")?;
        let within = within.trim().parse::<f64>();
        let within = within
            .ok()
            .filter(|d| (0.0..=FARTHEST).contains(d) && *d > 0.0);
        let within = within.ok_or(format!(
            "how near is in Å, up to {FARTHEST}: `within 5 of ligand`"
        ))?;
        let of = Selection::parse(of).map_err(|e| format!("{of}: {e}"))?;
        Ok(Around { within, of })
    }

    /// It in words: `within 5 Å of ligand`.
    pub fn said(&self) -> String {
        format!("within {} Å of {}", self.within, self.of.text())
    }
}

impl fmt::Display for Around {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(f, "within {} of {}", self.within, self.of.text())
    }
}

/// Molecules that a crystal's symmetry put beside others.
#[derive(Clone, Debug, PartialEq)]
pub struct Neighbour {
    /// Their atoms, in the system they were put in.
    pub atoms: Range<u32>,
    /// What puts them there, on parts of the cell's edges: `-x,y+1/2,-z+1`.
    pub symmetry: String,
}

impl Trajectory {
    /// The chains that the crystal's symmetry puts within `within` Å of `near`, beside those `shown`: all
    /// of each, with its ligands and its water, the nearest first. An atom on an axis, which the crystal
    /// has once, is in none. Or why there are none to find.
    pub fn neighbours(
        &self,
        shown: &[Part],
        near: &[[f64; 3]],
        within: f64,
    ) -> Result<Vec<(Part, Symmetry)>, String> {
        let frame = self.frames.first();
        let cell = frame.cell.filter(|cell| cell.filling == Filling::Crystal);
        let (Some(cell), Some(crystal)) = (cell, &self.crystal) else {
            return Err("it is no crystal's: its file has no cell and space group".into());
        };
        if !crystal.is_usual {
            return Err("its atoms are on other axes than a cell's usual ones".into());
        }
        if crystal.operations.is_empty() {
            let group = &crystal.group;
            return Err(format!("its space group is not known here: {group}"));
        }
        let near: Vec<[f64; 3]> = (near.iter().copied())
            .filter(|p| p.iter().all(|v| v.is_finite()))
            .collect();
        if near.is_empty() {
            return Ok(Vec::new());
        }
        let (middle, reach) = around(near.iter().copied());
        let cells = Cells::new(near.iter().copied(), within);
        let along = Along::of(&cell);
        let positions = &frame.positions;
        let chains = self.chains_of_atoms();
        // By the operation and the edges it is moved by: how near it comes, and which chains.
        let mut found: BTreeMap<(usize, [i64; 3]), (f64, Vec<usize>)> = BTreeMap::new();
        for (c, atoms) in chains.iter().enumerate() {
            let atoms = || {
                atoms
                    .iter()
                    .cloned()
                    .flatten()
                    .map(|i| positions[i as usize])
            };
            let has_place = |p: &[f64; 3]| p.iter().all(|v| v.is_finite());
            if atoms().find(has_place).is_none() {
                continue;
            }
            let (own_middle, own_reach) = around(atoms().filter(has_place));
            for (k, symmetry) in crystal.operations.iter().enumerate() {
                let operation = symmetry.in_cell(&cell);
                let there = operation.apply(own_middle);
                let apart = along.at(middle);
                let apart = sub(apart, along.at(there));
                let most = reach + own_reach + within;
                // (how far along an edge that can be)
                let spans = [0, 1, 2].map(|axis| {
                    let most = most * length(along.rows[axis]);
                    (apart[axis] - most).ceil() as i64..=(apart[axis] + most).floor() as i64
                });
                for edges in spans[0].clone().flat_map(|a| {
                    let [_, b, c] = &spans;
                    b.clone()
                        .flat_map(move |b| c.clone().map(move |c| [a, b, c]))
                }) {
                    let by = moved_by(&cell, edges);
                    if length(sub(add(there, by), middle)) > most {
                        continue;
                    }
                    let nearest = |p: [f64; 3]| {
                        let p = add(operation.apply(p), by);
                        let near = cells.near(p).map(|i| length(sub(near[i as usize], p)));
                        near.fold(f64::INFINITY, f64::min)
                    };
                    let nearest = atoms().filter(has_place).map(nearest);
                    let nearest = nearest.fold(f64::INFINITY, f64::min);
                    if nearest <= within {
                        let (least, which) =
                            found.entry((k, edges)).or_insert((nearest, Vec::new()));
                        *least = least.min(nearest);
                        which.push(c);
                    }
                }
            }
        }
        let mut found: Vec<_> = found.into_iter().collect();
        found.sort_by(|(_, (a, _)), (_, (b, _))| a.total_cmp(b));
        let mut there: Vec<Part> = shown.to_vec();
        let mut neighbours = Vec::new();
        for ((k, edges), (_, which)) in found {
            let symmetry = crystal.operations[k];
            let operation = symmetry.in_cell(&cell);
            let operation = Operation {
                translation: add(operation.translation, moved_by(&cell, edges)),
                ..operation
            };
            let is_there = |i: u32| {
                let p = positions[i as usize];
                let here = operation.apply(p);
                let mut others = there
                    .iter()
                    .filter(|part| part.atoms.iter().any(|r| r.contains(&i)));
                others.any(|part| length(sub(part.operation.apply(p), here)) < SAME)
            };
            let atoms = which
                .iter()
                .flat_map(|&c| chains[c].iter().cloned().flatten());
            let mut atoms: Vec<u32> = atoms.filter(|&i| !is_there(i)).collect();
            atoms.sort_unstable();
            if atoms.is_empty() {
                continue;
            }
            let part = Part {
                operation,
                atoms: ranges(&atoms),
            };
            there.push(part.clone());
            let by = [0, 1, 2].map(|axis| symmetry.by[axis] + edges[axis] as f64);
            neighbours.push((part, Symmetry { by, ..symmetry }));
        }
        Ok(neighbours)
    }

    /// The system that `shown` are of ([`made_of`](Self::made_of)), and after them the chains that the
    /// crystal's symmetry puts near what `around` says of it in its first frame
    /// ([`neighbours`](Self::neighbours)): as it is where there are none. Or why it cannot be made, as
    /// where it would have more atoms than `most`.
    pub fn with_neighbours(
        &self,
        shown: &[Part],
        around: &Around,
        most: usize,
    ) -> Result<Trajectory, String> {
        let alone = self.made_of(shown);
        let of = around.of.atoms(&alone, &Polymer::of(&alone), 0);
        let of = of.map_err(|e| format!("{}: {e}", around.of.text()))?;
        let positions = &alone.frames.first().positions;
        let near = positions.iter().zip(&of).filter(|(_, &is)| is);
        let near: Vec<[f64; 3]> = near.map(|(p, _)| *p).collect();
        if near.is_empty() {
            return Err(format!("nothing in it is {}", around.of.text()));
        }
        let neighbours = self.neighbours(shown, &near, around.within)?;
        let counts = neighbours.iter().map(|(part, _)| part.count());
        let count = alone.elements.len() + counts.sum::<usize>();
        if count > most {
            return Err(format!("with them it has {count} atoms, too many to draw"));
        }
        let mut end = alone.elements.len() as u32;
        let mut parts = shown.to_vec();
        let mut there = Vec::new();
        for (part, symmetry) in neighbours {
            let start = end;
            end += part.count() as u32;
            parts.push(part);
            there.push(Neighbour {
                atoms: start..end,
                symmetry: symmetry.to_string(),
            });
        }
        Ok(Trajectory {
            archived: self.archived.clone(),
            neighbours: there,
            ..self.made_of(&parts)
        })
    }

    /// What is shown of it: the parts of assembly `which`, or with none all that the file lists.
    pub fn parts_shown(&self, which: Option<usize>) -> Vec<Part> {
        let assembly = which.and_then(|k| self.assemblies.get(k));
        assembly.map_or_else(
            || {
                vec![Part {
                    operation: Operation::IDENTITY,
                    atoms: std::iter::once(0..self.elements.len() as u32).collect(),
                }]
            },
            |assembly| assembly.parts.clone(),
        )
    }

    /// Whether it is a crystal as chemistry and materials write one: atoms that have names, and are of no
    /// residues. Those are the files of crystals alone; a system made of one, with what is beside its cell,
    /// is one too, though the copies are told apart as chains are.
    pub fn is_of_atoms_alone(&self) -> bool {
        let is_bare =
            |label: &crate::AtomLabel| label.residue.is_empty() && label.number.is_empty();
        !self.labels.is_empty() && self.labels.iter().all(is_bare)
    }

    /// The atoms of each chain by its name, its ligands' and water's among them.
    fn chains_of_atoms(&self) -> Vec<Vec<Range<u32>>> {
        let count = self.elements.len() as u32;
        if self.labels.len() != self.elements.len() {
            return std::iter::once(0..count).map(|all| vec![all]).collect();
        }
        // A crystal of chemistry's has no chains: each atom is beside the others by itself, so that what
        // comes of a neighbouring cell is the atoms near, and not all of the cell.
        if self.is_of_atoms_alone() {
            return (0..count).map(|atom| ranges(&[atom])).collect();
        }
        let mut places: HashMap<Name, usize> = HashMap::new();
        let mut chains: Vec<Vec<u32>> = Vec::new();
        for (i, label) in (0..).zip(&self.labels) {
            let place = *places.entry(label.chain).or_insert_with(|| {
                chains.push(Vec::new());
                chains.len() - 1
            });
            chains[place].push(i);
        }
        chains.iter().map(|atoms| ranges(atoms)).collect()
    }
}

/// How far the cell's edges, so many of each, move a point.
fn moved_by(cell: &UnitCell, edges: [i64; 3]) -> [f64; 3] {
    let each = edges.iter().zip(cell.edges);
    each.fold([0.0; 3], |at, (&count, edge)| {
        add(at, scale(edge, count as f64))
    })
}

/// The middle of `points`, of which there are some, and how far from it they are at most.
fn around(points: impl Iterator<Item = [f64; 3]> + Clone) -> ([f64; 3], f64) {
    let mut ends = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
    for p in points.clone() {
        for k in 0..3 {
            ends[0][k] = ends[0][k].min(p[k]);
            ends[1][k] = ends[1][k].max(p[k]);
        }
    }
    let middle = scale(add(ends[0], ends[1]), 0.5);
    let reach = points.map(|p| length(sub(p, middle))).fold(0.0, f64::max);
    (middle, reach)
}

/// `atoms`, in order, as the stretches they are.
fn ranges(atoms: &[u32]) -> Vec<Range<u32>> {
    let mut ranges: Vec<Range<u32>> = Vec::new();
    for &i in atoms {
        match ranges.last_mut() {
            Some(last) if last.end == i => last.end += 1,
            _ => ranges.push(i..i + 1),
        }
    }
    ranges
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats::{mmcif, pdb};

    const CRAMBIN: &str = include_str!("../tests/data/1crn.pdb");

    fn around(text: &str) -> Around {
        Around::read(text).expect("it is one")
    }

    fn beside(t: &Trajectory, text: &str) -> Result<Trajectory, String> {
        t.with_neighbours(&t.parts_shown(None), &around(text), usize::MAX)
    }

    /// Carbons of a chain each, in a cell of 10 × 20 × 30 Å and `group`.
    fn carbons(group: &str, places: &[[f64; 3]], more: &str) -> Trajectory {
        let cell = format!(
            "CRYST1   10.000   20.000   30.000  90.00  90.00  90.00 {group:<11}\nEXPDTA    X-RAY\n{more}"
        );
        let atoms = places.iter().zip('A'..).map(|([x, y, z], chain)| {
            format!("ATOM      1  CA  GLY {chain}   1    {x:8.3}{y:8.3}{z:8.3}  1.00  1.00           C\n")
        });
        pdb::parse(&(cell + &atoms.collect::<String>())).expect("it reads")
    }

    #[test]
    fn every_group_is_made_whole_by_what_is_kept_of_it() {
        let mut counts = Vec::new();
        for line in GROUPS.lines().filter(|line| !line.starts_with('#')) {
            let (name, makers) = line.split_once(':').expect("a name and its operations");
            let stated = makers.split(';').filter(|maker| !maker.trim().is_empty());
            let read: Vec<Symmetry> = stated.clone().filter_map(Symmetry::parse).collect();
            assert_eq!(read.len(), stated.count(), "{name}");
            let all = made_by(&read);
            assert!(all.len() <= 192, "{name}");
            // (any two of them make another)
            let is_one = |made: &Symmetry| all.contains(made);
            assert!(
                read.iter().all(|a| all.iter().all(|b| is_one(&b.after(a)))),
                "{name}"
            );
            counts.push(all.len());
        }
        assert_eq!(counts.len(), 531);
        assert_eq!(counts.iter().max(), Some(&192));
    }

    #[test]
    fn a_group_is_found_by_the_names_files_give_it() {
        let right = [90.0; 3];
        let count = |group: &str, angles| Crystal::of(group, angles).operations.len();
        assert_eq!(count("P 1", right), 1);
        assert_eq!(count("P 1 21 1", right), 2);
        assert_eq!(
            Crystal::of("P 21", right).operations,
            Crystal::of("P 1 21 1", right).operations
        );
        assert_eq!(count("P 21 21 21", right), 4);
        assert_eq!(count("p212121", right), 4);
        assert_eq!(count("I 4 3 2", right), 48);
        // On hexagonal axes there are three times as many to a cell.
        assert_eq!(count("H 3 2", [90.0, 90.0, 120.0]), 18);
        assert_eq!(count("R 3 2", [90.0, 90.0, 120.0]), 18);
        assert_eq!(count("R 3 2", [80.0; 3]), 6);
        assert_eq!(count("Q 7", right), 0);
        assert_eq!(count("é", right), 0);
    }

    #[test]
    fn an_operation_is_written_as_it_is_read() {
        for text in [
            "x,y,z",
            "-x,y+1/2,-z",
            "-y,x-y,z+2/3",
            "-x+1/4,y-3/4,-z+2",
            "y+5/6,x,-z-1",
        ] {
            let read = Symmetry::parse(text).expect("it is one");
            assert_eq!(read.to_string(), text);
        }
    }

    #[test]
    fn what_stands_beside_crambin_in_its_crystal_is_found() {
        let t = pdb::parse(CRAMBIN).expect("crambin reads");
        let crystal = t.crystal.as_ref().expect("it is a crystal's");
        assert_eq!(
            (crystal.group.as_str(), crystal.operations.len()),
            ("P 1 21 1", 2)
        );
        let made = beside(&t, "within 5 of all").expect("it has some");
        let (own, all) = (t.elements.len(), made.elements.len());
        assert_eq!(all, own * (made.neighbours.len() + 1));
        // Each is a whole copy, by an operation that its name says, and none is in another's place.
        let positions = &made.frames.first().positions;
        let mut named: Vec<&str> = made
            .neighbours
            .iter()
            .map(|n| n.symmetry.as_str())
            .collect();
        named.sort_unstable();
        named.dedup();
        assert_eq!(named.len(), made.neighbours.len());
        for neighbour in &made.neighbours {
            let there = neighbour.atoms.clone().map(|i| positions[i as usize]);
            let least = there
                .clone()
                .flat_map(|p| positions[..own].iter().map(move |q| length(sub(p, *q))));
            let least = least.fold(f64::INFINITY, f64::min);
            assert!((2.0..5.0).contains(&least), "{least}");
            let cell = made.frames.first().cell.expect("it stays a crystal's");
            let symmetry = Symmetry::parse(&neighbour.symmetry).expect("it is one");
            let by = symmetry.in_cell(&cell);
            for (p, q) in positions[..own].iter().zip(there) {
                assert!(length(sub(by.apply(*p), q)) < 1e-9);
            }
        }
        let chains = made.labels.iter().map(|l| l.chain.as_str());
        assert_eq!(chains.filter(|c| *c == "A-2").count(), own);
        let picked = crate::measure::describe(&made, 0, own as u32);
        assert!(picked.contains(&made.neighbours[0].symmetry), "{picked}");
        // As a selection they are what is not the file's; and the same is there from the mmCIF file.
        let beside_it = Selection::parse("neighbours").expect("a word");
        let is = beside_it
            .atoms(&made, &Polymer::of(&made), 0)
            .expect("it is found");
        assert!(is[..own].iter().all(|is| !is) && is[own..].iter().all(|&is| is));
        let cif = mmcif::parse(include_str!("../tests/data/1crn.cif")).expect("crambin reads");
        let same = beside(&cif, "within 5 of all").expect("it has some");
        assert_eq!(same.neighbours, made.neighbours);
        // Around one residue there are fewer, or none, and 0.1 Å from it none.
        let of = |residue: usize| {
            let made = beside(&t, &format!("within 5 of {residue}"));
            made.expect("it is a crystal's").neighbours.len()
        };
        let counts: Vec<usize> = (1..=46).map(of).collect();
        assert!(counts.contains(&0) && counts.contains(&1));
        assert!(counts.iter().all(|&count| count < made.neighbours.len()));
        let none = beside(&t, "within 0.1 of 1").expect("there is nothing wrong with it");
        assert_eq!((none.elements.len(), none.neighbours.len()), (own, 0));
    }

    #[test]
    fn what_is_on_an_axis_is_there_once() {
        // A water on the axis along y, which the half turn leaves there, and one 1 Å beside it.
        let t = carbons("P 1 2 1", &[[0.0, 5.0, 0.0], [1.0, 5.0, 0.0]], "");
        let made = beside(&t, "within 3 of all").expect("it is a crystal's");
        assert_eq!(made.neighbours.len(), 1);
        let there = made.frames.first().positions[2];
        assert!(length(sub(there, [-1.0, 5.0, 0.0])) < 1e-9, "{there:?}");
        assert_eq!(made.elements.len(), 3);
        // What is shown already, as another copy of an assembly, is not put there again.
        let mut pair = t.parts_shown(None);
        pair.push(Part {
            operation: Operation {
                rotation: [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, -1.0]],
                translation: [0.0; 3],
            },
            atoms: ranges(&[1]),
        });
        let made = t.with_neighbours(&pair, &around("within 3 of all"), usize::MAX);
        assert!(made.expect("it is a crystal's").neighbours.is_empty());
    }

    #[test]
    fn a_crystal_s_own_copies_by_whole_edges_are_neighbours_too() {
        let t = carbons("P 1", &[[1.0, 1.0, 1.0]], "");
        let made = beside(&t, "within 10.5 of all").expect("it is a crystal's");
        let mut named: Vec<&str> = made
            .neighbours
            .iter()
            .map(|n| n.symmetry.as_str())
            .collect();
        named.sort_unstable();
        assert_eq!(named, ["x+1,y,z", "x-1,y,z"]);
    }

    #[test]
    fn why_there_are_none_is_said() {
        let why = |t: &Trajectory, text: &str| beside(t, text).expect_err("there are none");
        let one = [[1.0, 1.0, 1.0]];
        let axes = "\
SCALE1      0.000000  0.100000  0.000000        0.00000
SCALE2      0.050000  0.000000  0.000000        0.00000
SCALE3      0.000000  0.000000  0.033333        0.00000
";
        assert!(why(&carbons("P 2 2 2", &one, axes), "within 5 of all").contains("other axes"));
        let usual = axes.replace("0.000000  0.100000", "0.100000  0.000000");
        let usual = usual.replace("0.050000  0.000000", "0.000000  0.050000");
        assert!(beside(&carbons("P 2 2 2", &one, &usual), "within 5 of all").is_ok());
        assert!(why(&carbons("P 7", &one, ""), "within 5 of all").contains("not known here: P 7"));
        assert!(why(&crate::samples::methane(), "within 5 of all").contains("no crystal's"));
        assert!(why(&carbons("P 1", &one, ""), "within 5 of 7").contains("nothing in it is 7"));
        let many = carbons("P 1", &one, "");
        let many = many.with_neighbours(&many.parts_shown(None), &around("within 11 of all"), 2);
        assert!(many.expect_err("there are too many").contains("3 atoms"));
        for wrong in [
            "5 of all",
            "within 5",
            "within 0 of all",
            "within 101 of all",
            "within x of all",
            "within 5 of (",
        ] {
            assert!(Around::read(wrong).is_err(), "{wrong}");
        }
        assert_eq!(
            around("within 4.5 of chain A").to_string(),
            "within 4.5 of chain A"
        );
    }
}
