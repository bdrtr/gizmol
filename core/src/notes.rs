//! What is written on a drawing: the names of residues or atoms beside them, and measurements that
//! stay, each a dashed line between its atoms with its value.

use std::collections::BTreeMap;
use std::ops::Range;

use crate::conformations::Together;
use crate::measure::Measure;
use crate::model::ChainOf;
use crate::polymer::Polymer;
use crate::select::{self, is_backbone, Selection};
use crate::vector::{across, add, any_across, length, normalised, scale, sub};
use crate::{AtomLabel, Trajectory};

/// The most names written on a drawing: more could not be read, and each is laid out every frame.
pub const MOST: usize = 500;

/// A dash's length and the gap after it, Å. Both are stretched a little so that a line begins and
/// ends with a dash.
const DASH: (f64, f64) = (0.25, 0.18);
/// An angle's arc: this much of the shorter of its two arms, but no more than this, Å.
const ARC: (f64, f64) = (0.4, 1.2);
/// Into how many straight pieces an arc is drawn for each degree it goes round.
const PER_DEGREE: f64 = 0.25;

/// What of some atoms is named.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Naming {
    /// Each residue and ligand, by its name and number: `His87`, `HEM`.
    Residues,
    /// Each atom, by its name in its residue: `NE2`.
    Atoms,
}

impl Naming {
    /// What it is called, for a viewer to show.
    pub fn name(self) -> &'static str {
        match self {
            Naming::Residues => "residue names",
            Naming::Atoms => "atom names",
        }
    }
}

/// A name written on a drawing.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Label {
    /// The name.
    pub text: String,
    /// The atoms it is written in the middle of.
    pub on: Vec<u32>,
}

impl Label {
    /// Where it is written in a frame's `positions`, Å.
    pub fn place(&self, positions: &[[f64; 3]]) -> [f64; 3] {
        let sum = self.on.iter().map(|&a| positions[a as usize]);
        scale(sum.fold([0.0; 3], add), 1.0 / self.on.len() as f64)
    }
}

/// The names of what `parts` mark — each what of it is named, and whether each atom is of it —
/// where it is `drawn`: at most [`MOST`], and how many there would be. The last part that has an
/// atom says what is written there. A name is beside what is drawn as `balls`, else on the ribbon.
pub(crate) fn labels(
    trajectory: &Trajectory,
    polymer: &Polymer,
    parts: &[(Naming, &[bool])],
    drawn: &[bool],
    balls: &[Option<usize>],
) -> (Vec<Label>, usize) {
    if parts.is_empty() {
        return (Vec::new(), 0);
    }
    let naming = |atom: usize| {
        let mut marked = parts.iter().rev().filter(|(_, atoms)| atoms[atom]);
        marked
            .next()
            .filter(|_| drawn[atom])
            .map(|(naming, _)| *naming)
    };
    let wanted: Vec<Option<Naming>> = (0..drawn.len()).map(naming).collect();
    // A file that names no residues has its atoms named for them.
    let is_blank = |atom: usize| trajectory.labels.get(atom).is_none_or(AtomLabel::is_blank);
    let by_atom = |&a: &usize| match wanted[a] {
        Some(Naming::Residues) => is_blank(a),
        Some(Naming::Atoms) => true,
        None => false,
    };
    let atoms: Vec<usize> = (0..wanted.len()).filter(by_atom).collect();
    let by_residue = |a: usize| wanted[a] == Some(Naming::Residues) && !is_blank(a);
    let all: Vec<Range<u32>> = trajectory.residues().collect();
    // (hydrogens listed apart from their residue are named with it)
    let owners = trajectory.residues_owning(&all).into_iter().enumerate();
    let residues = owners.filter(|(k, owner)| k == owner).map(|(k, _)| &all[k]);
    let residues = residues.map(|r| r.start as usize..r.end as usize);
    let residues: Vec<Range<usize>> = residues.filter(|r| r.clone().any(by_residue)).collect();
    let count = residues.len() + atoms.len();

    let names = Names::of(trajectory, polymer, &residues);
    let of_residue = residues.into_iter().map(|residue| {
        let balls: Vec<usize> = residue.clone().filter(|&a| balls[a].is_some()).collect();
        Label {
            text: names.residue(residue.start),
            on: middle(trajectory, polymer, residue, balls),
        }
    });
    let together = Together::of(trajectory);
    let of_atoms = atoms.into_iter().map(|atom| Label {
        text: match trajectory.labels.get(atom).filter(|l| !l.name.is_empty()) {
            Some(label) => match label.alternate {
                Some(letter) if together.is_one_of_several(atom) => {
                    format!("{} {letter}", label.name)
                }
                _ => label.name.to_string(),
            },
            None => symbol_and_number(trajectory, atom),
        },
        on: vec![atom as u32],
    });
    (of_residue.chain(of_atoms).take(MOST).collect(), count)
}

/// The atoms a residue's name is in the middle of: of its `balls` its side chain's or its base's,
/// or with none of those the atom its ribbon passes through.
fn middle(
    trajectory: &Trajectory,
    polymer: &Polymer,
    residue: Range<usize>,
    balls: Vec<usize>,
) -> Vec<u32> {
    let name = |a: usize| trajectory.labels[a].name.as_str();
    let is_member = polymer.members[residue.start];
    let nucleic = residue.clone().any(|a| matches!(name(a), "C4'" | "C4*"));
    let aside = |&a: &usize| !is_member || !is_backbone(name(a), nucleic);
    let aside: Vec<usize> = balls.iter().copied().filter(aside).collect();
    let trace = || {
        let traced = |&a: &usize| is_member && matches!(name(a), "CA" | "C4'" | "C4*");
        residue.clone().find(traced).map(|a| vec![a])
    };
    let on = match (aside.is_empty(), balls.is_empty()) {
        (false, _) => aside,
        (true, false) => balls,
        (true, true) => trace().unwrap_or_else(|| residue.clone().collect()),
    };
    on.into_iter().map(|a| a as u32).collect()
}

/// What tells the residues named on a drawing apart.
struct Names<'a> {
    trajectory: &'a Trajectory,
    polymer: &'a Polymer,
    /// Whether they are of several chains: each then says which.
    several_chains: bool,
    /// How many of each ligand, ion or water there are in a chain, where any of them is named.
    others: BTreeMap<(ChainOf<'a>, &'a str), usize>,
}

impl<'a> Names<'a> {
    fn of(trajectory: &'a Trajectory, polymer: &'a Polymer, named: &[Range<usize>]) -> Names<'a> {
        let mut chains = named.iter().map(|r| trajectory.chain_of(r.start).1);
        let first = chains.next();
        let mut others = BTreeMap::new();
        if named.iter().any(|r| !polymer.members[r.start]) {
            for residue in trajectory.residues().map(|r| r.start as usize) {
                if !polymer.members[residue] {
                    let name = trajectory.labels[residue].residue.as_str();
                    *others
                        .entry((trajectory.chain_of(residue), name))
                        .or_insert(0) += 1;
                }
            }
        }
        Names {
            trajectory,
            polymer,
            several_chains: chains.any(|chain| Some(chain) != first),
            others,
        }
    }

    /// What the residue with atom `atom` is called: an amino acid `His87` and a nucleotide `dA5` or
    /// `U12`, as they are written; another by its name, with its number if its chain has two.
    fn residue(&self, atom: usize) -> String {
        let label = &self.trajectory.labels[atom];
        let (name, number) = (label.residue.as_str(), label.number.as_str());
        let mut text = if !self.polymer.members[atom] {
            let alike = self.others.get(&(self.trajectory.chain_of(atom), name));
            match alike {
                Some(1) => name.to_string(),
                _ => format!("{name} {number}"),
            }
        } else if let Some(base) = name.strip_prefix('D').filter(|base| base.len() == 1) {
            format!("d{base}{number}")
        } else {
            let (first, rest) = name.split_at_checked(1).unwrap_or((name, ""));
            format!("{first}{}{number}", rest.to_lowercase())
        };
        if self.several_chains && !label.chain.is_empty() {
            text += &format!("({})", label.chain);
        }
        text
    }
}

/// A measurement that stays: between two atoms, at the second of three or about the middle two of
/// four, each said so that it is found again in another version of the file.
#[derive(Clone, Debug, PartialEq)]
pub struct Measured {
    /// The atoms, each a selection of one.
    pub between: Vec<Selection>,
    /// Whether it is drawn. One that is not stays in the list, to be turned on again.
    pub on: bool,
}

impl Measured {
    /// Between `atoms` of `trajectory`, in this order; none for fewer than two or more than four.
    pub fn new(trajectory: &Trajectory, polymer: &Polymer, atoms: &[u32]) -> Option<Measured> {
        let between = atoms
            .iter()
            .map(|&a| select::of_atom(trajectory, polymer, a));
        (2..=4).contains(&atoms.len()).then(|| Measured {
            between: between.collect(),
            on: true,
        })
    }

    /// What `text` says, atom after atom: `HEM and atom FE to 87 and atom NE2`.
    pub fn read(text: &str) -> Result<Measured, String> {
        let between = text.split(" to ").map(|of| {
            let of = of.trim();
            Selection::parse(of).map_err(|e| format!("{of}: {e}"))
        });
        let between: Vec<Selection> = between.collect::<Result<_, _>>()?;
        match between.len() {
            2..=4 => Ok(Measured { between, on: true }),
            _ => Err(format!(
                "{text}: give two to four atoms with `to` between them, as in `#12 to #40`"
            )),
        }
    }

    /// All of its atoms, as one selection.
    pub fn of(&self) -> Selection {
        let each = self.between.iter().map(|of| format!("({})", of.text()));
        let text = each.collect::<Vec<_>>().join(" or ");
        Selection::parse(&text).expect("selections, one or another")
    }

    /// Its atoms in `trajectory`, or which of them is none or is several there.
    pub fn atoms(&self, trajectory: &Trajectory, polymer: &Polymer) -> Result<Vec<u32>, String> {
        let one = |of: &Selection| {
            let found = of.atoms(trajectory, polymer, 0);
            let found = found.map_err(|e| format!("{}: {e}", of.text()))?;
            let mut atoms = (0..found.len()).filter(|&a| found[a]);
            match (atoms.next(), atoms.count()) {
                (Some(atom), 0) => Ok(atom as u32),
                (None, _) => Err(format!("{}: there is none of it here", of.text())),
                (_, more) => Err(format!("{}: {} atoms, not one", of.text(), more + 1)),
            }
        };
        self.between.iter().map(one).collect()
    }
}

/// What `atoms` are, one after another, as a list of measurements says it: `His87 NE2 – HEM FE`.
pub fn between(trajectory: &Trajectory, polymer: &Polymer, atoms: &[u32]) -> String {
    let is_named = |&i: &usize| trajectory.labels.get(i).is_some_and(|l| !l.is_blank());
    let named = atoms.iter().map(|&a| a as usize).filter(is_named);
    let named: Vec<Range<usize>> = named.map(|i| i..i + 1).collect();
    let names = Names::of(trajectory, polymer, &named);
    let name = |&atom: &u32| match atom as usize {
        i if is_named(&i) => format!("{} {}", names.residue(i), trajectory.labels[i].name),
        i => symbol_and_number(trajectory, i),
    };
    atoms.iter().map(name).collect::<Vec<_>>().join(" – ")
}

/// What an atom its file does not name is called: `C3`.
fn symbol_and_number(trajectory: &Trajectory, atom: usize) -> String {
    let symbol = trajectory.elements[atom].symbol();
    format!("{symbol}{}", trajectory.number_of(atom))
}

/// Where each of some texts goes in the window so that none lies on another: in the middle of the
/// place it is for where that is free, else beside it or over or under, the nearest first.
#[derive(Clone, Debug, Default)]
pub struct Spread {
    /// Where each went the last time, by its place in [`WAYS`].
    ways: Vec<usize>,
}

/// Where a text can go, in its own widths and heights from the place it is for.
const WAYS: [[f32; 2]; 13] = [
    [0.0, 0.0],
    [0.0, -1.0],
    [0.0, 1.0],
    [0.6, 0.0],
    [-0.6, 0.0],
    [0.6, -1.0],
    [0.6, 1.0],
    [-0.6, -1.0],
    [-0.6, 1.0],
    [0.0, -2.0],
    [0.0, 2.0],
    [0.6, -2.0],
    [-0.6, 2.0],
];

impl Spread {
    /// The middle of each of `texts`, which is for a place and has a width and a height: the first
    /// of them have the first choice. One without a place has none. Asked again for the same texts
    /// in places a little aside, as a view is turned, each stays where it went as long as that is
    /// free, and goes back to its place once that is free with room to spare.
    pub fn over(&mut self, texts: &[(Option<[f32; 2]>, [f32; 2])]) -> Vec<Option<[f32; 2]>> {
        self.ways.resize(texts.len(), 0);
        let mut taken: Vec<([f32; 2], [f32; 2])> = Vec::with_capacity(texts.len());
        let mut places = Vec::with_capacity(texts.len());
        for (way, &(place, size)) in self.ways.iter_mut().zip(texts) {
            let Some(place) = place else {
                places.push(None);
                continue;
            };
            let at = |way: usize| [0, 1].map(|k| place[k] + WAYS[way][k] * size[k]);
            let is_free = |way: usize, room: f32| {
                let at = at(way);
                let apart = |k: usize, other: &([f32; 2], [f32; 2])| {
                    (at[k] - other.0[k]).abs() * 2.0 >= (size[k] + other.1[k]) * room
                };
                taken.iter().all(|other| apart(0, other) || apart(1, other))
            };
            *way = if is_free(0, 1.2) {
                0
            } else if is_free(*way, 1.0) {
                *way
            } else {
                // With no way free, over its place: it is not lost, though it is hard to read.
                (0..WAYS.len()).find(|&way| is_free(way, 1.0)).unwrap_or(0)
            };
            taken.push((at(*way), size));
            places.push(Some(at(*way)));
        }
        places
    }
}

/// How a measurement is drawn: its lines, dashed, and where its value is written, Å.
#[derive(Clone, Debug, PartialEq)]
pub struct Drawn {
    /// Each dash from here to there.
    pub dashes: Vec<[[f64; 3]; 2]>,
    /// The middle of its value.
    pub at: [f64; 3],
    /// Its value: `2.05 Å`.
    pub value: String,
}

impl Drawn {
    /// The measurement between the atoms that are drawn at `points`, in their order: a line from each
    /// to the next and, between three, the arc of the angle. Its value is of where they are
    /// `exactly` ([`Frame::exact`](crate::Frame::exact)). None where it has none ([`Measure::of`]).
    pub fn of(points: &[[f64; 3]], exactly: &[[f64; 3]]) -> Option<Drawn> {
        let measure = Measure::of(points)?;
        let value = Measure::of(exactly)?.value();
        let lines = points.windows(2).flat_map(|ends| dashes(ends[0], ends[1]));
        let mut dashes: Vec<[[f64; 3]; 2]> = lines.collect();
        let half = |a, b| scale(add(a, b), 0.5);
        let at = match (measure, points) {
            (Measure::Angle(degrees), &[a, b, c]) => {
                let (arc, at) = arc(a, b, c, degrees);
                dashes.extend(arc);
                at
            }
            (Measure::Dihedral(_), &[_, b, c, _]) => half(b, c),
            _ => half(points[0], points[1]),
        };
        Some(Drawn { dashes, at, value })
    }
}

/// The line from `a` to `b`, dashed.
pub fn dashes(a: [f64; 3], b: [f64; 3]) -> Vec<[[f64; 3]; 2]> {
    let (dash, gap) = DASH;
    let line = sub(b, a);
    let count = ((length(line) + gap) / (dash + gap)).round().max(1.0);
    // Of the whole: `count` dashes and one gap fewer.
    let whole = count * dash + (count - 1.0) * gap;
    let at = |along: f64| add(a, scale(line, along / whole));
    let starts = (0..count as usize).map(|k| k as f64 * (dash + gap));
    starts.map(|from| [at(from), at(from + dash)]).collect()
}

/// The arc of the angle at `b` from `a` to `c`, in straight pieces, and where its value is
/// written: past its middle.
fn arc(a: [f64; 3], b: [f64; 3], c: [f64; 3], degrees: f64) -> (Vec<[[f64; 3]; 2]>, [f64; 3]) {
    let (to_a, to_c) = (sub(a, b), sub(c, b));
    let radius = (ARC.0 * length(to_a).min(length(to_c))).min(ARC.1);
    let first = normalised(to_a);
    // The way round from `a`, in the plane of the three; any, where they are in a line.
    let round = across(to_c, first);
    let round = match length(round) > 1e-9 {
        true => normalised(round),
        false => any_across(first),
    };
    let at = |degrees: f64, radius: f64| {
        let (s, c) = degrees.to_radians().sin_cos();
        add(b, scale(add(scale(first, c), scale(round, s)), radius))
    };
    let pieces = (degrees * PER_DEGREE).ceil().max(1.0);
    let end = |k: f64| at(degrees * k / pieces, radius);
    let ends = (0..pieces as usize).map(|k| [end(k as f64), end(k as f64 + 1.0)]);
    (ends.collect(), at(degrees / 2.0, radius * 1.6))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats::pdb;
    use crate::model::distance;
    use crate::samples;
    use crate::scene::{Part, Role, Scene};
    use crate::style::Style;

    fn read(text: &str) -> (Trajectory, Polymer) {
        let t = pdb::parse(text).expect("it reads");
        let polymer = Polymer::of(&t);
        (t, polymer)
    }

    fn crambin() -> (Trajectory, Polymer) {
        read(include_str!("../tests/data/1crn.pdb"))
    }

    /// What is written on `t` in a cartoon, `drawn` as licorice over it, with each of `named`.
    fn written(
        (t, polymer): &(Trajectory, Polymer),
        drawn: &str,
        named: &[(&str, Naming)],
    ) -> Vec<Label> {
        let select = |text: &str| Selection::parse(text).expect(text);
        let mut scene = Scene::of_all(Style::Cartoon, Default::default());
        scene.draw(select(drawn), (Style::Licorice, Default::default()), 0);
        let parts = named.iter();
        let parts = parts.map(|(of, naming)| Part::new(select(of), Role::Named(*naming), 0));
        scene.parts.extend(parts);
        scene.plan(t, polymer).labels
    }

    fn texts(labels: &[Label]) -> Vec<&str> {
        labels.iter().map(|l| l.text.as_str()).collect()
    }

    #[test]
    fn residues_are_named_as_papers_write_them_beside_what_is_drawn_of_them() {
        let system = crambin();
        let labels = written(&system, "3", &[("3, 4, 20", Naming::Residues)]);
        assert_eq!(texts(&labels), ["Cys3", "Cys4", "Gly20"]);
        let names = |label: &Label| -> Vec<&str> {
            let atoms = label.on.iter();
            atoms
                .map(|&a| system.0.labels[a as usize].name.as_str())
                .collect()
        };
        // In sticks, its side chain; in the ribbon, where that passes.
        assert_eq!(names(&labels[0]), ["CB", "SG"]);
        assert_eq!(names(&labels[1]), ["CA"]);
        let now = system.0.frames.at(0);
        let positions = &now.positions;
        let place = labels[0].place(positions);
        let ends = labels[0].on.iter().map(|&a| positions[a as usize]);
        let away: Vec<f64> = ends.map(|p| distance(p, place)).collect();
        assert!((away[0] - away[1]).abs() < 1e-9, "{away:?}");
    }

    #[test]
    fn dna_water_and_chains_have_their_names() {
        let system = read(include_str!("../tests/data/1bna.pdb"));
        let labels = written(&system, "none", &[("chain A and 1-3", Naming::Residues)]);
        assert_eq!(texts(&labels), ["dC1", "dG2", "dC3"]);
        // Of two strands each says which.
        let labels = written(&system, "none", &[("12, 13", Naming::Residues)]);
        assert_eq!(texts(&labels), ["dG12(A)", "dC13(B)"]);
        // Water is not drawn in a cartoon, and then not named; one of many has its number.
        let water = [("25", Naming::Residues)];
        assert!(written(&system, "none", &water).is_empty());
        assert_eq!(texts(&written(&system, "water", &water)), ["HOH 25"]);
    }

    #[test]
    fn the_last_part_that_has_an_atom_says_what_is_written_there() {
        let system = crambin();
        let labels = written(
            &system,
            "3",
            &[("3-4", Naming::Residues), ("3 and atom SG", Naming::Atoms)],
        );
        assert_eq!(texts(&labels), ["Cys3", "Cys4", "SG"]);
        let labels = written(
            &system,
            "3",
            &[("3", Naming::Residues), ("3", Naming::Atoms)],
        );
        assert_eq!(texts(&labels), ["N", "CA", "C", "O", "CB", "SG"]);
    }

    #[test]
    fn atoms_a_file_does_not_name_are_their_element_and_number() {
        let water = samples::water();
        let polymer = Polymer::of(&water);
        for naming in [Naming::Residues, Naming::Atoms] {
            let mut scene = Scene::of_all(Style::BallAndStick, Default::default());
            let part = Part::new(Selection::all(), Role::Named(naming), 0);
            scene.parts.push(part);
            let plan = scene.plan(&water, &polymer);
            assert_eq!(texts(&plan.labels), ["O1", "H2", "H3"]);
            assert_eq!(plan.label_count, 3);
        }
    }

    #[test]
    fn more_names_than_can_be_read_are_counted_and_left_out() {
        let (t, polymer) = read(include_str!("../tests/data/1bna.pdb"));
        let mut scene = Scene::of_all(Style::Licorice, Default::default());
        let part = Part::new(Selection::all(), Role::Named(Naming::Atoms), 0);
        scene.parts.push(part);
        let plan = scene.plan(&t, &polymer);
        assert_eq!(plan.labels.len(), MOST);
        assert_eq!(plan.label_count, t.elements.len());
    }

    #[test]
    fn a_measurement_is_found_again_by_what_it_is_between() {
        let (t, polymer) = crambin();
        let measured = Measured::new(&t, &polymer, &[20, 5, 211]).expect("three atoms");
        assert_eq!(measured.atoms(&t, &polymer), Ok(vec![20, 5, 211]));
        let said: Vec<&str> = measured.between.iter().map(Selection::text).collect();
        assert_eq!(said[0], "chain A and 4 and atom N");
        assert_eq!(between(&t, &polymer, &[20, 5]), "Cys4 N – Thr1 OG1");
        let all = measured.of().atoms(&t, &polymer, 0).expect("its atoms");
        assert_eq!(all.iter().filter(|&&a| a).count(), 3);
        assert_eq!(Measured::read(&said.join(" to ")), Ok(measured));
        // In a file that names nothing, by its number.
        let water = samples::water();
        let none = Polymer::of(&water);
        let measured = Measured::new(&water, &none, &[2, 0]).expect("two atoms");
        assert_eq!(measured.between[0].text(), "#3");
        assert_eq!(between(&water, &none, &[2, 0]), "H3 – O1");
        assert_eq!(measured.atoms(&water, &none), Ok(vec![2, 0]));
        assert!(Measured::new(&water, &none, &[2]).is_none());
        for (text, says) in [("#1", "two to four"), ("#1 to chain", "chain: ")] {
            let error = Measured::read(text).expect_err(text);
            assert!(error.contains(says), "{error}");
        }
        for (text, says) in [
            ("#1 to 4", "6 atoms, not one"),
            ("#1 to #900", "none of it"),
        ] {
            let error = Measured::read(text).expect(text).atoms(&t, &polymer);
            let error = error.expect_err(text);
            assert!(error.contains(says), "{error}");
        }
    }

    #[test]
    fn texts_for_one_place_are_spread_and_stay_where_they_went() {
        let size = [60.0, 20.0];
        let at = |x: f32, y: f32| (Some([x, y]), size);
        let mut spread = Spread::default();
        let texts = [
            at(100.0, 100.0),
            at(104.0, 102.0),
            (None, size),
            at(99.0, 101.0),
        ];
        let places = spread.over(&texts);
        assert_eq!(places[0], Some([100.0, 100.0]));
        assert_eq!(places[2], None);
        let placed: Vec<[f32; 2]> = places.iter().flatten().copied().collect();
        for (i, a) in placed.iter().enumerate() {
            for b in &placed[..i] {
                let (x, y) = ((a[0] - b[0]).abs(), (a[1] - b[1]).abs());
                assert!(x >= size[0] || y >= size[1], "{a:?} on {b:?}");
            }
        }
        // Turned a little, they move with their places and none changes sides.
        let turned = texts.map(|(place, size)| (place.map(|[x, y]| [x + 3.0, y - 2.0]), size));
        for (before, after) in places.iter().zip(spread.over(&turned)) {
            let moved = before.zip(after).map(|(b, a)| [a[0] - b[0], a[1] - b[1]]);
            assert!(
                moved.is_none_or(|m| m == [3.0, -2.0]),
                "{before:?} {after:?}"
            );
        }
        // Once there is room each is in its own place again.
        let apart = [
            at(100.0, 100.0),
            at(200.0, 100.0),
            (None, size),
            at(300.0, 100.0),
        ];
        assert_eq!(spread.over(&apart), apart.map(|(place, _)| place));
    }

    fn drawn_of(points: &[[f64; 3]]) -> Option<Drawn> {
        Drawn::of(points, points)
    }

    #[test]
    fn a_line_begins_and_ends_with_a_dash() {
        let (a, b) = ([1.0, 2.0, 3.0], [1.0, 2.0, 5.05]);
        let drawn = drawn_of(&[a, b]).expect("a distance");
        assert_eq!(drawn.value, "2.05 Å");
        assert!((drawn.at[2] - 4.025).abs() < 1e-9);
        let dashes = &drawn.dashes;
        assert_eq!(dashes.len(), 5);
        let near = |p: [f64; 3], q: [f64; 3]| distance(p, q) < 1e-9;
        assert!(near(dashes[0][0], a) && near(dashes[4][1], b));
        let lengths = dashes.iter().map(|[p, q]| distance(*p, *q));
        assert!(lengths.into_iter().all(|l| (0.2..0.3).contains(&l)));
        // Nearer than a dash is long: one, the whole of it.
        let near_by = drawn_of(&[a, [1.0, 2.0, 3.1]]).expect("a distance");
        assert_eq!(near_by.dashes, [[a, [1.0, 2.0, 3.1]]]);
    }

    #[test]
    fn an_angle_has_its_arc_and_a_dihedral_its_middle() {
        let (a, b, c) = ([2.0, 0.0, 0.0], [0.0; 3], [0.0, 3.0, 0.0]);
        let drawn = drawn_of(&[a, b, c]).expect("an angle");
        assert_eq!(drawn.value, "90.0°");
        let lines = dashes(a, b).len() + dashes(b, c).len();
        let arc = &drawn.dashes[lines..];
        // From one arm to the other at one distance from the corner, without a break.
        let radius = 0.8;
        assert!(distance(arc[0][0], [radius, 0.0, 0.0]) < 1e-9);
        assert!(distance(arc[arc.len() - 1][1], [0.0, radius, 0.0]) < 1e-9);
        assert!(arc.windows(2).all(|two| two[0][1] == two[1][0]));
        assert!(arc.iter().all(|[p, _]| (length(*p) - radius).abs() < 1e-9));
        assert!((drawn.at[0] - drawn.at[1]).abs() < 1e-9 && drawn.at[0] > 0.0);
        // Straight, it goes round some way.
        let straight = drawn_of(&[a, b, [-2.0, 0.0, 0.0]]).expect("an angle");
        assert!(straight.at.iter().all(|v| v.is_finite()));
        let d = [1.0, 3.0, 1.0];
        let drawn = drawn_of(&[a, b, c, d]).expect("a dihedral");
        assert_eq!(drawn.at, [0.0, 1.5, 0.0]);
        assert!(drawn.value.ends_with('°'));
        assert_eq!(drawn_of(&[a, a, b]), None);
    }
}
