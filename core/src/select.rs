//! Selections: which atoms, said in words — `chain A and 40-60`, `ligand`, `residues within 5 of
//! HEM`. What a drawing, a label or a measurement is of.
//!
//! A selection is text first: it is what someone types, what a session file keeps and what the
//! command line takes, and a click in the molecule or the sequence writes one too
//! ([`of_residues`]). [`Selection::parse`] reads it, [`Selection::atoms`] says which atoms of a
//! trajectory it is in a frame.
//!
//! # The words
//!
//! | | |
//! |---|---|
//! | `all`, `none` | |
//! | `protein`, `dna`, `rna`, `nucleic`, `polymer` | the chains a cartoon is drawn along |
//! | `water`, `ion` | an ion is a residue of one atom |
//! | `ligand` | everything else: cofactors, drugs, sugars, lipids |
//! | `backbone`, `sidechain` | of proteins; of DNA and RNA, the sugars and phosphates, and the bases |
//! | `helix`, `strand`, `coil` | of proteins, as drawn in the frame |
//! | `chain A`, `chain A, B` | |
//! | `structure 4hhb`, `structure 2` | of several, by its file's name or its place among them; `model` is the same |
//! | `40`, `40-60`, `52A`, `-5--1` | residues by number; `residue 40-60` is the same |
//! | `HEM`, `ALA, GLY` | residues by name; `resname HEM` is the same, for a name that is a word here |
//! | `atom CA`, `atom H*` | atoms by name, `*` standing for any ending |
//! | `element Fe` | |
//! | `#120`, `#1-100` | atoms by their number in the file |
//! | `alt B`, `alt none` | atoms of a residue's conformation `B`; those in one place alone |
//! | `occupancy < 1` | atoms that are there in part of the crystal only |
//! | `b > 50`, `confidence < 70` | by B factor, or what the file has in its place |
//! | `charge < 0` | by the charge the file gives, e |
//! | `within 5 of X` | atoms within 5 Å of one of `X`, and `X` itself |
//! | `residues X`, `chains X` | every residue, every chain, with an atom in `X` |
//! | `not X`, `X and Y`, `X or Y`, `(X)` | `not` binds closest, then `and`, then `or` |
//!
//! Words are read in any case, chains as they are written. Anything in double quotes is a name and
//! not a word. Where PyMOL, VMD and MDAnalysis have another word for one of these it is read too:
//! `resi`, `resid`, `resn`, `name`, `elem`, `byres`, `same residue as`, `sheet`, `solvent`.

mod language;

use std::cell::OnceCell;
use std::collections::HashSet;
use std::fmt;
use std::ops::{Range, RangeInclusive};

use crate::cells::Cells;
use crate::model::{distance, ChainOf, Structure};
use crate::polymer::{is_water, Polymer};
use crate::secondary::{self, Secondary};
use crate::{AtomLabel, Element, Trajectory};

/// Which atoms, as someone said it.
#[derive(Clone, Debug, PartialEq)]
pub struct Selection {
    text: String,
    expression: Expression,
}

/// Why a text is not a selection, or is not one of a file.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SelectError {
    /// What is wrong, for someone to put right.
    pub message: String,
    /// Where in the text, in characters from 0, if it is at one place.
    pub at: Option<usize>,
}

impl fmt::Display for SelectError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.message)
    }
}

impl std::error::Error for SelectError {}

impl fmt::Display for Selection {
    /// The text it was read from.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.text)
    }
}

impl std::str::FromStr for Selection {
    type Err = SelectError;

    fn from_str(text: &str) -> Result<Selection, SelectError> {
        Selection::parse(text)
    }
}

/// What a selection says.
#[derive(Clone, Debug, PartialEq)]
enum Expression {
    All,
    None,
    Kind(Kind),
    Backbone,
    Sidechain,
    Structure(Secondary),
    Chain(Vec<Pattern>),
    /// Structures, by name or place.
    Of(Vec<Pattern>),
    /// Residues by name.
    Residue(Vec<Pattern>),
    /// A word that is none of the language's: a residue's name, which a file has to have.
    Bare(String),
    Number(Vec<RangeInclusive<Number>>),
    Atom(Vec<Pattern>),
    Element(Element),
    /// Atoms by the letter of their conformation; `none`, those that have none.
    Alternate(Vec<Pattern>),
    Occupancy(Comparison, f32),
    /// Atoms by their number in the file, from 1.
    Serial(Vec<RangeInclusive<usize>>),
    BFactor(Comparison, f32),
    Charge(Comparison, f32),
    Within(f64, Box<Expression>),
    Residues(Box<Expression>),
    Chains(Box<Expression>),
    Not(Box<Expression>),
    And(Box<Expression>, Box<Expression>),
    Or(Box<Expression>, Box<Expression>),
}

/// What a residue is of.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    Protein,
    Dna,
    Rna,
    Nucleic,
    Polymer,
    Water,
    Ion,
    Ligand,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Comparison {
    Less,
    LessOrEqual,
    Greater,
    GreaterOrEqual,
    Equal,
}

/// What is said for a conformation's letter of atoms that are in one place alone: `alt none`.
const NO_LETTER: &str = "none";

impl Comparison {
    fn holds(self, a: f32, b: f32) -> bool {
        match self {
            Comparison::Less => a < b,
            Comparison::LessOrEqual => a <= b,
            Comparison::Greater => a > b,
            Comparison::GreaterOrEqual => a >= b,
            Comparison::Equal => a == b,
        }
    }
}

/// A residue's number and its insertion code, in the order residues have along a chain: 52, 52A,
/// 53.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Number(i64, String);

impl Number {
    /// `52A` as 52 and `A`; none for what does not begin with a number.
    fn parse(text: &str) -> Option<Number> {
        let digits = text.strip_prefix('-').unwrap_or(text);
        let end = digits
            .find(|c: char| !c.is_ascii_digit())
            .unwrap_or(digits.len());
        let (number, code) = text.split_at(text.len() - digits.len() + end);
        if code.len() > 1 || !code.chars().all(|c| c.is_ascii_alphabetic()) {
            return None;
        }
        Some(Number(number.parse().ok()?, code.to_ascii_uppercase()))
    }
}

/// A name, or its beginning where a `*` ends it.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Pattern {
    name: String,
    /// Whether any ending may follow.
    open: bool,
    /// Whether `a` is not `A`: chains'.
    exact_case: bool,
}

impl Pattern {
    fn matches(&self, name: &str) -> bool {
        let same = |a: &str, b: &str| match self.exact_case {
            true => a == b,
            false => a.eq_ignore_ascii_case(b),
        };
        // `C1*`, as older files name a sugar's atom, is that name too.
        let literal = name.strip_suffix('*').is_some_and(|n| same(n, &self.name));
        let start = name.get(..self.name.len());
        same(name, &self.name)
            || self.open && (literal || start.is_some_and(|s| same(s, &self.name)))
    }
}

impl Selection {
    /// Reads a selection.
    pub fn parse(text: &str) -> Result<Selection, SelectError> {
        Ok(Selection {
            text: text.trim().to_string(),
            expression: language::parse(text)?,
        })
    }

    /// Every atom.
    pub fn all() -> Selection {
        Selection {
            text: "all".into(),
            expression: Expression::All,
        }
    }

    /// Whether it is every atom, said as [`all`](Self::all) says it.
    pub fn is_all(&self) -> bool {
        self.expression == Expression::All
    }

    /// What of it is of the structure called `name`, of several.
    pub fn in_structure(&self, name: &str) -> Selection {
        let name = language::quoted(name);
        let text = match self.is_all() {
            true => format!("structure {name}"),
            false => format!("structure {name} and ({})", self.text),
        };
        Selection::parse(&text).expect("a selection in a selection")
    }

    /// The text it was read from.
    pub fn text(&self) -> &str {
        &self.text
    }

    /// Whether each atom of `trajectory`, whose proteins, DNA and RNA are `polymer`, is in it in
    /// frame `frame`, or the last where it has not as many: helices and what is within reach can change
    /// from one to the next.
    ///
    /// Words for what the file does not have are an error — residues in an XYZ file, a residue's
    /// name misspelt — and not a selection of nothing, which is what `chain Z` is where there is
    /// none.
    pub fn atoms(
        &self,
        trajectory: &Trajectory,
        polymer: &Polymer,
        frame: usize,
    ) -> Result<Vec<bool>, SelectError> {
        let named = trajectory.labels.len() == trajectory.elements.len();
        let residues: Vec<Range<u32>> = match named {
            true => trajectory.residues().collect(),
            // An atom the file puts in no residue is one of its own.
            false => (0..trajectory.elements.len() as u32)
                .map(|i| i..i + 1)
                .collect(),
        };
        let system = System {
            trajectory,
            polymer,
            frame: frame.min(trajectory.frames.count() - 1),
            named,
            owners: match named {
                true => trajectory.residues_owning(&residues),
                false => (0..residues.len()).collect(),
            },
            residues,
            kinds: OnceCell::new(),
        };
        system.atoms(&self.expression)
    }
}

/// What a selection is asked of.
struct System<'a> {
    trajectory: &'a Trajectory,
    polymer: &'a Polymer,
    frame: usize,
    /// Whether the file names its residues.
    named: bool,
    residues: Vec<Range<u32>>,
    /// Which of them each belongs to, by its place ([`Trajectory::residues_owning`]).
    owners: Vec<usize>,
    /// What each residue is of, once asked.
    kinds: OnceCell<Vec<Kind>>,
}

impl System<'_> {
    fn atoms(&self, expression: &Expression) -> Result<Vec<bool>, SelectError> {
        let t = self.trajectory;
        let count = t.elements.len();
        let both = |a, b, join: fn(bool, bool) -> bool| -> Result<Vec<bool>, SelectError> {
            let mut a = self.atoms(a)?;
            for (a, b) in a.iter_mut().zip(self.atoms(b)?) {
                *a = join(*a, b);
            }
            Ok(a)
        };
        Ok(match expression {
            Expression::All => vec![true; count],
            Expression::None => vec![false; count],
            Expression::Not(x) => self.atoms(x)?.into_iter().map(|a| !a).collect(),
            Expression::And(a, b) => both(a, b, |a, b| a && b)?,
            Expression::Or(a, b) => both(a, b, |a, b| a || b)?,
            Expression::Kind(kind) => {
                self.needs_names()?;
                let kinds = self.kinds();
                self.of_residues(|r, _| kind.includes(kinds[r]))
            }
            Expression::Backbone | Expression::Sidechain => {
                self.needs_names()?;
                let wanted = *expression == Expression::Backbone;
                let atoms = t.labels.iter().zip(&self.polymer.members);
                let kinds = self.of_residues(|r, _| Kind::Nucleic.includes(self.kinds()[r]));
                atoms
                    .zip(kinds)
                    .map(|((label, &member), nucleic)| {
                        member && is_backbone(&label.name, nucleic) == wanted
                    })
                    .collect()
            }
            Expression::Structure(kind) => {
                self.needs_names()?;
                let mut atoms = vec![false; count];
                let structure = secondary::assign(t, self.polymer, self.frame);
                for (backbone, kinds) in self.polymer.backbones.iter().zip(structure) {
                    for (residue, _) in backbone.residues.iter().zip(kinds).filter(|r| r.1 == *kind)
                    {
                        mark(&mut atoms, &residue.atoms);
                    }
                }
                atoms
            }
            Expression::Chain(names) => {
                self.needs_names()?;
                self.of_residues(|_, label| names.iter().any(|n| n.matches(&label.chain)))
            }
            Expression::Of(names) => self.of_structures(names)?,
            Expression::Residue(names) => {
                self.needs_names()?;
                self.of_residues(|_, label| names.iter().any(|n| n.matches(&label.residue)))
            }
            Expression::Bare(name) => {
                self.needs_names()?;
                let atoms = self.of_residues(|_, label| label.residue.eq_ignore_ascii_case(name));
                if !atoms.contains(&true) {
                    return Err(SelectError {
                        message: format!(
                            "`{name}` is not a word of selections, nor a residue of this file"
                        ),
                        at: None,
                    });
                }
                atoms
            }
            Expression::Number(ranges) => {
                self.needs_names()?;
                self.of_residues(|_, label| {
                    let number = Number::parse(&label.number);
                    number.is_some_and(|n| ranges.iter().any(|r| r.contains(&n)))
                })
            }
            Expression::Atom(names) => {
                self.needs_names()?;
                let is_one = |l: &AtomLabel| names.iter().any(|n| n.matches(&l.name));
                t.labels.iter().map(is_one).collect()
            }
            Expression::Element(element) => t.elements.iter().map(|e| e == element).collect(),
            Expression::Alternate(letters) => {
                self.needs_names()?;
                let is_one = |label: &AtomLabel| {
                    let mut own = [0; 4];
                    let own = label.alternate.map(|letter| &*letter.encode_utf8(&mut own));
                    letters.iter().any(|l| l.matches(own.unwrap_or(NO_LETTER)))
                };
                t.labels.iter().map(is_one).collect()
            }
            Expression::Occupancy(comparison, value) => {
                self.needs_names()?;
                // (a file leaves them out where every atom is there in all of the crystal)
                let all = vec![1.0; count];
                let own = match t.occupancies.is_empty() {
                    true => &all,
                    false => &t.occupancies,
                };
                self.compared(own, "occupancies", *comparison, *value)?
            }
            Expression::Serial(ranges) => (0..count)
                .map(|i| ranges.iter().any(|r| r.contains(&t.number_of(i))))
                .collect(),
            Expression::BFactor(comparison, value) => {
                self.compared(&t.b_factors, "B factors", *comparison, *value)?
            }
            Expression::Charge(comparison, value) => {
                self.compared(&t.charges, "charges", *comparison, *value)?
            }
            Expression::Within(reach, x) => self.within(*reach, self.atoms(x)?),
            Expression::Residues(x) => {
                let atoms = self.atoms(x)?;
                let mut taken = vec![false; self.residues.len()];
                for (residue, &owner) in self.residues.iter().zip(&self.owners) {
                    taken[owner] |= any(&atoms, residue);
                }
                let mut whole = vec![false; count];
                let each = self.residues.iter().zip(&self.owners);
                each.filter(|(_, &owner)| taken[owner])
                    .for_each(|(residue, _)| mark(&mut whole, residue));
                whole
            }
            Expression::Chains(x) => {
                self.needs_names()?;
                let atoms = self.atoms(x)?;
                let chain = |r: &Range<u32>| t.chain_of(r.start as usize);
                let taken = self.residues.iter().filter(|r| any(&atoms, r)).map(chain);
                let taken: HashSet<ChainOf> = taken.collect();
                self.of_residues(|r, _| taken.contains(&chain(&self.residues[r])))
            }
        })
    }

    /// The atoms of the structures `names` says: by their names, or, where none has it, by their
    /// places from 1.
    fn of_structures(&self, names: &[Pattern]) -> Result<Vec<bool>, SelectError> {
        let structures = &self.trajectory.structures;
        let mut atoms = vec![false; self.trajectory.elements.len()];
        for pattern in names {
            let mut found: Vec<&Structure> = structures
                .iter()
                .filter(|s| pattern.matches(&s.name))
                .collect();
            if found.is_empty() {
                let place = pattern.name.parse::<usize>().ok().filter(|_| !pattern.open);
                let there = place.and_then(|k| structures.get(k.checked_sub(1)?));
                found.extend(there);
            }
            if found.is_empty() {
                let there = structures.iter().map(|s| s.name.as_str());
                let there = there.collect::<Vec<_>>().join(", ");
                return Err(SelectError {
                    message: format!("no structure `{}` here: {there}", pattern.name),
                    at: None,
                });
            }
            found.iter().for_each(|s| mark(&mut atoms, &s.atoms));
        }
        Ok(atoms)
    }

    fn needs_names(&self) -> Result<(), SelectError> {
        match self.named {
            true => Ok(()),
            false => Err(SelectError {
                message: "this file does not say what residues and chains its atoms are in: \
                          `element`, `#` and `within` are what it can be asked"
                    .into(),
                at: None,
            }),
        }
    }

    /// The atoms of the residues `wanted` says, by their place and the label of their first atom.
    fn of_residues(&self, wanted: impl Fn(usize, &AtomLabel) -> bool) -> Vec<bool> {
        let mut atoms = vec![false; self.trajectory.elements.len()];
        for (r, range) in self.residues.iter().enumerate() {
            if wanted(r, &self.trajectory.labels[range.start as usize]) {
                mark(&mut atoms, range);
            }
        }
        atoms
    }

    /// What each residue is of.
    fn kinds(&self) -> &[Kind] {
        self.kinds.get_or_init(|| {
            let mut of_atom = vec![None; self.trajectory.elements.len()];
            for residue in self.polymer.backbones.iter().flat_map(|b| &b.residues) {
                of_atom[residue.atoms.start as usize] = Some(Kind::Protein);
            }
            for nucleotide in self.polymer.nucleic.iter().flat_map(|b| &b.nucleotides) {
                of_atom[nucleotide.atoms.start as usize] = Some(match nucleotide.acid {
                    crate::polymer::NucleicAcid::Dna => Kind::Dna,
                    crate::polymer::NucleicAcid::Rna => Kind::Rna,
                });
            }
            let labels = &self.trajectory.labels;
            let kind = |r: &Range<u32>| {
                of_atom[r.start as usize].unwrap_or(match &labels[r.start as usize].residue {
                    name if is_water(name) => Kind::Water,
                    name if !name.is_empty() && self.trajectory.is_one_atom(r) => Kind::Ion,
                    _ => Kind::Ligand,
                })
            };
            let kinds: Vec<Kind> = self.residues.iter().map(kind).collect();
            self.owners.iter().map(|&owner| kinds[owner]).collect()
        })
    }

    /// The atoms whose one of `values`, which are `what` of them, holds against `value`.
    fn compared(
        &self,
        values: &[f32],
        what: &str,
        comparison: Comparison,
        value: f32,
    ) -> Result<Vec<bool>, SelectError> {
        if values.len() != self.trajectory.elements.len() {
            return Err(SelectError {
                message: format!("this file has no {what}"),
                at: None,
            });
        }
        let holds = |own: &f32| comparison.holds(*own, value);
        Ok(values.iter().map(holds).collect())
    }

    /// The atoms within `reach` Å of one of `atoms`, those included.
    fn within(&self, reach: f64, atoms: Vec<bool>) -> Vec<bool> {
        let now = self.trajectory.frames.at(self.frame);
        let positions = now.exact();
        let sources: Vec<[f64; 3]> = positions
            .iter()
            .zip(&atoms)
            .filter_map(|(p, &chosen)| chosen.then_some(*p))
            .collect();
        let cells = Cells::new(sources.iter().copied(), reach);
        let near = |p: &[f64; 3]| {
            let mut near = cells.near(*p);
            near.any(|s| distance(sources[s as usize], *p) <= reach)
        };
        let is_in = |(p, chosen): (&[f64; 3], bool)| chosen || near(p);
        positions.iter().zip(atoms).map(is_in).collect()
    }
}

impl Kind {
    /// Whether what is of kind `other` is of this one.
    fn includes(self, other: Kind) -> bool {
        match self {
            Kind::Nucleic => matches!(other, Kind::Dna | Kind::Rna),
            Kind::Polymer => matches!(other, Kind::Protein | Kind::Dna | Kind::Rna),
            kind => kind == other,
        }
    }
}

/// Whether an atom of a protein, or of DNA or RNA where `nucleic`, is of its backbone, by its name.
pub(crate) fn is_backbone(name: &str, nucleic: bool) -> bool {
    if nucleic {
        // The sugar's atoms end in a prime, or a star in older files; the rest is the phosphate's.
        let phosphate = [
            "P", "OP1", "OP2", "OP3", "O1P", "O2P", "O3P", "HOP2", "HOP3",
        ];
        return phosphate.contains(&name) || name.contains(['\'', '*']);
    }
    let hydrogens = ["H", "HN", "HA", "HA2", "HA3", "H1", "H2", "H3", "HXT"];
    ["N", "CA", "C", "O", "OXT"].contains(&name) || hydrogens.contains(&name)
}

fn mark(atoms: &mut [bool], range: &Range<u32>) {
    atoms[range.start as usize..range.end as usize].fill(true);
}

fn any(atoms: &[bool], range: &Range<u32>) -> bool {
    atoms[range.start as usize..range.end as usize].contains(&true)
}

/// The selection of the chains `atoms` are in: `chain A, B`. None for no atoms, or in a file that
/// names no chains.
pub fn of_chains(trajectory: &Trajectory, atoms: &[u32]) -> Option<String> {
    if trajectory.labels.len() != trajectory.elements.len() {
        return None;
    }
    let mut chains: Vec<ChainOf> = atoms
        .iter()
        .map(|&a| trajectory.chain_of(a as usize))
        .collect();
    chains.sort_unstable();
    chains.dedup();
    let of_structure = |own: &[ChainOf]| {
        let names: Vec<String> = own.iter().map(|c| language::quoted(c.1)).collect();
        in_structure(
            trajectory,
            own[0].0,
            &[format!("chain {}", names.join(", "))],
        )
    };
    let said: Vec<String> = chains
        .chunk_by(|a, b| a.0 == b.0)
        .map(of_structure)
        .collect();
    (!said.is_empty()).then(|| said.join(" or "))
}

/// `said`, one or the other, of the structure in place `k`, which is named where there are several.
fn in_structure(trajectory: &Trajectory, k: usize, said: &[String]) -> String {
    let text = said.join(" or ");
    if trajectory.structures.len() < 2 {
        return text;
    }
    let name = language::quoted(&trajectory.structures[k].name);
    match said.len() {
        1 => format!("structure {name} and {text}"),
        _ => format!("structure {name} and ({text})"),
    }
}

/// What is selected once the residues of `atoms` are added to `selected` — a selection, and whether
/// each atom is in it — or, without `add`, taken from it. None if that is nothing.
pub fn changed(
    trajectory: &Trajectory,
    selected: Option<(&Selection, &[bool])>,
    atoms: &[u32],
    add: bool,
) -> Option<Selection> {
    let count = trajectory.elements.len();
    // The atoms that come and go together: a residue's, or each alone where a file names none.
    let groups: Vec<Range<usize>> = match trajectory.labels.len() == count {
        true => (trajectory.sites().into_iter())
            .map(|r| r.start as usize..r.end as usize)
            .collect(),
        false => (0..count).map(|i| i..i + 1).collect(),
    };
    let mut marked = selected.map_or_else(|| vec![false; count], |(_, atoms)| atoms.to_vec());
    let whole = groups.iter().all(|g| {
        let first = marked[g.start];
        marked[g.clone()].iter().all(|&m| m == first)
    });
    let text = if whole {
        for &atom in atoms {
            let at = groups.partition_point(|g| g.end <= atom as usize);
            marked[groups[at].clone()].fill(add);
        }
        let firsts = groups.iter().filter(|g| marked[g.start]);
        let firsts: Vec<u32> = firsts.map(|g| g.start as u32).collect();
        of_residues(trajectory, &firsts)?
    } else {
        // Some of a residue's atoms, as `atom CA` has: said as it was, with the rest after it.
        let (said, _) = selected?;
        let Some(those) = of_residues(trajectory, atoms) else {
            return Some(said.clone());
        };
        let join = if add { "or" } else { "and not" };
        format!("({}) {join} ({those})", said.text())
    };
    let parsed = Selection::parse(&text);
    Some(parsed.expect("what is written of residues is read again"))
}

/// The selection of the residues `atoms` are in, as someone would write it: `chain A and 40-42, 45
/// or chain B and 7`. What clicks in the molecule or the sequence say. In a file that names no
/// residues, the atoms: `#1, 7`. Of several structures, with which: `structure 4hhb and chain A and
/// 40`. None for no atoms.
pub fn of_residues(trajectory: &Trajectory, atoms: &[u32]) -> Option<String> {
    let mut atoms = atoms.to_vec();
    atoms.sort_unstable();
    atoms.dedup();
    let of = |atom: &u32| trajectory.structure_of(*atom as usize);
    let of_structure = |own: &[u32]| {
        let said = residues_of_one(trajectory, own);
        in_structure(trajectory, of(&own[0]), &said)
    };
    let said: Vec<String> = atoms
        .chunk_by(|a, b| of(a) == of(b))
        .map(of_structure)
        .collect();
    (!said.is_empty()).then(|| said.join(" or "))
}

/// The selection of atom `atom` alone: by its residue and its name, `chain A and 87 and atom NE2`, so
/// that it is found again in another version of the file; by its number where that is not enough.
pub fn of_atom(trajectory: &Trajectory, polymer: &Polymer, atom: u32) -> Selection {
    let i = atom as usize;
    let [residue] = &residues_of_one(trajectory, &[atom])[..] else {
        unreachable!("one atom is in one residue");
    };
    let number = format!("#{}", trajectory.number_of(i));
    let chain = trajectory.labels.get(i).filter(|l| !l.chain.is_empty());
    let chain = chain.map(|l| format!("chain {} and ", language::quoted(&l.chain)));
    let name = trajectory.labels.get(i).filter(|l| !l.name.is_empty());
    let name = name.map(|l| {
        // (its conformation's letter too, so that it is this one with every one of them read)
        let letter = l.alternate.map(|letter| format!(" and alt {letter}"));
        let letter = letter.unwrap_or_default();
        format!("{residue} and atom {}{letter}", language::quoted(&l.name))
    });
    let ways = name.into_iter().chain([
        number.clone(),
        format!("{}{number}", chain.unwrap_or_default()),
    ]);
    let structure = trajectory.structure_of(i);
    let ways = ways.map(|said| in_structure(trajectory, structure, &[said]));
    let ways: Vec<Selection> = ways
        .filter_map(|said| Selection::parse(&said).ok())
        .collect();
    let is_it_alone = |of: &&Selection| {
        let found = of.atoms(trajectory, polymer, 0);
        found.is_ok_and(|atoms| atoms[i] && atoms.iter().filter(|&&a| a).count() == 1)
    };
    let last = ways.last().expect("a number is a selection");
    ways.iter().find(is_it_alone).unwrap_or(last).clone()
}

/// The residues `atoms` are in, in their order and of one structure: a text for each chain.
fn residues_of_one(trajectory: &Trajectory, atoms: &[u32]) -> Vec<String> {
    let label = trajectory.labels.get(atoms[0] as usize);
    if label.is_none_or(AtomLabel::is_blank) {
        let mut numbers: Vec<usize> = atoms
            .iter()
            .map(|&a| trajectory.number_of(a as usize))
            .collect();
        numbers.sort_unstable();
        numbers.dedup();
        return vec![format!("#{}", runs(&numbers))];
    }
    let wanted = |r: &Range<u32>| {
        let at = atoms.partition_point(|&a| a < r.start);
        atoms.get(at).is_some_and(|a| r.contains(a))
    };
    // Each chain in the order it is met, with its residues in theirs: a run of residues one after
    // another in the file is written as its ends if the numbers between say no other.
    // (two residues in one place, of two conformations, are one to its number)
    let mut chains: Vec<(&str, Vec<(usize, &str)>)> = Vec::new();
    for (place, range) in trajectory.sites().into_iter().enumerate() {
        if wanted(&range) {
            let label = &trajectory.labels[range.start as usize];
            let of_chain = match chains.iter_mut().find(|(c, _)| label.chain == *c) {
                Some((_, residues)) => residues,
                None => {
                    chains.push((&label.chain, Vec::new()));
                    &mut chains.last_mut().expect("just pushed").1
                }
            };
            of_chain.push((place, &label.number));
        }
    }
    let said = chains.into_iter().map(|(chain, residues)| {
        let mut spans: Vec<(usize, &str, usize, &str)> = Vec::new();
        for (place, number) in residues {
            let rises = |from: &str| {
                let ends = (Number::parse(from), Number::parse(number));
                matches!(ends, (Some(a), Some(b)) if a < b && b.0 - a.0 <= 1)
            };
            match spans.last_mut() {
                Some((_, _, end, last)) if *end + 1 == place && rises(last) => {
                    (*end, *last) = (place, number);
                }
                _ => spans.push((place, number, place, number)),
            }
        }
        let spans: Vec<String> = spans
            .into_iter()
            .map(|(_, first, _, last)| match first == last {
                true => first.to_string(),
                false => format!("{first}-{last}"),
            })
            .collect();
        format!("chain {} and {}", language::quoted(chain), spans.join(", "))
    });
    said.collect()
}

/// `1, 3-5` for 1, 3, 4, 5.
fn runs(numbers: &[usize]) -> String {
    let mut spans: Vec<(usize, usize)> = Vec::new();
    for &n in numbers {
        match spans.last_mut() {
            Some((_, end)) if *end + 1 == n => *end = n,
            _ => spans.push((n, n)),
        }
    }
    let said = spans.into_iter().map(|(a, b)| match a == b {
        true => a.to_string(),
        false => format!("{a}-{b}"),
    });
    said.collect::<Vec<_>>().join(", ")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats::{pdb, xyz};

    /// Crambin: 46 residues of one chain, helices and strands stated.
    fn crambin() -> (Trajectory, Polymer) {
        let t = pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("crambin reads");
        let polymer = Polymer::of(&t);
        (t, polymer)
    }

    #[test]
    fn hydrogens_listed_after_everything_else_are_of_their_residues() {
        // As Open Babel adds them: crambin, with one more on each of its first two amino acids, and
        // a ligand of two atoms with its own before those.
        let text = include_str!("../tests/data/1crn.pdb");
        let own: String = text
            .split_inclusive('\n')
            .filter(|line| line.starts_with("ATOM"))
            .collect();
        let more = [
            "HETATM  328  C1  LIG A 101      40.000  40.000  40.000  1.00  0.00           C",
            "HETATM  329  O1  LIG A 101      41.400  40.000  40.000  1.00  0.00           O",
            "ATOM    330  H   THR A   1      17.500  13.900   3.000  1.00  0.00           H",
            "ATOM    331  H   THR A   2      15.800  12.700   6.100  1.00  0.00           H",
            "HETATM  332  H   LIG A 101      39.000  40.000  40.000  1.00  0.00           H",
        ];
        let t = pdb::parse(&(own + &more.join("\n"))).expect("it reads");
        let polymer = Polymer::of(&t);
        let system = (t, polymer);
        assert_eq!(atoms(&system, "ligand"), [328, 329, 332]);
        assert_eq!(atoms(&system, "protein").len(), 327 + 2);
        assert_eq!(atoms(&system, "ion"), [0; 0]);
        let first = atoms(&system, "residues #330");
        assert_eq!((first.len(), first.last()), (7 + 1, Some(&330)));
        assert_eq!(atoms(&system, "residues #328"), [328, 329, 332]);
    }

    /// The numbers, from 1, of the atoms `text` selects.
    fn atoms(system: &(Trajectory, Polymer), text: &str) -> Vec<usize> {
        let selection = Selection::parse(text).unwrap_or_else(|e| panic!("{text}: {e}"));
        let chosen = selection.atoms(&system.0, &system.1, 0);
        let chosen = chosen.unwrap_or_else(|e| panic!("{text}: {e}"));
        let numbers = chosen.iter().enumerate();
        numbers.filter(|(_, &c)| c).map(|(i, _)| i + 1).collect()
    }

    fn count(system: &(Trajectory, Polymer), text: &str) -> usize {
        atoms(system, text).len()
    }

    /// Two alanines of chain A, a heme's iron and carbon, a zinc, two waters, and a glycine of
    /// chain b, 10 Å from one to the next but for the first two.
    fn mixed() -> (Trajectory, Polymer) {
        let atom = |serial, name: &str, residue: &str, chain, number: &str, x: f64, element| {
            format!(
                "ATOM  {serial:>5} {name:<4} {residue:<3} {chain}{number:<5}   {x:>8.3}{:>8.3}{:>8.3}{:>6.2}{serial:>6.2}          {element:>2}",
                0.0, 0.0, 1.0
            )
        };
        let text = [
            atom(1, " N  ", "ALA", 'A', " 1", 0.0, "N"),
            atom(2, " CA ", "ALA", 'A', " 1", 1.5, "C"),
            atom(3, " C  ", "ALA", 'A', " 1", 3.0, "C"),
            atom(4, " N  ", "ALA", 'A', " 1A", 4.3, "N"),
            atom(5, " CA ", "ALA", 'A', " 1A", 5.8, "C"),
            atom(6, " C  ", "ALA", 'A', " 1A", 7.3, "C"),
            atom(7, " CB ", "ALA", 'A', " 1A", 6.5, "C"),
            atom(8, "FE  ", "HEM", 'A', " 90", 17.0, "FE"),
            atom(9, " C1 ", "HEM", 'A', " 90", 19.0, "C"),
            atom(10, "ZN  ", " ZN", 'A', " 91", 29.0, "ZN"),
            atom(11, " O  ", "HOH", 'A', " 92", 39.0, "O"),
            atom(12, " O  ", "HOH", 'b', " -3", 49.0, "O"),
            atom(13, " CA ", "ALL", 'b', " 5", 59.0, "C"),
            atom(14, " C1 ", "ALL", 'b', " 5", 60.5, "C"),
        ]
        .join("\n");
        let t = pdb::parse(&text).expect("it reads");
        let polymer = Polymer::of(&t);
        (t, polymer)
    }

    #[test]
    fn what_residues_are_of() {
        let m = mixed();
        assert_eq!(atoms(&m, "protein"), [1, 2, 3, 4, 5, 6, 7]);
        assert_eq!(atoms(&m, "polymer"), atoms(&m, "protein"));
        assert_eq!(atoms(&m, "ligand"), [8, 9, 13, 14]);
        assert_eq!(atoms(&m, "ion"), [10]);
        assert_eq!(atoms(&m, "water"), [11, 12]);
        assert_eq!(atoms(&m, "sidechain"), [7]);
        assert_eq!(atoms(&m, "BACKBONE"), [1, 2, 3, 4, 5, 6]);
        assert!(atoms(&m, "none").is_empty());
        assert_eq!(count(&m, "all"), 14);
        let dna = pdb::parse(include_str!("../tests/data/1bna.pdb")).expect("a dodecamer");
        let dna = (dna.clone(), Polymer::of(&dna));
        assert_eq!(count(&dna, "dna"), 486);
        assert_eq!((count(&dna, "rna"), count(&dna, "protein")), (0, 0));
        assert_eq!(count(&dna, "nucleic and not water"), 486);
        // Each base's atoms are its side chain: 2 × (4 C, 4 G, 2 A, 2 T) of 8, 11, 10 and 9.
        let bases = 2 * (4 * 8 + 4 * 11 + 2 * 10 + 2 * 9);
        assert_eq!(count(&dna, "sidechain"), bases);
    }

    #[test]
    fn residues_by_number_name_and_chain() {
        let m = mixed();
        assert_eq!(atoms(&m, "1"), [1, 2, 3]);
        assert_eq!(atoms(&m, "1A"), [4, 5, 6, 7]);
        assert_eq!(atoms(&m, "1-90"), [1, 2, 3, 4, 5, 6, 7, 8, 9, 13, 14]);
        assert_eq!(atoms(&m, "-3"), [12]);
        assert_eq!(atoms(&m, "-5--1, 91"), [10, 12]);
        assert_eq!(atoms(&m, "residue 91, HEM"), [8, 9, 10]);
        assert_eq!(atoms(&m, "chain b"), [12, 13, 14]);
        assert!(atoms(&m, "chain B").is_empty(), "chains' case counts");
        assert_eq!(count(&m, "chain A, b"), 14);
        assert_eq!(count(&m, "chains A, b"), 14);
        assert_eq!(atoms(&m, "hem"), [8, 9]);
        assert_eq!(atoms(&m, "H*"), [8, 9, 11, 12]);
        // Allose is named as the word for everything.
        assert_eq!(atoms(&m, "\"ALL\""), [13, 14]);
        assert_eq!(atoms(&m, "resname ALL"), [13, 14]);
    }

    #[test]
    fn atoms_by_name_element_number_and_b_factor() {
        let m = mixed();
        assert_eq!(atoms(&m, "atom CA"), [2, 5, 13]);
        assert_eq!(atoms(&m, "name n, cb"), [1, 4, 7]);
        assert_eq!(atoms(&m, "element Fe, ZN"), [8, 10]);
        assert_eq!(atoms(&m, "#2-4, 14"), [2, 3, 4, 14]);
        assert_eq!(atoms(&m, "serial 1"), [1]);
        assert_eq!(atoms(&m, "b > 12"), [13, 14]);
        assert_eq!(atoms(&m, "b<=2"), [1, 2]);
        // A sugar's atom in an older file, and any ending.
        let pattern = |name: &str| Pattern {
            name: name.into(),
            open: true,
            exact_case: false,
        };
        assert!(pattern("C1").matches("C1*") && pattern("C1").matches("C12"));
        assert!(!pattern("C1").matches("C2*"));
    }

    #[test]
    fn helices_and_strands_are_the_ones_drawn() {
        let c = crambin();
        let residues = |text: &str| count(&c, &format!("({text}) and atom CA"));
        let (helix, strand, coil) = (residues("helix"), residues("strand"), residues("coil"));
        let drawn = secondary::assign(&c.0, &c.1, 0);
        let are = |kind| drawn[0].iter().filter(|&&s| s == kind).count();
        assert_eq!(
            (helix, strand),
            (are(Secondary::Helix), are(Secondary::Sheet))
        );
        assert_eq!(helix + strand + coil, 46);
        assert!(helix > 15 && strand > 5, "{helix} and {strand}");
    }

    #[test]
    fn what_is_near_and_what_is_whole() {
        let m = mixed();
        // The iron is 9.7 Å from the last of the protein.
        assert_eq!(atoms(&m, "within 9.6 of protein"), atoms(&m, "protein"));
        assert_eq!(atoms(&m, "within 9.8 of protein and not protein"), [8]);
        assert_eq!(
            atoms(&m, "residues within 9.8 Å of protein and HEM"),
            [8, 9]
        );
        assert_eq!(atoms(&m, "byres element Fe"), [8, 9]);
        assert_eq!(atoms(&m, "same residue as #9"), [8, 9]);
        assert_eq!(count(&m, "chains element Fe"), 11);
        assert_eq!(count(&m, "same chain as HEM"), 11);
        // Found in a frame there is no more, as of a run that is closed, it is what is near in the last.
        let of = Selection::parse("within 9.8 of protein").expect("it reads");
        assert_eq!(of.atoms(&m.0, &m.1, 9), of.atoms(&m.0, &m.1, 0));
        // Against every pair measured, in a real protein.
        let c = crambin();
        let now = c.0.frames.at(0);
        let positions = &now.positions;
        let near: Vec<usize> = (0..positions.len())
            .filter(|&i| {
                (0..positions.len()).any(|j| {
                    c.0.labels[j].number == "15" && distance(positions[i], positions[j]) <= 4.5
                })
            })
            .map(|i| i + 1)
            .collect();
        assert!(near.len() > 20);
        assert_eq!(atoms(&c, "within 4.5 of 15"), near);
    }

    #[test]
    fn not_binds_closest_then_and_then_or() {
        let m = mixed();
        let same = |a: &str, b: &str| assert_eq!(atoms(&m, a), atoms(&m, b), "{a} is {b}");
        same("ion or HEM and element Fe", "ion or (HEM and element Fe)");
        same("not HEM and chain A", "(not HEM) and chain A");
        same(
            "within 2 of HEM and element C",
            "(within 2 of HEM) and element C",
        );
        same("not not HEM", "HEM");
        same("!(HEM|ion) & chain A", "chain A and not (HEM or ion)");
    }

    #[test]
    fn what_is_not_a_selection_is_said_where_it_is_wrong() {
        for (text, at, says) in [
            ("", 0, "missing"),
            ("protein and", 11, "missing"),
            ("and protein", 0, "before `and`"),
            ("(protein", 0, "not closed"),
            ("protein)", 7, "closes nothing"),
            (
                "chain A 40-60",
                8,
                "`and` or `or` is missing before `40-60`",
            ),
            ("(protein within 5 of HEM)", 9, "missing before `within`"),
            ("chain", 5, "chain's name"),
            ("chain A,", 8, "chain's name"),
            ("protien", 0, "not a word"),
            ("60-40", 0, "ends before"),
            ("within of HEM", 7, "within 5 of ligand"),
            ("within 5 HEM", 9, "within 5 of ligand"),
            ("within -5 of HEM", 7, "distance"),
            ("element Xx", 8, "no element"),
            ("#0", 0, "atom's number"),
            ("#9-3", 0, "ends before"),
            ("b 50", 2, "compared"),
            ("b > high", 4, "compared"),
            ("same atom as HEM", 0, "same residue as"),
            ("\"HEM", 0, "not closed"),
            ("protein or Å <", 13, "missing before `<`"),
        ] {
            let error = Selection::parse(text).expect_err(text);
            assert_eq!(error.at, Some(at), "{text}: {error}");
            assert!(error.message.contains(says), "{text}: {error}");
        }
        let deep = "(".repeat(100_000);
        assert!(Selection::parse(&deep).is_err());
        assert!(Selection::parse(&"not ".repeat(100_000)).is_err());
    }

    #[test]
    fn what_a_file_does_not_have_is_said() {
        let m = mixed();
        let ask = |system: &(Trajectory, Polymer), text: &str| {
            let selection = Selection::parse(text).expect(text);
            selection.atoms(&system.0, &system.1, 0)
        };
        let error = ask(&m, "HEN").expect_err("no such residue");
        assert!(error.message.contains("`HEN`"), "{error}");
        assert!(ask(&m, "chain Z")
            .expect("chains may not be there")
            .iter()
            .all(|a| !a));
        let water = xyz::parse("3\n\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n").expect("water");
        let water = (water.clone(), Polymer::of(&water));
        for text in ["protein", "chain A", "3", "atom CA", "helix", "chains #1"] {
            let error = ask(&water, text).expect_err(text);
            assert!(
                error.message.contains("does not say what residues"),
                "{error}"
            );
        }
        assert!(ask(&water, "b > 1").is_err());
        assert_eq!(atoms(&water, "hydrogens"), [2, 3]);
        assert_eq!(atoms(&water, "residues within 0.5 of #1"), [1]);
    }

    #[test]
    fn residues_are_added_to_a_selection_and_taken_from_it() {
        let m = mixed();
        let (t, polymer) = (&m.0, &m.1);
        let change = |selected: Option<&str>, atoms: &[u32], add: bool| {
            let selected = selected.map(|text| Selection::parse(text).expect(text));
            let marked = selected
                .as_ref()
                .map(|s| s.atoms(t, polymer, 0).expect("there"));
            let selected = selected.as_ref().zip(marked.as_deref());
            changed(t, selected, atoms, add).map(|s| s.text().to_string())
        };
        let text = |text: &str| Some(text.to_string());
        assert_eq!(change(None, &[4], true), text("chain A and 1A"));
        assert_eq!(change(Some("1A"), &[0], true), text("chain A and 1-1A"));
        assert_eq!(change(Some("protein"), &[1], false), text("chain A and 1A"));
        assert_eq!(change(Some("1"), &[2], false), None);
        assert_eq!(change(None, &[2], false), None);
        // Not whole residues: what was said stays said.
        let more = change(Some("atom CA"), &[7], true);
        assert_eq!(more, text("(atom CA) or (chain A and 90)"));
        assert_eq!(atoms(&m, &more.expect("said")), [2, 5, 8, 9, 13]);
        let less = change(Some("atom CA"), &[0], false).expect("said");
        assert_eq!(atoms(&m, &less), [5, 13]);
        assert_eq!(change(Some("atom CA"), &[], true), text("atom CA"));
    }

    #[test]
    fn picked_residues_are_written_as_a_selection_that_selects_them() {
        let c = crambin();
        let picked: Vec<u32> = atoms(&c, "atom CA and (3-7, 20, 22)")
            .iter()
            .map(|&n| n as u32 - 1)
            .collect();
        let text = of_residues(&c.0, &picked).expect("residues");
        assert_eq!(text, "chain A and 3-7, 20, 22");
        assert_eq!(atoms(&c, &text), atoms(&c, "3-7, 20, 22"));
        let m = mixed();
        let text = of_residues(&m.0, &[13, 11, 0, 4, 7]).expect("residues");
        assert_eq!(text, "chain A and 1-1A, 90 or chain b and -3, 5");
        assert_eq!(count(&m, &text), 12);
        assert_eq!(of_residues(&m.0, &[]), None);
        let plain = xyz::parse("3\n\nO 0 0 0\nH 0 0 1\nH 0 1 0\n").expect("it reads");
        assert_eq!(of_residues(&plain, &[2, 0, 1]).as_deref(), Some("#1-3"));
        // A chain whose name is not a plain word.
        let mut odd = m.0.clone();
        odd.labels.iter_mut().for_each(|l| l.chain = "a b".into());
        let text = of_residues(&odd, &[0]).expect("residues");
        assert_eq!(text, "chain \"a b\" and 1");
        assert_eq!(count(&(odd, m.1), &text), 3);
    }
}
