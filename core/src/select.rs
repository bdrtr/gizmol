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
//! | `sugar` | of those, the sugars that papers have a symbol for ([`crate::sugars`]) |
//! | `backbone`, `sidechain` | of proteins, and of coarse-grained ones their `BB` beads and the rest; of DNA and RNA, the sugars and phosphates, and the bases |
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

mod atoms;
mod language;
mod naming;

pub(crate) use atoms::is_backbone;
use atoms::System;
pub use naming::{changed, of_atom, of_chains, of_residues};

use std::cell::OnceCell;
use std::collections::HashSet;
use std::fmt;
use std::ops::{Range, RangeInclusive};

use crate::cells::Cells;
use crate::model::{distance, ChainOf, Structure};
use crate::polymer::Polymer;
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
    Sugar,
    /// The atoms that are metals.
    Metal,
    /// The nucleotides whose bases pair with another's, or those of DNA and RNA whose do not.
    Paired(bool),
    Backbone,
    Sidechain,
    Structure(Secondary),
    /// What a crystal's symmetry put beside the others.
    Neighbours,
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
    /// Residues by where they are in a protein of UniProt's: of these proteins, or of any with none named,
    /// and at these of its amino acids, or at any.
    Protein(Vec<String>, Vec<RangeInclusive<u32>>),
    /// Residues in the domains these name: an accession, a name, or whose they are.
    Domain(Vec<String>),
    /// Residues that UniProt has a feature of one of these kinds for: `active-site`.
    Feature(Vec<String>),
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
        let system = System::new(trajectory, polymer, frame);
        system.atoms(&self.expression)
    }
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
