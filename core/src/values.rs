//! Numbers of someone's own for the residues, out of a table: how conserved each is, how much it moves,
//! what a mutation there does. [`Colouring::Values`](crate::colour::Colouring::Values) colours by them.
//!
//! A table is text, a residue a line, its columns apart by commas, semicolons, tabs or blanks. Where its
//! first line names them, the residue's number is the column called `number`, `residue number`, `resi`,
//! `position` or the like, its chain the one called `chain`, and the structure it is of, where there are
//! several, `structure`: so gizmol's own tables are read again. Without names the first column of whole
//! numbers is the residue's, and what is before it the chain. The value is the last column of numbers, or
//! the one asked for. A line with no chain is of that residue in every chain; of several lines for one
//! residue, as a scan of its mutations has, it is the mean.

use std::collections::HashMap;
use std::path::PathBuf;

use crate::colour::{on_scale, written};
use crate::contour::three_digits;
use crate::files;
use crate::name::Name;
use crate::polymer::Polymer;
use crate::Trajectory;

/// The colour of an amino acid or nucleotide that the table has no value for, sRGB 0–1: a yellow, since to
/// eyes that do not tell red from green every grey is one of the scale's reds (the module `sight` holds it
/// to that).
pub(crate) const UNKNOWN: [f32; 3] = written(0xD8D04A);

/// Where values are taken from, and how they are coloured.
#[derive(Clone, Debug, PartialEq)]
pub struct Given {
    /// The table's file.
    pub file: PathBuf,
    /// Which of its columns they are, if not the last of numbers.
    pub column: Option<String>,
    /// The values that the first colour and the last are for, if not the lowest and the highest.
    pub ends: Option<[f32; 2]>,
}

impl Given {
    /// Reads its table, or says why that is none.
    pub fn read(&self) -> Result<Table, String> {
        let text = files::read_to_string(&self.file).map_err(|e| e.to_string());
        let table = text.and_then(|text| Table::read(&text, self.column.as_deref()));
        table.map_err(|why| format!("{}: {why}", self.file.display()))
    }

    /// What the file is called, without what it ends in: what the values are of, where it has no name for
    /// them.
    pub fn name(&self) -> String {
        let name = self.file.file_stem().unwrap_or_default();
        name.to_string_lossy().into_owned()
    }
}

/// A table of values, as it was read.
#[derive(Clone, Debug, PartialEq)]
pub struct Table {
    /// What the values are of: their column's name, or none where the table names none.
    pub of: Option<String>,
    /// The sum of the values of each residue, and how many they are.
    residues: HashMap<Key, (f64, usize)>,
}

/// Which residue a line is of, as it says: what it does not say is empty.
#[derive(Clone, Debug, Default, PartialEq, Eq, Hash)]
struct Key {
    structure: String,
    chain: String,
    number: String,
}

/// The values a system's atoms have, each its residue's.
#[derive(Clone, Debug, PartialEq)]
pub struct Values {
    /// What they are of.
    pub of: String,
    /// The value that the first colour is for, and that of the last: the highest is first where the
    /// colours were asked for the other way round.
    pub ends: [f32; 2],
    /// Each atom's; not a number where its residue has none.
    pub atoms: Vec<f32>,
}

impl Values {
    /// Where atom `i`'s value is between the ends, from 0 to 1; none where it has none.
    fn along(&self, i: usize) -> Option<f32> {
        let value = self.atoms.get(i).copied().filter(|v| !v.is_nan())?;
        let [low, high] = self.ends;
        Some(match high == low {
            // All alike: the middle.
            true => 0.5,
            false => ((value - low) / (high - low)).clamp(0.0, 1.0),
        })
    }

    /// What the ends are, for a key: with a sign where some values are beyond one.
    pub(crate) fn ends_said(&self) -> [String; 2] {
        let [first, last] = self.ends;
        let some = || self.atoms.iter().copied().filter(|v| !v.is_nan());
        let is_under = |end: f32| some().any(|v| v < end);
        let is_over = |end: f32| some().any(|v| v > end);
        let said = |end: f32, is_low: bool| {
            let number = three_digits(end.into()).replace('-', "−");
            match is_low {
                true if is_under(end) => format!("≤ {number}"),
                false if is_over(end) => format!("≥ {number}"),
                _ => number,
            }
        };
        [said(first, first <= last), said(last, first > last)]
    }

    /// What its colours say: `RMSF (Å): blue 0.3, through grey, red ≥ 4`.
    pub(crate) fn said(&self) -> String {
        let [first, last] = self.ends_said();
        let of = &self.of;
        format!("{of}: blue {first}, through grey, red {last}; yellow where there is none")
    }
}

/// The colour each atom's residue has by its value among `values`, or as an amino acid or nucleotide
/// without one; none for other residues that have none, and where the system was given no values.
pub(crate) fn colours(
    values: Option<&Values>,
    trajectory: &Trajectory,
    polymer: &Polymer,
) -> Vec<Option<[f32; 3]>> {
    let count = trajectory.elements.len();
    let Some(values) = values else {
        return vec![None; count];
    };
    let of = |i: usize| values.along(i).map(|along| on_scale(2.0 * along));
    let mut colours: Vec<Option<[f32; 3]>> = (0..count).map(of).collect();
    for atom in polymer.monomers().flat_map(|(atoms, _)| atoms) {
        colours[atom as usize].get_or_insert(UNKNOWN);
    }
    colours
}

impl Trajectory {
    /// The same system with the values `table` has for its residues, the colours between `ends` or, with
    /// none, from the lowest to the highest; from as far under zero as over it where some are and others
    /// are not. Or why there are none.
    pub fn with_values(
        &self,
        table: &Table,
        called: &str,
        ends: Option<[f32; 2]>,
    ) -> Result<Trajectory, String> {
        if self.labels.is_empty() {
            return Err("the file does not say which residue an atom is of".into());
        }
        // A copy of a chain, in an assembly or beside it in the crystal, has the value of what it is of.
        let mut chains: HashMap<(usize, u32), Name> = HashMap::new();
        let mut atoms = vec![f32::NAN; self.elements.len()];
        for residue in self.residues() {
            let first = residue.start as usize;
            let is_copy_of = self.copied.get(first).copied().unwrap_or(residue.start);
            let chain = self.labels[first].chain;
            let place = (self.structure_of(first), is_copy_of);
            let of = *chains.entry(place).or_insert(chain);
            if let Some(value) = table.value(self, first, [chain, of]) {
                atoms[first..residue.end as usize].fill(value);
            }
        }
        let some = atoms.iter().copied().filter(|v| !v.is_nan());
        let (low, high) = some.fold((f32::INFINITY, f32::NEG_INFINITY), |(low, high), v| {
            (low.min(v), high.max(v))
        });
        if low > high {
            return Err(format!(
                "none of its residues are here: {}",
                table.some_residue()
            ));
        }
        let most = high.max(-low);
        let ends = ends.unwrap_or(match low < 0.0 && high > 0.0 {
            true => [-most, most],
            false => [low, high],
        });
        let of = table.of.clone().unwrap_or_else(|| called.into());
        let values = Values { of, ends, atoms };
        Ok(Trajectory {
            values: Some(values.into()),
            ..self.clone()
        })
    }

    /// How many residues have a value, and how many amino acids and nucleotides of `polymer` have none.
    pub fn valued(&self, polymer: &Polymer) -> (usize, usize) {
        let Some(values) = &self.values else {
            return (0, 0);
        };
        let has = |atom: u32| !values.atoms[atom as usize].is_nan();
        let with = self.residues().filter(|residue| has(residue.start));
        let without = polymer.monomers().filter(|(_, trace)| !has(*trace));
        (with.count(), without.count())
    }
}

impl Table {
    /// Reads `text`: the values of the column called `column` or, with none, the last of numbers. Or
    /// says what is wrong, and in which line.
    pub fn read(text: &str, column: Option<&str>) -> Result<Table, String> {
        let lines = text.trim_start_matches('\u{feff}').lines().enumerate();
        let mut lines = lines
            .map(|(k, line)| (k + 1, line.trim()))
            .filter(|(_, line)| !line.is_empty() && !line.starts_with('#'))
            .peekable();
        let first = lines.peek().ok_or("there is nothing in it")?.1;
        let mark = ['\t', ';', ','].into_iter().find(|&m| first.contains(m));
        let cut = |line: &str| cells(line, mark);
        // (with semicolons between them, numbers are written as in Turkey and Germany: 0,5)
        let number = |cell: &str| match mark {
            Some(';') => read_number(&cell.replace(',', ".")),
            _ => read_number(cell),
        };
        let names = cut(first);
        let is_named = !names.iter().any(|cell| number(cell).is_some());
        if is_named {
            lines.next();
        }
        let rows: Vec<(usize, Vec<String>)> = lines.map(|(k, line)| (k, cut(line))).collect();
        if rows.is_empty() {
            return Err("there are no residues in it".into());
        }
        let width = rows.iter().map(|(_, row)| row.len()).max().unwrap_or(0);
        let each_is = |at: usize, is: &dyn Fn(&str) -> bool| {
            let cells = rows.iter().filter_map(|(_, row)| row.get(at));
            let mut cells = cells.filter(|cell| !is_nothing(cell)).peekable();
            cells.peek().is_some() && cells.all(|cell| is(cell))
        };
        let called = |wanted: &[&str]| {
            let plain: Vec<String> = names.iter().map(|name| plain(name)).collect();
            let at = |one: &&str| plain.iter().position(|name| name == one);
            wanted.iter().find_map(at).filter(|_| is_named)
        };
        let is_place = |at: &usize| each_is(*at, &|cell| residue(cell).is_some());
        let places = called(NUMBERS).filter(is_place);
        let place = places
            .or_else(|| called(&["residue"]).filter(is_place))
            .or_else(|| (0..width).find(is_place).filter(|_| !is_named))
            .ok_or("no column says which residue a line is of: call the one that does `number`")?;
        let chain = match is_named {
            true => called(CHAINS),
            false => (place > 0).then_some(0),
        };
        let structure = called(&["structure"]);
        let taken = [Some(place), chain, structure];
        let is_value =
            |at: &usize| !taken.contains(&Some(*at)) && each_is(*at, &|c| number(c).is_some());
        let value = match column {
            Some(column) => {
                let wanted = plain(column);
                let named = || names.iter().map(|name| plain(name)).enumerate();
                let exact = named().find(|(_, name)| *name == wanted);
                let begins = || named().find(|(_, name)| name.starts_with(&wanted));
                let found = exact
                    .or_else(begins)
                    .filter(|_| is_named && !wanted.is_empty());
                let (at, _) = found.ok_or_else(|| match is_named {
                    true => format!("no column `{column}`: {}", names.join(", ")),
                    false => format!("no column `{column}`: its first line names none"),
                })?;
                at
            }
            None => (0..width).rev().find(is_value).ok_or(
                "no column of it is all numbers but the residues': say which, with `column NAME`",
            )?,
        };
        let mut residues: HashMap<Key, (f64, usize)> = HashMap::new();
        for (line, row) in &rows {
            let cell = |at: Option<usize>| at.and_then(|at| row.get(at)).map_or("", String::as_str);
            let said = cell(Some(value));
            if is_nothing(said) {
                continue;
            }
            let wrong = |what: &str, cell: &str| format!("line {line}: `{cell}` is no {what}");
            let number = number(said).ok_or_else(|| wrong("number", said))?;
            let at = cell(Some(place));
            let (of, at) = residue(at).ok_or_else(|| wrong("residue's number", at))?;
            let key = Key {
                structure: cell(structure).into(),
                chain: of.unwrap_or(cell(chain)).into(),
                number: at.into(),
            };
            let (sum, count) = residues.entry(key).or_default();
            (*sum, *count) = (*sum + number, *count + 1);
        }
        if residues.is_empty() {
            return Err("there is no value in it".into());
        }
        let of = names.get(value).filter(|name| is_named && !name.is_empty());
        Ok(Table {
            of: of.cloned(),
            residues,
        })
    }

    /// The value of the residue atom `i` of `trajectory` is of, in the first of `chains` that has one:
    /// that of the line that says most of it.
    fn value(&self, trajectory: &Trajectory, i: usize, chains: [Name; 2]) -> Option<f32> {
        let label = &trajectory.labels[i];
        let structure = trajectory.structures.get(trajectory.structure_of(i));
        let names = structure.map(|s| [Some(s.name.as_str()), s.run.as_deref()]);
        let names = names.into_iter().flatten().flatten().chain([""]);
        let of = |structure: &str, chain: &str| {
            let key = Key {
                structure: structure.into(),
                chain: chain.into(),
                number: label.number.to_string(),
            };
            self.residues.get(&key)
        };
        let chains = chains.map(|chain| chain.as_str());
        let mut both = names.flat_map(|s| [(s, chains[0]), (s, chains[1]), (s, "")]);
        let (sum, count) = both.find_map(|(structure, chain)| of(structure, chain))?;
        Some((sum / *count as f64) as f32)
    }

    /// One of its residues, for what is said where none is found.
    fn some_residue(&self) -> String {
        let least = self
            .residues
            .keys()
            .min_by_key(|key| (key.number.len(), &key.number));
        least.map_or(String::new(), |key| match key.chain.as_str() {
            "" => format!("it has {}, for one", key.number),
            chain => format!("it has {} of chain {chain}, for one", key.number),
        })
    }
}

/// What the column of the residues' numbers is called, without blanks and the like.
const NUMBERS: &[&str] = &[
    "number",
    "residuenumber",
    "resi",
    "resnum",
    "resnumber",
    "resseq",
    "resid",
    "residueid",
    "position",
    "pos",
    "authseqid",
    "seqid",
    "residueno",
    "resno",
];

/// What that of their chains is.
const CHAINS: &[&str] = &["chain", "chainid", "authasymid", "asymid", "segid"];

/// A column's name with only its letters and digits, in lower case: `Residue number` and
/// `residue_number` are one.
fn plain(name: &str) -> String {
    let letters = name.chars().filter(|c| c.is_alphanumeric());
    letters.flat_map(char::to_lowercase).collect()
}

/// Whether a cell says that there is no value.
fn is_nothing(cell: &str) -> bool {
    matches!(plain(cell).as_str(), "" | "na" | "nan" | "none" | "null")
}

fn read_number(cell: &str) -> Option<f64> {
    let cell = cell.replace('−', "-");
    cell.parse().ok().filter(|v: &f64| v.is_finite())
}

/// The chain, if it is said there, and the number of the residue that a cell names: `45`, `-3`, `52A`
/// with its insertion code, `A:45`.
fn residue(cell: &str) -> Option<(Option<&str>, &str)> {
    let (chain, number) = match cell.split_once([':', '/']) {
        Some((chain, number)) => (Some(chain), number),
        None => (None, cell),
    };
    let digits = number.strip_prefix('-').unwrap_or(number);
    let code = digits.trim_start_matches(|c: char| c.is_ascii_digit());
    let is_one = code.len() < digits.len()
        && code.len() <= 1
        && code.chars().all(|c| c.is_ascii_alphabetic());
    is_one.then_some((chain, number))
}

/// The cells of a `line`, apart by `mark` or, with none, by blanks; what is in quotation marks is one, and
/// two of these in it are one.
fn cells(line: &str, mark: Option<char>) -> Vec<String> {
    let Some(mark) = mark else {
        return line.split_whitespace().map(String::from).collect();
    };
    let (mut cells, mut cell, mut in_quotes) = (Vec::new(), String::new(), false);
    let mut letters = line.chars().peekable();
    while let Some(c) = letters.next() {
        match c {
            '"' if in_quotes && letters.peek() == Some(&'"') => cell.extend(letters.next()),
            '"' => in_quotes = !in_quotes,
            c if c == mark && !in_quotes => cells.push(std::mem::take(&mut cell)),
            c => cell.push(c),
        }
    }
    cells.push(cell);
    cells.iter().map(|cell| cell.trim().to_string()).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::assembly::{Assembly, Operation, Part};
    use crate::colour::Colouring;
    use crate::formats::pdb;
    use crate::tables;

    const CRAMBIN: &str = include_str!("../tests/data/1crn.pdb");

    fn crambin() -> Trajectory {
        pdb::parse(CRAMBIN).expect("crambin").named("1crn")
    }

    /// The value of residue `number` of crambin, as `text` has it.
    fn of(text: &str, number: &str) -> Option<f32> {
        let t = crambin();
        let table = Table::read(text, None).expect(text);
        let i = t.labels.iter().position(|l| l.number.as_str() == number);
        value(&table, &t, i.expect("it has it"))
    }

    fn value(table: &Table, t: &Trajectory, i: usize) -> Option<f32> {
        table.value(t, i, [t.labels[i].chain; 2])
    }

    #[test]
    fn a_table_is_read_however_its_columns_are_marked_off() {
        for text in [
            "chain,number,grade\nA,5,0.5\nA,6,-1\n",
            "\u{feff}Chain ID;Residue number;Grade\r\nA;5;0,5\r\nA;6;-1\r\n",
            "resi\tname\tgrade\n5\tPRO\t0.5\n6\tSER\t−1\n",
            "A 5 0.5\nA 6 -1",
            "# of my own\n5 0.5\n\n6 -1",
            "A,PRO,5,0.5\nA,SER,6,-1",
            "residue,score\nA:5,0.5\nA:6,-1",
            "number,\"what, it is\"\n5,\"0.5\"\n6,-1\n7,\n8,NA",
        ] {
            assert_eq!(of(text, "5"), Some(0.5), "{text}");
            assert_eq!(of(text, "6"), Some(-1.0), "{text}");
            assert_eq!(of(text, "7"), None, "{text}");
        }
        // Of several lines the mean; of another chain, none.
        assert_eq!(
            of("position,mutant,effect\n5,A,1\n5,G,4\n5,V,1", "5"),
            Some(2.0)
        );
        assert_eq!(of("chain,number,x\nB,5,1\nA,6,1", "5"), None);
        // A line of the chain goes before one of any.
        assert_eq!(of("chain,number,x\n,5,1\nA,5,3", "5"), Some(3.0));
    }

    #[test]
    fn a_column_is_asked_for_by_its_name() {
        let text = "number,Conservation grade,depth\n5,9,200\n6,1,180\n";
        let read = |column| Table::read(text, column).expect("it reads");
        assert_eq!(read(None).of.as_deref(), Some("depth"));
        for column in ["conservation", "Conservation grade", "conservation_grade"] {
            assert_eq!(read(Some(column)).of.as_deref(), Some("Conservation grade"));
        }
    }

    #[test]
    fn what_is_wrong_with_a_table_is_said() {
        for (text, column, says) in [
            ("", None, "nothing in it"),
            ("number,x\n", None, "no residues in it"),
            ("name,x\nPRO,1\n", None, "call the one that does `number`"),
            ("number,name\n5,PRO\n", None, "`column NAME`"),
            ("number,x\n5,1\n", Some("y"), "no column `y`: number, x"),
            ("5 1\n", Some("y"), "names none"),
            (
                "number,x\n5,1\n6,high\n",
                Some("x"),
                "line 3: `high` is no number",
            ),
            ("number,x\n5,NA\n", Some("x"), "no value in it"),
        ] {
            let error = Table::read(text, column).expect_err(text);
            assert!(error.contains(says), "{text}: {error}");
        }
        let table = Table::read("chain,number,x\nB,900,1\n", None).expect("it reads");
        let error = crambin().with_values(&table, "x", None).expect_err("none");
        assert!(error.contains("it has 900 of chain B"), "{error}");
        let nameless = crate::samples::benzene().with_values(&table, "x", None);
        assert!(nameless.is_err());
    }

    #[test]
    fn the_tables_gizmol_writes_are_read_again() {
        let t = crambin();
        let polymer = Polymer::of(&t);
        let traces: Vec<u32> = polymer.monomers().map(|(_, trace)| trace).collect();
        let moves: Vec<f64> = (0..traces.len()).map(|k| k as f64 / 8.0).collect();
        let table = Table::read(&tables::rmsf(&moves, &traces, &t), None).expect("it reads");
        assert_eq!(table.of.as_deref(), Some("RMSF (Å)"));
        let areas = vec![1.0; t.elements.len()];
        let area = tables::areas(&t, &vec![true; areas.len()], &areas);
        let area = Table::read(&area, None).expect("it reads");
        for (k, (atoms, trace)) in polymer.monomers().enumerate() {
            assert_eq!(value(&table, &t, trace as usize), Some(moves[k] as f32));
            let count = atoms.count() as f32;
            assert_eq!(value(&area, &t, trace as usize), Some(count));
        }
    }

    #[test]
    fn residues_have_their_value_s_colour_and_those_without_one_of_none() {
        let t = crambin();
        let polymer = Polymer::of(&t);
        let table = Table::read("number,x\n1,-2\n2,0\n3,1\n", None).expect("it reads");
        let by = Colouring::Values;
        assert!(!by.suits(&t) && t.valued(&polymer) == (0, 0));
        let t = t.with_values(&table, "mine", None).expect("it has some");
        assert!(by.suits(&t));
        assert_eq!(t.valued(&polymer), (3, 43));
        // As far under zero as over it, so that zero is the middle.
        assert_eq!(t.values.as_ref().map(|v| v.ends), Some([-2.0, 2.0]));
        let structure = crate::secondary::assign(&t, &polymer, 0);
        let residues = by.residues(&t, &polymer, &structure);
        let expected = [on_scale(0.0), on_scale(1.0), on_scale(1.5), UNKNOWN];
        assert_eq!(residues[..4], expected);
        let (balls, skin) = (by.atoms(&t, &polymer), by.surface(&t, &polymer));
        for (k, (atoms, _)) in polymer.monomers().take(4).enumerate() {
            for i in atoms.map(|i| i as usize) {
                let is_carbon = t.particle(i).is_painted();
                let of_atom = if is_carbon {
                    expected[k]
                } else {
                    t.particle(i).color()
                };
                assert_eq!((balls[i], skin[i]), (of_atom, expected[k]));
            }
        }
        // Ends of one's own, beyond which the colours go no further.
        let ends = Some([0.0, 1.0]);
        let t = t.with_values(&table, "mine", ends).expect("it has some");
        let residues = by.residues(&t, &polymer, &structure);
        assert_eq!(residues[..3], [0.0, 0.0, 2.0].map(on_scale));
    }

    #[test]
    fn a_chain_s_copies_have_its_values_and_a_structure_its_own() {
        let t = crambin();
        let copies = [0.0, 40.0].map(|x| Operation {
            translation: [x, 0.0, 0.0],
            ..Operation::IDENTITY
        });
        let mut dimer = t.clone();
        let file = t.parts_shown(None).remove(0);
        let parts = copies.map(|operation| Part {
            operation,
            ..file.clone()
        });
        dimer.assemblies = vec![Assembly {
            name: "1".into(),
            details: String::new(),
            parts: parts.into(),
        }];
        let dimer = dimer.assembled(0);
        let valued = |of: &Trajectory, text: &str| {
            let table = Table::read(text, None).expect(text);
            let valued = of.with_values(&table, "x", None).expect(text);
            valued.values.expect("it has them").atoms.clone()
        };
        let count = t.elements.len();
        let both = valued(&dimer, "chain,number,x\nA,1,5\n");
        assert_eq!((both[0], both[count]), (5.0, 5.0));
        // One that is said of the copy goes before.
        let own = valued(&dimer, "chain,number,x\nA,1,5\nA-2,1,7\n");
        assert_eq!((own[0], own[count]), (5.0, 7.0));

        let mutant = t.clone().named("mutant");
        let pair = Trajectory::together(&[(&t, copies[0]), (&mutant, copies[1])]);
        let one = valued(&pair, "structure,chain,number,x\nmutant,A,1,5\n");
        assert!(one[0].is_nan() && one[count] == 5.0);
        let each = valued(&pair, "number,x\n1,5\n");
        assert_eq!((each[0], each[count]), (5.0, 5.0));
    }

    #[test]
    fn the_ends_say_where_values_are_beyond_them() {
        let t = crambin();
        let table = Table::read("number,x\n1,-2\n2,0\n3,1\n", None).expect("it reads");
        let said = |ends| {
            let t = t.with_values(&table, "mine", ends).expect("it has some");
            t.values.expect("it has them").ends_said()
        };
        assert_eq!(said(None), ["−2", "2"]);
        assert_eq!(said(Some([-1.0, 0.5])), ["≤ −1", "≥ 0.5"]);
        // The other way round, blue is the highest.
        assert_eq!(said(Some([0.5, -2.0])), ["≥ 0.5", "−2"]);
    }
}
