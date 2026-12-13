//! NetCDF's classic files, of 32-bit offsets or 64-bit (CDF-1 and CDF-2), in which Amber keeps a run:
//! arrays of numbers, each with a name, the names and lengths of its dimensions, and words of its own
//! (attributes), all listed in the file's head, with words of the file's. One dimension may be
//! unlimited: the arrays that are first of it have one record after another, each record a part of
//! each of them, in turn, so that the file can grow by a record at a time. Big-endian throughout.
//!
//! NetCDF-4's files are HDF5's, another format, and not read; nor are those of 64-bit data (CDF-5),
//! which Amber does not write.

use super::stored::{Numbers, Stored};

/// What a NetCDF file's head says, and the file.
pub(super) struct NetCdf {
    stored: Stored,
    /// The file's own words.
    attributes: Vec<Attribute>,
    variables: Vec<Variable>,
    /// How many records the file has, whole ones.
    pub records: usize,
    /// The bytes of one.
    record: u64,
}

/// One of the arrays in a file.
pub(super) struct Variable {
    pub name: String,
    /// The lengths of its dimensions, the unlimited one's first if it is of it, as 0.
    lengths: Vec<u64>,
    /// Whether its first dimension is the unlimited one: whether it is one part of each record.
    pub is_recorded: bool,
    pub attributes: Vec<Attribute>,
    kind: Kind,
    /// Where it begins, or its part of the first record.
    begin: u64,
}

/// A word of a file's, or of one of its arrays.
pub(super) struct Attribute {
    pub name: String,
    pub value: Value,
}

/// What a word says: text, or numbers.
pub(super) enum Value {
    Text(String),
    Numbers(Vec<f64>),
}

/// The kinds of numbers an array may be of.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Kind {
    Byte,
    Char,
    Short,
    Int,
    Float,
    Double,
}

impl Kind {
    fn of(code: i32) -> Result<Kind, String> {
        Ok(match code {
            1 => Kind::Byte,
            2 => Kind::Char,
            3 => Kind::Short,
            4 => Kind::Int,
            5 => Kind::Float,
            6 => Kind::Double,
            // (CDF-5's are 7 to 11)
            _ => return Err(format!("no kind of number is {code}")),
        })
    }

    fn size(self) -> u64 {
        match self {
            Kind::Byte | Kind::Char => 1,
            Kind::Short => 2,
            Kind::Int | Kind::Float => 4,
            Kind::Double => 8,
        }
    }

    /// The next `count` of this kind, as numbers.
    fn numbers(self, from: &mut Numbers, count: usize) -> Result<Vec<f64>, String> {
        let one = |from: &mut Numbers| -> Result<f64, String> {
            Ok(match self {
                Kind::Byte | Kind::Char => f64::from(from.take(1)?[0] as i8),
                Kind::Short => {
                    let two = from.take(2)?;
                    f64::from(i16::from_be_bytes([two[0], two[1]]))
                }
                Kind::Int => f64::from(from.i32()?),
                Kind::Float => f64::from(from.f32()?),
                Kind::Double => from.f64()?,
            })
        };
        (0..count).map(|_| one(from)).collect()
    }
}

/// Whether a file that begins with these bytes is NetCDF's, classic or not.
pub(super) fn is_netcdf(opening: &[u8]) -> bool {
    opening.starts_with(b"CDF")
}

/// How a list in the head is marked.
const DIMENSIONS: i32 = 0x0A;
const VARIABLES: i32 = 0x0B;
const ATTRIBUTES: i32 = 0x0C;

/// The unlimited dimension's length, in a file that has not said how many records it has.
const STREAMING: i32 = -1;

/// A long header, of a file of many words, is read in pieces of this many bytes and more.
const FIRST: u64 = 1 << 16;

/// Why the head could not be read.
enum Fault {
    /// It goes on past the bytes read.
    Early,
    Wrong(String),
}

impl From<String> for Fault {
    fn from(why: String) -> Fault {
        match why.as_str() {
            "it ends early" => Fault::Early,
            _ => Fault::Wrong(why),
        }
    }
}

/// The file in `stored`, its head read.
pub(super) fn open(stored: Stored) -> Result<NetCdf, String> {
    let opening = stored.at(0, stored.size().min(4) as usize)?;
    match opening.as_slice() {
        [b'C', b'D', b'F', 1 | 2] => {}
        [b'C', b'D', b'F', 5] => {
            return Err("it is NetCDF of 64-bit data (CDF-5), which is not read".into())
        }
        _ if opening.starts_with(b"\x89HDF") => {
            return Err("it is NetCDF-4, which is HDF5's format, and not read: NetCDF-3's is, as Amber writes it".into());
        }
        _ => return Err("it does not begin as a NetCDF file does".into()),
    }
    let mut length = FIRST;
    loop {
        let head = stored.at(0, length.min(stored.size()) as usize)?;
        match read_head(&head) {
            Ok(head) => return NetCdf::of(stored, head),
            Err(Fault::Early) if length < stored.size() => length *= 4,
            Err(Fault::Early) => return Err("the file ends in its head".into()),
            Err(Fault::Wrong(why)) => return Err(why),
        }
    }
}

/// What a file's head says: its words, its arrays, and how many records there are, if it says.
struct Head {
    attributes: Vec<Attribute>,
    variables: Vec<Variable>,
    said: Option<u64>,
}

fn read_head(head: &[u8]) -> Result<Head, Fault> {
    let mut numbers = Numbers::big(head);
    let is_long = numbers.take(4)?[3] == 2;
    let said = match numbers.i32()? {
        STREAMING => None,
        count => {
            Some(u64::try_from(count).map_err(|_| "the number of records is below 0".to_string())?)
        }
    };
    let mut dimensions = Vec::new();
    for _ in 0..list(&mut numbers, DIMENSIONS)? {
        let name = name(&mut numbers)?;
        let length = count(&mut numbers)?;
        dimensions.push((name, length));
    }
    if dimensions.iter().filter(|(_, length)| *length == 0).count() > 1 {
        return Err(Fault::Wrong("it has two unlimited dimensions".into()));
    }
    let globals = attributes(&mut numbers)?;
    let mut variables = Vec::new();
    for _ in 0..list(&mut numbers, VARIABLES)? {
        let name = name(&mut numbers)?;
        let mut lengths = Vec::new();
        for _ in 0..count(&mut numbers)? {
            let id = count(&mut numbers)?;
            let (_, length) = dimensions.get(id as usize).ok_or_else(|| {
                format!(
                    "`{name}` is of dimension {id}, and there are {}",
                    dimensions.len()
                )
            })?;
            lengths.push(*length);
        }
        let is_recorded = lengths.first() == Some(&0);
        if lengths.iter().skip(1).any(|&length| length == 0) {
            return Err(Fault::Wrong(format!(
                "`{name}` is of the unlimited dimension, and not first"
            )));
        }
        let attributes = attributes(&mut numbers)?;
        let kind = Kind::of(numbers.i32()?)?;
        numbers.i32()?; // (its size, which the lengths say: and the head has 32 bits for it)
        let begin = match is_long {
            true => numbers.i64()?,
            false => i64::from(numbers.i32()?),
        };
        let begin = u64::try_from(begin).map_err(|_| format!("`{name}` begins before the file"))?;
        variables.push(Variable {
            name,
            lengths,
            is_recorded,
            attributes,
            kind,
            begin,
        });
    }
    Ok(Head {
        attributes: globals,
        variables,
        said,
    })
}

/// How many are in a list of `what` that `numbers` are at; 0 for none, which is marked as no list.
fn list(numbers: &mut Numbers, what: i32) -> Result<u64, Fault> {
    let mark = numbers.i32()?;
    let count = count(numbers)?;
    match mark {
        0 if count == 0 => Ok(0),
        _ if mark == what => Ok(count),
        _ => Err(Fault::Wrong(format!(
            "a list is marked {mark:#x} where one of {what:#x} is"
        ))),
    }
}

fn count(numbers: &mut Numbers) -> Result<u64, Fault> {
    let count = numbers.i32()?;
    u64::try_from(count).map_err(|_| Fault::Wrong(format!("a count is {count}")))
}

/// What is next, padded to four bytes.
fn padded<'a>(numbers: &mut Numbers<'a>, bytes: u64) -> Result<&'a [u8], Fault> {
    let taken = numbers.take(usize::try_from(bytes).map_err(|_| "it is too large".to_string())?)?;
    numbers.take(((4 - bytes % 4) % 4) as usize)?;
    Ok(taken)
}

fn name(numbers: &mut Numbers) -> Result<String, Fault> {
    let length = count(numbers)?;
    Ok(String::from_utf8_lossy(padded(numbers, length)?).into_owned())
}

fn attributes(numbers: &mut Numbers) -> Result<Vec<Attribute>, Fault> {
    let mut attributes = Vec::new();
    for _ in 0..list(numbers, ATTRIBUTES)? {
        let name = name(numbers)?;
        let kind = Kind::of(numbers.i32()?)?;
        let count = count(numbers)?;
        let bytes = padded(numbers, count * kind.size())?;
        let value = match kind {
            // (C's strings end in a 0, and some writers keep it)
            Kind::Char => Value::Text(
                String::from_utf8_lossy(bytes)
                    .trim_end_matches('\0')
                    .to_string(),
            ),
            _ => Value::Numbers(kind.numbers(&mut Numbers::big(bytes), count as usize)?),
        };
        attributes.push(Attribute { name, value });
    }
    Ok(attributes)
}

impl NetCdf {
    fn of(stored: Stored, head: Head) -> Result<NetCdf, String> {
        let Head {
            attributes,
            variables,
            said,
        } = head;
        let recorded: Vec<&Variable> = variables.iter().filter(|v| v.is_recorded).collect();
        // Each array's part of a record is padded to four bytes, unless it is the only one.
        let part = |v: &&Variable| match recorded.len() {
            1 => v.part(),
            _ => v.part().next_multiple_of(4),
        };
        let record = recorded.iter().map(part).sum::<u64>();
        let first = recorded.iter().map(|v| v.begin).min();
        // As many as the head says that the file has whole: one being written may have no count.
        let whole = match (first, record) {
            (Some(first), 1..) => stored.size().saturating_sub(first) / record,
            _ => 0,
        };
        let records = said.map_or(whole, |said| said.min(whole));
        let records = usize::try_from(records).map_err(|_| "it is too large")?;
        for v in variables.iter().filter(|v| !v.is_recorded) {
            if v.begin + v.part() > stored.size() {
                return Err(format!("the file ends before `{}`", v.name));
            }
        }
        Ok(NetCdf {
            stored,
            attributes,
            variables,
            records,
            record,
        })
    }

    /// The array called `name`.
    pub fn variable(&self, name: &str) -> Option<&Variable> {
        self.variables.iter().find(|v| v.name == name)
    }

    /// What the file's word `name` says, as text.
    pub fn text(&self, name: &str) -> Option<&str> {
        text(&self.attributes, name)
    }

    /// The numbers of `variable`, all of them, or its part of record `k`.
    pub fn read(&self, variable: &Variable, k: usize) -> Result<Vec<f64>, String> {
        let begin = match variable.is_recorded {
            true if k < self.records => variable.begin + k as u64 * self.record,
            true => return Err(format!("there is no record {}", k + 1)),
            false => variable.begin,
        };
        let size = variable.part();
        let bytes = self
            .stored
            .at(begin, usize::try_from(size).map_err(|_| "it is too large")?)?;
        let count = (size / variable.kind.size()) as usize;
        variable.kind.numbers(&mut Numbers::big(&bytes), count)
    }
}

impl Variable {
    /// The lengths of its dimensions after the unlimited one, or of all.
    pub fn shape(&self) -> &[u64] {
        &self.lengths[usize::from(self.is_recorded)..]
    }

    /// What its word `name` says, as text.
    pub fn text(&self, name: &str) -> Option<&str> {
        text(&self.attributes, name)
    }

    /// What its word `name` says, as numbers.
    pub fn numbers(&self, name: &str) -> Option<&[f64]> {
        self.attributes
            .iter()
            .find(|a| a.name == name)
            .and_then(|a| match &a.value {
                Value::Numbers(numbers) => Some(numbers.as_slice()),
                Value::Text(_) => None,
            })
    }

    /// The bytes of it, or of its part of a record.
    fn part(&self) -> u64 {
        self.shape().iter().product::<u64>() * self.kind.size()
    }
}

fn text<'a>(attributes: &'a [Attribute], name: &str) -> Option<&'a str> {
    attributes
        .iter()
        .find(|a| a.name == name)
        .and_then(|a| match &a.value {
            Value::Text(text) => Some(text.as_str()),
            Value::Numbers(_) => None,
        })
}

#[cfg(test)]
pub(super) mod tests {
    use super::*;

    /// A NetCDF file as a test writes it, of 64-bit offsets if `long`.
    pub struct Written {
        long: bool,
        records: i32,
        dimensions: Vec<(&'static str, i32)>,
        attributes: Vec<(&'static str, &'static str)>,
        variables: Vec<Array>,
    }

    /// An array: its name, its dimensions' ids, its words, and its numbers, as floats (5) or
    /// doubles (6), all of them, the records' one after another.
    struct Array(
        &'static str,
        Vec<i32>,
        Vec<(&'static str, &'static str)>,
        i32,
        Vec<f64>,
    );

    fn int(v: i32) -> [u8; 4] {
        v.to_be_bytes()
    }

    fn named(name: &str) -> Vec<u8> {
        let mut bytes = int(name.len() as i32).to_vec();
        bytes.extend(name.as_bytes());
        bytes.resize(bytes.len().next_multiple_of(4), 0);
        bytes
    }

    fn words(attributes: &[(&str, &str)]) -> Vec<u8> {
        if attributes.is_empty() {
            return [int(0), int(0)].concat();
        }
        let mut bytes = [int(ATTRIBUTES), int(attributes.len() as i32)].concat();
        for (name, text) in attributes {
            bytes.extend(named(name));
            bytes.extend(int(2));
            bytes.extend(named(text));
        }
        bytes
    }

    impl Written {
        pub fn new(long: bool, records: i32) -> Written {
            Written {
                long,
                records,
                dimensions: Vec::new(),
                attributes: Vec::new(),
                variables: Vec::new(),
            }
        }

        pub fn dimension(mut self, name: &'static str, length: i32) -> Written {
            self.dimensions.push((name, length));
            self
        }

        pub fn word(mut self, name: &'static str, text: &'static str) -> Written {
            self.attributes.push((name, text));
            self
        }

        pub fn variable(
            mut self,
            name: &'static str,
            dimensions: &[i32],
            words: &[(&'static str, &'static str)],
            kind: i32,
            numbers: Vec<f64>,
        ) -> Written {
            let array = Array(name, dimensions.to_vec(), words.to_vec(), kind, numbers);
            self.variables.push(array);
            self
        }

        pub fn bytes(&self) -> Vec<u8> {
            let size = |kind: i32| if kind == 6 { 8 } else { 4 };
            let length = |id: i32| self.dimensions[id as usize].1;
            let is_recorded = |dims: &[i32]| dims.first().is_some_and(|&id| length(id) == 0);
            let part = |Array(_, dims, _, kind, _): &Array| {
                let lengths = dims
                    .iter()
                    .skip(usize::from(is_recorded(dims)))
                    .map(|&id| length(id) as usize);
                lengths.product::<usize>() * size(*kind)
            };
            let head = |begins: &[u64]| {
                let mut bytes = b"CDF".to_vec();
                bytes.push(if self.long { 2 } else { 1 });
                bytes.extend(int(self.records));
                bytes.extend([int(DIMENSIONS), int(self.dimensions.len() as i32)].concat());
                for (name, length) in &self.dimensions {
                    bytes.extend(named(name));
                    bytes.extend(int(*length));
                }
                bytes.extend(words(&self.attributes));
                bytes.extend([int(VARIABLES), int(self.variables.len() as i32)].concat());
                for (k, v) in self.variables.iter().enumerate() {
                    bytes.extend(named(v.0));
                    bytes.extend(int(v.1.len() as i32));
                    for &id in &v.1 {
                        bytes.extend(int(id));
                    }
                    bytes.extend(words(&v.2));
                    bytes.extend(int(v.3));
                    bytes.extend(int(part(v).next_multiple_of(4) as i32));
                    match self.long {
                        true => bytes.extend((begins[k] as i64).to_be_bytes()),
                        false => bytes.extend(int(begins[k] as i32)),
                    }
                }
                bytes
            };
            let fixed: Vec<usize> = (0..self.variables.len())
                .filter(|&k| !is_recorded(&self.variables[k].1))
                .collect();
            let recorded: Vec<usize> = (0..self.variables.len())
                .filter(|&k| is_recorded(&self.variables[k].1))
                .collect();
            let start = head(&vec![0; self.variables.len()]).len() as u64;
            let mut begins = vec![0; self.variables.len()];
            let mut at = start;
            for &k in &fixed {
                begins[k] = at;
                at += part(&self.variables[k]).next_multiple_of(4) as u64;
            }
            let padding = |k: usize| match recorded.len() {
                1 => part(&self.variables[k]),
                _ => part(&self.variables[k]).next_multiple_of(4),
            };
            for &k in &recorded {
                begins[k] = at;
                at += padding(k) as u64;
            }
            let mut bytes = head(&begins);
            let number = |kind: i32, v: f64| match kind {
                6 => v.to_be_bytes().to_vec(),
                _ => (v as f32).to_be_bytes().to_vec(),
            };
            for &k in &fixed {
                let v = &self.variables[k];
                bytes.extend(v.4.iter().flat_map(|&n| number(v.3, n)));
                bytes.resize(bytes.len().next_multiple_of(4), 0);
            }
            let records = recorded
                .iter()
                .map(|&k| {
                    self.variables[k].4.len()
                        / (part(&self.variables[k]) / size(self.variables[k].3))
                })
                .max()
                .unwrap_or(0);
            for r in 0..records {
                for &k in &recorded {
                    let v = &self.variables[k];
                    let each = part(v) / size(v.3);
                    bytes.extend(v.4[r * each..][..each].iter().flat_map(|&n| number(v.3, n)));
                    let padded = bytes.len() + padding(k) - part(v);
                    bytes.resize(padded, 0);
                }
            }
            bytes
        }
    }

    /// Two records of a float array of 2 × 3 and a double one, of 32-bit offsets or 64.
    fn two_records(long: bool, records: i32) -> Written {
        Written::new(long, records)
            .dimension("frame", 0)
            .dimension("atom", 2)
            .dimension("spatial", 3)
            .word("Conventions", "AMBER")
            .variable("spatial", &[2], &[], 5, vec![1.0, 2.0, 3.0])
            .variable(
                "coordinates",
                &[0, 1, 2],
                &[("units", "angstrom")],
                5,
                (0..12).map(f64::from).collect(),
            )
            .variable("time", &[0], &[], 6, vec![0.5, 1.5])
    }

    #[test]
    fn records_one_after_another() {
        for long in [false, true] {
            let file = open(Stored::held(two_records(long, 2).bytes())).expect("it reads");
            assert_eq!(file.text("Conventions"), Some("AMBER"));
            assert_eq!(file.records, 2);
            let coordinates = file.variable("coordinates").expect("there");
            assert!(coordinates.is_recorded);
            assert_eq!(coordinates.shape(), [2, 3]);
            assert_eq!(coordinates.text("units"), Some("angstrom"));
            assert_eq!(
                file.read(coordinates, 1).expect("read"),
                (6..12).map(f64::from).collect::<Vec<_>>()
            );
            let time = file.variable("time").expect("there");
            assert_eq!(file.read(time, 1).expect("read"), [1.5]);
            assert_eq!(
                file.read(file.variable("spatial").expect("there"), 0)
                    .expect("read"),
                [1.0, 2.0, 3.0]
            );
            assert!(file.read(time, 2).is_err());
        }
    }

    #[test]
    fn as_many_records_as_there_are() {
        // A file being written: its head says one, or none, or is ahead of what there is.
        for said in [1, STREAMING] {
            let file = open(Stored::held(two_records(true, said).bytes())).expect("it reads");
            assert_eq!(file.records, if said == 1 { 1 } else { 2 });
        }
        let mut cut = two_records(true, 2).bytes();
        cut.truncate(cut.len() - 4);
        assert_eq!(open(Stored::held(cut)).expect("it reads").records, 1);
    }

    #[test]
    fn a_lone_array_of_records_is_not_padded() {
        let bytes = Written::new(false, 3)
            .dimension("frame", 0)
            .variable("n", &[0], &[], 5, vec![1.0, 2.0, 3.0])
            .bytes();
        let file = open(Stored::held(bytes)).expect("it reads");
        assert_eq!(file.records, 3);
        assert_eq!(
            file.read(file.variable("n").expect("there"), 2)
                .expect("read"),
            [3.0]
        );
    }

    #[test]
    fn what_is_not_read_is_said() {
        let refused = |bytes: &[u8]| open(Stored::held(bytes.to_vec())).err().expect("refused");
        assert!(refused(b"\x89HDF\r\n\x1a\n and so on").contains("NetCDF-4"));
        assert!(refused(b"CDF\x05").contains("CDF-5"));
        assert!(refused(b"GROMACS").contains("does not begin"));
        let whole = two_records(false, 2).bytes();
        assert!(refused(&whole[..40]).contains("ends in its head"));
        let mut wrong = whole.clone();
        wrong[11] = 0x0B;
        assert!(refused(&wrong).contains("marked 0xb"));
    }
}
