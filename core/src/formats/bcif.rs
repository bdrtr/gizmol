//! BinaryCIF (<https://github.com/molstar/BinaryCIF>): an mmCIF file's categories, kept a column at a
//! time and not as text. The wwPDB's archives and AlphaFold's database have every entry as such a file
//! too, smaller than the text and read without making its numbers from their digits. What the items mean
//! is [`super::mmcif`]'s.
//!
//! The file is a MessagePack map (`msgpack.rs`) of data blocks, categories and columns. A column is
//! bytes and the steps they were made in, which are undone here from the last to the first: little-endian
//! numbers (`ByteArray`), integers in fewer bytes than they are kept in (`IntegerPacking`), runs of the
//! same one (`RunLength`), each less the one before it (`Delta`), decimals as integers (`FixedPoint`,
//! `IntervalQuantization`), and texts as which one of a few each is (`StringArray`). Its mask says which
//! of its values are CIF's `.` and `?`.
//!
//! Of several data blocks the first is read, as of a text.

use std::borrow::Cow;
use std::cell::OnceCell;
use std::collections::HashMap;

use super::msgpack::Value;
use super::rows::Rows;
use super::{error, mmcif, ParseError};
use crate::conformations::Conformations;
use crate::{Name, Trajectory};

/// More rows than any file's category has: one that says it has more is not believed.
const MOST_ROWS: usize = 1 << 26;

/// Reads a BinaryCIF file, as [`mmcif::parse`] does the same file's text.
pub fn parse(file: &[u8]) -> Result<Trajectory, ParseError> {
    read(file, Conformations::First)
}

/// The same with every conformation of its residues.
pub fn parse_all(file: &[u8]) -> Result<Trajectory, ParseError> {
    read(file, Conformations::All)
}

fn read(file: &[u8], conformations: Conformations) -> Result<Trajectory, ParseError> {
    let refused = |why: String| error(0, why);
    let not_one = |why: &str| error(0, format!("not a BinaryCIF file: {why}"));
    let file = Value::read(file).map_err(|why| not_one(&why))?;
    let blocks = file.get("dataBlocks").and_then(Value::list);
    let block = blocks.and_then(<[_]>::first);
    let categories = block.and_then(|block| block.get("categories")?.list());
    let categories = categories.ok_or_else(|| not_one("it has no data block"))?;
    let mut entry = mmcif::Entry::new(conformations);
    for category in categories {
        let name = category.get("name").and_then(Value::text).unwrap_or("");
        let mut rows = Columns::new(name, category).map_err(refused)?;
        entry.take(name, &mut rows).map_err(in_row)?;
    }
    entry.finish().map_err(in_row)
}

/// An error at a row: there are no lines.
fn in_row(e: ParseError) -> ParseError {
    match e.line {
        0 => e,
        row => error(0, format!("row {row}: {}", e.message)),
    }
}

/// A category, its columns undone as they are asked for.
struct Columns<'f, 'a> {
    category: &'f str,
    /// Each column the file has: its name, and the rest of it.
    stored: Vec<(&'a str, &'f Value<'a>)>,
    rows: usize,
    read: Vec<Column<'a>>,
    /// Why a column that was asked for cannot be read.
    failed: Option<String>,
    /// The row it is at, from 1; 0 before the first.
    row: usize,
}

/// A column undone.
enum Column<'a> {
    Texts(Texts<'a>),
    Numbers {
        numbers: Numbers<'a>,
        mask: Option<Vec<i32>>,
    },
}

/// Texts, each kept once.
struct Texts<'a> {
    distinct: Vec<Cow<'a, str>>,
    /// The name of each, once it has been asked for.
    names: Vec<OnceCell<Name>>,
    /// Which of them each row has: [`MISSING`] for none.
    of: Vec<u32>,
}

const MISSING: u32 = u32::MAX;

/// Numbers, as the file has them or as they were made.
enum Numbers<'a> {
    /// Each in eight bytes, as a float.
    Stored(&'a [[u8; 8]]),
    Integers(Vec<i32>),
    Made(Vec<f64>),
}

impl Numbers<'_> {
    fn len(&self) -> usize {
        match self {
            Numbers::Stored(numbers) => numbers.len(),
            Numbers::Integers(numbers) => numbers.len(),
            Numbers::Made(numbers) => numbers.len(),
        }
    }

    fn at(&self, row: usize) -> f64 {
        match self {
            Numbers::Stored(numbers) => f64::from_le_bytes(numbers[row]),
            Numbers::Integers(numbers) => numbers[row].into(),
            Numbers::Made(numbers) => numbers[row],
        }
    }
}

impl<'f, 'a> Columns<'f, 'a> {
    fn new(category: &'f str, stored: &'f Value<'a>) -> Result<Columns<'f, 'a>, String> {
        let amiss = || format!("{category} is not as BinaryCIF has a category");
        let rows = stored.get("rowCount").and_then(Value::integer);
        let rows = rows.and_then(|rows| usize::try_from(rows).ok());
        let rows = rows.filter(|&rows| rows <= MOST_ROWS).ok_or_else(amiss)?;
        let columns = stored.get("columns").and_then(Value::list);
        let columns = columns.ok_or_else(amiss)?.iter();
        let named = columns.map(|column| Some((column.get("name")?.text()?, column)));
        Ok(Columns {
            category,
            stored: named.collect::<Option<_>>().ok_or_else(amiss)?,
            rows,
            read: Vec::new(),
            failed: None,
            row: 0,
        })
    }

    /// The place among those read of the column of `item`, undone by `undo`.
    fn column(
        &mut self,
        item: &str,
        undo: impl Fn(&'f Value<'a>, usize) -> Result<Column<'a>, String>,
    ) -> Option<usize> {
        let is_it = |(name, _): &&(&str, _)| name.eq_ignore_ascii_case(item);
        let (name, stored) = *self.stored.iter().find(is_it)?;
        match undo(stored, self.rows) {
            Ok(column) => self.read.push(column),
            Err(why) => {
                self.failed = Some(format!("{}.{name}: {why}", self.category));
                return None;
            }
        }
        Some(self.read.len() - 1)
    }
}

impl Rows for Columns<'_, '_> {
    fn items(&self) -> Vec<String> {
        let names = self
            .stored
            .iter()
            .map(|(name, _)| name.to_ascii_lowercase());
        names.collect()
    }

    fn texts(&mut self, item: &str) -> Option<usize> {
        self.column(item, |stored, rows| Ok(Column::Texts(texts(stored, rows)?)))
    }

    fn numbers(&mut self, item: &str) -> Option<usize> {
        self.column(item, numbers)
    }

    fn advance(&mut self) -> Result<bool, ParseError> {
        if let Some(why) = self.failed.take() {
            return Err(error(0, why));
        }
        let is_there = self.row < self.rows;
        self.row += usize::from(is_there);
        Ok(is_there)
    }

    fn text(&self, column: usize) -> Option<&str> {
        match &self.read[column] {
            Column::Texts(texts) => {
                let which = texts.of[self.row - 1] as usize;
                texts.distinct.get(which).map(AsRef::as_ref)
            }
            Column::Numbers { .. } => None,
        }
    }

    fn name(&self, column: usize) -> Option<Name> {
        match &self.read[column] {
            Column::Texts(texts) => {
                let which = texts.of[self.row - 1] as usize;
                let name = texts.names.get(which)?;
                Some(*name.get_or_init(|| Name::new(&texts.distinct[which])))
            }
            Column::Numbers { .. } => None,
        }
    }

    fn number(&self, column: usize) -> Option<f64> {
        match &self.read[column] {
            Column::Texts(_) => self.text(column)?.parse().ok(),
            Column::Numbers { numbers, mask } => {
                let is_there = mask.as_ref().is_none_or(|mask| mask[self.row - 1] == 0);
                is_there.then(|| numbers.at(self.row - 1))
            }
        }
    }

    fn said(&self, column: usize) -> String {
        let number = || self.number(column).map(|number| number.to_string());
        let said = self.text(column).map(String::from).or_else(number);
        said.unwrap_or_else(|| "?".into())
    }

    fn line(&self) -> usize {
        self.row
    }
}

/// What the steps of a column's data, undone, come to.
enum Undone<'a> {
    Numbers(Numbers<'a>),
    /// The texts there are, and which one each row has: none below 0.
    Texts(Vec<&'a str>, Vec<i32>),
}

/// The column `stored`, of so many rows, as numbers; one of texts as those.
fn numbers<'a>(stored: &Value<'a>, rows: usize) -> Result<Column<'a>, String> {
    let undone = undone(stored.get("data"), rows)?;
    Ok(match undone {
        Undone::Numbers(numbers) => Column::Numbers {
            numbers,
            mask: mask(stored, rows)?,
        },
        Undone::Texts(..) => Column::Texts(texts_of(undone, mask(stored, rows)?)?),
    })
}

/// The same as texts: a number as it is written.
fn texts<'a>(stored: &Value<'a>, rows: usize) -> Result<Texts<'a>, String> {
    texts_of(undone(stored.get("data"), rows)?, mask(stored, rows)?)
}

/// Which of the column's values are not there, unless all are: the ones that are not 0.
fn mask(stored: &Value, rows: usize) -> Result<Option<Vec<i32>>, String> {
    let mask = match stored.get("mask") {
        None | Some(Value::Other) => return Ok(None),
        mask => match undone(mask, rows)? {
            Undone::Numbers(Numbers::Integers(mask)) => mask,
            _ => return Err("its mask is not of integers".into()),
        },
    };
    Ok(mask.iter().any(|&m| m != 0).then_some(mask))
}

fn texts_of(undone: Undone, mask: Option<Vec<i32>>) -> Result<Texts, String> {
    let is_there = |row: usize| mask.as_ref().is_none_or(|mask| mask[row] == 0);
    let (distinct, of): (Vec<Cow<str>>, Vec<u32>) = match undone {
        Undone::Texts(distinct, of) => {
            let which = |(row, which): (usize, i32)| match u32::try_from(which) {
                Ok(which) if (which as usize) < distinct.len() => Ok(which),
                // (what is under the mask is whatever it is)
                Ok(_) if is_there(row) => Err(format!("row {}: there is no such text", row + 1)),
                _ => Ok(MISSING),
            };
            let of = of.into_iter().enumerate().map(which);
            let of = of.collect::<Result<_, _>>()?;
            (distinct.into_iter().map(Cow::Borrowed).collect(), of)
        }
        Undone::Numbers(Numbers::Integers(integers)) => {
            let mut places: HashMap<i32, u32> = HashMap::new();
            let mut distinct: Vec<Cow<str>> = Vec::new();
            // (mostly the one of the row before)
            let mut last = None;
            let of = integers.into_iter().map(|integer| match last {
                Some((before, place)) if before == integer => place,
                _ => {
                    let place = *places.entry(integer).or_insert_with(|| {
                        distinct.push(integer.to_string().into());
                        distinct.len() as u32 - 1
                    });
                    last = Some((integer, place));
                    place
                }
            });
            let of = of.collect();
            (distinct, of)
        }
        Undone::Numbers(numbers) => {
            let each = (0..numbers.len()).map(|row| numbers.at(row).to_string().into());
            (each.collect(), (0..numbers.len() as u32).collect())
        }
    };
    let missing = |(row, which)| if is_there(row) { which } else { MISSING };
    let of: Vec<u32> = match mask {
        None => of,
        Some(_) => of.into_iter().enumerate().map(missing).collect(),
    };
    Ok(Texts {
        names: distinct.iter().map(|_| OnceCell::new()).collect(),
        distinct,
        of,
    })
}

/// A column's data or its mask, its steps undone, of `rows`.
fn undone<'a>(data: Option<&Value<'a>>, rows: usize) -> Result<Undone<'a>, String> {
    let data = data.ok_or("it has no data")?;
    let bytes = data.get("data").and_then(Value::bytes);
    let steps = data.get("encoding").and_then(Value::list);
    let (Some(bytes), Some(steps)) = (bytes, steps) else {
        return Err("its data is not bytes and how they are encoded".into());
    };
    let undone = match steps {
        [texts] if kind(texts) == "StringArray" => undone_texts(texts, bytes)?,
        steps => Undone::Numbers(undone_numbers(steps, bytes)?),
    };
    let count = match &undone {
        Undone::Numbers(numbers) => numbers.len(),
        Undone::Texts(_, of) => of.len(),
    };
    match count == rows {
        true => Ok(undone),
        false => Err(format!(
            "it has {count} values, and its category {rows} rows"
        )),
    }
}

/// What a step is called.
fn kind<'a>(step: &Value<'a>) -> &'a str {
    step.get("kind").and_then(Value::text).unwrap_or("")
}

/// An integer that a step has to say of itself.
fn integer(step: &Value, name: &str) -> Result<i64, String> {
    let integer = step.get(name).and_then(Value::integer);
    integer.ok_or_else(|| format!("{} without {name}", kind(step)))
}

/// The same of any number.
fn number(step: &Value, name: &str) -> Result<f64, String> {
    let number = step.get(name).and_then(Value::number);
    number.ok_or_else(|| format!("{} without {name}", kind(step)))
}

/// How many values a step says it was made from.
fn size(step: &Value) -> Result<usize, String> {
    let size = usize::try_from(integer(step, "srcSize")?).ok();
    let size = size.filter(|&size| size <= MOST_ROWS);
    size.ok_or_else(|| format!("{} of more values than there can be", kind(step)))
}

/// The texts of a `StringArray`: one text of all the different ones end to end, where in it each
/// begins, and which of them each row has.
fn undone_texts<'a>(step: &Value<'a>, bytes: &'a [u8]) -> Result<Undone<'a>, String> {
    let integers = |steps: &str, bytes: &'a [u8]| {
        let steps = step.get(steps).and_then(Value::list).unwrap_or_default();
        match undone_numbers(steps, bytes)? {
            Numbers::Integers(integers) => Ok(integers),
            _ => Err(String::from("StringArray by what is not integers")),
        }
    };
    let of = integers("dataEncoding", bytes)?;
    let offsets = step.get("offsets").and_then(Value::bytes);
    let offsets = integers(
        "offsetEncoding",
        offsets.ok_or("StringArray without offsets")?,
    )?;
    let all = step.get("stringData").and_then(Value::text);
    let all = all.ok_or("StringArray without stringData")?;
    let is_ascii = all.is_ascii();
    // The offsets count UTF-16's units, as the first programs that wrote such files have them.
    let mut places = Vec::new();
    if !is_ascii {
        for (place, letter) in all.char_indices() {
            places.extend(std::iter::repeat_n(place, letter.len_utf16()));
        }
        places.push(all.len());
    }
    let place = |offset: i32| {
        let offset = usize::try_from(offset).ok()?;
        match is_ascii {
            true => Some(offset),
            false => places.get(offset).copied(),
        }
    };
    let text = |ends: &[i32]| all.get(place(ends[0])?..place(ends[1])?);
    let distinct = offsets.windows(2).map(text).collect::<Option<_>>();
    let distinct = distinct.ok_or("StringArray whose offsets are not in its text")?;
    Ok(Undone::Texts(distinct, of))
}

/// `bytes` with `steps` undone, from the last to the first.
fn undone_numbers<'a>(steps: &[Value], bytes: &'a [u8]) -> Result<Numbers<'a>, String> {
    let (stored, steps) = steps
        .split_last()
        .ok_or("it is not said how it is encoded")?;
    if kind(stored) != "ByteArray" {
        return Err(format!("{} with no ByteArray after it", kind(stored)));
    }
    let mut numbers = stored_numbers(integer(stored, "type")?, bytes)?;
    for step in steps.iter().rev() {
        let Numbers::Integers(integers) = numbers else {
            return Err(format!("{} of what is not integers", kind(step)));
        };
        numbers = match kind(step) {
            "IntegerPacking" => Numbers::Integers(unpacked(integers, step)?),
            "RunLength" => Numbers::Integers(run_out(&integers, size(step)?)?),
            "Delta" => {
                let mut last = integer(step, "origin")? as i32;
                let mut integers = integers;
                for integer in &mut integers {
                    last = last.wrapping_add(*integer);
                    *integer = last;
                }
                Numbers::Integers(integers)
            }
            // (divided, and not multiplied by what one is worth: 1234 thousandths are 1.234)
            "FixedPoint" => {
                let factor = number(step, "factor")?;
                let each = integers.into_iter().map(|i| f64::from(i) / factor);
                Numbers::Made(each.collect())
            }
            "IntervalQuantization" => {
                let [low, high] = [number(step, "min")?, number(step, "max")?];
                let one = (high - low) / (number(step, "numSteps")? - 1.0);
                let each = integers.into_iter().map(|i| low + f64::from(i) * one);
                Numbers::Made(each.collect())
            }
            other => return Err(format!("`{other}` is not an encoding BinaryCIF has")),
        };
    }
    Ok(numbers)
}

/// A `ByteArray`'s numbers, little-endian, of the type whose number is `kind`.
fn stored_numbers(kind: i64, bytes: &[u8]) -> Result<Numbers<'_>, String> {
    fn each<const N: usize, T>(bytes: &[u8], read: fn([u8; N]) -> T) -> Result<Vec<T>, String> {
        let (numbers, rest) = bytes.as_chunks::<N>();
        match rest.is_empty() {
            true => Ok(numbers.iter().copied().map(read).collect()),
            false => Err("ByteArray that ends within a number".into()),
        }
    }
    let integers = match kind {
        1 => each(bytes, |b| i8::from_le_bytes(b).into())?,
        2 => each(bytes, |b| i16::from_le_bytes(b).into())?,
        3 => each(bytes, i32::from_le_bytes)?,
        4 => each(bytes, |b| u8::from_le_bytes(b).into())?,
        5 => each(bytes, |b| u16::from_le_bytes(b).into())?,
        6 => {
            let large = each(bytes, |b| i32::try_from(u32::from_le_bytes(b)))?;
            let integers = large.into_iter().collect::<Result<_, _>>();
            integers.map_err(|_| "a number past two billion")?
        }
        32 => {
            return Ok(Numbers::Made(each(bytes, |b| {
                f32::from_le_bytes(b).into()
            })?))
        }
        33 => {
            return match bytes.as_chunks() {
                (numbers, []) => Ok(Numbers::Stored(numbers)),
                _ => Err("ByteArray that ends within a number".into()),
            }
        }
        _ => {
            return Err(format!(
                "ByteArray of type {kind}, which BinaryCIF does not have"
            ))
        }
    };
    Ok(Numbers::Integers(integers))
}

/// Integers of fewer bytes than they need: one that is the largest or the least there can be goes on in
/// the next.
fn unpacked(packed: Vec<i32>, step: &Value) -> Result<Vec<i32>, String> {
    let size = size(step)?;
    let is_unsigned = step.get("isUnsigned") == Some(&Value::Flag(true));
    let (high, low) = match (integer(step, "byteCount")?, is_unsigned) {
        (1, true) => (0xFF, None),
        (1, false) => (0x7F, Some(-0x80)),
        (2, true) => (0xFFFF, None),
        (2, false) => (0x7FFF, Some(-0x8000)),
        _ => return Err("IntegerPacking in neither one byte nor two".into()),
    };
    if packed.len() == size {
        return Ok(packed);
    }
    let mut unpacked = Vec::with_capacity(size.min(packed.len()));
    let mut sum = 0i32;
    for part in packed {
        sum = sum.wrapping_add(part);
        if part != high && Some(part) != low {
            unpacked.push(sum);
            sum = 0;
        }
    }
    match unpacked.len() == size {
        true => Ok(unpacked),
        false => Err(format!(
            "IntegerPacking of {} integers, not {size}",
            unpacked.len()
        )),
    }
}

/// Pairs of a number and how many times it comes, as so many.
fn run_out(pairs: &[i32], size: usize) -> Result<Vec<i32>, String> {
    let mut all = Vec::with_capacity(size);
    for pair in pairs.chunks(2) {
        let &[value, times] = pair else {
            return Err("RunLength of half a run".into());
        };
        let times = usize::try_from(times).unwrap_or(usize::MAX);
        if times > size - all.len() {
            return Err(format!("RunLength of more than its {size} values"));
        }
        all.resize(all.len() + times, value);
    }
    match all.len() == size {
        true => Ok(all),
        false => Err(format!("RunLength of {} values, not {size}", all.len())),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A value in MessagePack's bytes, as short as these tests need them.
    fn packed(value: &Value) -> Vec<u8> {
        let of = |kind: u8, count: usize| vec![kind | u8::try_from(count).expect("a few")];
        match value {
            Value::Other => vec![0xC0],
            Value::Flag(flag) => vec![0xC2 | u8::from(*flag)],
            Value::Integer(integer) => [vec![0xD3], integer.to_be_bytes().to_vec()].concat(),
            Value::Float(float) => [vec![0xCB], float.to_be_bytes().to_vec()].concat(),
            Value::Text(text) => {
                let length = u8::try_from(text.len()).expect("a short text");
                [&[0xD9, length], text.as_bytes()].concat()
            }
            Value::Bytes(bytes) => {
                let length = u8::try_from(bytes.len()).expect("a few bytes");
                [&[0xC4, length], *bytes].concat()
            }
            Value::List(list) => [of(0x90, list.len())]
                .into_iter()
                .chain(list.iter().map(packed))
                .collect::<Vec<_>>()
                .concat(),
            Value::Map(pairs) => {
                let each = pairs.iter().map(|(key, value)| {
                    let key = packed(&Value::Text(key));
                    [key, packed(value)].concat()
                });
                [of(0x80, pairs.len())]
                    .into_iter()
                    .chain(each)
                    .collect::<Vec<_>>()
                    .concat()
            }
        }
    }

    fn step<'a>(kind: &'a str, says: &[(&'a str, Value<'a>)]) -> Value<'a> {
        let kind = ("kind", Value::Text(kind));
        Value::Map([&[kind], says].concat())
    }

    fn byte_array<'a>(kind: i64) -> Value<'a> {
        step("ByteArray", &[("type", Value::Integer(kind))])
    }

    fn packing<'a>(count: i64, bytes: i64, is_unsigned: bool) -> Value<'a> {
        let says = [
            ("byteCount", Value::Integer(bytes)),
            ("isUnsigned", Value::Flag(is_unsigned)),
            ("srcSize", Value::Integer(count)),
        ];
        step("IntegerPacking", &says)
    }

    fn sized<'a>(kind: &'a str, count: i64) -> Value<'a> {
        step(kind, &[("srcSize", Value::Integer(count))])
    }

    fn data<'a>(bytes: &'a [u8], steps: Vec<Value<'a>>) -> Value<'a> {
        Value::Map(vec![
            ("data", Value::Bytes(bytes)),
            ("encoding", Value::List(steps)),
        ])
    }

    fn column<'a>(name: &'a str, data: Value<'a>, mask: Value<'a>) -> Value<'a> {
        Value::Map(vec![
            ("name", Value::Text(name)),
            ("data", data),
            ("mask", mask),
        ])
    }

    fn category<'a>(name: &'a str, rows: i64, columns: Vec<Value<'a>>) -> Value<'a> {
        Value::Map(vec![
            ("name", Value::Text(name)),
            ("rowCount", Value::Integer(rows)),
            ("columns", Value::List(columns)),
        ])
    }

    fn file(categories: Vec<Value>) -> Vec<u8> {
        let block = Value::Map(vec![
            ("header", Value::Text("X")),
            ("categories", Value::List(categories)),
        ]);
        packed(&Value::Map(vec![("dataBlocks", Value::List(vec![block]))]))
    }

    /// What a column of integers comes to.
    fn integers(bytes: &[u8], steps: Vec<Value>) -> Result<Vec<i32>, String> {
        match undone_numbers(&steps, bytes)? {
            Numbers::Integers(integers) => Ok(integers),
            _ => Err("not integers".into()),
        }
    }

    #[test]
    fn integers_are_undone_from_their_last_step_to_their_first() {
        let is = |bytes: &[u8], steps: Vec<Value>, want: &[i32]| {
            assert_eq!(integers(bytes, steps).as_deref(), Ok(want));
        };
        is(
            &[1, 0, 0, 0, 0xFF, 0xFF, 0xFF, 0xFF],
            vec![byte_array(3)],
            &[1, -1],
        );
        is(&[0xFE, 1], vec![byte_array(1)], &[-2, 1]);
        is(&[0xFE, 1], vec![byte_array(4)], &[254, 1]);
        is(&[0, 1, 0xFE, 0xFF], vec![byte_array(2)], &[256, -2]);
        is(&[0, 1, 0xFE, 0xFF], vec![byte_array(5)], &[256, 65534]);
        is(&[0, 1, 0, 0], vec![byte_array(6)], &[256]);
        is(
            &[1, 3, 5, 2],
            vec![sized("RunLength", 5), byte_array(4)],
            &[1, 1, 1, 5, 5],
        );
        let delta = step("Delta", &[("origin", Value::Integer(1000))]);
        is(
            &[0, 3, 0xFE],
            vec![delta, byte_array(1)],
            &[1000, 1003, 1001],
        );
        // One that is as large as can be goes on in the next, though that is nothing.
        is(
            &[1, 2, 127, 127, 1, 127, 0, 0x80, 0xFF],
            vec![packing(5, 1, false), byte_array(1)],
            &[1, 2, 255, 127, -129],
        );
        is(
            &[255, 1, 7],
            vec![packing(2, 1, true), byte_array(4)],
            &[256, 7],
        );

        let refused = |bytes: &[u8], steps: Vec<Value>, why: &str| {
            let e = integers(bytes, steps).expect_err(why);
            assert!(e.contains(why), "{e}");
        };
        refused(&[1, 2, 3], vec![byte_array(3)], "within a number");
        refused(&[1], vec![byte_array(7)], "type 7");
        refused(&[1], vec![], "not said");
        refused(&[1], vec![sized("RunLength", 1)], "no ByteArray");
        refused(
            &[1],
            vec![sized("RunLength", 1), byte_array(4)],
            "half a run",
        );
        refused(
            &[1, 9],
            vec![sized("RunLength", 5), byte_array(4)],
            "more than its 5",
        );
        refused(
            &[1, 2],
            vec![sized("RunLength", 5), byte_array(4)],
            "2 values, not 5",
        );
        refused(
            &[1, 2],
            vec![sized("RunLength", 1 << 40), byte_array(4)],
            "than there can be",
        );
        refused(&[1], vec![step("Zip", &[]), byte_array(4)], "`Zip`");
        refused(&[255; 4], vec![byte_array(6)], "two billion");
    }

    #[test]
    fn decimals_are_the_ones_their_digits_are() {
        let of = |bytes: &[u8], steps: Vec<Value>| {
            let numbers = undone_numbers(&steps, bytes).expect("they are numbers");
            (0..numbers.len())
                .map(|k| numbers.at(k))
                .collect::<Vec<_>>()
        };
        let thousandths = step("FixedPoint", &[("factor", Value::Float(1000.0))]);
        let each = (-4321i32..4321).step_by(7);
        let bytes: Vec<u8> = each.clone().flat_map(i32::to_le_bytes).collect();
        let want: Vec<f64> = each
            .map(|i| format!("{i}e-3").parse().expect("a number"))
            .collect();
        assert_eq!(of(&bytes, vec![thousandths, byte_array(3)]), want);
        assert_eq!(of(&1.25f64.to_le_bytes(), vec![byte_array(33)]), [1.25]);
        assert_eq!(of(&1.25f32.to_le_bytes(), vec![byte_array(32)]), [1.25]);
        let says = [
            ("min", Value::Integer(1)),
            ("max", Value::Integer(2)),
            ("numSteps", Value::Integer(5)),
        ];
        let steps = vec![step("IntervalQuantization", &says), byte_array(4)];
        assert_eq!(of(&[0, 1, 4], steps), [1.0, 1.25, 2.0]);
    }

    /// Two atoms and a third whose place is under the mask, or not.
    fn atoms(mask: &[u8]) -> Vec<u8> {
        let texts = |all: &'static str, offsets: &'static [u8], of: &'static [u8]| {
            let says = [
                ("dataEncoding", Value::List(vec![byte_array(1)])),
                ("stringData", Value::Text(all)),
                ("offsetEncoding", Value::List(vec![byte_array(4)])),
                ("offsets", Value::Bytes(offsets)),
            ];
            data(of, vec![step("StringArray", &says)])
        };
        let place = |mask| {
            let tenths = step("FixedPoint", &[("factor", Value::Integer(10))]);
            data(mask, vec![tenths, byte_array(1)])
        };
        let there = || Value::Other;
        let masked = |mask| data(mask, vec![byte_array(4)]);
        file(vec![
            category(
                "_struct",
                1,
                // (in UTF-16's units: the first letter is one, and two bytes here)
                vec![column("title", texts("Öab c", &[0, 2, 5], &[1]), there())],
            ),
            category(
                "_atom_site",
                3,
                vec![
                    column("type_symbol", texts("CO", &[0, 1, 2], &[0, 1, 0]), there()),
                    column(
                        "label_atom_id",
                        texts("C1O", &[0, 2, 3], &[0, 1, 0]),
                        there(),
                    ),
                    column(
                        "auth_seq_id",
                        data(&[7, 7, 8], vec![byte_array(1)]),
                        there(),
                    ),
                    // (what is under a mask is whatever it is)
                    column(
                        "label_alt_id",
                        texts("", &[0], &[0, 0, 0]),
                        masked(&[1, 1, 2]),
                    ),
                    column("Cartn_x", place(&[5, 15, 25]), masked(mask)),
                    column("Cartn_y", place(&[0, 0, 0]), there()),
                    column("Cartn_z", place(&[0xFF, 0, 0]), there()),
                ],
            ),
        ])
    }

    #[test]
    fn a_small_file_s_texts_numbers_and_what_it_has_not() {
        let t = parse(&atoms(&[0, 0, 0])).expect("it reads");
        let names: Vec<String> = t
            .labels
            .iter()
            .map(|l| format!("{}{}", l.name, l.number))
            .collect();
        assert_eq!(names, ["C17", "O7", "C18"]);
        let frame = t.frames.at(0);
        assert_eq!(frame.comment, "b c");
        assert_eq!(frame.positions[0], [0.5, 0.0, -0.1]);
        assert_eq!(frame.positions[2], [2.5, 0.0, 0.0]);

        let e = parse(&atoms(&[0, 0, 2])).expect_err("an atom that is nowhere");
        assert_eq!(e.to_string(), "row 3: Cartn_x is `?`, not a coordinate");
        let e = parse(&atoms(&[0, 0])).expect_err("a mask of other rows");
        assert_eq!(
            e.to_string(),
            "_atom_site.Cartn_x: it has 2 values, and its category 3 rows"
        );
        assert!(parse(b"data_x").is_err_and(|e| e.message.contains("not a BinaryCIF file")));
        let empty = parse(&file(Vec::new())).expect_err("it has no atoms");
        assert_eq!(empty.line, 0);
    }

    #[test]
    fn a_damaged_file_is_refused_or_read_and_never_a_panic() {
        let whole = atoms(&[0, 0, 0]);
        for end in 0..whole.len() {
            assert!(parse(&whole[..end]).is_err(), "cut at {end}");
        }
        for at in 0..whole.len() {
            for with in [0x00, 0x01, 0x7F, 0x80, 0xC0, 0xDF, 0xFF] {
                let mut other = whole.clone();
                other[at] = with;
                parse(&other).ok();
            }
        }
    }
}
