//! MessagePack (<https://github.com/msgpack/msgpack/blob/master/spec.md>), which a BinaryCIF file is
//! written in: numbers, texts, bytes, lists and maps, each after a byte that says which it is. Texts and
//! bytes are borrowed from the file.

/// A value.
#[derive(Clone, Debug, PartialEq)]
pub(super) enum Value<'a> {
    /// Nothing, or what programs add of their own, which is not read.
    Other,
    Flag(bool),
    Integer(i64),
    Float(f64),
    Text(&'a str),
    Bytes(&'a [u8]),
    List(Vec<Value<'a>>),
    Map(Vec<(&'a str, Value<'a>)>),
}

/// How many lists and maps there can be in one another: a file that has more is not believed.
const DEEPEST: usize = 32;

impl<'a> Value<'a> {
    /// The value `bytes` begin with.
    pub fn read(bytes: &'a [u8]) -> Result<Value<'a>, String> {
        Reader { rest: bytes }.value(DEEPEST)
    }

    /// What a map has under `key`; `None` in anything else.
    pub fn get(&self, key: &str) -> Option<&Value<'a>> {
        match self {
            Value::Map(pairs) => Some(&pairs.iter().find(|(k, _)| *k == key)?.1),
            _ => None,
        }
    }

    pub fn text(&self) -> Option<&'a str> {
        match *self {
            Value::Text(text) => Some(text),
            _ => None,
        }
    }

    pub fn bytes(&self) -> Option<&'a [u8]> {
        match *self {
            Value::Bytes(bytes) => Some(bytes),
            _ => None,
        }
    }

    pub fn list(&self) -> Option<&[Value<'a>]> {
        match self {
            Value::List(list) => Some(list),
            _ => None,
        }
    }

    pub fn integer(&self) -> Option<i64> {
        match *self {
            Value::Integer(integer) => Some(integer),
            // (a program whose numbers are all of one kind may write a count as `12.0`)
            Value::Float(float) if float.fract() == 0.0 && float.abs() < 1e15 => Some(float as i64),
            _ => None,
        }
    }

    pub fn number(&self) -> Option<f64> {
        match *self {
            Value::Integer(integer) => Some(integer as f64),
            Value::Float(float) => Some(float),
            _ => None,
        }
    }
}

struct Reader<'a> {
    rest: &'a [u8],
}

impl<'a> Reader<'a> {
    fn take(&mut self, count: usize) -> Result<&'a [u8], String> {
        let (taken, rest) = self
            .rest
            .split_at_checked(count)
            .ok_or("it ends too soon")?;
        self.rest = rest;
        Ok(taken)
    }

    /// The next `N` bytes as they are.
    fn exactly<const N: usize>(&mut self) -> Result<[u8; N], String> {
        Ok(self.take(N)?.try_into().expect("as many as were asked for"))
    }

    /// A number without a sign, of so many bytes, the largest first.
    fn unsigned(&mut self, bytes: usize) -> Result<u64, String> {
        let bytes = self.take(bytes)?.iter();
        Ok(bytes.fold(0, |number, &byte| number << 8 | u64::from(byte)))
    }

    /// The same of something's length.
    fn length(&mut self, bytes: usize) -> Result<usize, String> {
        usize::try_from(self.unsigned(bytes)?).map_err(|e| e.to_string())
    }

    /// The same of a number with a sign.
    fn signed(&mut self, bytes: usize) -> Result<Value<'a>, String> {
        let unused = 64 - 8 * bytes as u32;
        let number = self.unsigned(bytes)? as i64;
        Ok(Value::Integer(number << unused >> unused))
    }

    fn text(&mut self, length: usize) -> Result<Value<'a>, String> {
        let text = std::str::from_utf8(self.take(length)?);
        text.map(Value::Text).map_err(|e| e.to_string())
    }

    /// So many values; `deeper` is how many lists there can still be in one another.
    fn list(&mut self, count: usize, deeper: usize) -> Result<Value<'a>, String> {
        let deeper = self.can_hold(count, deeper)?;
        let values = (0..count).map(|_| self.value(deeper));
        Ok(Value::List(values.collect::<Result<_, _>>()?))
    }

    fn map(&mut self, count: usize, deeper: usize) -> Result<Value<'a>, String> {
        let deeper = self.can_hold(count, deeper)?;
        let pairs = (0..count).map(|_| {
            let key = self.value(0)?.text().ok_or("a key that is not a text")?;
            Ok((key, self.value(deeper)?))
        });
        Ok(Value::Map(pairs.collect::<Result<_, String>>()?))
    }

    /// Whether there can be so many values in what is left, a byte each at least; and how many lists
    /// there can be in one another in them.
    fn can_hold(&self, count: usize, deeper: usize) -> Result<usize, String> {
        if count > self.rest.len() {
            return Err("it ends too soon".into());
        }
        deeper
            .checked_sub(1)
            .ok_or_else(|| "too many lists in one another".into())
    }

    fn value(&mut self, deeper: usize) -> Result<Value<'a>, String> {
        let [first] = self.exactly()?;
        // How many bytes the length or the number takes, of the kinds that come in several sizes.
        let sized = |from: u8| 1 << (first - from);
        Ok(match first {
            0x00..=0x7F => Value::Integer(first.into()),
            0x80..=0x8F => self.map(usize::from(first & 0x0F), deeper)?,
            0x90..=0x9F => self.list(usize::from(first & 0x0F), deeper)?,
            0xA0..=0xBF => self.text(usize::from(first & 0x1F))?,
            0xC0 | 0xC1 => Value::Other,
            0xC2 | 0xC3 => Value::Flag(first == 0xC3),
            0xC4..=0xC6 => {
                let length = self.length(sized(0xC4))?;
                Value::Bytes(self.take(length)?)
            }
            // (a kind of the program's own: its length, then the kind, then it)
            0xC7..=0xC9 => {
                let length = self.length(sized(0xC7))?;
                self.take(1)?;
                self.take(length)?;
                Value::Other
            }
            0xCA => Value::Float(f32::from_be_bytes(self.exactly()?).into()),
            0xCB => Value::Float(f64::from_be_bytes(self.exactly()?)),
            0xCC..=0xCF => {
                let number = self.unsigned(sized(0xCC))?;
                i64::try_from(number).map_or(Value::Float(number as f64), Value::Integer)
            }
            0xD0..=0xD3 => self.signed(sized(0xD0))?,
            0xD4..=0xD8 => {
                self.take(1 + sized(0xD4))?;
                Value::Other
            }
            0xD9..=0xDB => {
                let length = self.length(sized(0xD9))?;
                self.text(length)?
            }
            0xDC | 0xDD => {
                let count = self.length(2 * sized(0xDC))?;
                self.list(count, deeper)?
            }
            0xDE | 0xDF => {
                let count = self.length(2 * sized(0xDE))?;
                self.map(count, deeper)?
            }
            0xE0..=0xFF => Value::Integer((first as i8).into()),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn each_kind_of_value_is_read_by_its_first_byte() {
        let of = |bytes: &[u8]| Value::read(bytes).map(|v| format!("{v:?}"));
        let is =
            |bytes: &[u8], value: Value| assert_eq!(Value::read(bytes), Ok(value), "{bytes:?}");
        is(&[0x07], Value::Integer(7));
        is(&[0xFF], Value::Integer(-1));
        is(&[0xE0], Value::Integer(-32));
        is(&[0xCC, 200], Value::Integer(200));
        is(&[0xCD, 1, 0], Value::Integer(256));
        is(&[0xD0, 0x80], Value::Integer(-128));
        is(&[0xD1, 0xFF, 0xFE], Value::Integer(-2));
        is(&[0xD2, 0, 0, 1, 0], Value::Integer(256));
        is(
            &[0xD3, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFD],
            Value::Integer(-3),
        );
        is(&[0xCA, 0x3F, 0xC0, 0, 0], Value::Float(1.5));
        is(&[0xCB, 0xC0, 0, 0, 0, 0, 0, 0, 0], Value::Float(-2.0));
        is(&[0xA2, b'a', b'b'], Value::Text("ab"));
        is(&[0xD9, 1, b'a'], Value::Text("a"));
        is(&[0xC5, 0, 2, 8, 9], Value::Bytes(&[8, 9]));
        is(&[0xC0], Value::Other);
        is(
            &[0x92, 1, 0xC3],
            Value::List(vec![Value::Integer(1), Value::Flag(true)]),
        );
        is(&[0xDC, 0, 1, 5], Value::List(vec![Value::Integer(5)]));
        // What a program adds of its own is passed over, and what is after it is read.
        is(
            &[0x93, 0xD4, 1, 2, 0xC7, 2, 1, 8, 9, 5],
            Value::List(vec![Value::Other, Value::Other, Value::Integer(5)]),
        );
        let map = Value::read(&[0x82, 0xA1, b'a', 1, 0xA1, b'b', 0xA1, b'c']).expect("a map");
        assert_eq!(map.get("a").and_then(Value::integer), Some(1));
        assert_eq!(map.get("b").and_then(Value::text), Some("c"));
        assert_eq!(map.get("c"), None);

        // Cut short, or saying it has more than there is; or lists without an end.
        for bytes in [
            &[][..],
            &[0xA3, b'a'],
            &[0xCB, 0],
            &[0xDD, 255, 255, 255, 255, 1],
        ] {
            assert_eq!(of(bytes), Err("it ends too soon".into()), "{bytes:?}");
        }
        assert!(of(&[0x81, 1, 1]).unwrap_err().contains("key"));
        assert!(of(&[0x91; 1000]).unwrap_err().contains("one another"));
    }
}
