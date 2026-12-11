//! A short text that many atoms share: an atom's name, its residue's, its residue's number, its
//! chain. A file of two million atoms has a few dozen different atom names, so each text is kept once
//! for the whole program, and a [`Name`] is which one it is: four bytes, copied and compared as a
//! number, and read as the text it stands for.
//!
//! What was kept once is kept until the program ends: the different texts of a file come to a few
//! kilobytes, and those of the next one are mostly the same.

use std::cell::Cell;
use std::cmp::Ordering;
use std::collections::HashMap;
use std::fmt;
use std::ops::Deref;
use std::sync::{LazyLock, Mutex, OnceLock, PoisonError};

/// A text kept once for all that have it. Reads as a `&str`; made from one with `into`.
#[derive(Clone, Copy, Default, PartialEq, Eq, Hash)]
pub struct Name(u32);

/// The texts by their names' numbers: the first 1024, the next 2048, the next 4096… so that none is
/// ever moved, and one is read without waiting for a thread that adds another.
static TEXTS: [OnceLock<Box<[OnceLock<&'static str>]>>; 23] = [const { OnceLock::new() }; 23];

/// How many texts the first part of [`TEXTS`] holds.
const FIRST: u32 = 1024;

/// Each text's number, and so how many there are. The empty one is [`Name::default`]'s.
static NUMBERS: LazyLock<Mutex<HashMap<&'static str, u32>>> =
    LazyLock::new(|| Mutex::new(HashMap::from([("", 0)])));

thread_local! {
    /// Names this thread made lately, each at the place its text gives it ([`lately`]): a file says the
    /// same few again and again, and threads that read files beside one another need not wait for
    /// [`NUMBERS`] each time.
    static LATELY: [Cell<Name>; 256] = const { [const { Cell::new(Name(0)) }; 256] };
}

/// Where in [`LATELY`] the name of `text` is, if it is there.
fn lately(text: &str) -> usize {
    let mixed = text.bytes().fold(0u32, |mixed, byte| {
        (mixed ^ u32::from(byte)).wrapping_mul(0x0100_0193)
    });
    (mixed ^ (mixed >> 16)) as usize % 256
}

/// Which part of [`TEXTS`] the text of `number` is in, and where in it.
fn place(number: u32) -> (usize, usize) {
    let from_first = u64::from(number) + u64::from(FIRST);
    let part = from_first.ilog2() - FIRST.ilog2();
    let place = from_first - (u64::from(FIRST) << part);
    (part as usize, place as usize)
}

impl Name {
    /// The name of `text`.
    pub fn new(text: &str) -> Name {
        LATELY.with(|names| {
            let at = &names[lately(text)];
            if at.get() != *text {
                at.set(Name::of_all(text));
            }
            at.get()
        })
    }

    /// The name of `text` among those of every thread.
    fn of_all(text: &str) -> Name {
        // (a thread that panicked while it held this left a map that is whole)
        let mut numbers = NUMBERS.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some(&number) = numbers.get(text) {
            return Name(number);
        }
        let number = u32::try_from(numbers.len()).expect("fewer than four billion names");
        let text: &'static str = Box::leak(text.into());
        let (part, place) = place(number);
        let texts = TEXTS[part].get_or_init(|| {
            let size = (FIRST as usize) << part;
            (0..size).map(|_| OnceLock::new()).collect()
        });
        texts[place]
            .set(text)
            .expect("a number is given to one text");
        numbers.insert(text, number);
        Name(number)
    }

    /// The text.
    pub fn as_str(&self) -> &'static str {
        if self.0 == 0 {
            return "";
        }
        let (part, place) = place(self.0);
        let texts = TEXTS[part].get();
        texts
            .and_then(|texts| texts[place].get())
            .expect("a name's text is kept before the name is made")
    }
}

impl Deref for Name {
    type Target = str;

    fn deref(&self) -> &str {
        self.as_str()
    }
}

impl From<&str> for Name {
    fn from(text: &str) -> Name {
        Name::new(text)
    }
}

impl From<String> for Name {
    fn from(text: String) -> Name {
        Name::new(&text)
    }
}

impl AsRef<str> for Name {
    fn as_ref(&self) -> &str {
        self
    }
}

impl PartialEq<str> for Name {
    fn eq(&self, other: &str) -> bool {
        self.as_str() == other
    }
}

impl PartialEq<&str> for Name {
    fn eq(&self, other: &&str) -> bool {
        self.as_str() == *other
    }
}

impl PartialOrd for Name {
    fn partial_cmp(&self, other: &Name) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Name {
    /// As their texts are.
    fn cmp(&self, other: &Name) -> Ordering {
        self.as_str().cmp(other.as_str())
    }
}

impl fmt::Display for Name {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(self.as_str(), f)
    }
}

impl fmt::Debug for Name {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Debug::fmt(self.as_str(), f)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_text_has_one_name_and_a_name_its_text() {
        let ca = Name::new("CA");
        assert_eq!(ca, Name::from("CA".to_string()));
        assert_ne!(ca, Name::new("CB"));
        assert_eq!(ca, "CA");
        assert_eq!(format!("{ca} {ca:?} {ca:>4}"), "CA \"CA\"   CA");
        assert!(ca.starts_with('C'));
        assert_eq!((Name::default(), Name::default().as_str()), ("".into(), ""));
        // In the order of their texts, whichever was met first.
        let (z, a) = (Name::new("name test Z"), Name::new("name test A"));
        assert!(a < z);
        assert_eq!(std::mem::size_of::<Name>(), 4);
    }

    #[test]
    fn threads_that_meet_the_same_texts_give_them_the_same_names() {
        let text = |i: u32| format!("name test {i}");
        let names = || (0..5000).map(|i| Name::new(&text(i))).collect::<Vec<_>>();
        let of_each: Vec<Vec<Name>> = std::thread::scope(|scope| {
            let threads: Vec<_> = (0..4).map(|_| scope.spawn(names)).collect();
            threads.into_iter().map(|t| t.join().unwrap()).collect()
        });
        for of_one in &of_each {
            assert_eq!(of_one, &of_each[0]);
            assert!((0..).zip(of_one).all(|(i, name)| *name == *text(i)));
        }
    }

    #[test]
    fn every_number_has_one_place() {
        assert_eq!((place(0), place(1023)), ((0, 0), (0, 1023)));
        assert_eq!((place(1024), place(3071)), ((1, 0), (1, 2047)));
        assert_eq!(place(3072), (2, 0));
        let (part, at) = place(u32::MAX);
        assert_eq!(part, TEXTS.len() - 1);
        assert!(at < (FIRST as usize) << part);
    }
}
