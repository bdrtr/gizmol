//! What comes after a command's word, read: words, quoted or not, numbers, selections, changes to a
//! part, sizes; and a line's remark left out.

use gizmol_core::solid;
use gizmol_core::writing::Format;

use super::writing::written;
use super::*;

/// The action the words `first` and `rest` are, if they are one's.
pub(super) fn read_action(first: &str, rest: &str) -> Option<Action> {
    let named = |name: &str| name.to_ascii_lowercase().replace('-', " ");
    let of = |action: &Action| {
        let text = action.command();
        let (word, after) = text.split_once(' ').unwrap_or((text.as_str(), ""));
        word == first && named(after) == named(rest)
    };
    // A style and a colouring by any of their names.
    match first {
        "style" => Style::named(rest).map(Action::Style),
        "colour" => Colouring::named(rest).map(Action::Colour),
        _ => None,
    }
    .or_else(|| Action::every().into_iter().find(of))
}

/// `line` without the remark in it: all of one that begins with `#`, and what is behind a command from a `#`
/// with a blank on either side. (`#120` is an atom, and what is in quotation marks a name.)
pub(super) fn without_remark(line: &str) -> &str {
    if line.starts_with('#') {
        return "";
    }
    let (mut in_quotes, mut after_blank) = (false, false);
    for (at, c) in line.char_indices() {
        let is_followed = || line[at + 1..].starts_with(|next: char| !next.is_whitespace());
        match c {
            '"' => in_quotes = !in_quotes,
            '#' if after_blank && !in_quotes && !is_followed() => return line[..at].trim_end(),
            _ => {}
        }
        after_blank = c.is_whitespace();
    }
    line
}

/// `text` cut at its blanks, but for those in quotation marks; a mark in those, or a `\`, has a `\`
/// before it.
pub(super) fn split(text: &str) -> Result<Vec<String>, String> {
    let mut words = Vec::new();
    let mut word: Option<String> = None;
    let mut letters = text.chars();
    while let Some(c) = letters.next() {
        match c {
            '"' => {
                let word = word.get_or_insert_default();
                loop {
                    match letters.next().ok_or("a quotation mark is not closed")? {
                        '"' => break,
                        // (of a path on Windows it is a part)
                        '\\' if matches!(letters.as_str().chars().next(), Some('"' | '\\')) => {
                            word.extend(letters.next())
                        }
                        c => word.push(c),
                    }
                }
            }
            c if c.is_whitespace() => words.extend(word.take()),
            c => word.get_or_insert_default().push(c),
        }
    }
    words.extend(word);
    Ok(words)
}

pub(super) fn some_words(text: &str) -> Result<Vec<String>, String> {
    let words = split(text)?;
    match words.is_empty() {
        true => Err("give a file, or an identifier such as 4hhb".into()),
        false => Ok(words),
    }
}

/// The one word `text` is: one with blanks in it has quotation marks round it.
pub(super) fn one_word(text: &str) -> Result<String, String> {
    let mut words = split(text)?;
    match words.len() {
        1 => Ok(words.remove(0)),
        _ => Err("give one name, in quotation marks if it has blanks in it".into()),
    }
}

pub(super) fn selection(text: &str) -> Result<Selection, String> {
    Selection::parse(text).map_err(|e| e.to_string())
}

/// A table of values, as `scores.csv column grade from 1 to 9` says it.
pub fn read_values(text: &str) -> Result<Given, String> {
    let words = split(text)?;
    let words: Vec<&str> = words.iter().map(String::as_str).collect();
    let [file, rest @ ..] = &words[..] else {
        return Err("give the table's file".into());
    };
    let (column, rest) = match rest {
        ["column", name, rest @ ..] => (Some(name.to_string()), rest),
        rest => (None, rest),
    };
    let end = |text: &str| number(text, f32::MIN..=f32::MAX);
    let ends = match rest {
        [] => None,
        ["from", first, "to", last] => Some([end(first)?, end(last)?]),
        _ => {
            return Err(
                "after the file come its column and the ends of the colours: \
                        column NAME from LOW to HIGH"
                    .into(),
            )
        }
    };
    Ok(Given {
        file: file.into(),
        column,
        ends,
    })
}

/// What a run's clusters are by, and within what distance, as `chain A within 2`.
pub fn grouping(text: &str) -> Result<Grouping, String> {
    let is_distance = |text: &str| {
        text.trim()
            .trim_end_matches('Å')
            .trim_end()
            .parse::<f64>()
            .ok()
    };
    let (of, within) = match text.rsplit_once(" within ") {
        // (or that is of the selection, `residues within 5 of ligand`)
        Some((of, within)) if is_distance(within).is_some() => (of, is_distance(within)),
        _ => (text, None),
    };
    if within.is_some_and(|within| !(within > 0.0 && within.is_finite())) {
        return Err("a cluster is within more than 0 Å".into());
    }
    Ok(Grouping {
        of: selection(of)?,
        within,
    })
}

/// The two parts of an interface, as `chain A with chain B`.
pub(super) fn pair(text: &str) -> Result<(Selection, Selection), String> {
    let (first, second) = text
        .rsplit_once(" with ")
        .ok_or("say both: chain A with chain B")?;
    Ok((selection(first.trim())?, selection(second.trim())?))
}

/// What an area is of, and what is beside it.
pub(super) fn bare(text: &str) -> Result<Bare, String> {
    let (of, beside) = match text.rsplit_once(" beside ") {
        Some((of, beside)) => (of, Some(selection(beside)?)),
        None => (text, None),
    };
    Ok(Bare {
        of: selection(of)?,
        beside,
    })
}

/// The table `of` says it is of, and the file it goes into.
pub(super) fn read_table(
    rest: &str,
    of: fn(&str) -> Result<Table, String>,
) -> Result<Command, String> {
    let (what, out) = match rest.rsplit_once(" into ") {
        Some((what, out)) => (what.trim(), Some(PathBuf::from(one_word(out)?))),
        None => (rest, None),
    };
    Ok(Command::Table(of(what)?, out))
}

/// What is written, and the file it goes into, whose name says as what.
pub(super) fn read_write(rest: &str) -> Result<Command, String> {
    let (of, out) = rest
        .rsplit_once(" into ")
        .ok_or("say the file it goes into: into FILE.pdb or .cif")?;
    let out = PathBuf::from(one_word(out)?);
    match Format::of(&out) {
        Some(_) => Ok(Command::Write(selection(of.trim())?, out)),
        None => Err(format!("{}: give a .pdb or a .cif", out.display())),
    }
}

/// The file the way from each structure to the next goes into, and how many steps that has if it is said.
pub(super) fn read_morph(rest: &str) -> Result<Command, String> {
    let rest = rest.strip_prefix("into ");
    let rest = rest.ok_or("say the file it goes into: into FILE.pdb or .cif")?;
    let words = split(rest)?;
    let (out, steps) = match &words[..] {
        [out] => (out, morph::USUAL),
        [out, with, steps, of] if with == "with" && of == "steps" => {
            let count = steps.parse().ok().filter(|count| *count > 0);
            (
                out,
                count.ok_or_else(|| format!("{steps} is no number of steps"))?,
            )
        }
        _ => return Err("into FILE.pdb, and after it as in: with 60 steps".into()),
    };
    let out = PathBuf::from(out);
    match Format::of(&out) {
        Some(_) => Ok(Command::Morph(out, steps)),
        None => Err(format!("{}: give a .pdb or a .cif", out.display())),
    }
}

/// What is counted through the run, the file its density goes into, and how wide the cells are if it is said:
/// as the command that `made` makes of them.
pub(super) fn read_density(
    rest: &str,
    made: fn(Selection, PathBuf, f64) -> Command,
) -> Result<Command, String> {
    let (of, after) = rest
        .rsplit_once(" into ")
        .ok_or("say the file it goes into: into FILE.dx")?;
    let words = split(after)?;
    let (out, cell) = match &words[..] {
        [out] => (out, density::USUAL),
        [out, with, cells, of, wide] if with == "with" && cells == "cells" && of == "of" => {
            let cell = wide.trim_end_matches('Å').parse::<f64>();
            (out, cell.map_err(|_| format!("{wide} is no width, in Å"))?)
        }
        _ => return Err("into FILE.dx, and after it as in: with cells of 0.5".into()),
    };
    Counts::new(cell)?;
    let out = PathBuf::from(out);
    match crate::writing::is_map(&out) {
        true => Ok(made(selection(of.trim())?, out, cell)),
        false => Err(format!("{}: give a .dx", out.display())),
    }
}

/// What a run's motions are by, and which of them is drawn as arrows if one is, from 0: `protein with mode 1`.
pub fn swayed(text: &str) -> Result<(Selection, Option<usize>), String> {
    let (by, mode) = match text.rsplit_once(" with mode ") {
        Some((by, number)) => {
            let number: usize = number
                .trim()
                .parse()
                .map_err(|_| format!("{number} is no number of a motion"))?;
            (
                by,
                Some(
                    number
                        .checked_sub(1)
                        .ok_or("the motions are numbered from 1")?,
                ),
            )
        }
        None => (text, None),
    };
    Ok((selection(by)?, mode))
}

/// Which of a run's motions, by what, the file its frames go into, and in how many steps if that is said.
pub(super) fn read_mode(rest: &str) -> Result<Command, String> {
    let wrong = "say which and of what: mode 1 of SELECTION into FILE.pdb";
    let (number, rest) = rest.split_once(" of ").ok_or(wrong)?;
    let number: usize = number.trim().parse().map_err(|_| wrong)?;
    let mode = number
        .checked_sub(1)
        .ok_or("the motions are numbered from 1")?;
    let (of, after) = rest
        .rsplit_once(" into ")
        .ok_or("say the file it goes into: into FILE.pdb or .cif")?;
    let words = split(after)?;
    let (out, steps) = match &words[..] {
        [out] => (out, crate::view::STEPS),
        [out, with, steps, of] if with == "with" && of == "steps" => {
            let count = steps.parse().ok().filter(|count| *count > 0);
            (
                out,
                count.ok_or_else(|| format!("{steps} is no number of steps"))?,
            )
        }
        _ => return Err("into FILE.pdb, and after it as in: with 20 steps".into()),
    };
    let out = PathBuf::from(out);
    match Format::of(&out) {
        Some(_) => Ok(Command::Mode(mode, selection(of.trim())?, out, steps)),
        None => Err(format!("{}: give a .pdb or a .cif", out.display())),
    }
}

/// The file what is drawn is written into, whose name says as what.
pub(super) fn read_export(rest: &str) -> Result<Command, String> {
    let out = PathBuf::from(one_word(rest)?);
    match solid::Format::of(&out) {
        Some(_) => Ok(Command::Model(out)),
        None => Err(format!("{}: give a .glb or an .stl", out.display())),
    }
}

pub(super) fn alone(rest: &str, command: Command) -> Result<Command, String> {
    match rest {
        "" => Ok(command),
        _ => Err("nothing comes after it".into()),
    }
}

pub(super) fn turn(action: Action, rest: &str) -> Result<Command, String> {
    match rest {
        "on" => Ok(Command::Turn(action, true)),
        "off" => Ok(Command::Turn(action, false)),
        _ => Err("give on or off".into()),
    }
}

/// A part for `role`, of what `rest` says; or of nothing, none of that `kind`.
pub(super) fn have(rest: &str, role: Role, kind: Kind) -> Result<Command, String> {
    match rest {
        "nothing" => Ok(Command::HaveNone(kind)),
        rest => Ok(Command::Have(selection(rest)?, role)),
    }
}

/// A number in `range`.
pub(super) fn number(text: &str, range: std::ops::RangeInclusive<f32>) -> Result<f32, String> {
    let number = text.parse().ok().filter(|n| range.contains(n));
    let (least, most) = (range.start(), range.end());
    number.ok_or_else(|| format!("{text}: give a number from {least} to {most}"))
}

pub(super) fn over_zero(text: &str) -> Result<f64, String> {
    let number = text.parse::<f64>().ok();
    let number = number.filter(|v| v.is_finite() && *v > 0.0);
    number.ok_or_else(|| format!("{text}: give a number over 0"))
}

/// A number counted from 1, from 0.
pub(super) fn from_one(text: &str) -> Result<usize, String> {
    let number = text.parse::<usize>().ok();
    let number = number.and_then(|number| number.checked_sub(1));
    number.ok_or_else(|| format!("{text}: give a number, from 1"))
}

/// `2 off`: the number, from 0, and what is done to the thing that has it.
pub(super) fn numbered(rest: &str) -> Result<(usize, Change), String> {
    let (number, change) = rest.split_once(char::is_whitespace).unwrap_or((rest, ""));
    Ok((from_one(number)?, read_change(change.trim())?))
}

fn read_change(text: &str) -> Result<Change, String> {
    let (first, rest) = text.split_once(char::is_whitespace).unwrap_or((text, ""));
    let rest = rest.trim();
    let seconds = |rest: &str| number(rest, 0.0..=3600.0);
    match (first, rest) {
        ("on", "") => Ok(Change::On(true)),
        ("off", "") => Ok(Change::On(false)),
        ("up", "") => Ok(Change::Up),
        ("down", "") => Ok(Change::Down),
        ("remove", "") => Ok(Change::Remove),
        ("as", role) => Ok(Change::As(Role::read(role)?)),
        ("way", rest) => Ok(Change::Way(seconds(rest)?)),
        ("stay", rest) => Ok(Change::Stay(seconds(rest)?)),
        ("called", rest) => Ok(Change::Called(one_word(rest)?)),
        _ => Err("say what is done to it: on, off, up, down or remove".into()),
    }
}

/// `change`, if it is one for what has no place to change nor a name.
pub(super) fn only_there(change: Change) -> Result<Change, String> {
    match change {
        Change::On(_) | Change::Remove => Ok(change),
        _ => Err("it can be on, off or removed".into()),
    }
}

/// `of 2: REST`: which map, from 0, and the rest; or the map the keys are for, and all of it.
pub(super) fn of_map(text: &str) -> Result<(Option<usize>, &str), String> {
    let of = text.strip_prefix("of ").and_then(|t| t.split_once(':'));
    match of {
        Some((number, rest)) => Ok((Some(from_one(number.trim())?), rest.trim())),
        None => Ok((None, text)),
    }
}

pub(super) fn read_assembly(rest: &str) -> Result<Command, String> {
    let (which, of) = match rest.split_once(" of ") {
        Some((which, of)) => (which.trim(), Some(one_word(of)?)),
        None => (rest, None),
    };
    let which = match which {
        "none" => None,
        number => Some(from_one(number).map_err(|e| e + ", or none")?),
    };
    Ok(Command::Assembly(which, of))
}

pub(super) fn read_draw(rest: &str) -> Result<Command, String> {
    let part = Part::read(rest, Colouring::default())?;
    let said = rest.rsplit_once(" as ").map_or("", |(_, look)| look);
    let (style, colouring) = part.look().expect("what is drawn");
    let colouring = said.contains(',').then_some(colouring);
    Ok(Command::Draw(part.of, style, colouring))
}

pub(super) fn read_camera(rest: &str) -> Result<Command, String> {
    let words: Vec<&str> = rest.split_whitespace().collect();
    let wrong = || "give turned YAW PITCH distance D centre X Y Z, as a session has them";
    let ["turned", yaw, pitch, "distance", distance, "centre", x, y, z] = words[..] else {
        return Err(wrong().into());
    };
    let near = |text: &str| text.parse::<f32>().ok();
    let place = |text: &str| text.parse::<f64>().ok();
    let orbit = near(yaw).zip(near(pitch)).zip(near(distance));
    let centre = place(x).zip(place(y)).zip(place(z));
    let (((yaw, pitch), distance), ((x, y), z)) = orbit.zip(centre).ok_or_else(wrong)?;
    let (orbit, centre) = Orbit::placed(yaw, pitch, distance, [x, y, z])?;
    Ok(Command::Camera(orbit, centre))
}

/// Its name, or its number, and what follows it.
pub(super) fn read_view(rest: &str) -> Result<Command, String> {
    let words = split(rest)?;
    let [name, change @ ..] = &words[..] else {
        return Err("give its name or its number".into());
    };
    let is_quoted = rest.starts_with('"');
    let name = match from_one(name) {
        Ok(k) if !is_quoted => Name::Number(k),
        _ => Name::Called(name.clone()),
    };
    if change.is_empty() {
        return Ok(Command::View(name));
    }
    let change = change.iter().map(|word| written(word));
    let change = read_change(&change.collect::<Vec<_>>().join(" "))?;
    match change {
        Change::On(_) | Change::As(_) => {
            Err("a view is changed with way, stay, called, up, down or remove".into())
        }
        change => Ok(Command::Kept(name, change)),
    }
}

/// A picture's size: pixels, or in print where it says a unit.
pub fn read_size(text: &str) -> Result<Size, String> {
    if text.contains(|c: char| c.is_alphabetic() && !c.eq_ignore_ascii_case(&'x')) {
        return Ok(Size::Print(Paper::read(text)?));
    }
    let (least, most) = SIDES;
    let bad =
        || format!("{text}: give WIDTHxHEIGHT, each {least} to {most}, as 1600x1000; or 85x60mm");
    let (w, h) = text.split_once(['x', 'X']).ok_or_else(bad)?;
    let side = |s: &str| s.parse().ok().filter(|v| (least..=most).contains(v));
    Ok(Size::Pixels(
        side(w).ok_or_else(bad)?,
        side(h).ok_or_else(bad)?,
    ))
}

/// What a file that is drawn into is called, with its `kind`'s ending; and the words after it.
fn drawn_into(rest: &str, kind: &str) -> Result<(PathBuf, Vec<String>), String> {
    let mut words = some_words(rest)?;
    let out = PathBuf::from(words.remove(0));
    let is_one = |e: &std::ffi::OsStr| e.eq_ignore_ascii_case(kind);
    match out.extension().is_some_and(is_one) {
        true => Ok((out, words)),
        false => Err(format!("{}: name it .{kind}", out.display())),
    }
}

pub(super) fn read_picture(rest: &str) -> Result<Command, String> {
    let (out, mut words) = drawn_into(rest, "png")?;
    let transparent = words.last().is_some_and(|word| word == "transparent");
    words.truncate(words.len() - usize::from(transparent));
    let (size, letters) = read_sized(&words)?;
    Ok(Command::Picture {
        out,
        size,
        letters,
        transparent,
    })
}

/// A size, and after it how large the letters are: either may be left out.
fn read_sized(words: &[String]) -> Result<(Option<Size>, Option<f32>), String> {
    let (size, letters) = match words {
        [size @ .., word, times] if word == "letters" => (size, Some(number(times, 0.1..=10.0)?)),
        size => (size, None),
    };
    let size = (!size.is_empty()).then(|| read_size(&size.join(" ")));
    Ok((size.transpose()?, letters))
}

pub(super) fn read_film(rest: &str) -> Result<Command, String> {
    let (out, words) = drawn_into(rest, "mp4")?;
    let mut words = words.as_slice();
    let named = |word: &String| Of::ALL.into_iter().find(|of| of.name() == word);
    let of = words.first().and_then(named);
    words = &words[usize::from(of.is_some())..];
    let mut seconds = None;
    if let [number_of, unit, rest @ ..] = words {
        if unit == "s" {
            seconds = Some(number(number_of, 0.1..=3600.0)?);
            words = rest;
        }
    }
    let (size, letters) = read_sized(words)?;
    Ok(Command::Film {
        out,
        of,
        seconds,
        size,
        letters,
    })
}
