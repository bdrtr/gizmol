//! Real files spoiled on purpose, many times over, each read as the viewer reads it and then drawn.
//! A file gizmol cannot read is to be refused with a reason; one that makes it panic, hang or ask for
//! more memory than there is closes the window, and with it what was not saved.
//!
//! ```text
//! cargo build --release -p gizmol-core --example spoiled
//! (ulimit -v 4000000; target/release/examples/spoiled [--from N] [--cases N] FILE...)
//! target/release/examples/spoiled --show CASE FILE OUT
//! ```
//!
//! Each case changes a file in one to three places: a character or a byte, a number made 0, −1,
//! huge or not one, a run of it cut out or repeated, lines swapped or dropped, the end cut off.
//! A case is the same every time, so `--show` writes the file of one to look at, and `--from` goes
//! on where an earlier run stopped (CI tries twenty thousand new ones of each file every week).
//! What goes wrong is said a line each: `PANIC`, `SLOW` (a case over ten seconds), `ENDED` (the
//! reading process died: under `ulimit -v`, an allocation of more than there is), and `ODD` (read,
//! but a place that is not a number would be drawn); then the program ends with 1.
//!
//! The cases are tried in a process of their own, which says which it begins; where one ends that
//! process, the next goes on in another. A file of no format gizmol reads, such as the topology a run
//! input was made from, is said to be one and passed over.

use std::io::{BufRead, BufReader, Read, Write};
use std::panic::{self, AssertUnwindSafe};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::mpsc;
use std::sync::{Arc, Mutex};
use std::time::Duration;

use gizmol_core::cartoon::{self, Resolution};
use gizmol_core::colour::Colouring;
use gizmol_core::contour::Contour;
use gizmol_core::formats::{self, Stored};
use gizmol_core::map::{Cut, Map};
use gizmol_core::mesh::TriMesh;
use gizmol_core::polymer::Polymer;
use gizmol_core::scene::Scene;
use gizmol_core::style::Style;
use gizmol_core::unit_cell::Filling;
use gizmol_core::{bonds, secondary, sugars, Trajectory};

/// How long a case may take.
const SLOW: Duration = Duration::from_secs(10);

fn main() {
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    let mut take = |flag: &str| {
        let at = args.iter().position(|a| a == flag)?;
        let value = args.get(at + 1).cloned();
        args.drain(at..(at + 2).min(args.len()));
        value
    };
    let number = |n: String| n.parse::<u64>().expect("a number");
    let cases = take("--cases").map_or(2000, number);
    let from = take("--from").map_or(0, number);
    let show = take("--show").map(number);
    let alone = take("--alone");
    if let Some(case) = show {
        let [file, out] = &args[..] else {
            eprintln!("usage: spoiled --show CASE FILE OUT");
            std::process::exit(2);
        };
        let seed = Seed::of(Path::new(file));
        std::fs::write(out, seed.spoiled(case)).expect("it is written");
        return;
    }
    if let Some(file) = alone {
        return try_alone(&file, from, cases);
    }
    if args.is_empty() {
        eprintln!("usage: spoiled [--from N] [--cases N] FILE...");
        std::process::exit(2);
    }
    let (mut tried, mut refused, mut wrong) = (0, 0, 0);
    let end = from + cases;
    for file in &args {
        if Kind::all_of(&unzipped_name(Path::new(file))).is_empty() {
            println!("{file} is of no format gizmol reads");
            continue;
        }
        let mut next = from;
        while next < end {
            let ended = watch(file, next, end - next);
            tried += ended.tried;
            refused += ended.refused;
            wrong += ended.wrong;
            match ended.at {
                Some(case) => {
                    wrong += 1;
                    tried += 1;
                    next = case + 1;
                }
                None => break,
            }
        }
    }
    if tried > 0 {
        println!("{tried} cases, {refused} refused, {wrong} wrong");
    }
    if wrong > 0 {
        std::process::exit(1);
    }
}

/// What a process trying cases came to.
#[derive(Default)]
struct Ended {
    tried: u64,
    refused: u64,
    wrong: u64,
    /// The case it ended in, if it did not end of itself.
    at: Option<u64>,
}

/// Tries `cases` cases of `file` from `from` in a process of their own, and says what goes wrong.
fn watch(file: &str, from: u64, cases: u64) -> Ended {
    let me = std::env::current_exe().expect("this program is somewhere");
    let mut child = Command::new(me)
        .args([
            "--alone",
            file,
            "--from",
            &from.to_string(),
            "--cases",
            &cases.to_string(),
        ])
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("it starts");
    let (send, lines) = mpsc::channel();
    let out = child.stdout.take().expect("it is piped");
    std::thread::spawn(move || {
        for line in BufReader::new(out).lines().map_while(Result::ok) {
            let _ = send.send(line);
        }
    });
    let mut err = child.stderr.take().expect("it is piped");
    let said = std::thread::spawn(move || {
        let mut said = String::new();
        let _ = err.read_to_string(&mut said);
        said
    });
    let mut ended = Ended::default();
    let mut at = from;
    loop {
        match lines.recv_timeout(SLOW) {
            Ok(line) => {
                if let Some(case) = line.strip_prefix("BEGIN ") {
                    at = case.parse().expect("a case");
                } else if let Some(counts) = line.strip_prefix("DONE ") {
                    let counts: Vec<u64> = counts
                        .split(' ')
                        .map(|n| n.parse().expect("a count"))
                        .collect();
                    (ended.tried, ended.refused, ended.wrong) = (counts[0], counts[1], counts[2]);
                } else {
                    println!("{line}");
                }
            }
            Err(mpsc::RecvTimeoutError::Timeout) => {
                let _ = child.kill();
                let _ = child.wait();
                println!("SLOW {file} case {at}");
                ended.at = Some(at);
                ended.tried = at - from;
                return ended;
            }
            Err(mpsc::RecvTimeoutError::Disconnected) => break,
        }
    }
    let status = child.wait().expect("it ends");
    if !status.success() {
        let said = said.join().unwrap_or_default();
        let last = said.lines().last().unwrap_or("").trim();
        println!("ENDED {file} case {at}: {status}, {last}");
        ended.at = Some(at);
        ended.tried = at - from;
    }
    ended
}

/// Tries `cases` cases of `file` from `from` here, saying as each begins.
fn try_alone(file: &str, from: u64, cases: u64) {
    let said = Arc::new(Mutex::new(String::new()));
    let hook_said = said.clone();
    panic::set_hook(Box::new(move |info| {
        let place = info
            .location()
            .map(|l| format!(" at {}:{}", l.file(), l.line()));
        let payload = info.payload();
        let message = payload.downcast_ref::<&str>().map(|s| s.to_string());
        let message = message.or_else(|| payload.downcast_ref::<String>().cloned());
        *hook_said.lock().unwrap() = format!(
            "{}{}",
            message.unwrap_or_default(),
            place.unwrap_or_default()
        );
    }));
    let seed = Seed::of(Path::new(file));
    let mut out = std::io::stdout().lock();
    let (mut tried, mut refused, mut wrong) = (0, 0, 0);
    for case in from..from + cases {
        let _ = writeln!(out, "BEGIN {case}");
        let _ = out.flush();
        let bytes = seed.spoiled(case);
        let outcome = panic::catch_unwind(AssertUnwindSafe(|| seed.try_on(&bytes)));
        tried += 1;
        match outcome {
            Ok(Ok(true)) => {}
            Ok(Ok(false)) => refused += 1,
            Ok(Err(odd)) => {
                wrong += 1;
                let _ = writeln!(out, "ODD {file} case {case}: {odd}");
            }
            Err(_) => {
                wrong += 1;
                let _ = writeln!(out, "PANIC {file} case {case}: {}", said.lock().unwrap());
            }
        }
    }
    if let Some(folder) = seed.copy.parent() {
        let _ = std::fs::remove_dir_all(folder);
    }
    let _ = writeln!(out, "DONE {tried} {refused} {wrong}");
}

/// What a file is read as.
#[derive(Clone, Copy)]
enum Kind {
    Structure,
    Motion,
    Map,
}

impl Kind {
    /// All that a file of this name, unzipped, is read as: none if gizmol does not read it.
    fn all_of(name: &Path) -> Vec<Kind> {
        let mut kinds = Vec::new();
        kinds.extend(formats::for_path(name).map(|_| Kind::Structure));
        kinds.extend(formats::motion_for_path(name).map(|_| Kind::Motion));
        kinds.extend(formats::map_for_path(name).map(|_| Kind::Map));
        kinds
    }
}

/// The name of the file at `path`, in small letters, without the `.gz` of a zipped one.
fn unzipped_name(path: &Path) -> PathBuf {
    let name = path.file_name().unwrap_or_default();
    let name = name.to_string_lossy().to_lowercase();
    PathBuf::from(name.strip_suffix(".gz").unwrap_or(&name))
}

/// A real file, unzipped, and what it is read as.
struct Seed {
    bytes: Vec<u8>,
    kinds: Vec<Kind>,
    text: bool,
    name: u64,
    /// Where a spoiled copy is written to be read, as the viewer reads it: with the file's extension.
    copy: PathBuf,
    /// For a run, a structure of as many atoms as it has, to open it over.
    structure: Option<PathBuf>,
    /// For a topology, a frame of as many atoms as it has, to open it with.
    frame: Option<PathBuf>,
}

impl Seed {
    fn of(path: &Path) -> Seed {
        let mut bytes = std::fs::read(path).expect("the file is read");
        let name = path.file_name().unwrap().to_string_lossy().to_lowercase();
        let inner = unzipped_name(path);
        if inner != Path::new(&name) {
            let mut unzipped = Vec::new();
            flate2::read::MultiGzDecoder::new(&bytes[..])
                .read_to_end(&mut unzipped)
                .expect("it unzips");
            bytes = unzipped;
        }
        let kinds = Kind::all_of(&inner);
        assert!(
            !kinds.is_empty(),
            "{} is of no format gizmol reads",
            path.display()
        );
        let text = std::str::from_utf8(&bytes).is_ok();
        let hash = name.bytes().fold(0xcbf2_9ce4_8422_2325u64, |h, b| {
            (h ^ u64::from(b)).wrapping_mul(0x100_0000_01b3)
        });
        let folder = std::env::temp_dir().join(format!("gizmol-spoiled-{}", std::process::id()));
        std::fs::create_dir_all(&folder).expect("a folder for the copies");
        let extension = inner
            .extension()
            .expect("an extension")
            .to_string_lossy()
            .into_owned();
        let copy = folder.join(format!("case.{extension}"));
        let structure = formats::motion_for_path(&inner).map(|motion| {
            let run = (motion.open)(Stored::held(bytes.clone())).expect("the run is read");
            let structure = folder.join("of.xyz");
            let atoms = "Ar 0 0 0\n".repeat(run.atoms);
            std::fs::write(&structure, format!("{}\nc\n{atoms}", run.atoms))
                .expect("it is written");
            structure
        });
        let frame = formats::for_path(&inner)
            .filter(|f| !f.places)
            .map(|format| {
                let read = match format.parse {
                    formats::Parse::Text(parse) => parse(&String::from_utf8_lossy(&bytes)),
                    formats::Parse::Bytes(parse) => parse(&bytes),
                };
                let atoms = read.expect("the topology is read").elements.len();
                // Amber's restart: ten atoms to a row, ten rows to a layer, 1.5 Å apart.
                let at = |i: usize| {
                    [i % 10, i / 10 % 10, i / 100]
                        .map(|k| format!("{:12.7}", k as f64 * 1.5))
                        .concat()
                };
                let places: Vec<String> = (0..atoms).map(at).collect();
                let lines: Vec<String> = places.chunks(2).map(|two| two.concat()).collect();
                let frame = folder.join("of.rst7");
                std::fs::write(&frame, format!("places\n{atoms:6}\n{}\n", lines.join("\n")))
                    .expect("it is written");
                frame
            });
        Seed {
            bytes,
            kinds,
            text,
            name: hash,
            copy,
            structure,
            frame,
        }
    }

    /// The file, spoiled as case `case` spoils it.
    fn spoiled(&self, case: u64) -> Vec<u8> {
        let mut random = Random::new(self.name ^ case.wrapping_mul(0x9e37_79b9_7f4a_7c15));
        let mut bytes = self.bytes.clone();
        for _ in 0..1 + random.below(3) {
            spoil(&mut bytes, &mut random, self.text);
        }
        if self.text {
            bytes = String::from_utf8_lossy(&bytes).into_owned().into_bytes();
        }
        bytes
    }

    /// Reads `bytes` as the viewer reads the file, as each format it is of, and draws what is read:
    /// whether it was read, or what in it is not a number where one is drawn.
    fn try_on(&self, bytes: &[u8]) -> Result<bool, String> {
        std::fs::write(&self.copy, bytes).expect("the copy is written");
        let mut read = false;
        for kind in &self.kinds {
            read |= match kind {
                Kind::Structure => {
                    let mut any = false;
                    let reads = match &self.frame {
                        Some(frame) => {
                            vec![formats::read_over(&self.copy, std::slice::from_ref(frame))]
                        }
                        None => vec![formats::read(&self.copy), formats::read_all(&self.copy)],
                    };
                    for t in reads.into_iter().flatten() {
                        any = true;
                        drawn(&t)?;
                        for k in 0..t.assemblies.len() {
                            if t.assemblies[k].atom_count() < 2_000_000 {
                                drawn(&t.assembled(k))?;
                            }
                        }
                    }
                    any
                }
                Kind::Motion => {
                    let structure = self.structure.as_ref().expect("a run has one");
                    match formats::read_over(structure, std::slice::from_ref(&self.copy)) {
                        Ok(t) => {
                            let n = t.frames.count();
                            for k in [0, n / 2, n - 1] {
                                if let Ok(frame) = t.frames.get(k) {
                                    let infinite = frame
                                        .positions
                                        .iter()
                                        .flatten()
                                        .filter(|v| v.is_infinite())
                                        .count();
                                    if infinite > 0 {
                                        return Err(format!(
                                            "frame {k} has {infinite} numbers that are infinite"
                                        ));
                                    }
                                }
                            }
                            drawn(&t)?;
                            true
                        }
                        Err(_) => false,
                    }
                }
                Kind::Map => match formats::read_maps(&self.copy) {
                    Ok(maps) => {
                        for map in &maps {
                            contoured(map)?;
                        }
                        true
                    }
                    Err(_) => false,
                },
            };
        }
        Ok(read)
    }
}

/// Makes what the viewer draws of `t`, as the `archive` example does.
fn drawn(t: &Trajectory) -> Result<(), String> {
    let last = t.frames.count() - 1;
    let polymer = Polymer::of(t);
    let (origin, radius) = t.bounds();
    if !radius.is_finite() && !t.elements.is_empty() {
        return Err(format!("its radius is {radius}"));
    }
    let structure = secondary::assign(t, &polymer, last);
    let coarse = Resolution {
        sections: 3,
        sides: 6,
    };
    let ribbons = cartoon::ribbons(t, &polymer, &structure, &[], last, origin, coarse);
    let odd = |v: &[f32; 3]| v.iter().any(|x| !x.is_finite());
    let bad = ribbons
        .positions
        .iter()
        .zip(&ribbons.normals)
        .filter(|(p, n)| odd(p) || odd(n));
    let bad = bad.count();
    if bad > 0 {
        return Err(format!("{bad} of its cartoon's vertices"));
    }
    let in_box = t
        .frames
        .first()
        .cell
        .is_some_and(|cell| cell.filling == Filling::Box);
    if in_box {
        if let Ok(whole) = t.whole() {
            let bad = whole
                .frames
                .at(last)
                .positions
                .iter()
                .flatten()
                .filter(|v| v.is_infinite())
                .count();
            if bad > 0 {
                return Err(format!("{bad} numbers of it made whole"));
            }
        }
    }
    let bonds = bonds::of(t);
    for style in [
        Style::BallAndStick,
        Style::Cartoon,
        Style::SpaceFilling,
        Style::Symbols,
    ] {
        let plan = Scene::of_all(style, Colouring::Standard).plan(t, &polymer);
        let shapes = plan.shapes(t, &bonds, &polymer, last, origin);
        let bad = shapes.sticks.iter().filter(|s| odd(&s.from) || odd(&s.to));
        let bad = bad.count() + shapes.balls.iter().filter(|b| odd(&b.centre)).count();
        if bad > 0 {
            return Err(format!("{bad} balls and sticks in {}", style.name()));
        }
        if style == Style::Symbols {
            let mut symbols = TriMesh::default();
            let drawn: Vec<bool> = plan.symbols.iter().map(Option::is_some).collect();
            let frame = t.frames.at(last);
            sugars::put(
                &polymer.sugars,
                &drawn,
                &frame.positions,
                origin,
                0,
                &mut symbols,
            );
            let bad = symbols.positions.iter().filter(|p| odd(p)).count();
            if bad > 0 {
                return Err(format!("{bad} of its sugars' vertices"));
            }
        }
    }
    Ok(())
}

/// Makes the surface the viewer first shows of `map`.
fn contoured(map: &Map) -> Result<(), String> {
    let contour = Contour::of(map);
    let cut = Cut {
        level: contour.level,
        near: None,
        origin: [0.0; 3],
        most: 2_000_000,
    };
    let surface = map.surface(&cut).drawn;
    let odd = surface
        .positions
        .iter()
        .flatten()
        .filter(|x| !x.is_finite())
        .count();
    match odd {
        0 => Ok(()),
        _ => Err(format!("{odd} numbers of its surface")),
    }
}

/// Spoils `bytes` in one place.
fn spoil(bytes: &mut Vec<u8>, random: &mut Random, text: bool) {
    if bytes.is_empty() {
        bytes.extend_from_slice(b"0\n");
        return;
    }
    let at = random.below(bytes.len());
    match random.below(if text { 9 } else { 6 }) {
        0 => {
            const ODD: &[u8] = b"09-.+ \n\t#_;'\"eE*?";
            bytes[at] = match random.below(3) {
                0 => ODD[random.below(ODD.len())],
                1 => random.next() as u8,
                _ => bytes[at] ^ (1 << random.below(8)),
            };
        }
        1 => {
            let to = (at + 1 + random.below(64)).min(bytes.len());
            bytes.drain(at..to);
        }
        2 => {
            let to = (at + 1 + random.below(256)).min(bytes.len());
            let run = bytes[at..to].to_vec();
            let into = random.below(bytes.len());
            bytes.splice(into..into, run);
        }
        3 => bytes.truncate(at),
        4 if text => {
            // a number made another
            const NUMBERS: &[&str] = &[
                "0",
                "-1",
                "-0",
                "1",
                "2",
                "99999999",
                "2147483648",
                "4294967297",
                "18446744073709551616",
                "1e308",
                "-1e308",
                "1e-320",
                "nan",
                "inf",
                "-inf",
                "0.0",
                "1.5",
                "",
            ];
            let digit = |b: &u8| b.is_ascii_digit() || *b == b'.' || *b == b'-';
            let from = bytes[..at]
                .iter()
                .rposition(|b| !digit(b))
                .map_or(0, |p| p + 1);
            let to = bytes[at..]
                .iter()
                .position(|b| !digit(b))
                .map_or(bytes.len(), |p| at + p);
            let number = NUMBERS[random.below(NUMBERS.len())];
            bytes.splice(from..to, number.bytes());
        }
        4 | 5 => {
            // a number of four bytes, in either order; often in the first kilobyte, the header
            let at = match random.below(2) {
                0 => random.below(bytes.len().min(1024)),
                _ => at,
            } & !3;
            if at + 4 <= bytes.len() {
                let numbers: [u32; 8] = [
                    0,
                    1,
                    0x7fff_ffff,
                    0x8000_0000,
                    0xffff_ffff,
                    f32::NAN.to_bits(),
                    f32::INFINITY.to_bits(),
                    random.next() as u32,
                ];
                let n = numbers[random.below(numbers.len())];
                let b = if random.below(2) == 0 {
                    n.to_be_bytes()
                } else {
                    n.to_le_bytes()
                };
                bytes[at..at + 4].copy_from_slice(&b);
            }
        }
        6 => {
            const WIDE: &[&str] = &["é", "—", "𝔸", "\u{feff}", "\r"];
            let wide = WIDE[random.below(WIDE.len())];
            bytes.splice(at..at, wide.bytes());
        }
        7 | 8 => {
            let lines: Vec<(usize, usize)> = line_spans(bytes);
            if lines.len() < 2 {
                return;
            }
            let a = random.below(lines.len());
            let b = random.below(lines.len());
            let line = |k: usize| bytes[lines[k].0..lines[k].1].to_vec();
            let mut out = Vec::with_capacity(bytes.len());
            for (k, &(from, to)) in lines.iter().enumerate() {
                match k {
                    _ if k == a && random.below(2) == 0 => {} // dropped
                    _ if k == a => out.extend(line(b)),
                    _ if k == b => out.extend(line(a)),
                    _ => out.extend_from_slice(&bytes[from..to]),
                }
            }
            *bytes = out;
        }
        _ => unreachable!(),
    }
}

/// Where each line of `bytes` starts and ends, its newline in it.
fn line_spans(bytes: &[u8]) -> Vec<(usize, usize)> {
    let mut spans = Vec::new();
    let mut from = 0;
    for (k, b) in bytes.iter().enumerate() {
        if *b == b'\n' {
            spans.push((from, k + 1));
            from = k + 1;
        }
    }
    if from < bytes.len() {
        spans.push((from, bytes.len()));
    }
    spans
}

/// Numbers that look random and are the same each time: xorshift64*.
struct Random(u64);

impl Random {
    fn new(seed: u64) -> Random {
        Random(seed | 1)
    }

    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
}
