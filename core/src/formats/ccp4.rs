//! CCP4 and MRC maps: the electron density of crystals (`.ccp4`, `.map`) and what cryo-EM
//! reconstructs (`.mrc`, `.map`). One format, of a header of 1024 bytes, the crystal's symmetry in
//! words, and the numbers (Cheng et al., *J. Struct. Biol.* 192, 146, 2015).
//!
//! A map of a crystal whose file has a part of the unit cell alone, the least that its symmetry makes
//! the rest of, is read as the whole cell.

use super::stored::{Numbers, Stored};
use crate::map::{Grid, Kind, Map};
use crate::vector::{add, scale};
use crate::UnitCell;

/// The header's length, bytes.
const HEADER: u64 = 1024;
/// A symmetry operation's in what follows it.
const RECORD: usize = 80;
/// The most points a cell may have: a crystal's of 500 Å every 0.5 Å. Four bytes each.
const MOST: usize = 1 << 30;

/// How the numbers are written.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Mode {
    Int8,
    Int16,
    Float32,
    Uint16,
    Float16,
}

impl Mode {
    fn of(number: i32) -> Result<Mode, String> {
        match number {
            0 => Ok(Mode::Int8),
            1 => Ok(Mode::Int16),
            2 => Ok(Mode::Float32),
            6 => Ok(Mode::Uint16),
            12 => Ok(Mode::Float16),
            3 | 4 => Err("it is of complex numbers, a transform and no map".into()),
            other => Err(format!("its numbers are of mode {other}, which is not one")),
        }
    }

    /// Bytes a number.
    fn width(self) -> usize {
        match self {
            Mode::Int8 => 1,
            Mode::Int16 | Mode::Uint16 | Mode::Float16 => 2,
            Mode::Float32 => 4,
        }
    }

    fn read(self, bytes: &[u8], big: bool) -> f32 {
        let two = || {
            let pair = [bytes[0], bytes[1]];
            if big {
                u16::from_be_bytes(pair)
            } else {
                u16::from_le_bytes(pair)
            }
        };
        match self {
            Mode::Int8 => f32::from(bytes[0] as i8),
            Mode::Int16 => f32::from(two() as i16),
            Mode::Uint16 => f32::from(two()),
            Mode::Float16 => half(two()),
            Mode::Float32 => {
                let four = [bytes[0], bytes[1], bytes[2], bytes[3]];
                match big {
                    true => f32::from_be_bytes(four),
                    false => f32::from_le_bytes(four),
                }
            }
        }
    }
}

/// A number of sixteen bits, as IEEE 754 has them.
fn half(bits: u16) -> f32 {
    let sign = if bits >> 15 == 1 { -1.0 } else { 1.0 };
    let (exponent, part) = (i32::from(bits >> 10 & 31), f32::from(bits & 1023) / 1024.0);
    match exponent {
        0 => sign * part * 2.0_f32.powi(-14),
        31 if part == 0.0 => sign * f32::INFINITY,
        31 => f32::NAN,
        _ => sign * (1.0 + part) * 2.0_f32.powi(exponent - 15),
    }
}

/// An operation of a crystal's symmetry, on parts of its cell's edges.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Symmetry {
    turn: [[i32; 3]; 3],
    by: [f64; 3],
}

impl Symmetry {
    /// `-X, Y+1/2, -Z`; none where it is not such.
    fn parse(text: &str) -> Option<Symmetry> {
        let mut rows = text.split(',');
        let mut turn = [[0; 3]; 3];
        let mut by = [0.0; 3];
        for k in 0..3 {
            let row: String = rows.next()?.split_whitespace().collect();
            let mut rest = row.as_str();
            while !rest.is_empty() {
                let sign = if rest.starts_with('-') { -1 } else { 1 };
                rest = rest.trim_start_matches(['+', '-']);
                let end = rest.find(['+', '-']).unwrap_or(rest.len());
                let (term, after) = rest.split_at(end);
                match term.to_ascii_lowercase().as_str() {
                    "x" => turn[k][0] += sign,
                    "y" => turn[k][1] += sign,
                    "z" => turn[k][2] += sign,
                    number => {
                        let value = match number.split_once('/') {
                            Some((a, b)) => a.parse::<f64>().ok()? / b.parse::<f64>().ok()?,
                            None => number.parse().ok()?,
                        };
                        by[k] += f64::from(sign) * value;
                    }
                }
                rest = after;
            }
            if turn[k] == [0; 3] {
                return None;
            }
        }
        rows.next().is_none().then_some(Symmetry { turn, by })
    }

    /// The point of a cell of `size` points that it takes point `at` to.
    fn takes(&self, at: [i64; 3], size: [usize; 3]) -> [usize; 3] {
        std::array::from_fn(|k| {
            let part = |j: usize| f64::from(self.turn[k][j]) * at[j] as f64 / size[j] as f64;
            let along = (part(0) + part(1) + part(2) + self.by[k]) * size[k] as f64;
            (along.round() as i64).rem_euclid(size[k] as i64) as usize
        })
    }
}

/// Reads a map.
pub fn read(stored: Stored) -> Result<Vec<Map>, String> {
    let bytes = stored
        .at(0, HEADER as usize)
        .map_err(|_| "it is shorter than a map's header".to_string())?;
    // Which way round its numbers are the axes say: 1, 2 and 3 in some order.
    let axes_of = |big: bool| -> Option<[usize; 3]> {
        let mut numbers = Numbers::new(&bytes[64..76], big);
        let axes = [0; 3].map(|_| numbers.i32().unwrap_or(0));
        let mut sorted = axes;
        sorted.sort_unstable();
        (sorted == [1, 2, 3]).then(|| axes.map(|a| a as usize - 1))
    };
    let int = |big: bool, word: usize| Numbers::new(&bytes[4 * (word - 1)..], big).i32();
    let (big, axes) = match (axes_of(false), axes_of(true)) {
        (Some(axes), _) => (false, axes),
        (None, Some(axes)) => (true, axes),
        // Old files of microscopes have none.
        (None, None) if bytes[64..76].iter().all(|&b| b == 0) => {
            let is_little = matches!(int(false, 4), Ok(0..=12));
            (!is_little, [0, 1, 2])
        }
        _ => return Err("it is no CCP4 or MRC map: its axes are not 1, 2 and 3".into()),
    };
    let int = |word: usize| int(big, word);
    let float = |word: usize| {
        Numbers::new(&bytes[4 * (word - 1)..], big)
            .f32()
            .map(f64::from)
    };
    let count = |word: usize| -> Result<usize, String> {
        let n = int(word)?;
        match usize::try_from(n) {
            Ok(n) if n > 0 => Ok(n),
            _ => Err(format!("it has {n} points along an axis")),
        }
    };
    let filed = [count(1)?, count(2)?, count(3)?];
    let mode = Mode::of(int(4)?)?;
    // Of the file's columns, rows and sections; from here on of the cell's edges.
    let mut size = [0; 3];
    let mut start = [0i64; 3];
    for (k, &axis) in axes.iter().enumerate() {
        size[axis] = filed[k];
        start[axis] = i64::from(int(5 + k)?);
    }
    let in_cell: [usize; 3] = std::array::from_fn(|k| {
        let n = int(8 + k).unwrap_or(0);
        usize::try_from(n)
            .ok()
            .filter(|&n| n > 0)
            .unwrap_or(size[k])
    });
    let number = |word: usize| float(word).unwrap_or(0.0);
    let sides = [number(11), number(12), number(13)];
    let angles = [number(14), number(15), number(16)];
    let cell = UnitCell::of_sides(sides, angles);
    // (a microscope's old files may have no cell: a point an Å)
    let edges = cell.map_or([0, 1, 2].map(|k| along(k, in_cell[k] as f64)), |c| c.edges);
    let steps: [[f64; 3]; 3] = std::array::from_fn(|k| scale(edges[k], 1.0 / in_cell[k] as f64));
    let group = int(23)?;
    let symmetry_bytes = u64::try_from(int(24)?).map_err(|_| "its header is not one")?;
    let is_square = angles.iter().all(|a| (a - 90.0).abs() < 1e-3);
    // Cryo-EM's are of group 1, as if the box were a cell, or 0; and 401 and over are stacks.
    let is_crystal = cell.is_some() && (2..=230).contains(&group) || (group == 1 && !is_square);

    let points = size.iter().try_fold(1usize, |n, &k| n.checked_mul(k));
    let points = points
        .filter(|&n| n <= MOST)
        .ok_or("it has too many points")?;
    let from = HEADER + symmetry_bytes;
    let needed = from + (points * mode.width()) as u64;
    if stored.size() < needed {
        let [x, y, z] = filed;
        return Err(format!(
            "it ends early: {x} × {y} × {z} points need {needed} bytes, and it has {}",
            stored.size()
        ));
    }
    let values = read_values(&stored, from, (filed, axes, size), (mode, big))?;

    // A microscope's says where its first point is in Å, or as a crystal's does in steps.
    let origin = [number(50), number(51), number(52)];
    let has_origin = origin.iter().all(|v| v.is_finite()) && origin != [0.0; 3];
    let first = match !is_crystal && has_origin {
        true => origin,
        false => (0..3).fold([0.0; 3], |p, k| add(p, scale(steps[k], start[k] as f64))),
    };
    let grid = Grid {
        size,
        origin: first,
        steps,
    };
    if !is_crystal {
        return Ok(vec![Map::new(Kind::Volume, grid, values, false)?]);
    }
    // All of the cell, with a point more where the first is repeated at its end, or less.
    let is_whole = (0..3).all(|k| size[k] >= in_cell[k]);
    let text = stored.at(HEADER, symmetry_bytes as usize)?;
    let records = text
        .chunks(RECORD)
        .filter_map(|r| std::str::from_utf8(r).ok());
    let operations: Vec<Symmetry> = records.filter_map(Symmetry::parse).collect();
    if !is_whole && operations.is_empty() {
        return Ok(vec![Map::new(Kind::Crystal, grid, values, false)?]);
    }
    let one = Symmetry {
        turn: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        by: [0.0; 3],
    };
    let operations = if is_whole { vec![one] } else { operations };
    let cell_points = in_cell.iter().try_fold(1usize, |n, &k| n.checked_mul(k));
    let cell_points = cell_points
        .filter(|&n| n <= MOST)
        .ok_or("its cell has too many points")?;
    let mut whole = vec![f32::NAN; cell_points];
    for (i, value) in values.iter().enumerate() {
        let own = [i % size[0], i / size[0] % size[1], i / size[0] / size[1]];
        let at = std::array::from_fn(|k| own[k] as i64 + start[k]);
        for operation in &operations {
            let [x, y, z] = operation.takes(at, in_cell);
            let there = &mut whole[(z * in_cell[1] + y) * in_cell[0] + x];
            if there.is_nan() {
                *there = *value;
            }
        }
    }
    let grid = Grid {
        size: in_cell,
        origin: [0.0; 3],
        steps,
    };
    Ok(vec![Map::new(Kind::Crystal, grid, whole, true)?])
}

fn along(k: usize, by: f64) -> [f64; 3] {
    let mut edge = [0.0; 3];
    edge[k] = by;
    edge
}

/// The numbers from byte `from`, of `filed` columns, rows and sections that are along `axes`, in the
/// order of the axes themselves.
fn read_values(
    stored: &Stored,
    from: u64,
    (filed, axes, size): ([usize; 3], [usize; 3], [usize; 3]),
    (mode, big): (Mode, bool),
) -> Result<Vec<f32>, String> {
    let [columns, rows, sections] = filed;
    // How much further a step along each of the file's is in what is made.
    let step = axes.map(|axis| size[..axis].iter().product::<usize>());
    let mut values = vec![0.0; columns * rows * sections];
    let section = columns * rows * mode.width();
    for s in 0..sections {
        let bytes = stored.at(from + (s * section) as u64, section)?;
        for (i, bytes) in bytes.chunks_exact(mode.width()).enumerate() {
            let at = (i % columns) * step[0] + (i / columns) * step[1] + s * step[2];
            values[at] = mode.read(bytes, big);
        }
    }
    Ok(values)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::distance;

    /// A map's file: `filed` columns, rows and sections along `axes` (1 to 3), from `start`, of a cell
    /// of `in_cell` points with `sides`, of space group `group` with `symmetry`.
    struct Made<'a> {
        filed: [i32; 3],
        axes: [i32; 3],
        start: [i32; 3],
        in_cell: [i32; 3],
        sides: [f32; 3],
        group: i32,
        symmetry: &'a [&'a str],
        origin: [f32; 3],
    }

    impl Made<'_> {
        /// Its bytes, each number what `of` gives its point of the cell.
        fn bytes(&self, mode: i32, big: bool, of: impl Fn([i32; 3]) -> f32) -> Vec<u8> {
            let int = |v: i32| {
                if big {
                    v.to_be_bytes()
                } else {
                    v.to_le_bytes()
                }
            };
            let float = |v: f32| int(v.to_bits() as i32);
            let mut words = vec![[0u8; 4]; 256];
            let mut put = |word: usize, value: [u8; 4]| words[word - 1] = value;
            for k in 0..3 {
                put(1 + k, int(self.filed[k]));
                put(5 + k, int(self.start[k]));
                put(8 + k, int(self.in_cell[k]));
                put(11 + k, float(self.sides[k]));
                put(14 + k, float(90.0));
                put(17 + k, int(self.axes[k]));
                put(50 + k, float(self.origin[k]));
            }
            put(4, int(mode));
            put(23, int(self.group));
            put(24, int(80 * self.symmetry.len() as i32));
            put(53, *b"MAP ");
            let mut bytes = words.concat();
            for symmetry in self.symmetry {
                bytes.extend(format!("{symmetry:<80}").bytes());
            }
            for s in 0..self.filed[2] {
                for r in 0..self.filed[1] {
                    for c in 0..self.filed[0] {
                        let mut at = [0; 3];
                        for (k, i) in [c, r, s].into_iter().enumerate() {
                            at[self.axes[k] as usize - 1] = i + self.start[k];
                        }
                        let v = of(at);
                        match mode {
                            0 => bytes.push(v as i8 as u8),
                            1 => bytes.extend(&int((v as i32) << if big { 16 } else { 0 })[..2]),
                            _ => bytes.extend(float(v)),
                        }
                    }
                }
            }
            bytes
        }
    }

    fn one(bytes: Vec<u8>) -> Result<Map, String> {
        read(Stored::held(bytes)).map(|mut maps| maps.remove(0))
    }

    #[test]
    fn a_microscope_s_map_is_where_its_origin_says() {
        let made = Made {
            filed: [4, 5, 6],
            axes: [1, 2, 3],
            start: [0; 3],
            in_cell: [4, 5, 6],
            sides: [6.0, 10.0, 18.0],
            group: 1,
            symmetry: &[],
            origin: [10.0, -20.0, 30.0],
        };
        let of = |[x, y, z]: [i32; 3]| (x + 10 * y - 7 * z) as f32;
        for (mode, big) in [(2, false), (2, true), (0, false), (1, false), (1, true)] {
            let map = one(made.bytes(mode, big, of)).expect("a map");
            assert_eq!((map.kind, map.repeats()), (Kind::Volume, false));
            assert_eq!(map.grid().size, [4, 5, 6]);
            // Steps of 1.5, 2 and 3 Å.
            assert_eq!(map.at([10.0, -20.0, 30.0]), Some(0.0));
            let at = map.at([13.0, -14.0, 45.0]).expect("inside");
            assert!(
                (at - f64::from(of([2, 3, 5]))).abs() < 1e-5,
                "{mode} {big} {at}"
            );
            assert_eq!(map.at([9.0, -20.0, 30.0]), None);
        }
    }

    #[test]
    fn a_crystal_s_part_is_made_the_whole_cell_whichever_way_it_is_filed() {
        // P 21: a twofold screw along y. The density of one ball and its copy.
        let sides = [8.0, 12.0, 10.0];
        let centres = [[2.0, 3.0, 4.0], [6.0, 9.0, 6.0]];
        let of = |at: [i32; 3]| {
            let p = [0, 1, 2].map(|k| f64::from(at[k]) * 0.5);
            let each = centres.iter().map(|&c| {
                let images = (0..27).map(|i| {
                    let by = [i % 3, i / 3 % 3, i / 9].map(|v| f64::from(v) - 1.0);
                    distance(p, std::array::from_fn(|k| c[k] + by[k] * sides[k]))
                });
                (-images.fold(f64::INFINITY, f64::min)).exp()
            });
            each.sum::<f64>() as f32
        };
        // Half the cell along y, from below its start; filed in sections along y.
        let mut made = Made {
            filed: [20, 16, 13],
            axes: [3, 1, 2],
            start: [0, 0, -2],
            in_cell: [16, 24, 20],
            sides: [8.0, 12.0, 10.0],
            group: 4,
            symmetry: &["X,  Y,  Z", "-X,  Y+1/2,  -Z"],
            origin: [0.0; 3],
        };
        let map = one(made.bytes(2, false, of)).expect("a map");
        assert_eq!((map.kind, map.repeats()), (Kind::Crystal, true));
        assert_eq!(map.grid().size, [16, 24, 20]);
        let most = map.range()[1];
        for centre in centres {
            assert!((map.at(centre).expect("it is everywhere") - most).abs() < 1e-3);
        }
        assert!((map.at([2.0, -9.0, 4.0]).unwrap() - most).abs() < 1e-3);
        // With no symmetry said it is the part that the file has.
        made.symmetry = &[];
        let part = one(made.bytes(2, false, of)).expect("a map");
        assert!(!part.repeats() && part.grid().size == [16, 13, 20]);
        assert!(part.at(centres[0]).is_some() && part.at(centres[1]).is_none());
    }

    #[test]
    fn symmetry_is_read_as_it_is_written() {
        let parse = |text: &str| Symmetry::parse(text);
        let screw = parse("-x, y+1/2 ,-z").expect("an operation");
        assert_eq!(screw.turn, [[-1, 0, 0], [0, 1, 0], [0, 0, -1]]);
        assert_eq!(screw.by, [0.0, 0.5, 0.0]);
        let hexagonal = parse("1/3-Y,2/3+X-Y,Z - 0.25").expect("an operation");
        assert_eq!(hexagonal.turn, [[0, -1, 0], [1, -1, 0], [0, 0, 1]]);
        assert_eq!(hexagonal.by[2], -0.25);
        assert_eq!(hexagonal.takes([3, 0, 0], [12, 12, 8]), [4, 11, 6]);
        for not_one in ["", "x,y", "x,y,z,x", "x,y,1/2", "x,y,w"] {
            assert_eq!(parse(not_one), None, "{not_one}");
        }
    }

    #[test]
    fn a_number_of_sixteen_bits() {
        for (bits, value) in [
            (0x3C00, 1.0),
            (0xC000, -2.0),
            (0x3555, 0.333_251_95),
            (0x7BFF, 65504.0),
            (0x0001, 5.960_464_5e-8),
            (0x8000, 0.0),
        ] {
            assert_eq!(half(bits), value, "{bits:x}");
        }
        assert!(half(0x7C00).is_infinite() && half(0x7E00).is_nan());
    }

    #[test]
    fn what_is_wrong_is_said() {
        let made = Made {
            filed: [4, 4, 4],
            axes: [1, 2, 3],
            start: [0; 3],
            in_cell: [4, 4, 4],
            sides: [4.0; 3],
            group: 1,
            symmetry: &[],
            origin: [0.0; 3],
        };
        let good = made.bytes(2, false, |at| at[0] as f32);
        let said = |bytes: Vec<u8>| one(bytes).expect_err("it is refused");
        assert!(said(good[..900].to_vec()).contains("shorter than a map's header"));
        assert!(said(good[..1200].to_vec()).contains("4 × 4 × 4 points need 1280 bytes"));
        let with = |word: usize, value: i32| {
            let mut bytes = good.clone();
            bytes[4 * (word - 1)..4 * word].copy_from_slice(&value.to_le_bytes());
            bytes
        };
        assert!(said(with(4, 4)).contains("complex"));
        assert!(said(with(4, 9)).contains("mode 9"));
        assert!(said(with(17, 7)).contains("axes"));
        assert!(said(with(1, -4)).contains("-4 points"));
        assert!(said(with(1, i32::MAX)).contains("too many points"));
        assert!(said(with(24, -80)).contains("header"));
    }
}
