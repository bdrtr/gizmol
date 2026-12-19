//! OpenDX maps of scalars on a regular grid: what APBS writes the electrostatic potential in, kT/e, and gizmol how
//! many atoms are found at each place of a run ([`crate::density`]).
//!
//! The format has no place for what the numbers are but a comment before them. One without a comment that is
//! known is a potential.

use super::{error, ParseError, Stored};
use crate::map::{Grid, Kind, Map, Unit};

/// What the comment begins with that says the numbers are [`Kind::Presence`], and how one ends that they are of water's oxygens.
const PRESENCE: &str = "# ATOMS PER CUBIC ANGSTROM";
const OF_WATER: &str = "OF WATER'S OXYGENS";

/// What the comment is that says they are [`Kind::Room`].
const ROOM: &str = "# PERCENT OF FRAMES WITH A POCKET THERE";

/// What MDAnalysis has in its densities, whose unit is not said, and others in whatever they write with the same library.
const GRID_DATA: &str = "# OpenDX density file written by";

/// How many characters of a line of a comment VMD reads.
const WIDE: usize = 80;

/// The most points a grid may have.
const MOST: usize = 1 << 30;

/// Reads a file's map.
pub fn read(stored: Stored) -> Result<Vec<Map>, String> {
    let bytes = stored.at(0, stored.size() as usize)?;
    let text = std::str::from_utf8(&bytes).map_err(|_| "it is not text")?;
    map(text).map(|map| vec![map]).map_err(|e| e.to_string())
}

fn map(text: &str) -> Result<Map, ParseError> {
    let mut size = None;
    let mut origin = None;
    let mut steps: Vec<[f64; 3]> = Vec::new();
    let mut lines = text
        .lines()
        .enumerate()
        .map(|(k, line)| (k + 1, line.trim()));
    let three = |line: usize, words: &[&str]| -> Result<[f64; 3], ParseError> {
        let numbers: Vec<f64> = words.iter().filter_map(|w| w.parse().ok()).collect();
        let numbers = <[f64; 3]>::try_from(numbers);
        numbers.map_err(|_| error(line, "three numbers are expected"))
    };
    let (mut presence, mut is_density) = (None, false);
    // Up to where the numbers begin.
    let begun = loop {
        let Some((line, text)) = lines.next() else {
            return Err(error(
                1,
                "there is no `data follows`: it is no map of OpenDX",
            ));
        };
        if text.starts_with(PRESENCE) {
            let is_water = text.ends_with(OF_WATER);
            presence = Some(Kind::Presence { is_water });
        }
        if text == ROOM {
            presence = Some(Kind::Room);
        }
        is_density |= text.starts_with(GRID_DATA);
        let words: Vec<&str> = text.split_ascii_whitespace().collect();
        match words[..] {
            ["origin", ..] => origin = Some(three(line, &words[1..])?),
            ["delta", ..] => steps.push(three(line, &words[1..])?),
            ["object", ..] => {
                let after = |name: &str| words.iter().position(|w| *w == name);
                if let Some(at) = after("gridpositions").and(after("counts")) {
                    let counts = three(line, &words[at + 1..])?;
                    if counts.iter().any(|v| *v < 1.0 || v.fract() != 0.0) {
                        return Err(error(line, "its counts are no numbers of points"));
                    }
                    size = Some(counts.map(|v| v as usize));
                }
                // (`data follows`, as OpenDX writes it; some write `follows` alone)
                if words.contains(&"follows") {
                    break line;
                }
            }
            _ => {}
        }
    };
    let missing = |what: &str| error(begun, format!("the numbers begin before {what} is said"));
    let size = size.ok_or_else(|| missing("the number of points"))?;
    let origin = origin.ok_or_else(|| missing("the origin"))?;
    let steps = <[[f64; 3]; 3]>::try_from(steps).map_err(|_| missing("each axis's delta"))?;
    let [nx, ny, nz] = size;
    let count = nx.checked_mul(ny).and_then(|n| n.checked_mul(nz));
    let count = count.filter(|&n| n <= MOST);
    let count = count.ok_or_else(|| error(begun, "the grid has too many points"))?;
    // (no more than the text can hold, a number and a space each, before any is made)
    if count > text.len() / 2 {
        return Err(error(
            begun,
            format!("it ends early: {nx} × {ny} × {nz} points are more numbers than it has"),
        ));
    }
    let mut values = vec![0.0f32; count];
    let mut read = 0;
    let mut last = begun;
    for (line, text) in lines {
        // What follows the numbers begins with one of these, whether they are all there or not.
        let is_after = ["attribute", "object", "component"];
        if read == count || is_after.iter().any(|word| text.starts_with(word)) {
            break;
        }
        last = line;
        for word in text.split_ascii_whitespace().take(count - read) {
            let value = word
                .parse()
                .map_err(|_| error(line, format!("{word}: not a number")))?;
            // The last axis is the fastest in the file, and the first here.
            let (z, y, x) = (read % nz, read / nz % ny, read / nz / ny);
            values[(z * ny + y) * nx + x] = value;
            read += 1;
        }
    }
    if read < count {
        let why = format!(
            "it ends early: {nx} × {ny} × {nz} points are {count} numbers, and it has {read}"
        );
        return Err(error(last, why));
    }
    let grid = Grid {
        size,
        origin,
        steps,
    };
    // (a potential written again with that library is negative somewhere)
    is_density &= values.iter().all(|&v| v >= 0.0);
    let kind = presence.unwrap_or(match is_density {
        true => Kind::Volume,
        false => Kind::Potential(Unit::Thermal),
    });
    Map::new(kind, grid, values, false).map_err(|why| error(begun, why))
}

/// `map` as a file that this reads, and other programs: before it as comments what it is, if it is one of
/// [`Kind::Presence`] or of [`Kind::Room`], and `about` it, a line for each.
pub fn write(map: &Map, about: &[String]) -> String {
    let grid = map.grid();
    let mut text = String::new();
    if let Kind::Presence { is_water } = map.kind {
        text += PRESENCE;
        if is_water {
            text += " ";
            text += OF_WATER;
        }
        text += "\n";
    }
    if map.kind == Kind::Room {
        text += ROOM;
        text += "\n";
    }
    for line in about {
        let line = line.chars().map(|c| if c.is_control() { ' ' } else { c });
        let said: String = "# ".chars().chain(line).take(WIDE).collect();
        text += said.trim_end();
        text += "\n";
    }
    let three = |v: [f64; 3]| v.map(|v| v.to_string()).join(" ");
    let [nx, ny, nz] = grid.size;
    text += &format!("object 1 class gridpositions counts {nx} {ny} {nz}\n");
    text += &format!("origin {}\n", three(grid.origin));
    for step in grid.steps {
        text += &format!("delta {}\n", three(step));
    }
    text += &format!("object 2 class gridconnections counts {nx} {ny} {nz}\n");
    let values = map.values();
    let count = values.len();
    text += &format!("object 3 class array type double rank 0 items {count} data follows\n");
    for k in 0..count {
        // The last axis is the fastest in the file, and the first here.
        let (z, y, x) = (k % nz, k / nz % ny, k / nz / ny);
        // (as short as reads back the same)
        text += &values[(z * ny + y) * nx + x].to_string();
        let is_last = k % 3 == 2 || k + 1 == count;
        text.push(if is_last { '\n' } else { ' ' });
    }
    text += "attribute \"dep\" string \"positions\"\n";
    text += "object \"regular positions regular connections\" class field\n";
    text += "component \"positions\" value 1\n";
    text += "component \"connections\" value 2\n";
    text += "component \"data\" value 3\n";
    text
}

#[cfg(test)]
mod tests {
    use super::*;

    const FILE: &str = "# Data from APBS
#
# POTENTIAL (kT/e)
#
object 1 class gridpositions counts 2 3 2
origin -1.0e+00 2.0 3.0
delta 5.0e-01 0.0 0.0
delta 0.0 1.0 0.0
delta 0.0 0.0 2.0
object 2 class gridconnections counts 2 3 2
object 3 class array type double rank 0 items 12 data follows
0.0 1.0 2.0
3.0 4.0 5.0
-6.0 7.0 8.0
9.0 10.0 11.0
attribute \"dep\" string \"positions\"
object \"regular positions regular connections\" class field
";

    #[test]
    fn a_potential_apbs_wrote() {
        let map = map(FILE).expect("a map");
        assert_eq!(
            (map.kind, map.grid().size),
            (Kind::Potential(Unit::Thermal), [2, 3, 2])
        );
        assert_eq!(map.range(), [-6.0, 11.0]);
        assert_eq!(map.at([-1.0, 2.0, 5.0]), Some(1.0));
        assert_eq!(map.at([-1.0, 4.0, 3.0]), Some(4.0));
        assert_eq!(map.at([-0.5, 2.0, 3.0]), Some(-6.0));
    }

    #[test]
    fn what_is_written_is_read_again() {
        let water = [true, false].map(|is_water| Kind::Presence { is_water });
        for kind in [water[0], water[1], Kind::Room] {
            let read = map(FILE).expect("a map");
            let values = read.values().iter().map(|v| v / 3.0).collect();
            let made = Map::new(kind, *read.grid(), values, false).expect("a map");
            let about = ["of chain A\nand B".into(), "long ".repeat(30)];
            let text = write(&made, &about);
            assert_eq!(map(&text).expect("it is read"), made);
            assert!(text.lines().all(|line| line.chars().count() <= WIDE));
            assert_eq!(text.lines().nth(1), Some("# of chain A and B"));
        }
    }

    #[test]
    fn a_density_mdanalysis_wrote_is_no_potential() {
        let said = "# OpenDX density file written by gridDataFormats.Grid.export()";
        let density = FILE.replace("# Data from APBS", said);
        let kind = |text: &str| map(text).expect("a map").kind;
        assert_eq!(kind(&density), Kind::Potential(Unit::Thermal), "negative");
        assert_eq!(kind(&density.replace("-6.0", "6.0")), Kind::Volume);
    }

    #[test]
    fn what_is_wrong_is_said_with_its_line() {
        let said = |text: &str| map(text).expect_err("it is refused").to_string();
        assert!(said(&FILE.replace("9.0 10.0 11.0\n", "")).contains("12 numbers, and it has 9"));
        assert!(said(&FILE.replace("delta 0.0 1.0 0.0\n", "")).contains("each axis's delta"));
        assert!(said(&FILE.replace("origin", "orient")).starts_with("line 11: the numbers begin"));
        assert_eq!(
            said(&FILE.replace("4.0", "four")),
            "line 13: four: not a number"
        );
        assert!(said("ATOM\n").contains("no map of OpenDX"));
        // (some write `follows` alone)
        assert!(map(&FILE.replace("data follows", "follows")).is_ok());
        // (a count spoiled to billions, which once asked for 4 GB)
        let spoiled = FILE.replace("counts 2 3 2\norigin", "counts 2000 3000 20\norigin");
        assert!(
            said(&spoiled).contains("2000 × 3000 × 20 points are more numbers than it has"),
            "{}",
            said(&spoiled)
        );
        assert!(
            said(&FILE.replace("counts 2 3 2\norigin", "counts 2 0 2\norigin")).contains("counts")
        );
    }
}
