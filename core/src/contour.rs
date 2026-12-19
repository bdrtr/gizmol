//! How a [map](crate::map) is shown: at which level, as lines or a surface, near which atoms.

use std::fmt;

use crate::density;
use crate::map::{Kind, Map, Unit};
use crate::select::Selection;

/// As what a level of a map is drawn.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Shape {
    /// A mesh of lines, as crystallographers look at densities: atoms are seen through it.
    Lines,
    /// A surface with nothing seen behind it.
    Surface,
    /// A surface seen through.
    SeeThrough,
}

impl Shape {
    /// Every shape.
    pub const ALL: [Shape; 3] = [Shape::Lines, Shape::SeeThrough, Shape::Surface];

    /// Its name.
    pub fn name(self) -> &'static str {
        match self {
            Shape::Lines => "lines",
            Shape::Surface => "surface",
            Shape::SeeThrough => "see-through surface",
        }
    }

    /// The one called `name`, its words apart or joined with dashes.
    pub fn named(name: &str) -> Option<Shape> {
        let name = name.trim().to_ascii_lowercase().replace('-', " ");
        let is_it = |s: &Shape| s.name().replace('-', " ") == name;
        Shape::ALL.into_iter().find(is_it)
    }

    /// The one after it, and after the last the first.
    pub fn next(self) -> Shape {
        let at = Shape::ALL.iter().position(|&s| s == self).unwrap_or(0);
        Shape::ALL[(at + 1) % Shape::ALL.len()]
    }
}

/// How a map is shown.
#[derive(Clone, Debug, PartialEq)]
pub struct Contour {
    /// The level: in σ for a crystal's, else in the map's own unit. Not under zero.
    pub level: f64,
    /// Whether what is under the level's negative is shown too, in another colour.
    pub both: bool,
    /// As what.
    pub shape: Shape,
    /// The atoms it is shown near alone, and the frame distances in that are measured in; none, all
    /// that are drawn or, of a map that does not repeat, all of it.
    pub near: Option<(Selection, usize)>,
    /// How far on either side of zero the colours go that a potential gives a molecule's surface
    /// ([`crate::colour::by_potential`]), in its own unit; none, as far as is usual.
    pub scale: Option<f64>,
    /// Whether it is shown.
    pub on: bool,
}

/// What of a [`Contour`] is a number to set.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Dial {
    /// Its level.
    Level,
    /// How far a potential's colours go.
    Scale,
}

/// What was asked for of a [`Contour`]: the rest is as is usual for the map.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Asked {
    /// The level, if it was said.
    pub level: Option<f64>,
    /// Whether under its negative too was.
    pub both: bool,
    /// As what, if it was said.
    pub shape: Option<Shape>,
    /// Near what, if it was.
    pub near: Option<Selection>,
}

impl Asked {
    /// Reads `1.5`, `±3 as lines`, `0.02 as surface around ligand`; or says what is wrong.
    pub fn read(text: &str) -> Result<Asked, String> {
        let (before, near) = match text.split_once(" around ") {
            Some((before, of)) => {
                let of = Selection::parse(of).map_err(|e| format!("{of}: {e}"))?;
                (before, Some(of))
            }
            None => (text, None),
        };
        let (level, shape) = match before.split_once(" as ") {
            Some((level, name)) => {
                let shape = Shape::named(name);
                let names = Shape::ALL.map(Shape::name).join(", ");
                let wrong = || format!("{}: give one of {names}", name.trim());
                (level, Some(shape.ok_or_else(wrong)?))
            }
            None => (before, None),
        };
        let level = level.trim();
        let alone = level.trim_start_matches('±').trim();
        let number = alone.parse::<f64>().ok();
        let number = number.filter(|v| v.is_finite() && *v >= 0.0);
        let wrong = || {
            format!("{level}: give a level, as in `1.5`, `±3 as lines` or `0.02 as surface around ligand`")
        };
        Ok(Asked {
            level: Some(number.ok_or_else(wrong)?),
            both: level.starts_with('±'),
            shape,
            near,
        })
    }
}

impl fmt::Display for Asked {
    /// As [`Asked::read`] reads it, where it has a level.
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        let sign = if self.both { "±" } else { "" };
        let mut level = self.level.iter();
        level.try_for_each(|level| write!(f, "{sign}{level}"))?;
        let mut shape = self.shape.iter();
        shape.try_for_each(|shape| write!(f, " as {}", shape.name()))?;
        let mut near = self.near.iter();
        near.try_for_each(|near| write!(f, " around {}", near.text()))
    }
}

impl Contour {
    /// How `map` is first shown: as most figures of its kind are.
    pub fn of(map: &Map) -> Contour {
        let both = match map.kind {
            Kind::Crystal => is_of_differences(&map.name),
            Kind::Orbital | Kind::Potential(_) => true,
            Kind::Volume | Kind::Electrons | Kind::Presence { .. } | Kind::Room => false,
        };
        Contour {
            level: usual_level(map, both),
            both,
            shape: match map.kind {
                Kind::Crystal => Shape::Lines,
                _ => Shape::SeeThrough,
            },
            near: None,
            scale: None,
            on: true,
        }
    }

    /// The same as `asked`.
    pub fn asked(map: &Map, asked: &Asked) -> Contour {
        let usual = Contour::of(map);
        Contour {
            level: asked.level.unwrap_or(usual.level),
            both: usual.both || asked.both,
            shape: asked.shape.unwrap_or(usual.shape),
            near: asked.near.clone().map(|of| (of, 0)),
            ..usual
        }
    }

    /// How far from the atoms it is shown near it goes, Å.
    pub fn reach(kind: Kind) -> f64 {
        match kind {
            // A density known to an Å or two lies on its atoms; one of cryo-EM's is wider.
            Kind::Crystal => 2.0,
            _ => 3.0,
        }
    }

    /// Its colours, sRGB: where the map is over the level, and where under its negative.
    pub fn colours(&self, kind: Kind) -> [[f32; 3]; 2] {
        match kind {
            // As every crystallographer's program has a density and the differences to it: green and
            // red, the one light and the other dark, for those who do not see red from green.
            Kind::Crystal if self.both => [[0.20, 0.85, 0.50], [0.86, 0.16, 0.16]],
            Kind::Crystal | Kind::Volume | Kind::Presence { .. } | Kind::Room => {
                [[0.36, 0.60, 0.95], [0.95, 0.45, 0.30]]
            }
            Kind::Orbital | Kind::Electrons => [[0.30, 0.55, 0.95], [0.95, 0.55, 0.15]],
            // Positive blue and negative red, as everyone's potentials.
            Kind::Potential(_) => [[0.25, 0.42, 0.95], [0.93, 0.27, 0.27]],
        }
    }

    /// Those colours in words.
    pub fn colour_names(&self, kind: Kind) -> [&'static str; 2] {
        match kind {
            Kind::Crystal if self.both => ["green", "red"],
            Kind::Potential(_) => ["blue", "red"],
            _ => ["blue", "orange"],
        }
    }

    /// What it is of.
    pub fn name(&self, kind: Kind) -> &'static str {
        match kind {
            Kind::Crystal if self.both => "difference density",
            Kind::Crystal | Kind::Electrons => "electron density",
            Kind::Volume => "density",
            Kind::Orbital => "orbital",
            Kind::Potential(_) => "electrostatic potential",
            Kind::Presence { is_water: true } => "water through the run",
            Kind::Presence { is_water: false } => "atoms through the run",
            Kind::Room => "pockets through the run",
        }
    }

    /// Its level of `map` in words: `1.50 σ`, `±0.02`, `0.0235 (4.1 σ)`.
    pub fn written(&self, map: &Map) -> String {
        let sign = if self.both { "±" } else { "" };
        let level = self.level;
        match map.kind {
            Kind::Crystal => format!("{sign}{level:.2} σ"),
            Kind::Potential(unit) => format!("{sign}{} {}", three_digits(level), unit.name()),
            Kind::Volume => {
                let sigmas = map.in_sigmas(level);
                format!("{sign}{} ({sigmas:.1} σ)", three_digits(level))
            }
            Kind::Orbital | Kind::Electrons => format!("{sign}{}", three_digits(level)),
            // In the file's own unit, which a level is asked in, and other programs'; and of water beside it
            // in what says something.
            Kind::Presence { is_water: true } => {
                format!("{} per Å³ ({})", three_digits(level), in_bulks(level))
            }
            Kind::Presence { is_water: false } => format!("{} per Å³", three_digits(level)),
            Kind::Room => format!("{} % of the frames", three_digits(level)),
        }
    }

    /// Each surface's level of `map` in words, the first over it, and the other under its negative:
    /// `+3.00 σ` and `−3.00 σ`, or `1.50 σ` alone.
    pub fn levels_written(&self, map: &Map) -> Vec<String> {
        let one = Contour {
            both: false,
            ..self.clone()
        };
        let level = match map.kind {
            // (a key's line is short)
            Kind::Presence { is_water: true } => in_bulks(self.level),
            _ => one.written(map),
        };
        match self.both {
            true => ["+", "−"].map(|sign| format!("{sign}{level}")).into(),
            false => vec![level],
        }
    }

    /// How far the colours go that `map` gives a surface, in its unit: 5 kT/e, if nothing
    /// else was said. None of a map that is no potential.
    pub fn scale(&self, map: &Map) -> Option<f64> {
        let usual = match map.kind {
            Kind::Potential(Unit::Thermal) => 5.0,
            Kind::Potential(Unit::Atomic) => 0.05,
            _ => return None,
        };
        Some(self.scale.unwrap_or(usual))
    }

    /// That in words: `±5 kT/e`.
    pub fn scale_written(&self, map: &Map) -> Option<String> {
        let Kind::Potential(unit) = map.kind else {
            return None;
        };
        Some(format!(
            "±{} {}",
            three_digits(self.scale(map)?),
            unit.name()
        ))
    }

    /// Where `dial` is between the least and the most it can be set to, from 0 to 1: a level in σ
    /// evenly, all else by how many times it is as much, as an orbital's are a hundredth and a
    /// thousandth.
    pub fn along(&self, map: &Map, dial: Dial) -> f64 {
        let ([least, most], now) = (reach_of(map, dial), self.at(map, dial));
        let along = match is_in_sigmas(map, dial) {
            true => (now - least) / (most - least),
            false => (now.max(least) / least).ln() / (most / least).ln(),
        };
        along.clamp(0.0, 1.0)
    }

    /// Sets `dial` to what is there.
    pub fn set_along(&mut self, map: &Map, dial: Dial, along: f64) {
        let [least, most] = reach_of(map, dial);
        let along = along.clamp(0.0, 1.0);
        let there = match is_in_sigmas(map, dial) {
            // To a twentieth of σ: a finer one is seen no better, and is remembered worse.
            true => ((least + along * (most - least)) * 20.0).round() / 20.0,
            false => least * (most / least).powf(along),
        };
        self.set(dial, there);
    }

    /// Raises `dial` by `steps`, each a tenth of σ or a tenth of what it is.
    pub fn raise(&mut self, map: &Map, dial: Dial, steps: i32) {
        let ([least, most], now) = (reach_of(map, dial), self.at(map, dial));
        let raised = match is_in_sigmas(map, dial) {
            true => now + 0.1 * f64::from(steps),
            false => now * 1.1_f64.powi(steps),
        };
        self.set(dial, raised.clamp(least, most));
    }

    fn at(&self, map: &Map, dial: Dial) -> f64 {
        match dial {
            Dial::Level => self.level,
            Dial::Scale => self.scale(map).unwrap_or(1.0),
        }
    }

    /// Sets `dial` to `to`.
    pub fn set(&mut self, dial: Dial, to: f64) {
        match dial {
            Dial::Level => self.level = to,
            Dial::Scale => self.scale = Some(to),
        }
    }
}

/// How many times as many waters as water has far from everything a `level` per Å³ is: `6.01 × bulk`.
fn in_bulks(level: f64) -> String {
    format!("{} × bulk", three_digits(level / density::WATER))
}

/// Whether `dial` of `map` is counted in σ.
fn is_in_sigmas(map: &Map, dial: Dial) -> bool {
    map.kind == Kind::Crystal && dial == Dial::Level
}

/// The most of `map`, whichever its sign.
fn most(map: &Map) -> f64 {
    let [low, high] = map.range();
    let most = match map.kind {
        Kind::Volume | Kind::Electrons | Kind::Presence { .. } | Kind::Room => high,
        _ => high.max(-low),
    };
    // (one that is nowhere over zero has no level there, and one is needed)
    if most > 0.0 {
        most
    } else {
        1.0
    }
}

/// The least and the most `dial` of `map` can be set to.
fn reach_of(map: &Map, dial: Dial) -> [f64; 2] {
    match (dial, map.kind) {
        (Dial::Scale, Kind::Potential(Unit::Atomic)) => [0.001, 1.0],
        (Dial::Scale, _) => [0.1, 100.0],
        (Dial::Level, Kind::Crystal) => [0.0, most(map).min(10.0)],
        (Dial::Level, _) => [most(map) * 1e-3, most(map)],
    }
}

/// The level that most figures of such a map have, if it has any there.
fn usual_level(map: &Map, both: bool) -> f64 {
    let usual = match map.kind {
        Kind::Crystal if both => 3.0,
        Kind::Crystal => 1.5,
        Kind::Orbital => 0.02,
        Kind::Electrons => 0.002,
        Kind::Potential(Unit::Thermal) => 1.0,
        Kind::Potential(Unit::Atomic) => 0.02,
        // There is none: a reconstruction's numbers are in no unit. Its molecule fills about this
        // much of its box.
        Kind::Volume => return map.over(0.01).max(reach_of(map, Dial::Level)[0]),
        // Twice what water has anywhere; but in a short run it is there in many a place by chance.
        Kind::Presence { is_water: true } => map.over(0.01).max(2.0 * density::WATER),
        Kind::Presence { is_water: false } => map.over(0.01).max(reach_of(map, Dial::Level)[0]),
        // Where there is one in half of the frames.
        Kind::Room => 50.0,
    };
    if usual < most(map) {
        usual
    } else {
        most(map) * 0.3
    }
}

/// Whether a crystal's map called `name` is of the differences to its model, Fo−Fc: its file does
/// not say, and whoever wrote it had to.
fn is_of_differences(name: &str) -> bool {
    let name: String = name
        .to_lowercase()
        .chars()
        .filter(|c| c.is_alphanumeric())
        .collect();
    // `2mFo-DFc` and `2fofc` are not.
    let is_of = |what: &str| {
        let mut found = name.match_indices(what);
        found.any(|(at, _)| !name[..at].trim_end_matches('m').ends_with(['2', '3']))
    };
    name.contains("diff") || name.contains("delfwt") || is_of("fofc") || is_of("fodfc")
}

/// A number to three digits that count: `0.0235`, `1.5`, `12300`.
pub(crate) fn three_digits(v: f64) -> String {
    if v == 0.0 || !v.is_finite() {
        return format!("{v}");
    }
    let before = v.abs().log10().floor() as i32;
    let after = (2 - before).clamp(0, 12) as usize;
    let text = format!("{v:.after$}");
    match text.contains('.') {
        true => text.trim_end_matches('0').trim_end_matches('.').into(),
        false => text,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::map::Grid;
    use crate::vector::dot;

    /// What falls from `most` at the middle of a box, over a floor of nothing.
    fn peak(kind: Kind, most: f64) -> Map {
        let grid = Grid {
            size: [21; 3],
            origin: [-2.5; 3],
            steps: [[0.25, 0.0, 0.0], [0.0, 0.25, 0.0], [0.0, 0.0, 0.25]],
        };
        let at = |i: usize| [i % 21, i / 21 % 21, i / 441].map(|v| v as f64 * 0.25 - 2.5);
        let values = (0..9261).map(|i| (most * (-dot(at(i), at(i))).exp()) as f32);
        Map::new(kind, grid, values.collect(), false).expect("a map")
    }

    #[test]
    fn a_map_is_first_shown_as_its_kind_is() {
        let mut density = peak(Kind::Crystal, 1.0);
        let first = Contour::of(&density);
        assert_eq!(
            (first.level, first.both, first.shape),
            (1.5, false, Shape::Lines)
        );
        assert_eq!(first.written(&density), "1.50 σ");
        density.name = "1iep_diff".into();
        let first = Contour::of(&density);
        assert_eq!((first.level, first.both), (3.0, true));
        assert_eq!(first.written(&density), "±3.00 σ");
        assert_eq!(first.colour_names(density.kind), ["green", "red"]);
        assert_eq!(first.levels_written(&density), ["+3.00 σ", "−3.00 σ"]);
        let orbital = peak(Kind::Orbital, 1.0);
        let first = Contour::of(&orbital);
        assert_eq!((first.level, first.shape), (0.02, Shape::SeeThrough));
        assert_eq!(first.written(&orbital), "±0.02");
        // One that has none of what is usual, at some of its own.
        let faint = peak(Kind::Orbital, 1e-3);
        assert!((Contour::of(&faint).level - 3e-4).abs() < 1e-6);
        // A hundredth of a volume's points are over its level.
        let volume = peak(Kind::Volume, 1.0);
        let first = Contour::of(&volume);
        assert!((first.level - volume.over(0.01)).abs() < 1e-9);
        assert!(first.written(&volume).ends_with(" σ)"));
        // Water through a run, in what a level is asked in and in what it says of water; a key has the last.
        let water = peak(Kind::Presence { is_water: true }, 1.0);
        let mut first = Contour::of(&water);
        assert!((first.level - water.over(0.01)).abs() < 1e-9 && !first.both);
        first.level = 0.2;
        assert_eq!(first.written(&water), "0.2 per Å³ (6.01 × bulk)");
        assert_eq!(first.levels_written(&water), ["6.01 × bulk"]);
        let ions = peak(Kind::Presence { is_water: false }, 1.0);
        assert_eq!(first.written(&ions), "0.2 per Å³");
        assert_eq!(first.levels_written(&ions), ["0.2 per Å³"]);
        let rooms = peak(Kind::Room, 80.0);
        let first = Contour::of(&rooms);
        assert_eq!((first.level, first.both), (50.0, false));
        assert_eq!(first.written(&rooms), "50 % of the frames");
        assert_eq!(first.name(rooms.kind), "pockets through the run");
        // (where it is nowhere twice as often as anywhere, at that all the same)
        let thin = peak(Kind::Presence { is_water: true }, 0.05);
        assert!(Contour::of(&thin).level < 0.05);
    }

    #[test]
    fn differences_are_known_by_what_the_file_is_called() {
        for name in ["1iep_diff", "x_fofc", "model-mFo-DFc", "DELFWT", "Fo-Fc"] {
            assert!(is_of_differences(name), "{name}");
        }
        for name in [
            "1iep", "x_2fofc", "2mFo-DFc", "2Fo-Fc", "3fo2fc", "emd_1234",
        ] {
            assert!(!is_of_differences(name), "{name}");
        }
    }

    #[test]
    fn a_potential_has_a_scale_of_colours_beside_its_level() {
        let potential = peak(Kind::Potential(Unit::Thermal), 40.0);
        let mut contour = Contour::of(&potential);
        assert_eq!(contour.written(&potential), "±1 kT/e");
        assert_eq!(contour.scale(&potential), Some(5.0));
        assert_eq!(
            contour.scale_written(&potential).as_deref(),
            Some("±5 kT/e")
        );
        contour.raise(&potential, Dial::Scale, 1);
        assert_eq!(
            contour.scale_written(&potential).as_deref(),
            Some("±5.5 kT/e")
        );
        contour.set_along(&potential, Dial::Scale, 0.5);
        assert!((contour.scale(&potential).expect("a scale") - 10f64.sqrt()).abs() < 1e-9);
        assert!((contour.along(&potential, Dial::Scale) - 0.5).abs() < 1e-9);
        assert_eq!(contour.level, 1.0, "its level is its own");
        let small = peak(Kind::Potential(Unit::Atomic), 1.0);
        let contour = Contour::of(&small);
        assert_eq!(contour.written(&small), "±0.02 a.u.");
        assert_eq!(contour.scale(&small), Some(0.05));
        assert_eq!(contour.scale(&peak(Kind::Orbital, 1.0)), None);
    }

    #[test]
    fn a_level_is_set_along_a_line_and_by_steps() {
        for (map, level) in [
            (peak(Kind::Crystal, 1.0), 2.35),
            (peak(Kind::Orbital, 1.0), 0.0173),
        ] {
            let mut contour = Contour::of(&map);
            contour.level = level;
            let along = contour.along(&map, Dial::Level);
            contour.set_along(&map, Dial::Level, along);
            assert!((contour.level / level - 1.0).abs() < 1e-9, "{level}");
            contour.set_along(&map, Dial::Level, 7.0);
            assert_eq!(contour.along(&map, Dial::Level), 1.0);
            contour.raise(&map, Dial::Level, -1000);
            assert_eq!(contour.along(&map, Dial::Level), 0.0);
        }
        let density = peak(Kind::Crystal, 1.0);
        let mut contour = Contour::of(&density);
        contour.raise(&density, Dial::Level, 3);
        assert!((contour.level - 1.8).abs() < 1e-9);
    }

    #[test]
    fn what_is_asked_for_is_read() {
        let read = |text: &str| Asked::read(text).expect(text);
        assert_eq!(read("1.5").level, Some(1.5));
        let asked = read("±3 as see-through-surface around ligand or resn 12");
        assert_eq!((asked.level, asked.both), (Some(3.0), true));
        assert_eq!(asked.shape, Some(Shape::SeeThrough));
        assert!(asked.near.is_some_and(|of| of.text().starts_with("ligand")));
        let map = peak(Kind::Orbital, 1.0);
        let contour = Contour::asked(&map, &read("0.05 as surface"));
        assert_eq!(
            (contour.level, contour.shape, contour.both),
            (0.05, Shape::Surface, true)
        );
        for (wrong, says) in [
            ("", "give a level"),
            ("-3", "give a level"),
            ("1.5 as dots", "lines, see-through surface, surface"),
            ("1.5 around within", "within"),
        ] {
            let said = Asked::read(wrong).expect_err(wrong);
            assert!(said.contains(says), "{wrong}: {said}");
        }
    }

    #[test]
    fn numbers_are_written_to_three_digits_that_count() {
        for (v, text) in [
            (0.0235, "0.0235"),
            (0.02, "0.02"),
            (1.5, "1.5"),
            (12345.6, "12346"),
            (0.0, "0"),
            (2e-5, "0.00002"),
        ] {
            assert_eq!(three_digits(v), text);
        }
    }
}
