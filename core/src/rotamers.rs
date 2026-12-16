//! Whether a protein's side chains are bent as side chains are: their rotamers.
//!
//! A side chain turns about its bonds by the angles χ1, χ2 and so on, outwards from the backbone, and about
//! each it mostly keeps to a few places, where its atoms are out of one another's way. Where a model has
//! one that is hardly ever seen, it is mostly wrong there, or drawn where the map shows nothing; some are
//! right, and held so by what is about them.
//!
//! How often each way is seen is the Top8000 of the Richardson Lab, by whose numbers MolProbity and the
//! wwPDB's validation reports judge: for each kind of residue, the share of the well-resolved ones of its
//! kind that are bent some rarer way. `rotamers/top8000.bin.gz` is written from it by
//! `packaging/rotamers.py`.
//!
//! - Hintze B. J., Lewis S. M., Richardson J. S., Richardson D. C. (2016) MolProbity's ultimate rotamer-library
//!   distributions for model validation. *Proteins* 84, 1177–1189. The data: CC BY 4.0,
//!   <https://github.com/rlabduke/reference_data>.
//!
//! A rotamer is called by where its angles are: `p` for plus, near 60°, `t` for trans, near 180°, and `m`
//! for minus, near −60°, with the last one's degrees where that is at the end of a flat group: `mt`, `m-80`.

use std::io::Read;
use std::sync::OnceLock;

use crate::measure::Measure;
use crate::ramachandran::Verdict;
use crate::sequence::letter;
use crate::Trajectory;

const TOP8000: &[u8] = include_bytes!("rotamers/top8000.bin.gz");
const NAMES: &str = include_str!("rotamers/names.txt");

/// At least this share is favoured, and at least that is allowed.
const FAVOURED: f64 = 0.02;
const ALLOWED: f64 = 0.003;

/// A kind of residue whose side chain turns about something.
#[derive(Debug)]
pub struct Kind {
    /// Its name, as `Leu`.
    pub name: &'static str,
    /// Its one letter.
    letter: char,
    /// The atoms of its side chain that its angles are of, those before the first being N and Cα: each
    /// with the names it goes by.
    atoms: &'static [&'static [&'static str]],
    /// How many places its grid has along each of the angles it is judged by, outwards; and over how many
    /// degrees the last of them is: 180 where the end of the side chain is the same turned half round.
    places: &'static [usize],
    last: f64,
}

/// One, whose last angle goes all the way round.
const fn kind(
    name: &'static str,
    letter: char,
    atoms: &'static [&'static [&'static str]],
    places: &'static [usize],
) -> Kind {
    Kind {
        name,
        letter,
        atoms,
        places,
        last: 360.0,
    }
}

/// The same, the last angle of which goes half round.
const fn half(one: Kind) -> Kind {
    Kind { last: 180.0, ..one }
}

const CB: &[&str] = &["CB"];
const CG: &[&str] = &["CG"];
const CD: &[&str] = &["CD"];
const CD1: &[&str] = &["CD1"];

/// Every kind, in the order of the grids; tyrosine has phenylalanine's, and its own none.
pub static KINDS: [Kind; 18] = [
    kind("Arg", 'R', &[CB, CG, CD, &["NE"], &["CZ"]], &[36; 4]),
    kind("Asn", 'N', &[CB, CG, &["OD1"]], &[72; 2]),
    half(kind("Asp", 'D', &[CB, CG, &["OD1"]], &[72, 36])),
    kind("Cys", 'C', &[CB, &["SG"]], &[360]),
    kind("Gln", 'Q', &[CB, CG, CD, &["OE1"]], &[45; 3]),
    half(kind("Glu", 'E', &[CB, CG, CD, &["OE1"]], &[45, 45, 23])),
    kind("His", 'H', &[CB, CG, &["ND1"]], &[72; 2]),
    // (its last carbon is CD in the force fields of CHARMM and GROMACS)
    kind("Ile", 'I', &[CB, &["CG1"], &["CD1", "CD"]], &[72; 2]),
    kind("Leu", 'L', &[CB, CG, CD1], &[72; 2]),
    kind("Lys", 'K', &[CB, CG, CD, &["CE"], &["NZ"]], &[36; 4]),
    // (selenomethionine among them)
    kind("Met", 'M', &[CB, CG, &["SD", "SE"], &["CE"]], &[45; 3]),
    half(kind("Phe", 'F', &[CB, CG, CD1], &[72, 36])),
    // Its ring is one way or the other by the first alone.
    kind("Pro", 'P', &[CB, CG, CD, &["N"]], &[360]),
    kind("Ser", 'S', &[CB, &["OG"]], &[360]),
    kind("Thr", 'T', &[CB, &["OG1"]], &[360]),
    kind("Trp", 'W', &[CB, CG, CD1], &[72; 2]),
    half(kind("Tyr", 'Y', &[CB, CG, CD1], &[72, 36])),
    kind("Val", 'V', &[CB, &["CG1"]], &[360]),
];

impl Kind {
    /// The kind of the residue called `name`, if its side chain turns about anything: not that of glycine,
    /// of alanine, or of any but the twenty and selenomethionine.
    pub fn of(name: &str) -> Option<&'static Kind> {
        let letter = letter(name, false);
        KINDS.iter().find(|kind| kind.letter == letter)
    }

    /// How many angles it is judged by, of those its side chain has.
    pub fn judged_by(&self) -> usize {
        self.places.len()
    }

    /// The share of residues of this kind that are bent some rarer way than by `angles`, χ1 first,
    /// degrees: from 1, as most are, to 0, as none is.
    pub fn share(&self, angles: &[f64]) -> f64 {
        between(self.grid(), self.places, self.last, angles)
    }

    /// The largest share there is for each pair of its first two angles, whatever the others are: what a
    /// plot of those two shows.
    pub fn plane(&self) -> Plane {
        let grid = self.grid();
        let Some((places, _)) = self.places.split_at_checked(2) else {
            return Plane {
                places: self.places,
                last: self.last,
                shares: grid.to_vec(),
            };
        };
        let others = grid.chunks(grid.len() / (places[0] * places[1]));
        Plane {
            places,
            last: if self.places.len() == 2 {
                self.last
            } else {
                360.0
            },
            shares: others
                .map(|of| of.iter().copied().fold(0.0, f32::max))
                .collect(),
        }
    }

    /// What its rotamer about `angles` is called, if that has a name.
    pub fn rotamer(&self, angles: &[f64]) -> Option<&'static str> {
        let round = |k: usize| match k + 1 == self.places.len() {
            true => self.last,
            false => 360.0,
        };
        let is_in = |name: &&Named| {
            name.kind == self.name
                && name.ranges.len() == angles.len()
                && (name.ranges.iter().zip(angles).enumerate()).all(|(k, (&(low, high), angle))| {
                    (low..=high).contains(&angle.rem_euclid(round(k)))
                })
        };
        names().iter().find(is_in).map(|name| name.called)
    }

    fn grid(&self) -> &'static [f32] {
        let its = |kind: &Kind| match kind.name {
            "Tyr" => "Phe",
            name => name,
        };
        let k = KINDS.iter().position(|kind| kind.name == its(self));
        &grids()[k.expect("it is one of them")]
    }
}

/// What is to be thought of a side chain so large a `share` of whose kind is bent some rarer way.
pub fn verdict(share: f64) -> Verdict {
    match share {
        share if share >= FAVOURED => Verdict::Favoured,
        share if share >= ALLOWED => Verdict::Allowed,
        _ => Verdict::Outlier,
    }
}

/// The shares of a kind over its first two angles, or its only one.
pub struct Plane {
    places: &'static [usize],
    last: f64,
    shares: Vec<f32>,
}

impl Plane {
    /// The share about the angles `chi1` and `chi2`, degrees; of a kind with one, the second is nothing.
    pub fn share(&self, chi1: f64, chi2: f64) -> f64 {
        between(&self.shares, self.places, self.last, &[chi1, chi2])
    }
}

/// What `grid` has at `angles`, so many `places` along each, the last over `last` degrees and the others
/// over 360: between the places about it, as MolProbity has it, and round the circle at its ends.
fn between(grid: &[f32], places: &[usize], last: f64, angles: &[f64]) -> f64 {
    let mut about = [(0, 0, 0.0); 4];
    for (k, (&count, angle)) in places.iter().zip(angles).enumerate() {
        let span = if k + 1 == places.len() { last } else { 360.0 };
        let along = angle / span * count as f64 - 0.5;
        let from = along.floor();
        let place = |at: f64| (at as i64).rem_euclid(count as i64) as usize;
        about[k] = (place(from), place(from + 1.0), along - from);
    }
    let about = &about[..places.len()];
    let corner = |which: usize| {
        let (mut at, mut part) = (0, 1.0);
        for (k, (&count, &(this, next, by))) in places.iter().zip(about).enumerate() {
            let (place, of_it) = match which >> k & 1 {
                0 => (this, 1.0 - by),
                _ => (next, by),
            };
            at = at * count + place;
            part *= of_it;
        }
        f64::from(grid[at]) * part
    };
    (0..1 << places.len()).map(corner).sum()
}

/// How a side chain is bent.
#[derive(Clone, Copy, Debug)]
pub struct SideChain {
    /// The alpha carbon of its residue, which stands for it.
    pub atom: u32,
    /// Its kind, whose grid it is held to.
    pub kind: &'static Kind,
    /// How far it is turned about each of its bonds, degrees, −180 to 180; nothing after the last.
    angles: [f64; 4],
    /// The share of its kind that is bent some rarer way.
    pub share: f64,
}

impl SideChain {
    /// How far it is turned about each of its bonds, χ1 first, degrees from −180 to 180.
    #[doc(alias = "chi")]
    pub fn angles(&self) -> &[f64] {
        &self.angles[..self.kind.atoms.len() - 1]
    }

    /// What is to be thought of it.
    pub fn verdict(&self) -> Verdict {
        verdict(self.share)
    }

    /// What the rotamer it is nearest is called, as `mt`; nothing of one that is as hardly any is.
    pub fn rotamer(&self) -> Option<&'static str> {
        match self.verdict() {
            Verdict::Outlier => None,
            _ => self.kind.rotamer(self.angles()),
        }
    }
}

/// How the side chain of each residue is bent that has all the atoms its angles are of, at `positions`: in
/// the order of the atoms. Of a residue in several conformations, the first.
pub fn side_chains(trajectory: &Trajectory, positions: &[[f64; 3]]) -> Vec<SideChain> {
    if trajectory.labels.len() != positions.len() {
        return Vec::new();
    }
    let bent = |residue: std::ops::Range<u32>| {
        let label = |atom: u32| &trajectory.labels[atom as usize];
        let called = label(residue.start).residue;
        let kind = Kind::of(called.as_str())?;
        let named = |names: &[&str]| {
            let is_it = |&atom: &u32| {
                label(atom).residue == called && names.contains(&label(atom).name.as_str())
            };
            residue.clone().find(is_it)
        };
        let atom = named(&["CA"])?;
        // The four atoms of each angle, one after another along the side chain.
        let mut along = vec![named(&["N"])?, atom];
        for names in kind.atoms {
            along.push(named(names)?);
        }
        let mut angles = [0.0; 4];
        for (angle, four) in angles.iter_mut().zip(along.windows(4)) {
            let places: Vec<[f64; 3]> = four.iter().map(|&a| positions[a as usize]).collect();
            *angle = Measure::of(&places)?.number();
        }
        Some(SideChain {
            atom,
            kind,
            angles,
            share: kind.share(&angles[..kind.atoms.len() - 1]),
        })
    };
    trajectory.sites().into_iter().filter_map(bent).collect()
}

/// A rotamer's name, and between which angles side chains of its kind have it.
struct Named {
    kind: &'static str,
    called: &'static str,
    ranges: Vec<(f64, f64)>,
}

fn names() -> &'static [Named] {
    static NAMED: OnceLock<Vec<Named>> = OnceLock::new();
    NAMED.get_or_init(|| {
        let lines = NAMES.lines().filter(|line| !line.starts_with('#'));
        let named = lines.filter_map(|line| {
            let mut words = line.split(' ');
            let (kind, called) = (words.next()?, words.next()?);
            let range = |word: &str| {
                let (low, high) = word.split_once('-')?;
                Some((low.parse().ok()?, high.parse().ok()?))
            };
            Some(Named {
                kind,
                called,
                ranges: words.map(range).collect::<Option<_>>()?,
            })
        });
        named.collect()
    })
}

/// The grid of every kind, as shares; that of tyrosine is empty.
fn grids() -> &'static [Vec<f32>] {
    static GRIDS: OnceLock<Vec<Vec<f32>>> = OnceLock::new();
    GRIDS.get_or_init(|| {
        let mut bytes = Vec::new();
        let read = flate2::read::GzDecoder::new(TOP8000).read_to_end(&mut bytes);
        read.expect("the grids are in the program");
        let mut bytes = bytes.into_iter();
        let mut number = || {
            let mut value = 0;
            for shift in (0..).step_by(7) {
                let byte = bytes.next().expect("the grids are whole");
                value |= u32::from(byte & 127) << shift;
                if byte < 128 {
                    break;
                }
            }
            value
        };
        let each = KINDS.iter().map(|kind| {
            if kind.name == "Tyr" {
                return Vec::new();
            }
            let whole = f64::from(number());
            let count = kind.places.iter().product();
            let shares = (0..count).map(|_| (f64::from(number()) / whole) as f32);
            shares.collect()
        });
        each.collect()
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::Path;

    fn kind_of(name: &str) -> &'static Kind {
        Kind::of(name).expect(name)
    }

    #[test]
    fn every_kind_has_its_grid_and_its_names() {
        for kind in &KINDS {
            let count: usize = kind.places.iter().product();
            assert_eq!(kind.grid().len(), count, "{}", kind.name);
            let its = |name: &&Named| name.kind == kind.name;
            assert!(names().iter().filter(its).count() >= 2, "{}", kind.name);
        }
        assert_eq!(names().len(), 226);
        // As the files of the Top8000 have them, at places of theirs.
        for (name, angles, share) in [
            ("ARG", &[315.0, 115.0, 195.0, 65.0][..], 3.941_749_699e-4),
            ("LYS", &[235.0, 125.0, 45.0, 165.0], 1.763_979_538e-4),
            ("ASP", &[2.5, 72.5], 1.403_469_376e-5),
            ("GLU", &[4.0, 140.0, 160.434_782_609], 3.554_354_973e-5),
            ("MET", &[4.0, 148.0, 92.0], 5.523_946_307e-5),
            ("TYR", &[2.5, 52.5], 1.958_710_385e-5),
            ("PRO", &[0.5, 36.0, -30.0], 0.011_154_822),
            ("VAL", &[0.5], 9.276_824_616e-4),
        ] {
            let has = kind_of(name).share(angles);
            assert!((has / share - 1.0).abs() < 1e-6, "{name}: {has}");
        }
    }

    #[test]
    fn between_places_it_is_between_their_shares_and_round_the_circle() {
        let of = |chi1: f64, chi2: f64| kind_of("LEU").share(&[chi1, chi2]);
        let four = [
            (-67.5, 177.5),
            (-67.5, -177.5),
            (-62.5, 177.5),
            (-62.5, -177.5),
        ];
        let mean = four.iter().map(|&(a, b)| of(a, b)).sum::<f64>() / 4.0;
        assert!((of(-65.0, 180.0) - mean).abs() < 1e-9);
        assert!((of(-65.0, -180.0) - mean).abs() < 1e-9);
        // The ring of phenylalanine is the same turned half round, that of tryptophan is not.
        let turned = |name: &str| {
            let kind = kind_of(name);
            (kind.share(&[-65.0, 95.0]) - kind.share(&[-65.0, -85.0])).abs()
        };
        assert!(turned("PHE") < 1e-9 && turned("TRP") > 0.1);
    }

    #[test]
    fn a_rotamer_is_called_by_where_its_angles_are() {
        let called = |name: &str, angles: &[f64]| kind_of(name).rotamer(angles);
        assert_eq!(called("LEU", &[-65.0, 175.0]), Some("mt"));
        assert_eq!(called("LEU", &[180.0, 65.0]), Some("tp"));
        assert_eq!(called("MSE", &[-66.0, -178.0, 70.0]), Some("mtp"));
        // One whose last group is flat and the same turned half round, and one whose is not.
        assert_eq!(called("PHE", &[-66.0, 99.0]), Some("m-80"));
        assert_eq!(called("PHE", &[-66.0, -81.0]), Some("m-80"));
        assert_eq!(called("ASN", &[-64.0, 115.0]), Some("m110"));
        assert_eq!(called("ASN", &[-64.0, -65.0]), Some("m-40"));
        assert_eq!(called("PRO", &[-25.0, 36.0, -32.0]), Some("Cg_exo"));
        assert!(
            Kind::of("GLY").is_none() && Kind::of("ALA").is_none() && Kind::of("HEM").is_none()
        );
    }

    #[test]
    fn a_plane_has_the_best_that_the_angles_after_it_can_be() {
        let lysine = kind_of("LYS");
        let plane = lysine.plane();
        let at = |chi3: f64, chi4: f64| lysine.share(&[295.0, 175.0, chi3, chi4]);
        let best = (0..36 * 36).map(|k| {
            at(
                f64::from(k / 36) * 10.0 + 5.0,
                f64::from(k % 36) * 10.0 + 5.0,
            )
        });
        assert!((plane.share(295.0, 175.0) - best.fold(0.0, f64::max)).abs() < 1e-9);
        // Of those with two angles and with one it is the grid.
        let leucine = kind_of("LEU");
        assert_eq!(
            leucine.plane().share(-70.0, 170.0),
            leucine.share(&[-70.0, 170.0])
        );
        assert_eq!(
            kind_of("SER").plane().share(64.0, 0.0),
            kind_of("SER").share(&[64.0])
        );
        assert_eq!(
            kind_of("ASP").plane().share(64.0, 10.0),
            kind_of("ASP").share(&[64.0, -170.0])
        );
    }

    #[test]
    fn crambin_has_the_rotamers_its_validation_report_has() {
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/1crn.pdb");
        let crambin = crate::read(Path::new(path)).expect("it is read");
        let frame = crambin.frames.at(0);
        let sides = side_chains(&crambin, &frame.positions);
        // All of its 46 but four glycines and five alanines.
        assert_eq!(sides.len(), 37);
        assert!(sides.iter().all(|side| side.verdict() != Verdict::Outlier));
        let of = |number: &str| {
            let is_it = |side: &&SideChain| crambin.labels[side.atom as usize].number == number;
            sides.iter().find(is_it).expect(number)
        };
        assert_eq!(of("7").rotamer(), Some("mt"));
        assert_eq!(of("10").rotamer(), Some("tpp-160"));
        assert_eq!(of("10").angles().len(), 4);
        assert_eq!(of("36").verdict(), Verdict::Allowed);
        assert_eq!(of("44").rotamer(), Some("m-80"));
        // One without its last atom is not judged.
        let mut cut = frame.positions.clone();
        let last = |label: &crate::AtomLabel| label.number == "44" && label.name == "CD1";
        cut[crambin.labels.iter().position(last).expect("Tyr 44")] = [f64::NAN; 3];
        assert_eq!(side_chains(&crambin, &cut).len(), 36);
    }
}
