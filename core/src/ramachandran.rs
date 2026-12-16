//! Whether a protein's backbone is bent as backbones are: its Ramachandran plot.
//!
//! Between two peptide bonds an amino acid turns about two bonds only, by φ and by ψ, and most pairs of
//! those angles have its atoms run into one another. Where a model has one that is hardly ever seen, it is
//! mostly wrong there; some are right, and then mostly matter.
//!
//! How often each pair is seen is the Top8000 of the Richardson Lab, by whose numbers MolProbity and the
//! wwPDB's validation reports judge: for each of six kinds of residue, the share of the well-resolved ones of
//! its kind that are somewhere rarer. `ramachandran/top8000.bin.gz` is written from it by
//! `packaging/ramachandran.py`.
//!
//! - Williams C. J. et al. (2018) MolProbity: More and better reference data for improved all-atom
//!   structure validation. *Protein Sci.* 27, 293–315. The data: CC BY 4.0,
//!   <https://github.com/rlabduke/reference_data>.

use std::io::Read;
use std::ops::Range;
use std::sync::OnceLock;

use crate::measure::Measure;
use crate::model::distance;
use crate::polymer::{Polymer, Residue, PEPTIDE_BOND};
use crate::Trajectory;

const TOP8000: &[u8] = include_bytes!("ramachandran/top8000.bin.gz");

/// How many places a grid has a side, and how far apart they are, degrees. The first is at −179°.
const PLACES: usize = 180;
const APART: f64 = 360.0 / PLACES as f64;
/// What the lowest number of a grid but none stands for; the highest stands for 1.
const LEAST: f64 = 1e-7;

/// At least this share is favoured, of every kind.
const FAVOURED: f64 = 0.02;

/// The kinds of residue that bend each in their own way.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Kind {
    /// All but the others.
    General,
    /// Isoleucine and valine, whose side chains branch beside the backbone.
    Branched,
    /// What is before a proline, but for glycine and proline.
    #[doc(alias = "prepro")]
    BeforeProline,
    /// Glycine, which has no side chain to be in the way.
    Glycine,
    /// Proline, after a peptide bond that is trans as most are.
    TransProline,
    /// Proline after one that is cis.
    CisProline,
}

impl Kind {
    /// Every kind, in the order of the grids.
    pub const ALL: [Kind; 6] = [
        Kind::General,
        Kind::Branched,
        Kind::BeforeProline,
        Kind::Glycine,
        Kind::TransProline,
        Kind::CisProline,
    ];

    /// Its name.
    pub fn name(self) -> &'static str {
        match self {
            Kind::General => "general",
            Kind::Branched => "Ile and Val",
            Kind::BeforeProline => "before Pro",
            Kind::Glycine => "Gly",
            Kind::TransProline => "trans Pro",
            Kind::CisProline => "cis Pro",
        }
    }

    /// The least share that is allowed.
    fn allowed(self) -> f64 {
        match self {
            Kind::General => 0.0005,
            Kind::CisProline => 0.002,
            _ => 0.001,
        }
    }

    /// The share of residues of this kind that bend somewhere rarer than by `phi` and `psi`, degrees: from
    /// 1, where most are, to 0, where none is.
    pub fn share(self, phi: f64, psi: f64) -> f64 {
        let grid = &grids()[self as usize * PLACES * PLACES..][..PLACES * PLACES];
        // Between the four places about it, as MolProbity has it; round the circle at its ends.
        let between = |angle: f64| {
            let along = (angle + 180.0).rem_euclid(360.0) / APART - 0.5;
            let from = along.floor();
            let place = |k: f64| (k as i64).rem_euclid(PLACES as i64) as usize;
            let by = along - from;
            [(place(from), 1.0 - by), (place(from + 1.0), by)]
        };
        let mut share = 0.0;
        for (row, down) in between(phi) {
            for (column, across) in between(psi) {
                share += f64::from(grid[row * PLACES + column]) * down * across;
            }
        }
        share
    }

    /// What is to be thought of a residue of this kind that has so large a `share` of the others somewhere
    /// rarer.
    pub fn verdict(self, share: f64) -> Verdict {
        match share {
            share if share >= FAVOURED => Verdict::Favoured,
            share if share >= self.allowed() => Verdict::Allowed,
            _ => Verdict::Outlier,
        }
    }
}

/// What is to be thought of how a residue is bent.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Verdict {
    /// As 98 in 100 are.
    Favoured,
    /// As few are.
    Allowed,
    /// As hardly any is: wrong, or worth a look.
    Outlier,
}

impl Verdict {
    /// Its name.
    pub fn name(self) -> &'static str {
        match self {
            Verdict::Favoured => "favoured",
            Verdict::Allowed => "allowed",
            Verdict::Outlier => "outlier",
        }
    }
}

/// How an amino acid between two others is bent.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bend {
    /// Its alpha carbon, which stands for it.
    pub atom: u32,
    /// Its kind, whose grid it is held to.
    pub kind: Kind,
    /// How far it is turned about its N–Cα, degrees, −180 to 180.
    pub phi: f64,
    /// And about its Cα–C.
    pub psi: f64,
    /// The share of its kind that is bent some rarer way.
    pub share: f64,
}

impl Bend {
    /// What is to be thought of it.
    pub fn verdict(&self) -> Verdict {
        self.kind.verdict(self.share)
    }
}

/// What is needed of a residue's neighbour to say how it is bent: the atom it is joined to there, and what
/// the neighbour is called.
struct Neighbour<'a> {
    joined: u32,
    /// Its alpha carbon, where it has one.
    ca: Option<u32>,
    called: &'a str,
}

/// How each amino acid of `polymer` is bent that is joined to another on either side, its atoms at
/// `positions`: in the order of its backbones. None of a coarse-grained one, whose backbone is not there.
pub fn bends(trajectory: &Trajectory, polymer: &Polymer, positions: &[[f64; 3]]) -> Vec<Bend> {
    let sites: Vec<Range<u32>> = match polymer.backbones.is_empty() {
        true => return Vec::new(),
        false => trajectory.sites(),
    };
    let called = |atoms: &Range<u32>| trajectory.labels[atoms.start as usize].residue.as_str();
    let place = |atom: u32| positions[atom as usize];
    let about = |atoms: [u32; 4]| Measure::of(&atoms.map(place)).map(|angle| angle.number());
    // At the end of a backbone, what is there may be no whole amino acid, and joined to it yet: what
    // caps it, or one whose other atoms were not seen.
    let beside = |it: &Residue, is_before: bool| {
        let k = sites.partition_point(|site| site.end <= it.ca);
        let k = if is_before { k.checked_sub(1)? } else { k + 1 };
        let site = sites.get(k)?;
        let chain = |atom: u32| trajectory.chain_of(atom as usize);
        let named = |name: &str| {
            site.clone()
                .find(|&a| trajectory.labels[a as usize].name == name)
        };
        let (name, end) = if is_before { ("C", it.n) } else { ("N", it.c) };
        let joined = named(name).filter(|&atom| {
            chain(atom) == chain(it.ca) && distance(place(atom), place(end)) <= PEPTIDE_BOND
        })?;
        let ca = named("CA");
        Some(Neighbour {
            joined,
            ca,
            called: called(site),
        })
    };
    let bend = |residues: &[Residue], k: usize| {
        let it = &residues[k];
        let whole = |residue: &Residue, joined: u32| Neighbour {
            joined,
            ca: Some(residue.ca),
            called: called(&residue.atoms),
        };
        let before = match k.checked_sub(1) {
            Some(before) => whole(&residues[before], residues[before].c),
            None => beside(it, true)?,
        };
        let after = match residues.get(k + 1) {
            Some(after) => whole(after, after.n),
            None => beside(it, false)?,
        };
        let phi = about([before.joined, it.n, it.ca, it.c])?;
        let psi = about([it.n, it.ca, it.c, after.joined])?;
        let kind = match called(&it.atoms) {
            "GLY" => Kind::Glycine,
            "PRO" => {
                let omega = before
                    .ca
                    .and_then(|ca| about([ca, before.joined, it.n, it.ca]));
                match omega.is_some_and(|omega| omega.abs() < 90.0) {
                    true => Kind::CisProline,
                    false => Kind::TransProline,
                }
            }
            _ if after.called == "PRO" => Kind::BeforeProline,
            "ILE" | "VAL" => Kind::Branched,
            _ => Kind::General,
        };
        Some(Bend {
            atom: it.ca,
            kind,
            phi,
            psi,
            share: kind.share(phi, psi),
        })
    };
    let atomic = (polymer.backbones.iter()).filter(|b| !b.residues.iter().any(Residue::is_bead));
    let each = atomic.flat_map(|b| (0..b.residues.len()).filter_map(|k| bend(&b.residues, k)));
    each.collect()
}

/// Every grid, one after another, as shares.
fn grids() -> &'static [f32] {
    static GRIDS: OnceLock<Vec<f32>> = OnceLock::new();
    GRIDS.get_or_init(|| {
        let mut bytes = Vec::new();
        let read = flate2::read::GzDecoder::new(TOP8000).read_to_end(&mut bytes);
        read.expect("the grids are in the program");
        let share = |code: u16| match code {
            0 => 0.0,
            code => LEAST.powf(1.0 - f64::from(code - 1) / 65534.0) as f32,
        };
        let codes = bytes
            .as_chunks()
            .0
            .iter()
            .map(|&two| u16::from_le_bytes(two));
        codes.map(share).collect()
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::Path;

    #[test]
    fn every_kind_has_its_grid() {
        assert_eq!(grids().len(), 6 * PLACES * PLACES);
        // As the files of the Top8000 have them, at places of theirs.
        for (kind, phi, psi, share) in [
            (Kind::General, -179.0, -179.0, 0.005_560_270_487),
            (Kind::Branched, -179.0, -165.0, 2.563_011_641e-5),
            (Kind::BeforeProline, -179.0, -171.0, 8.933_212_058e-4),
            (Kind::Glycine, -179.0, -165.0, 0.326_403_005),
            (Kind::TransProline, -155.0, -179.0, 1.506_841_058e-5),
            (Kind::CisProline, -143.0, 17.0, 2.736_726_875e-4),
        ] {
            let has = kind.share(phi, psi);
            assert!((has / share - 1.0).abs() < 2e-4, "{kind:?}: {has}");
        }
        assert_eq!(Kind::TransProline.share(60.0, 60.0), 0.0);
    }

    #[test]
    fn between_places_it_is_between_their_shares_and_round_the_circle() {
        let of = |phi: f64, psi: f64| Kind::Glycine.share(phi, psi);
        let middle = (of(-179.0, 179.0) + of(179.0, 179.0)) / 2.0;
        assert!((of(180.0, 179.0) - middle).abs() < 1e-9);
        assert!((of(-180.0, 179.0) - middle).abs() < 1e-9);
        let four = [(59.0, 31.0), (59.0, 33.0), (61.0, 31.0), (61.0, 33.0)];
        let mean = four.map(|(phi, psi)| of(phi, psi)).iter().sum::<f64>() / 4.0;
        assert!((of(60.0, 32.0) - mean).abs() < 1e-9);
    }

    #[test]
    fn helices_and_strands_are_favoured_and_what_runs_into_itself_is_not() {
        let verdict = |kind: Kind, phi, psi| kind.verdict(kind.share(phi, psi));
        assert_eq!(verdict(Kind::General, -63.0, -42.0), Verdict::Favoured);
        assert_eq!(verdict(Kind::Branched, -120.0, 130.0), Verdict::Favoured);
        assert_eq!(verdict(Kind::General, 60.0, -90.0), Verdict::Outlier);
        // What only glycine does.
        assert_eq!(verdict(Kind::General, 85.0, -170.0), Verdict::Outlier);
        assert_eq!(verdict(Kind::Glycine, 85.0, -170.0), Verdict::Favoured);
        // The least that is allowed is each kind's own.
        assert_eq!(Kind::General.verdict(0.0006), Verdict::Allowed);
        assert_eq!(Kind::Glycine.verdict(0.0006), Verdict::Outlier);
        assert_eq!(Kind::CisProline.verdict(0.0015), Verdict::Outlier);
    }

    #[test]
    fn crambin_is_bent_as_it_should_be() {
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/1crn.pdb");
        let crambin = crate::read(Path::new(path)).expect("it is read");
        let polymer = Polymer::of(&crambin);
        let frame = crambin.frames.at(0);
        let bends = bends(&crambin, &polymer, &frame.positions);
        assert_eq!(bends.len(), 44);
        let count = |kind: Kind| bends.iter().filter(|b| b.kind == kind).count();
        assert_eq!(count(Kind::Glycine), 4);
        assert_eq!(count(Kind::TransProline), 5);
        assert!(bends.iter().all(|b| b.verdict() != Verdict::Outlier));
        // In its first helix, as Biopython has it.
        let label = |b: &Bend| crambin.labels[b.atom as usize].number.to_string();
        let tenth = bends.iter().find(|b| label(b) == "10").expect("Arg 10");
        assert_eq!(tenth.kind, Kind::General);
        assert!((-75.0..-55.0).contains(&tenth.phi) && (-50.0..-30.0).contains(&tenth.psi));
    }
}
