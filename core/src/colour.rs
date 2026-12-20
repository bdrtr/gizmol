//! Colourings: how atoms and a cartoon's amino acids and nucleotides are coloured, apart from how
//! they are drawn.
//!
//! - **standard**: atoms by element (CPK, Jmol's palette), the cartoon by structure (Jmol's
//!   scheme: [`Secondary::colour`] for a protein, violet for DNA, magenta for RNA);
//! - **chain**: each chain a colour, in the order the file first names them (ten, and
//!   the same again from the eleventh chain): the cartoon and the chain's carbon atoms, other
//!   elements by element so a ligand's oxygens and nitrogens still read as such (PyMOL's
//!   `util.cbc`);
//! - **rainbow**: each chain from blue at its first amino acid or nucleotide to red at its last,
//!   the cartoon and their carbons; other atoms as standard. What it shows is how a chain folds:
//!   which ends of it are near;
//! - **B factor**: every atom from blue, the lowest, through grey to red, the highest, and the
//!   cartoon as its alpha carbons or C4′s: how well each place is known, or how much it moves. The
//!   ends are where a twentieth of the atoms but water's are beyond, so that a few loose ones do
//!   not turn the rest one blue;
//! - **confidence**: a predicted structure's, in the four steps and colours AlphaFold's database
//!   shows it in;
//! - **charge**: every atom from red, the most negative, through grey to blue, the most positive, as
//!   chemistry colours them, as far on one side as on the other; the cartoon as standard;
//! - **hydrophobicity**: each amino acid from teal, the least hydrophobic, through grey to ochre, the most, by
//!   Kyte and Doolittle's numbers: the cartoon, the carbons and beads as **chain** has them, and a surface all
//!   over, so that a pocket shows where it is greasy. Ligands, water and DNA are as standard;
//! - **values**: each residue by a number someone's own table has for it ([`crate::values`]), from blue
//!   through grey to red as B factors are, where **hydrophobicity** has its colours; yellow on an amino
//!   acid or nucleotide that the table has none for;
//! - **potential**: a molecular surface by an electrostatic potential, red to blue as charges are
//!   ([`by_potential`]). It is of places and not of atoms: these, and the cartoon, are as standard;
//! - **structure**: where there are several, each of them a colour, as **chain** gives each chain
//!   one: what is seen where one is laid over another;
//! - **one's own** ([`Rgb`]): the cartoon and the carbons in the colour someone chose, as **chain** has
//!   them in the chain's (PyMOL's `util.cbag` and its like), and a surface in it all over.
//!
//! An atom the file does not name (XYZ) keeps its element's colour in every colouring.

use std::borrow::Cow;
use std::collections::HashMap;
use std::ops::Range;

use crate::domains::Classified;
use crate::map::Map;
use crate::measure::signed;
use crate::mesh::TriMesh;
use crate::model::ChainOf;
use crate::polymer::{NucleicAcid, Polymer};
use crate::secondary::Secondary;
use crate::values::{self, Values};
use crate::Trajectory;

pub(crate) mod hydrophobicity;
mod rgb;

pub use hydrophobicity::hydrophobicity;
pub use rgb::Rgb;

/// How atoms and amino acids are coloured.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Colouring {
    /// Atoms by element, the cartoon by structure.
    #[default]
    Standard,
    /// By chain.
    Chain,
    /// Each chain from blue to red, first amino acid to last.
    Rainbow,
    /// By [`Trajectory::b_factors`].
    BFactor,
    /// By the same, taken as a prediction's confidence.
    Confidence,
    /// By [`Trajectory::charges`].
    Charge,
    /// Each amino acid by how hydrophobic it is ([`hydrophobicity()`]).
    Hydrophobicity,
    /// Each domain that Pfam has of its proteins in a colour of its own ([`Trajectory::domains`]).
    Pfam,
    /// Each domain that CATH has of them.
    Cath,
    /// Each residue by [`Trajectory::values`].
    Values,
    /// Each residue by how well it fits a map ([`Trajectory::fit`]).
    QScore,
    /// Each residue by how far it lies from its like in the first structure ([`Trajectory::displaced`]).
    Displacement,
    /// A surface by a potential's map.
    Potential,
    /// By structure, of several.
    Structure,
    /// All in one colour, that someone chose: the cartoon, surfaces, and the carbons and beads; or,
    /// where a part of what is drawn has neither, as water has not, all its atoms.
    Own(Rgb),
}

/// A colour as it is written everywhere, `0xRRGGBB`, sRGB 0–1.
pub(crate) const fn written(colour: u32) -> [f32; 3] {
    [
        (colour >> 16 & 0xFF) as f32 / 255.0,
        (colour >> 8 & 0xFF) as f32 / 255.0,
        (colour & 0xFF) as f32 / 255.0,
    ]
}

/// The B factors' scale: lowest, middle and highest (Moreland's cool to warm, 2009), and the charges'
/// the other way round. Told apart without telling red from green, and its grey middle seen on white
/// paper.
const B_SCALE: [[f32; 3]; 3] = [written(0x3B4CC0), written(0xDDDDDD), written(0xB40426)];

/// Confidence's steps, as AlphaFold's database colours them: the pLDDT each is for above, and its
/// colour.
pub(crate) const CONFIDENCES: [(f32, [f32; 3]); 4] = [
    (90.0, written(0x0053D6)),
    (70.0, written(0x65CBF3)),
    (50.0, written(0xFFDB13)),
    (f32::NEG_INFINITY, written(0xFF7D45)),
];

/// DNA's colour in Jmol's structure scheme.
pub(crate) const DNA: [f32; 3] = written(0xAE00FE);
/// RNA's.
pub(crate) const RNA: [f32; 3] = written(0xFD0081);

/// The colour of what is in no domain, where domains are coloured: white, since every grey between is
/// one of the chains' colours to some eye (the module `sight` holds it to that).
pub const OUTSIDE: [f32; 3] = [1.0, 1.0, 1.0];

/// For chains, ten colours of which any two are told apart, by those who do not see red from green
/// too (the module `sight` holds them to it): the nearest to Tableau 10 that are. Its own third and
/// fifth, a red and a green, are one colour to such eyes. The first four differ most, since most
/// structures have no more chains.
pub(crate) const CHAINS: [[f32; 3]; 10] = [
    written(0x3F6EAB),
    written(0xEE7F07),
    written(0x6CBDDB),
    written(0xECC942),
    written(0xC14772),
    written(0x53B06C),
    written(0xDBCCC1),
    written(0xAB7FAF),
    written(0xAA6F27),
    written(0xF190A7),
];

/// Along a chain, at even steps from its first residue to its last: from blue to red as a rainbow
/// goes, through lighter colours to a yellow. What lies a quarter of the chain apart is told apart by
/// those who do not see red from green too; in a rainbow of one brightness, they see one colour from
/// its green to its orange.
const RAINBOW: [[f32; 3]; 9] = [
    written(0x2A2FC8),
    written(0x2A7AE6),
    written(0x35B5E0),
    written(0x7FD3B8),
    written(0xD8E070),
    written(0xFBCB3A),
    written(0xF58A20),
    written(0xDC3A1A),
    written(0xA80C12),
];

impl Colouring {
    /// Every colouring there is but for those of [one's own](Colouring::Own), in the order a viewer
    /// steps through them.
    pub const ALL: [Colouring; 14] = [
        Colouring::Standard,
        Colouring::Chain,
        Colouring::Rainbow,
        Colouring::BFactor,
        Colouring::Confidence,
        Colouring::Charge,
        Colouring::Hydrophobicity,
        Colouring::Pfam,
        Colouring::Cath,
        Colouring::Values,
        Colouring::QScore,
        Colouring::Displacement,
        Colouring::Potential,
        Colouring::Structure,
    ];

    /// Its name, for a viewer to show: of one's own, the colour's.
    pub fn name(self) -> Cow<'static, str> {
        let name = match self {
            Colouring::Standard => "standard",
            Colouring::Chain => "chain",
            Colouring::Rainbow => "rainbow",
            Colouring::BFactor => "B factor",
            Colouring::Confidence => "confidence",
            Colouring::Charge => "charge",
            Colouring::Hydrophobicity => "hydrophobicity",
            Colouring::Pfam => "Pfam",
            Colouring::Cath => "CATH",
            Colouring::Values => "values",
            Colouring::QScore => "Q-score",
            Colouring::Displacement => "displacement",
            Colouring::Potential => "potential",
            Colouring::Structure => "structure",
            Colouring::Own(colour) => return colour.to_string().into(),
        };
        name.into()
    }

    /// The colouring called `name`, in any case, its words apart by spaces or dashes: `b-factor`; or
    /// everything in the colour it is one of ([`Rgb::read`]).
    pub fn named(name: &str) -> Option<Colouring> {
        let mut all = Colouring::ALL.into_iter();
        let one = all.find(|c| crate::style::is_named(&c.name(), name));
        one.or_else(|| Rgb::read(name).map(Colouring::Own))
    }

    /// The same, or what there is in place of what is none.
    pub fn read(name: &str) -> Result<Colouring, String> {
        Colouring::named(name).ok_or_else(|| {
            format!(
                "no colouring `{}`: {}, or a colour, as orange or #ff8c00",
                name.trim(),
                Colouring::ALL.map(Colouring::name).join(", ")
            )
        })
    }

    /// Whose domains this colours by, if it does.
    pub fn classified(self) -> Option<Classified> {
        match self {
            Colouring::Pfam => Some(Classified::Pfam),
            Colouring::Cath => Some(Classified::Cath),
            _ => None,
        }
    }

    /// Which of the domains this colours by each atom's residue is in, counted among those from 0: the
    /// colour it takes of the chains' in turn. None for an atom that is in none, which is [`OUTSIDE`].
    pub fn domains(self, trajectory: &Trajectory) -> Vec<Option<usize>> {
        let by = self.classified();
        let is_its = |domain: &crate::domains::Domain| Some(domain.by) == by;
        let mut rank = Vec::with_capacity(trajectory.domains.len());
        let mut before = 0;
        for domain in &trajectory.domains {
            rank.push(before);
            before += usize::from(is_its(domain));
        }
        let of = trajectory.in_domains(is_its);
        of.into_iter()
            .map(|domain| domain.map(|k| rank[k]))
            .collect()
    }

    /// The numbers `trajectory` was given that this colours residues by, if it was given them.
    pub(crate) fn given(self, trajectory: &Trajectory) -> Option<&Values> {
        match self {
            Colouring::Values => trajectory.values.as_deref(),
            Colouring::QScore => trajectory.fit.as_deref(),
            Colouring::Displacement => trajectory.displaced.as_deref(),
            _ => None,
        }
    }

    /// Whether it says something of `trajectory`: not of its B factors or charges where the file gives
    /// none, nor of them as what they are not. A potential is not in it, and says nothing here.
    pub fn suits(self, trajectory: &Trajectory) -> bool {
        let given = !trajectory.b_factors.is_empty();
        let mut starts = trajectory.wholes().into_iter().map(|w| w.start as usize);
        let mut is_confidence = |wanted| starts.any(|i| trajectory.is_confidence(i) == wanted);
        match self {
            Colouring::BFactor => given && is_confidence(false),
            Colouring::Confidence => given && is_confidence(true),
            Colouring::Charge => !trajectory.charges.is_empty(),
            Colouring::Hydrophobicity => {
                let mut labels = trajectory.labels.iter();
                labels.any(|label| hydrophobicity(&label.residue).is_some())
            }
            Colouring::Values | Colouring::QScore | Colouring::Displacement => {
                self.given(trajectory).is_some()
            }
            Colouring::Potential => false,
            Colouring::Structure => trajectory.structures.len() > 1,
            Colouring::Pfam | Colouring::Cath => {
                let by = self.classified();
                trajectory
                    .domains
                    .iter()
                    .any(|domain| Some(domain.by) == by)
            }
            _ => true,
        }
    }

    /// The colouring after this one in [`ALL`](Self::ALL) that `suits`, the first after the last and
    /// after one that is not among them.
    pub fn next(self, suits: impl Fn(Colouring) -> bool) -> Colouring {
        let at = Self::ALL.iter().position(|&c| c == self);
        let mut after = Self::ALL.iter().cycle().skip(at.map_or(0, |at| at + 1));
        after.find(|&&c| suits(c)).copied().unwrap_or_default()
    }

    /// What its colours say of `trajectory`, for one that needs saying.
    pub fn legend(self, trajectory: &Trajectory) -> Option<String> {
        let what = match self {
            Colouring::BFactor => "B factor",
            Colouring::Confidence => "confidence",
            Colouring::Hydrophobicity => {
                return Some(match self.suits(trajectory) {
                    true => "hydrophobicity: teal −4.5, arginine, through grey, ochre +4.5, isoleucine: \
                             Kyte & Doolittle 1982"
                        .into(),
                    false => "hydrophobicity: there are no amino acids".into(),
                });
            }
            Colouring::Pfam | Colouring::Cath => {
                let by = self.classified()?;
                let count = trajectory.domains.iter().filter(|d| d.by == by).count();
                return Some(match count {
                    0 => format!(
                        "{}: its domains are not here: `domains` fetches them",
                        by.name()
                    ),
                    1 => format!("{}: 1 domain, in a colour; white is in none", by.name()),
                    _ => format!(
                        "{}: {count} domains, each in a colour; white is in none",
                        by.name()
                    ),
                });
            }
            Colouring::Values => {
                let said = trajectory.values.as_ref().map(|values| values.said());
                return Some(said.unwrap_or_else(|| "values: no table of them was given".into()));
            }
            Colouring::QScore => {
                let said = trajectory.fit.as_ref().map(|fit| fit.said());
                return Some(said.unwrap_or_else(|| "Q-score: there is no density to fit".into()));
            }
            Colouring::Displacement => {
                let said = trajectory.displaced.as_ref().map(|values| values.said());
                let none = || "displacement: there is no structure beside the first".into();
                return Some(said.unwrap_or_else(none));
            }
            Colouring::Charge => {
                let most = most_charged(trajectory);
                return Some(match most > 0.0 {
                    true => format!(
                        "charge: red {}, through grey, blue {} e",
                        signed(-most),
                        signed(most)
                    ),
                    false => "charge: the file gives none".to_string(),
                });
            }
            _ => return None,
        };
        if trajectory.b_factors.is_empty() {
            return Some(format!("{what}: the file gives none"));
        }
        Some(if self == Colouring::Confidence {
            "confidence (pLDDT): blue above 90, light blue above 70, yellow above 50, orange below"
                .to_string()
        } else {
            let (low, high) = b_range(trajectory, &self.valued(trajectory));
            format!("B factor: blue {low:.1} or less, through grey, red {high:.1} or more")
        })
    }

    /// Each atom's colour as balls and sticks draw it, sRGB 0–1, in atom order.
    pub fn atoms(self, trajectory: &Trajectory, polymer: &Polymer) -> Vec<[f32; 3]> {
        let atoms = 0..trajectory.elements.len();
        let mut colours: Vec<[f32; 3]> = atoms.map(|i| trajectory.particle(i).color()).collect();
        let labelled = trajectory.labels.len() == trajectory.elements.len();
        let carbon = |i: usize| trajectory.particle(i).is_painted();
        match self {
            Colouring::Standard | Colouring::Potential => {}
            Colouring::Chain if labelled => {
                let chains = chain_colours(trajectory);
                for (i, colour) in colours.iter_mut().enumerate() {
                    if carbon(i) && !trajectory.labels[i].is_blank() {
                        *colour = chains[&trajectory.chain_of(i)];
                    }
                }
            }
            Colouring::Rainbow => {
                let residues = rainbow(trajectory, polymer);
                for ((atoms, _), colour) in polymer.monomers().zip(residues) {
                    for atom in atoms {
                        if carbon(atom as usize) {
                            colours[atom as usize] = colour;
                        }
                    }
                }
            }
            Colouring::BFactor | Colouring::Confidence if !trajectory.b_factors.is_empty() => {
                let by_b = self.by_b(trajectory);
                let valued = colours.iter_mut().zip(by_b);
                valued.for_each(|(colour, b)| *colour = b.unwrap_or(*colour));
            }
            Colouring::Charge => {
                let most = most_charged(trajectory);
                let charged = colours.iter_mut().zip(&trajectory.charges);
                for (colour, charge) in charged.filter(|(_, q)| q.is_finite()) {
                    *colour = on_scale(1.0 - charge / most);
                }
            }
            Colouring::Structure if trajectory.structures.len() > 1 => {
                for (k, whole) in trajectory.wholes().into_iter().enumerate() {
                    let atoms = (whole.start as usize..whole.end as usize).filter(|&i| carbon(i));
                    atoms.for_each(|i| colours[i] = CHAINS[k % CHAINS.len()]);
                }
            }
            Colouring::Hydrophobicity => {
                let numbers = hydrophobicity::of_atoms(trajectory);
                for (i, colour) in colours.iter_mut().enumerate().filter(|(i, _)| carbon(*i)) {
                    *colour = numbers[i].map_or(*colour, hydrophobicity::colour);
                }
            }
            Colouring::Values | Colouring::QScore | Colouring::Displacement => {
                let by_value = values::colours(self.given(trajectory), trajectory, polymer);
                for (i, colour) in colours.iter_mut().enumerate().filter(|(i, _)| carbon(*i)) {
                    *colour = by_value[i].unwrap_or(*colour);
                }
            }
            Colouring::Pfam | Colouring::Cath if self.suits(trajectory) => {
                let domains = self.domains(trajectory);
                for (i, colour) in colours.iter_mut().enumerate().filter(|(i, _)| carbon(*i)) {
                    *colour = domains[i].map_or(OUTSIDE, |k| CHAINS[k % CHAINS.len()]);
                }
            }
            Colouring::Own(own) => {
                let painted = colours.iter_mut().enumerate().filter(|(i, _)| carbon(*i));
                painted.for_each(|(_, colour)| *colour = own.shares());
            }
            Colouring::Chain
            | Colouring::BFactor
            | Colouring::Confidence
            | Colouring::Pfam
            | Colouring::Cath
            | Colouring::Structure => {}
        }
        colours
    }

    /// Each atom's colour as a surface round it has it: the same, but of a colour of one's own, which
    /// it has everywhere, and of a residue's hydrophobicity or value, which all its atoms have.
    pub fn surface(self, trajectory: &Trajectory, polymer: &Polymer) -> Vec<[f32; 3]> {
        match self {
            Colouring::Own(own) => vec![own.shares(); trajectory.elements.len()],
            Colouring::Hydrophobicity => {
                let numbers = hydrophobicity::of_atoms(trajectory).into_iter();
                let colours = self.atoms(trajectory, polymer).into_iter().zip(numbers);
                let colour =
                    |(is, number): (_, Option<f32>)| number.map_or(is, hydrophobicity::colour);
                colours.map(colour).collect()
            }
            Colouring::Values | Colouring::QScore | Colouring::Displacement => {
                let by_value =
                    values::colours(self.given(trajectory), trajectory, polymer).into_iter();
                let colours = self.atoms(trajectory, polymer).into_iter().zip(by_value);
                colours.map(|(is, value)| value.unwrap_or(is)).collect()
            }
            _ => self.atoms(trajectory, polymer),
        }
    }

    /// Each amino acid's and nucleotide's colour as the cartoon draws it, sRGB 0–1, in the order
    /// [`Polymer::monomers`] gives them and [`crate::cartoon::ribbons`] numbers them.
    /// `structure` is the amino acids', as [`crate::secondary::assign`] gives it.
    pub fn residues(
        self,
        trajectory: &Trajectory,
        polymer: &Polymer,
        structure: &[Vec<Secondary>],
    ) -> Vec<[f32; 3]> {
        match self {
            Colouring::Standard => {
                let nucleotides = polymer.nucleic.iter().flat_map(|b| &b.nucleotides);
                let amino = structure.iter().flatten().map(|k| k.colour());
                amino
                    .chain(nucleotides.map(|n| match n.acid {
                        NucleicAcid::Dna => DNA,
                        NucleicAcid::Rna => RNA,
                    }))
                    .collect()
            }
            Colouring::Chain => {
                let chains = chain_colours(trajectory);
                polymer
                    .monomers()
                    .map(|(_, trace)| chains[&trajectory.chain_of(trace as usize)])
                    .collect()
            }
            Colouring::Rainbow => rainbow(trajectory, polymer),
            Colouring::BFactor | Colouring::Confidence => {
                let standard = Colouring::Standard.residues(trajectory, polymer, structure);
                if trajectory.b_factors.is_empty() {
                    return standard;
                }
                let atoms = self.by_b(trajectory);
                let traces = polymer.monomers().enumerate();
                traces
                    .map(|(k, (_, trace))| {
                        let without = || standard.get(k).copied().unwrap_or([0.5; 3]);
                        atoms[trace as usize].unwrap_or_else(without)
                    })
                    .collect()
            }
            Colouring::Structure if trajectory.structures.len() > 1 => {
                let of = |trace| trajectory.structure_of(trace as usize);
                let traces = polymer.monomers().map(|(_, trace)| trace);
                traces.map(|t| CHAINS[of(t) % CHAINS.len()]).collect()
            }
            Colouring::Hydrophobicity => {
                let numbers = hydrophobicity::of_atoms(trajectory);
                let mut colours = Colouring::Standard.residues(trajectory, polymer, structure);
                for ((_, trace), colour) in polymer.monomers().zip(&mut colours) {
                    *colour = numbers[trace as usize].map_or(*colour, hydrophobicity::colour);
                }
                colours
            }
            Colouring::Values | Colouring::QScore | Colouring::Displacement => {
                let by_value = values::colours(self.given(trajectory), trajectory, polymer);
                let mut colours = Colouring::Standard.residues(trajectory, polymer, structure);
                for ((_, trace), colour) in polymer.monomers().zip(&mut colours) {
                    *colour = by_value[trace as usize].unwrap_or(*colour);
                }
                colours
            }
            Colouring::Pfam | Colouring::Cath if self.suits(trajectory) => {
                let domains = self.domains(trajectory);
                let traces = polymer.monomers().map(|(_, trace)| domains[trace as usize]);
                traces
                    .map(|domain| domain.map_or(OUTSIDE, |k| CHAINS[k % CHAINS.len()]))
                    .collect()
            }
            Colouring::Own(own) => vec![own.shares(); polymer.monomers().count()],
            Colouring::Charge
            | Colouring::Potential
            | Colouring::Pfam
            | Colouring::Cath
            | Colouring::Structure => Colouring::Standard.residues(trajectory, polymer, structure),
        }
    }

    /// Whether each atom's B factor is what this colours by: of a prediction laid over a crystal's
    /// structure one is a confidence and the other is not. Where all are the same, it was asked for.
    pub(crate) fn valued(self, trajectory: &Trajectory) -> Vec<bool> {
        let wanted = self == Colouring::Confidence;
        let wholes = trajectory.wholes();
        let is = |w: &Range<u32>| trajectory.is_confidence(w.start as usize) == wanted;
        let mixed = wholes.iter().any(&is) && !wholes.iter().all(&is);
        let finite = trajectory.b_factors.iter().map(|b| b.is_finite());
        let mut valued: Vec<bool> = finite.collect();
        for whole in wholes.iter().filter(|w| mixed && !is(w)) {
            valued[whole.start as usize..whole.end as usize].fill(false);
        }
        valued
    }

    /// Each atom's colour by its B factor, or by it as a confidence; none where it has none.
    fn by_b(self, trajectory: &Trajectory) -> Vec<Option<[f32; 3]>> {
        let valued = self.valued(trajectory);
        let (low, high) = b_range(trajectory, &valued);
        let colour = |&b: &f32| {
            if self == Colouring::Confidence {
                let step = CONFIDENCES.iter().find(|(above, _)| b > *above);
                return step.map_or(CONFIDENCES[3].1, |(_, colour)| *colour);
            }
            // All alike: the middle.
            on_scale(match high > low {
                true => ((b - low) / (high - low)).clamp(0.0, 1.0) * 2.0,
                false => 1.0,
            })
        };
        let colours = trajectory.b_factors.iter().map(colour);
        let colours = colours.zip(valued);
        colours.map(|(colour, has)| has.then_some(colour)).collect()
    }
}

/// The colour `along` [`B_SCALE`]: 0 its lowest, 1 its middle, 2 its highest.
pub(crate) fn on_scale(along: f32) -> [f32; 3] {
    between(&B_SCALE, along)
}

/// The colour `along` `steps`, from 0 at the first, 1 a step.
pub(crate) fn between(steps: &[[f32; 3]], along: f32) -> [f32; 3] {
    let from = (along.max(0.0) as usize).min(steps.len() - 2);
    let by = along - from as f32;
    [0, 1, 2].map(|k| steps[from][k] * (1.0 - by) + steps[from + 1][k] * by)
}

/// How far off a surface a potential is taken, along its normal, Å: where the middle of an atom that
/// lies on it would be, as ChimeraX takes it.
const OFF: f64 = 1.4;

/// The colour of a surface where the potential's map does not reach, sRGB 0–1: no colour of the
/// scale.
pub(crate) const BEYOND: [f32; 3] = [0.30; 3];

/// A share of a colour, sRGB, as it adds up with others: linear, what a light and a 3D model take.
pub fn linear(c: f32) -> f32 {
    if c <= 0.04045 {
        c / 12.92
    } else {
        ((c + 0.055) / 1.055).powf(2.4)
    }
}

/// The colours that a `potential` gives the vertices of a surface whose positions are relative to
/// `origin`: from red, `ends` under zero and below, through grey to blue, as much over it. And
/// whether some of them are where the map does not reach, in a dark grey.
pub fn by_potential(
    surface: &TriMesh,
    origin: [f64; 3],
    potential: &Map,
    ends: f64,
) -> (Vec<[f32; 3]>, bool) {
    let mut is_beyond = false;
    let vertices = surface.positions.iter().zip(&surface.normals);
    let colours = vertices.map(|(position, normal)| {
        let there =
            [0, 1, 2].map(|k| origin[k] + f64::from(position[k]) + OFF * f64::from(normal[k]));
        match potential.at(there) {
            Some(value) => on_scale(1.0 - (value / ends).clamp(-1.0, 1.0) as f32),
            None => {
                is_beyond = true;
                BEYOND
            }
        }
    });
    (colours.collect(), is_beyond)
}

/// The largest charge of either sign, e; 0 where the file gives none.
pub(crate) fn most_charged(trajectory: &Trajectory) -> f32 {
    let sizes = trajectory.charges.iter().map(|q| q.abs());
    sizes.fold(0.0, f32::max)
}

/// The B factors a twentieth of the atoms `valued` are below, and a twentieth above; water's left
/// out, unless there is nothing else.
pub(crate) fn b_range(trajectory: &Trajectory, valued: &[bool]) -> (f32, f32) {
    let b = &trajectory.b_factors;
    let wet = |i: usize| trajectory.is_water(i);
    let of = |wanted: &dyn Fn(usize) -> bool| -> Vec<f32> {
        let atoms = (0..b.len()).filter(|&i| valued[i] && wanted(i));
        atoms.map(|i| b[i]).collect()
    };
    let mut kept = of(&|i| !wet(i));
    if kept.is_empty() {
        kept = of(&|_| true);
    }
    if kept.is_empty() {
        return (0.0, 0.0);
    }
    let last = kept.len() - 1;
    let beyond = last / 20;
    let mut at = |k: usize| *kept.select_nth_unstable_by(k, f32::total_cmp).1;
    (at(beyond), at(last - beyond))
}

/// Each chain's colour, the chains in the order the file first names them.
fn chain_colours(trajectory: &Trajectory) -> HashMap<ChainOf<'_>, [f32; 3]> {
    let mut colours = HashMap::new();
    let named = |i: &usize| !trajectory.labels[*i].is_blank();
    for i in (0..trajectory.labels.len()).filter(named) {
        let next = colours.len();
        colours
            .entry(trajectory.chain_of(i))
            .or_insert(CHAINS[next % CHAINS.len()]);
    }
    colours
}

/// Each amino acid's and nucleotide's rainbow colour, as [`Polymer::monomers`] gives them: its
/// place along its chain, gaps and all, from blue to red.
fn rainbow(trajectory: &Trajectory, polymer: &Polymer) -> Vec<[f32; 3]> {
    let residues: Vec<ChainOf> = polymer
        .monomers()
        .map(|(_, trace)| trajectory.chain_of(trace as usize))
        .collect();
    let mut length: HashMap<ChainOf, usize> = HashMap::new();
    for &chain in &residues {
        *length.entry(chain).or_default() += 1;
    }
    let mut seen: HashMap<ChainOf, usize> = HashMap::new();
    residues
        .iter()
        .map(|&chain| {
            let place = seen.entry(chain).or_default();
            let along = *place as f32 / (length[&chain] - 1).max(1) as f32;
            *place += 1;
            along_chain(along)
        })
        .collect()
}

/// The [`RAINBOW`]'s colour `along` a chain, from 0 to 1.
pub(crate) fn along_chain(along: f32) -> [f32; 3] {
    between(&RAINBOW, along * (RAINBOW.len() - 1) as f32)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats::pdb;
    use crate::{samples, secondary, Element};

    /// An atom in a potential as many kT/e as it is Å high.
    #[test]
    fn a_surface_is_coloured_by_the_potential_off_it() {
        use crate::map::{Grid, Kind, Unit};
        use crate::surface::{around, Sphere};
        let origin = [20.0, -3.0, 0.0];
        let atom = Sphere {
            atom: 0,
            centre: origin,
            radius: 1.7,
        };
        let surface = around(&[atom], origin, 0.4);
        let map = |size: usize| {
            let grid = Grid {
                size: [size; 3],
                origin: origin.map(|v| v - 4.0),
                steps: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            };
            let values = (0..size.pow(3)).map(|i| (i / size / size) as f32 - 4.0);
            Map::new(
                Kind::Potential(Unit::Thermal),
                grid,
                values.collect(),
                false,
            )
            .expect("a map")
        };
        let (colours, is_beyond) = by_potential(&surface, origin, &map(9), 2.0);
        assert!(!is_beyond);
        assert_eq!(colours.len(), surface.positions.len());
        for (colour, position) in colours.iter().zip(&surface.positions) {
            // 1.4 Å off a ball of 1.7 Å: as high again by that much.
            let potential = position[2] * (1.7 + 1.4) / 1.7;
            let expected = on_scale(1.0 - (potential / 2.0).clamp(-1.0, 1.0));
            let near = (0..3).all(|k| (colour[k] - expected[k]).abs() < 0.03);
            assert!(near, "{position:?}: {colour:?}, not {expected:?}");
        }
        let top = |colours: &[[f32; 3]], sign: f32| {
            let height = |k: usize| surface.positions[k][2] * sign;
            let k = (0..colours.len()).max_by(|&a, &b| height(a).total_cmp(&height(b)));
            colours[k.expect("a surface")]
        };
        assert_eq!(top(&colours, 1.0), B_SCALE[0], "positive is blue");
        assert_eq!(top(&colours, -1.0), B_SCALE[2], "negative is red");
        // A map that ends a little over its middle.
        let (colours, is_beyond) = by_potential(&surface, origin, &map(6), 2.0);
        assert!(is_beyond);
        assert_eq!(top(&colours, 1.0), BEYOND);
    }

    #[test]
    fn charges_go_from_red_to_blue_as_far_on_either_side() {
        let mut water = samples::water();
        let polymer = Polymer::of(&water);
        assert!(!Colouring::Charge.suits(&water));
        let suits = |c: Colouring| c.suits(&water);
        assert_eq!(Colouring::BFactor.next(suits), Colouring::Standard);
        water.charges = vec![-0.8, 0.4, f32::NAN];
        assert!(Colouring::Charge.suits(&water));
        let colours = Colouring::Charge.atoms(&water, &polymer);
        assert_eq!(colours[0], B_SCALE[2], "the most negative is red");
        let half = [0, 1, 2].map(|k| (B_SCALE[0][k] + B_SCALE[1][k]) / 2.0);
        assert!(
            (0..3).all(|k| (colours[1][k] - half[k]).abs() < 1e-6),
            "half as far to blue"
        );
        assert_eq!(colours[2], Element::H.color(), "one it says nothing of");
        assert_eq!(
            Colouring::Charge.legend(&water).as_deref(),
            Some("charge: red −0.800, through grey, blue +0.800 e")
        );
        assert_eq!(Colouring::named("charge"), Some(Colouring::Charge));
    }

    fn crambin() -> Trajectory {
        pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("crambin reads")
    }

    #[test]
    fn standard_is_element_and_structure() {
        let t = crambin();
        let polymer = Polymer::of(&t);
        let structure = secondary::assign(&t, &polymer, 0);
        let atoms = Colouring::Standard.atoms(&t, &polymer);
        assert!(atoms.iter().zip(&t.elements).all(|(c, e)| *c == e.color()));
        let residues = Colouring::Standard.residues(&t, &polymer, &structure);
        assert_eq!(residues.len(), 46);
        assert_eq!(residues[0], Secondary::Sheet.colour());
        assert_eq!(residues[10], Secondary::Helix.colour());
    }

    #[test]
    fn chain_colours_the_chain_and_its_carbons() {
        let mut t = crambin();
        // The second half named chain B.
        let half = Polymer::of(&t).backbones[0].residues[23].atoms.start as usize;
        for label in &mut t.labels[half..] {
            label.chain = "B".into();
        }
        let polymer = Polymer::of(&t);
        let structure = secondary::assign(&t, &polymer, 0);
        let residues = Colouring::Chain.residues(&t, &polymer, &structure);
        assert!(residues[..23].iter().all(|&c| c == CHAINS[0]));
        assert!(residues[23..].iter().all(|&c| c == CHAINS[1]));
        let atoms = Colouring::Chain.atoms(&t, &polymer);
        for (i, colour) in atoms.iter().enumerate() {
            let want = match (t.elements[i] == Element::C, i < half) {
                (true, true) => CHAINS[0],
                (true, false) => CHAINS[1],
                (false, _) => t.elements[i].color(),
            };
            assert_eq!(*colour, want, "atom {i}");
        }
    }

    #[test]
    fn one_s_own_colour_is_the_cartoon_s_the_surface_s_and_the_carbons() {
        let t = crambin();
        let polymer = Polymer::of(&t);
        let orange = Colouring::named("orange").expect("a colour");
        assert_eq!(orange.name(), "orange");
        let own = [1.0, 165.0 / 255.0, 0.0];
        assert_eq!(orange.residues(&t, &polymer, &[]), vec![own; 46]);
        assert_eq!(orange.surface(&t, &polymer), vec![own; 327]);
        for (colour, element) in orange.atoms(&t, &polymer).iter().zip(&t.elements) {
            let is_carbon = *element == Element::C;
            assert_eq!(*colour, if is_carbon { own } else { element.color() });
        }
        let why = Colouring::read("orangish").expect_err("no colour");
        assert!(
            why.starts_with("no colouring `orangish`: standard, chain,"),
            "{why}"
        );
        assert!(why.ends_with("as orange or #ff8c00"), "{why}");
    }

    #[test]
    fn an_amino_acid_is_coloured_by_how_hydrophobic_it_is() {
        let mut t = crambin();
        // One that is modified, of which the scale says nothing.
        let modified = Polymer::of(&t).backbones[0].residues[1].clone();
        let atoms = modified.atoms.start as usize..modified.atoms.end as usize;
        t.labels[atoms.clone()]
            .iter_mut()
            .for_each(|label| label.residue = "TPO".into());
        let polymer = Polymer::of(&t);
        let structure = secondary::assign(&t, &polymer, 0);
        let by = Colouring::Hydrophobicity;
        let expected = |atom: usize| hydrophobicity(&t.labels[atom].residue);
        let residues = by.residues(&t, &polymer, &structure);
        for (k, (_, trace)) in polymer.monomers().enumerate() {
            let standard = structure[0][k].colour();
            let number = expected(trace as usize);
            assert_eq!(residues[k], number.map_or(standard, hydrophobicity::colour));
            assert_eq!(number.is_none(), k == 1);
        }
        let [balls, surface] = [by.atoms(&t, &polymer), by.surface(&t, &polymer)];
        for (i, element) in t.elements.iter().enumerate() {
            let number = expected(i).map(hydrophobicity::colour);
            assert_eq!(surface[i], number.unwrap_or(element.color()));
            let is_carbon = *element == Element::C;
            let of_ball = number.filter(|_| is_carbon);
            assert_eq!(balls[i], of_ball.unwrap_or(element.color()));
        }
        // Isoleucine is at one end, arginine at the other.
        let ends = ["ILE", "ARG"].map(|name| hydrophobicity(name).map(hydrophobicity::colour));
        assert_eq!(ends, [1.0, 0.0].map(|end| Some(hydrophobicity::along(end))));
        assert!(by.suits(&t) && !by.suits(&samples::water()));
        let dna = pdb::parse(include_str!("../tests/data/1bna.pdb")).expect("it reads");
        assert!(!by.suits(&dna));
        assert_eq!(Colouring::named("hydrophobicity"), Some(by));
    }

    #[test]
    fn rainbow_runs_blue_to_red_along_each_chain() {
        let t = crambin();
        let polymer = Polymer::of(&t);
        let structure = secondary::assign(&t, &polymer, 0);
        let residues = Colouring::Rainbow.residues(&t, &polymer, &structure);
        let (blue, red) = (RAINBOW[0], RAINBOW[8]);
        assert_eq!((residues[0], residues[45]), (blue, red));
        // Red rises and blue falls, end to end.
        assert!(residues
            .windows(2)
            .all(|w| w[1][0] >= w[0][0] || w[1][2] <= w[0][2]));
        // An alpha carbon takes its amino acid's colour; its nitrogen keeps blue-violet CPK.
        let atoms = Colouring::Rainbow.atoms(&t, &polymer);
        let first = &polymer.backbones[0].residues[0];
        assert_eq!(atoms[first.ca as usize], blue);
        assert_eq!(atoms[first.n as usize], Element::N.color());
    }

    #[test]
    fn b_factors_run_from_blue_through_grey_to_red() {
        let t = crambin();
        let polymer = Polymer::of(&t);
        // Independently: the atoms sorted by B factor, a twentieth of them off either end.
        let mut sorted = t.b_factors.clone();
        sorted.sort_by(f32::total_cmp);
        let (low, high) = (sorted[16], sorted[326 - 16]);
        assert_eq!(b_range(&t, &[true; 327]), (low, high));
        let colours = Colouring::BFactor.atoms(&t, &polymer);
        for (colour, &b) in colours.iter().zip(&t.b_factors) {
            let middle = (low + high) / 2.0;
            match b {
                b if b <= low => assert_eq!(*colour, B_SCALE[0]),
                b if b >= high => assert_eq!(*colour, B_SCALE[2]),
                b if b < middle => assert!(colour[2] > colour[0], "{b}: {colour:?}"),
                _ => assert!(colour[0] >= colour[2], "{b}: {colour:?}"),
            }
        }
        // The ribbon is coloured as its alpha carbons, and the legend says the ends.
        let residues = Colouring::BFactor.residues(&t, &polymer, &[]);
        assert_eq!(residues.len(), 46);
        for (colour, (_, ca)) in residues.iter().zip(polymer.monomers()) {
            assert_eq!(*colour, colours[ca as usize]);
        }
        let legend = Colouring::BFactor.legend(&t).expect("a legend");
        assert!(legend.contains(&format!("blue {low:.1}")), "{legend}");
        // All alike: neither low nor high.
        let mut flat = t.clone();
        flat.b_factors.fill(20.0);
        assert!(Colouring::BFactor
            .atoms(&flat, &polymer)
            .iter()
            .all(|&c| c == B_SCALE[1]));
    }

    #[test]
    fn water_does_not_stretch_the_b_factors_scale() {
        let label = |residue: &str| crate::AtomLabel {
            residue: residue.into(),
            ..Default::default()
        };
        let mut t = Trajectory::single("", vec![Element::O; 4], vec![[0.0; 3]; 4]);
        t.labels = vec![label("GLY"), label("GLY"), label("HOH"), label("HOH")];
        t.b_factors = vec![10.0, 20.0, 90.0, 80.0];
        assert_eq!(b_range(&t, &[true; 4]), (10.0, 20.0));
        t.labels = vec![label("HOH"); 4];
        assert_eq!(b_range(&t, &[true; 4]), (10.0, 90.0));
    }

    #[test]
    fn confidence_is_in_the_steps_alphafold_shows() {
        let mut t = Trajectory::single("", vec![Element::C; 5], vec![[0.0; 3]; 5]);
        t.b_factors = vec![98.0, 90.0, 70.0, 50.0, 12.0];
        let colours = Colouring::Confidence.atoms(&t, &Polymer::default());
        let steps = [0, 1, 2, 3, 3].map(|k| CONFIDENCES[k].1);
        assert_eq!(colours, steps);
        // A file that gives none: the elements' colours, and the legend says why.
        t.b_factors.clear();
        let colours = Colouring::Confidence.atoms(&t, &Polymer::default());
        assert_eq!(colours, vec![Element::C.color(); 5]);
        let legend = Colouring::Confidence.legend(&t);
        assert_eq!(legend.as_deref(), Some("confidence: the file gives none"));
    }

    #[test]
    fn dna_is_violet_by_structure_and_runs_blue_to_red_along_each_strand() {
        let t = pdb::parse(include_str!("../tests/data/1bna.pdb")).expect("1BNA reads");
        let polymer = Polymer::of(&t);
        let standard = Colouring::Standard.residues(&t, &polymer, &[]);
        assert_eq!(standard, vec![DNA; 24]);
        let chain = Colouring::Chain.residues(&t, &polymer, &[]);
        assert_eq!((chain[0], chain[12]), (CHAINS[0], CHAINS[1]));
        let rainbow = Colouring::Rainbow.residues(&t, &polymer, &[]);
        let (blue, red) = (RAINBOW[0], RAINBOW[8]);
        assert_eq!(
            [rainbow[0], rainbow[11], rainbow[12], rainbow[23]],
            [blue, red, blue, red]
        );
    }

    #[test]
    fn unnamed_atoms_keep_their_element_s_colour() {
        let t = samples::benzene();
        let polymer = Polymer::of(&t);
        for colouring in Colouring::ALL {
            let atoms = colouring.atoms(&t, &polymer);
            assert!(
                atoms.iter().zip(&t.elements).all(|(c, e)| *c == e.color()),
                "{}",
                colouring.name()
            );
            assert!(colouring.residues(&t, &polymer, &[]).is_empty());
        }
    }

    #[test]
    fn the_colourings_go_round_those_that_suit_the_file() {
        let round = |t: &Trajectory| {
            let suits = |c: Colouring| c.suits(t);
            let mut c = Colouring::default();
            let mut seen = vec![c];
            while c.next(suits) != Colouring::default() {
                c = c.next(suits);
                seen.push(c);
            }
            seen
        };
        let mut crystal = crambin();
        let by_number = [Colouring::BFactor, Colouring::Hydrophobicity];
        assert_eq!(round(&crystal)[..3], Colouring::ALL[..3]);
        assert_eq!(round(&crystal)[3..], by_number);
        assert_eq!(round(&samples::benzene()), Colouring::ALL[..3]);
        crystal.confidence = true;
        let prediction = round(&crystal);
        assert_eq!(prediction[3..], [Colouring::Confidence, by_number[1]]);
        // One chosen for the last file that does not suit this one leads back into the round.
        for one in [Colouring::BFactor, Colouring::Own(Rgb([1, 2, 3]))] {
            let next = one.next(|c| c.suits(&samples::benzene()));
            assert_eq!(next, Colouring::Standard);
        }
    }
}
