//! Colourings: how atoms and a cartoon's amino acids and nucleotides are coloured, apart from how
//! they are drawn.
//!
//! - **standard**: atoms by element (CPK, Jmol's palette), the cartoon by structure (Jmol's
//!   scheme: [`Secondary::colour`] for a protein, violet for DNA, magenta for RNA);
//! - **chain**: each chain a colour, in the order the file first names them (Tableau 10, its
//!   ten colours again from the eleventh chain): the cartoon and the chain's carbon atoms, other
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
//! - **potential**: a molecular surface by an electrostatic potential, red to blue as charges are
//!   ([`by_potential`]). It is of places and not of atoms: these, and the cartoon, are as standard;
//! - **structure**: where there are several, each of them a colour, as **chain** gives each chain
//!   one: what is seen where one is laid over another.
//!
//! An atom the file does not name (XYZ) keeps its element's colour in every colouring.

use std::collections::HashMap;
use std::ops::Range;

use crate::map::Map;
use crate::measure::signed;
use crate::mesh::TriMesh;
use crate::model::ChainOf;
use crate::polymer::{is_water, NucleicAcid, Polymer};
use crate::secondary::Secondary;
use crate::{Element, Trajectory};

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
    /// A surface by a potential's map.
    Potential,
    /// By structure, of several.
    Structure,
}

/// The B factors' scale, sRGB 0–1: lowest, middle and highest (Moreland's cool to warm, 2009), and
/// the charges' the other way round. Told apart without telling red from green, and its grey middle seen on white paper.
const B_SCALE: [[f32; 3]; 3] = [
    [
        0x3B as f32 / 255.0,
        0x4C as f32 / 255.0,
        0xC0 as f32 / 255.0,
    ],
    [
        0xDD as f32 / 255.0,
        0xDD as f32 / 255.0,
        0xDD as f32 / 255.0,
    ],
    [
        0xB4 as f32 / 255.0,
        0x04 as f32 / 255.0,
        0x26 as f32 / 255.0,
    ],
];

/// Confidence's steps, as AlphaFold's database colours them: the pLDDT each is for above, and its
/// colour, sRGB 0–1.
pub(crate) const CONFIDENCES: [(f32, [f32; 3]); 4] = [
    (
        90.0,
        [
            0x00 as f32 / 255.0,
            0x53 as f32 / 255.0,
            0xD6 as f32 / 255.0,
        ],
    ),
    (
        70.0,
        [
            0x65 as f32 / 255.0,
            0xCB as f32 / 255.0,
            0xF3 as f32 / 255.0,
        ],
    ),
    (
        50.0,
        [
            0xFF as f32 / 255.0,
            0xDB as f32 / 255.0,
            0x13 as f32 / 255.0,
        ],
    ),
    (
        f32::NEG_INFINITY,
        [
            0xFF as f32 / 255.0,
            0x7D as f32 / 255.0,
            0x45 as f32 / 255.0,
        ],
    ),
];

/// DNA's colour in Jmol's structure scheme, sRGB 0–1.
pub(crate) const DNA: [f32; 3] = [
    0xAE as f32 / 255.0,
    0x00 as f32 / 255.0,
    0xFE as f32 / 255.0,
];
/// RNA's.
pub(crate) const RNA: [f32; 3] = [
    0xFD as f32 / 255.0,
    0x00 as f32 / 255.0,
    0x81 as f32 / 255.0,
];

/// Tableau 10, sRGB 0–1: ten colours told apart at a glance, for chains.
pub(crate) const CHAINS: [[f32; 3]; 10] = [
    [
        0x4E as f32 / 255.0,
        0x79 as f32 / 255.0,
        0xA7 as f32 / 255.0,
    ],
    [
        0xF2 as f32 / 255.0,
        0x8E as f32 / 255.0,
        0x2B as f32 / 255.0,
    ],
    [
        0xE1 as f32 / 255.0,
        0x57 as f32 / 255.0,
        0x59 as f32 / 255.0,
    ],
    [
        0x76 as f32 / 255.0,
        0xB7 as f32 / 255.0,
        0xB2 as f32 / 255.0,
    ],
    [
        0x59 as f32 / 255.0,
        0xA1 as f32 / 255.0,
        0x4F as f32 / 255.0,
    ],
    [
        0xED as f32 / 255.0,
        0xC9 as f32 / 255.0,
        0x48 as f32 / 255.0,
    ],
    [
        0xB0 as f32 / 255.0,
        0x7A as f32 / 255.0,
        0xA1 as f32 / 255.0,
    ],
    [
        0xFF as f32 / 255.0,
        0x9D as f32 / 255.0,
        0xA7 as f32 / 255.0,
    ],
    [
        0x9C as f32 / 255.0,
        0x75 as f32 / 255.0,
        0x5F as f32 / 255.0,
    ],
    [
        0xBA as f32 / 255.0,
        0xB0 as f32 / 255.0,
        0xAC as f32 / 255.0,
    ],
];

impl Colouring {
    /// Every colouring, in the order a viewer steps through them.
    pub const ALL: [Colouring; 8] = [
        Colouring::Standard,
        Colouring::Chain,
        Colouring::Rainbow,
        Colouring::BFactor,
        Colouring::Confidence,
        Colouring::Charge,
        Colouring::Potential,
        Colouring::Structure,
    ];

    /// Its name, for a viewer to show.
    pub fn name(self) -> &'static str {
        match self {
            Colouring::Standard => "standard",
            Colouring::Chain => "chain",
            Colouring::Rainbow => "rainbow",
            Colouring::BFactor => "B factor",
            Colouring::Confidence => "confidence",
            Colouring::Charge => "charge",
            Colouring::Potential => "potential",
            Colouring::Structure => "structure",
        }
    }

    /// The colouring called `name`, in any case, its words apart by spaces or dashes: `b-factor`.
    pub fn named(name: &str) -> Option<Colouring> {
        let mut all = Colouring::ALL.into_iter();
        all.find(|c| crate::style::is_named(c.name(), name))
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
            Colouring::Potential => false,
            Colouring::Structure => trajectory.structures.len() > 1,
            _ => true,
        }
    }

    /// The colouring after this one in [`ALL`](Self::ALL) that `suits`, the first after the last.
    pub fn next(self, suits: impl Fn(Colouring) -> bool) -> Colouring {
        let at = Self::ALL.iter().position(|&c| c == self).unwrap_or(0);
        let mut after = Self::ALL.iter().cycle().skip(at + 1);
        after.find(|&&c| suits(c)).copied().unwrap_or_default()
    }

    /// What its colours say of `trajectory`, for one that needs saying.
    pub fn legend(self, trajectory: &Trajectory) -> Option<String> {
        let what = match self {
            Colouring::BFactor => "B factor",
            Colouring::Confidence => "confidence",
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
        let mut colours: Vec<[f32; 3]> = trajectory.elements.iter().map(|e| e.color()).collect();
        let labelled = trajectory.labels.len() == trajectory.elements.len();
        let carbon = |i: usize| trajectory.elements[i] == Element::C;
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
            Colouring::Chain
            | Colouring::BFactor
            | Colouring::Confidence
            | Colouring::Structure => {}
        }
        colours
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
            Colouring::Charge | Colouring::Potential | Colouring::Structure => {
                Colouring::Standard.residues(trajectory, polymer, structure)
            }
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
    let (from, to, by) = if along < 1.0 {
        (B_SCALE[0], B_SCALE[1], along)
    } else {
        (B_SCALE[1], B_SCALE[2], along - 1.0)
    };
    [0, 1, 2].map(|k| from[k] * (1.0 - by) + to[k] * by)
}

/// How far off a surface a potential is taken, along its normal, Å: where the middle of an atom that
/// lies on it would be, as ChimeraX takes it.
const OFF: f64 = 1.4;

/// The colour of a surface where the potential's map does not reach, sRGB 0–1: no colour of the
/// scale.
pub(crate) const BEYOND: [f32; 3] = [0.30; 3];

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
    let wet = |i: usize| {
        let label = trajectory.labels.get(i);
        label.is_some_and(|l| is_water(&l.residue))
    };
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

/// The rainbow's colour `along` a chain, from 0 to 1: hues from 240° (blue) to 0° (red).
pub(crate) fn along_chain(along: f32) -> [f32; 3] {
    hsv((1.0 - along) * 240.0, 0.85, 0.95)
}

/// A colour from hue (degrees), saturation and value, sRGB 0–1.
fn hsv(hue: f32, saturation: f32, value: f32) -> [f32; 3] {
    let c = value * saturation;
    let h = (hue / 60.0).rem_euclid(6.0);
    let x = c * (1.0 - (h % 2.0 - 1.0).abs());
    let [r, g, b] = match h as u32 {
        0 => [c, x, 0.0],
        1 => [x, c, 0.0],
        2 => [0.0, c, x],
        3 => [0.0, x, c],
        4 => [x, 0.0, c],
        _ => [c, 0.0, x],
    };
    let m = value - c;
    [r + m, g + m, b + m]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats::pdb;
    use crate::{samples, secondary};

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
    fn rainbow_runs_blue_to_red_along_each_chain() {
        let t = crambin();
        let polymer = Polymer::of(&t);
        let structure = secondary::assign(&t, &polymer, 0);
        let residues = Colouring::Rainbow.residues(&t, &polymer, &structure);
        let blue = hsv(240.0, 0.85, 0.95);
        let red = hsv(0.0, 0.85, 0.95);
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
        let (blue, red) = (hsv(240.0, 0.85, 0.95), hsv(0.0, 0.85, 0.95));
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
        assert_eq!(round(&crystal), Colouring::ALL[..4]);
        assert_eq!(round(&samples::benzene()), Colouring::ALL[..3]);
        crystal.confidence = true;
        let prediction = round(&crystal);
        assert_eq!(prediction.len(), 4);
        assert_eq!(prediction[3], Colouring::Confidence);
        // One chosen for the last file that does not suit this one leads back into the round.
        assert_eq!(
            Colouring::BFactor.next(|c| c.suits(&samples::benzene())),
            Colouring::Standard
        );
        assert_eq!(hsv(120.0, 1.0, 1.0), [0.0, 1.0, 0.0]);
    }
}
