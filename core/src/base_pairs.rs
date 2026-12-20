//! The base pairs of DNA and RNA: which nucleotide's base lies beside which other's, held by hydrogen bonds,
//! in one plane with it.
//!
//! Two bases are a pair if they are in about one plane, neither over the other, and two or more of their
//! nitrogens and oxygens are within reach of a hydrogen bond of one another: the geometry that 3DNA and DSSR
//! look for (Lu & Olson, 2003), without their frames of reference. A pair is Watson and Crick's where it is
//! held as theirs are, adenine's N1 by the N3 of uracil or thymine and its N6 by their O4, guanine's N1 by
//! cytosine's N3 and its O6 or N2 by cytosine's N4 or O2; it is a wobble where guanine's N1 holds uracil's O2
//! and its O6 uracil's N3; and of some other kind else, as the pairs in the corners of a folded RNA are. What
//! a base is goes by the atoms it has, so that one that was modified is still what it was made of.

use crate::cells::Cells;
use crate::contacts::{Joining, Which};
use crate::model::distance;
use crate::polymer::Polymer;
use crate::tables::field;
use crate::vector::{add, cross, dot, length, scale, sub};
use crate::Trajectory;

/// How near a nitrogen or oxygen of one base is to one of the other where a hydrogen bond may be between
/// them, Å, and how many such there are at least in a pair.
const REACH: f64 = 3.6;
const FEWEST: usize = 2;

/// How far a pair's two bases lean from one plane at most, as the cosine of the angle between them: 65°.
const LEANING: f64 = 0.4226;

/// How far the middle of one is over the other's plane at most, Å: half of what one over another is.
const OVER: f64 = 2.5;

/// How near the atoms that the two sugars are on are at least, Å: nearer, the two are one after another.
const BESIDE: f64 = 4.5;

/// The nitrogens and oxygens of a base, and its ring that all bases have.
const POLAR: [&str; 9] = ["N1", "N2", "N3", "N4", "N6", "N7", "O2", "O4", "O6"];
const RING: [&str; 6] = ["N1", "C2", "N3", "C4", "C5", "C6"];

/// How a pair is held.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Kind {
    /// As Watson and Crick's: A with U or T, G with C.
    #[doc(alias("canonical"))]
    WatsonCrick,
    /// G with U, each a step along from where Watson and Crick's would be.
    Wobble,
    /// Otherwise: Hoogsteen's, sheared, reversed, and the rest.
    #[doc(alias("non-canonical", "Hoogsteen"))]
    Other,
}

impl Kind {
    /// Every kind.
    pub const ALL: [Kind; 3] = [Kind::WatsonCrick, Kind::Wobble, Kind::Other];

    /// Its name.
    pub fn name(self) -> &'static str {
        match self {
            Kind::WatsonCrick => "Watson–Crick",
            Kind::Wobble => "wobble",
            Kind::Other => "other",
        }
    }
}

/// Two bases that pair.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pair {
    /// The two nucleotides, by their places among all of the polymer's, one strand after another.
    pub nucleotides: [usize; 2],
    /// The atom the cartoon passes through of each: its C4′.
    pub traces: [u32; 2],
    /// How it is held.
    pub kind: Kind,
    /// How many of their nitrogens and oxygens are within reach of one another.
    pub bonds: usize,
}

/// A nucleotide's base, where its atoms are.
struct Base {
    trace: u32,
    /// The atoms by name that hold another base, each where it is; none of one the base has not.
    polar: [Option<[f64; 3]>; 9],
    middle: [f64; 3],
    /// Square to its plane, of length one.
    normal: [f64; 3],
    /// The atom the sugar is on.
    foot: [f64; 3],
}

impl Base {
    fn at(&self, name: &str) -> Option<[f64; 3]> {
        self.polar[POLAR.iter().position(|polar| *polar == name)?]
    }

    /// Whether it is a purine like adenine, like guanine, or a pyrimidine like cytosine or like uracil
    /// and thymine: by what is on its ring.
    fn is(&self, like: char, purine: bool) -> bool {
        let has = |name: &str| self.at(name).is_some();
        // (a purine's ring of five has N7)
        has("N7") == purine
            && match like {
                'A' => has("N6") && !has("O6"),
                'G' => has("O6"),
                'C' => has("N4"),
                _ => has("O4"),
            }
    }
}

/// The base pairs of `polymer`'s nucleotides, where the atoms of `trajectory` are at `positions`: each once,
/// the nucleotide that comes first in the file first.
pub fn of(trajectory: &Trajectory, polymer: &Polymer, positions: &[[f64; 3]]) -> Vec<Pair> {
    let nucleotides = polymer
        .nucleic
        .iter()
        .flat_map(|strand| &strand.nucleotides);
    let bases: Vec<Option<Base>> = nucleotides
        .map(|nucleotide| {
            let named = |name: &str| {
                let mut atoms = nucleotide.atoms.clone();
                let atom =
                    atoms.find(|&atom| trajectory.labels[atom as usize].name.as_str() == name)?;
                let place = positions[atom as usize];
                place.iter().all(|v| v.is_finite()).then_some(place)
            };
            let ring: Vec<[f64; 3]> = RING.iter().filter_map(|name| named(name)).collect();
            if ring.len() < RING.len() {
                return None;
            }
            let middle = scale(ring.iter().fold([0.0; 3], |sum, p| add(sum, *p)), 1.0 / 6.0);
            // Square to the ring: the sum of what every two corners after one another are square to.
            let around =
                (0..6).map(|k| cross(sub(ring[k], middle), sub(ring[(k + 1) % 6], middle)));
            let normal = around.fold([0.0; 3], add);
            let long = length(normal);
            (long > 1e-9).then(|| Base {
                trace: nucleotide.c4,
                polar: POLAR.map(named),
                middle,
                normal: scale(normal, 1.0 / long),
                foot: named("N9").or(named("N1")).unwrap_or(middle),
            })
        })
        .collect();
    // Every nitrogen and oxygen of a base, with its nucleotide.
    let mut polar: Vec<(usize, [f64; 3])> = Vec::new();
    for (k, base) in bases.iter().enumerate() {
        let atoms = base.iter().flat_map(|base| base.polar.iter().flatten());
        polar.extend(atoms.map(|place| (k, *place)));
    }
    let cells = Cells::new(polar.iter().map(|(_, place)| *place), REACH);
    let mut near = std::collections::BTreeMap::new();
    for (k, place) in &polar {
        for other in cells.near(*place) {
            let (j, there) = polar[other as usize];
            if j > *k && distance(*place, there) <= REACH {
                *near.entry((*k, j)).or_insert(0usize) += 1;
            }
        }
    }
    let mut pairs = Vec::new();
    for ((a, b), bonds) in near {
        let (Some(first), Some(second)) = (&bases[a], &bases[b]) else {
            continue;
        };
        let between = sub(second.middle, first.middle);
        let over = dot(between, first.normal)
            .abs()
            .max(dot(between, second.normal).abs());
        let is_pair = bonds >= FEWEST
            && dot(first.normal, second.normal).abs() >= LEANING
            && over <= OVER
            && distance(first.foot, second.foot) >= BESIDE;
        if is_pair {
            pairs.push(Pair {
                nucleotides: [a, b],
                traces: [first.trace, second.trace],
                kind: kind_of(first, second),
                bonds,
            });
        }
    }
    // A base beside one pairs with that one's neighbour too, where a helix is bent or was built loosely: of
    // two that are one after another in their strand, the better held is the pair.
    let strand_of: Vec<usize> = polymer
        .nucleic
        .iter()
        .enumerate()
        .flat_map(|(k, strand)| std::iter::repeat_n(k, strand.nucleotides.len()))
        .collect();
    let rank = |pair: &Pair| {
        let kind = Kind::ALL.iter().position(|kind| *kind == pair.kind);
        (std::cmp::Reverse(kind), pair.bonds)
    };
    let is_worse = |pair: &Pair| {
        pairs.iter().any(|other| {
            let shared = pair
                .nucleotides
                .iter()
                .find(|k| other.nucleotides.contains(k));
            let Some(&shared) = shared.filter(|_| other != pair) else {
                return false;
            };
            let mate = |of: &Pair| of.nucleotides[usize::from(of.nucleotides[0] == shared)];
            let (mine, theirs) = (mate(pair), mate(other));
            mine.abs_diff(theirs) == 1
                && strand_of[mine] == strand_of[theirs]
                && rank(other) > rank(pair)
        })
    };
    let kept: Vec<Pair> = pairs
        .iter()
        .filter(|pair| !is_worse(pair))
        .copied()
        .collect();
    kept
}

/// How two bases that pair are held.
fn kind_of(first: &Base, second: &Base) -> Kind {
    let held = |a: &Base, from: &str, b: &Base, to: &str| {
        let ends = a.at(from).zip(b.at(to));
        ends.is_some_and(|(from, to)| distance(from, to) <= REACH)
    };
    for (purine, other) in [(first, second), (second, first)] {
        let is_theirs = (purine.is('A', true) && other.is('U', false))
            && held(purine, "N1", other, "N3")
            && held(purine, "N6", other, "O4");
        let is_theirs = is_theirs
            || (purine.is('G', true) && other.is('C', false))
                && held(purine, "N1", other, "N3")
                && (held(purine, "O6", other, "N4") || held(purine, "N2", other, "O2"));
        if is_theirs {
            return Kind::WatsonCrick;
        }
        let wobbles = (purine.is('G', true) && other.is('U', false))
            && held(purine, "N1", other, "O2")
            && held(purine, "O6", other, "N3");
        if wobbles {
            return Kind::Wobble;
        }
    }
    Kind::Other
}

/// Whether each atom of `trajectory` is of a nucleotide that one of `pairs` has.
pub fn paired(trajectory: &Trajectory, polymer: &Polymer, pairs: &[Pair]) -> Vec<bool> {
    let mut is_paired = vec![false; trajectory.elements.len()];
    let nucleotides: Vec<_> = polymer
        .nucleic
        .iter()
        .flat_map(|strand| &strand.nucleotides)
        .collect();
    for k in pairs.iter().flat_map(|pair| pair.nucleotides) {
        let atoms = nucleotides[k].atoms.clone();
        atoms.for_each(|atom| is_paired[atom as usize] = true);
    }
    is_paired
}

/// What finds the hydrogen bonds that hold those of `pairs` with an atom `marked`: between the bases of their
/// nucleotides, and nothing else of them.
pub fn joining(
    trajectory: &Trajectory,
    polymer: &Polymer,
    pairs: &[Pair],
    marked: &[bool],
) -> Joining {
    let count = trajectory.elements.len();
    let nucleotides: Vec<_> = polymer
        .nucleic
        .iter()
        .flat_map(|strand| &strand.nucleotides)
        .collect();
    // What is of the sugar and the phosphate has a prime in its name, or is a phosphate's.
    let is_of_base = |atom: u32| {
        let name = trajectory.labels[atom as usize].name.as_str();
        let of_phosphate = matches!(name, "P" | "OP1" | "OP2" | "OP3" | "O1P" | "O2P" | "O3P");
        !name.contains(['\'', '*']) && !of_phosphate
    };
    // A hydrogen bond is found between what is asked for and the rest: so that each base is once on the
    // other side of each other one, they are asked for by each digit of their nucleotide's number in turn.
    let digits = usize::BITS - nucleotides.len().max(2).leading_zeros();
    let mut of = vec![vec![false; count]; digits as usize];
    let mut hidden = vec![true; count];
    let wanted = pairs
        .iter()
        .filter(|pair| pair.traces.iter().any(|&atom| marked[atom as usize]));
    for k in wanted.flat_map(|pair| pair.nucleotides) {
        for atom in nucleotides[k]
            .atoms
            .clone()
            .filter(|&atom| is_of_base(atom))
        {
            hidden[atom as usize] = false;
            for (digit, of) in of.iter_mut().enumerate() {
                of[atom as usize] = k >> digit & 1 == 1;
            }
        }
    }
    Joining {
        of: of.into_iter().map(|of| (of, Which::Polar)).collect(),
        hidden,
    }
}

/// What is said of `pairs` in a line: how many, and of which kinds.
pub fn said(pairs: &[Pair]) -> String {
    let of = |kind: Kind| pairs.iter().filter(|pair| pair.kind == kind).count();
    let kinds = Kind::ALL.into_iter().filter(|kind| of(*kind) > 0);
    let kinds = kinds.map(|kind| format!("{} {}", of(kind), kind.name()));
    match pairs.len() {
        0 => "no base pairs".into(),
        1 => format!("1 base pair: {}", kinds.collect::<Vec<_>>().join(", ")),
        count => format!(
            "{count} base pairs: {}",
            kinds.collect::<Vec<_>>().join(", ")
        ),
    }
}

/// Those of `pairs` that have an atom `marked`, as a table: the two nucleotides, how the pair is held, and by
/// how many nitrogens and oxygens within reach of one another.
pub fn table(trajectory: &Trajectory, marked: &[bool], pairs: &[Pair]) -> String {
    let mut table = String::from(
        "chain,residue,number,structure,other chain,other residue,other number,other structure,pair,within reach\n",
    );
    for pair in pairs
        .iter()
        .filter(|pair| pair.traces.iter().any(|&atom| marked[atom as usize]))
    {
        for atom in pair.traces.map(|atom| atom as usize) {
            let label = &trajectory.labels[atom];
            let structure = trajectory.structures.get(trajectory.structure_of(atom));
            for part in [&label.chain, &label.residue, &label.number] {
                table += &field(part);
                table.push(',');
            }
            table += &structure.map_or(String::new(), |s| field(&s.name));
            table.push(',');
        }
        table += &format!("{},{}\n", pair.kind.name(), pair.bonds);
    }
    table
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats;
    use std::path::Path;

    fn read(name: &str) -> (Trajectory, Polymer) {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data")
            .join(name);
        let t = formats::read(&path).expect("it reads");
        let polymer = Polymer::of(&t);
        (t, polymer)
    }

    #[test]
    fn a_double_helix_of_twelve_has_twelve_pairs_of_watson_and_crick_s() {
        let (t, polymer) = read("1bna.pdb");
        let now = t.frames.at(0);
        let pairs = of(&t, &polymer, now.exact());
        assert_eq!(pairs.len(), 12, "{}", said(&pairs));
        assert!(pairs.iter().all(|pair| pair.kind == Kind::WatsonCrick));
        // The first of the one strand with the last of the other, and so on.
        for pair in &pairs {
            assert_eq!(pair.nucleotides[0] + pair.nucleotides[1], 23, "{pair:?}");
            assert!(pair.bonds >= 2);
        }
        assert_eq!(said(&pairs), "12 base pairs: 12 Watson–Crick");
        let all = vec![true; t.elements.len()];
        let table = table(&t, &all, &pairs);
        assert_eq!(table.lines().count(), 13);
        assert!(table
            .lines()
            .nth(1)
            .is_some_and(|row| row.starts_with("A,DC,1,") && row.contains(",B,DG,24,")));
        // Every nucleotide is in one; of the first strand alone, each pair still once.
        let is_paired = paired(&t, &polymer, &pairs);
        let nucleic = polymer.nucleic.iter().flat_map(|s| &s.nucleotides);
        assert!(nucleic
            .flat_map(|n| n.atoms.clone())
            .all(|atom| is_paired[atom as usize]));
        let first: Vec<bool> = t.labels.iter().map(|l| l.chain.as_str() == "A").collect();
        assert_eq!(super::table(&t, &first, &pairs).lines().count(), 13);
        assert_eq!(said(&[]), "no base pairs");
        // What holds them: two hydrogen bonds or three a pair, between the bases alone.
        let chemistry = crate::contacts::Chemistry::of(&t, &polymer, &crate::bonds::of(&t));
        let bonds = joining(&t, &polymer, &pairs, &all).contacts(&chemistry, now.exact());
        assert!((30..=36).contains(&bonds.len()), "{}", bonds.len());
        let is_of_base = |atom: u32| !t.labels[atom as usize].name.as_str().contains('\'');
        assert!(bonds
            .iter()
            .all(|bond| bond.atoms.iter().all(|&atom| is_of_base(atom))));
        let chains =
            |bond: &crate::contacts::Contact| bond.atoms.map(|atom| t.labels[atom as usize].chain);
        assert!(bonds.iter().all(|bond| chains(bond)[0] != chains(bond)[1]));
    }

    #[test]
    fn bases_one_over_another_are_no_pair() {
        // The strand by itself: its bases are stacked, each 3.4 Å over the next, and none beside another.
        let (t, polymer) = read("1bna.pdb");
        let now = t.frames.at(0);
        let mut alone = now.exact().to_vec();
        for (atom, label) in t.labels.iter().enumerate() {
            if label.chain.as_str() == "B" {
                alone[atom] = [f64::NAN; 3];
            }
        }
        assert_eq!(of(&t, &polymer, &alone), []);
    }
}
