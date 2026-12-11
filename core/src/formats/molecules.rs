//! What chemistry's files of molecules share, SDF and MOL2: molecules one after another, each with
//! its own atoms and all of its bonds. Where each is the one before in another place — a ligand
//! docked this way and that, the conformers of one — they are a run's frames as any are. Where they
//! are of several molecules, as a library is, each is a frame too and has its own atoms alone
//! ([`Frame::has`]), so that they are gone through one by one.

use std::collections::{BTreeMap, HashMap};
use std::hash::{Hash, Hasher};

use crate::bonds::Order;
use crate::frames::{Frames, Source};
use crate::model::NOWHERE;
use crate::{AtomLabel, Element, Frame, Trajectory, UnitCell};

/// The most memory the frames of several molecules are held in, bytes; those that would take more
/// are put together when one is asked for.
const HELD: usize = 64 << 20;

/// How many characters of what a file says of a molecule are shown, and of one thing it says.
const SAID: (usize, usize) = (100, 32);
/// What is shown first of what a file says of a molecule: how well it is docked.
const FIRST: [&str; 5] = ["affinity", "score", "result", "energy", "rmsd"];

/// A molecule as a file has it.
#[derive(Default)]
pub(super) struct Molecule {
    /// What the file says of it, for a frame's caption: see [`caption`].
    pub caption: String,
    pub elements: Vec<Element>,
    /// Who its atoms are, one each.
    pub labels: Vec<AtomLabel>,
    /// Its atoms' charges, e, one each.
    pub charges: Vec<f32>,
    pub positions: Vec<[f64; 3]>,
    /// Its bonds, `(i, j)` with `i < j`, and what each is if it is not single.
    pub bonds: BTreeMap<(u32, u32), Option<Order>>,
    pub cell: Option<UnitCell>,
}

impl Molecule {
    /// Whether `other` is the same in another place. The double bonds of a ring, or of a carboxylate,
    /// can be written in two ways, and a program that works them out anew for each pose writes now
    /// one and now the other: so it is enough that the same atoms are bonded, and that as many of
    /// each element have the same charge and as many bonds.
    fn is(&self, other: &Molecule) -> bool {
        self.elements == other.elements
            && self.bonds.keys().eq(other.bonds.keys())
            && self.labels == other.labels
            && self.kinds() == other.kinds()
    }

    /// A number that is the same for the same molecule.
    fn digest(&self) -> u64 {
        let mut hasher = std::hash::DefaultHasher::new();
        self.elements.hash(&mut hasher);
        self.bonds.keys().for_each(|bond| bond.hash(&mut hasher));
        self.kinds().hash(&mut hasher);
        hasher.finish()
    }

    /// The atoms, whichever they are, by their element, their charge and the bonds they have, a double
    /// one counting as two; in an order of their own.
    fn kinds(&self) -> Vec<(u32, u32, u32)> {
        let mut halves = vec![0; self.elements.len()];
        for (&(i, j), order) in &self.bonds {
            let of = match order {
                None => 2,
                Some(Order::Aromatic) => 3,
                Some(Order::Double) => 4,
                Some(Order::Triple) => 6,
            };
            [i, j].iter().for_each(|&atom| halves[atom as usize] += of);
        }
        let each = self.elements.iter().zip(&self.charges).zip(halves);
        let mut kinds: Vec<_> = each
            .map(|((e, q), halves)| (e.number(), q.to_bits(), halves))
            .collect();
        kinds.sort_unstable();
        kinds
    }
}

/// `molecules`, each a frame.
///
/// # Panics
///
/// If there are none.
pub(super) fn trajectory(molecules: Vec<Molecule>) -> Trajectory {
    // Each molecule once, by where its atoms begin; and which each frame is of.
    let mut different: Vec<(u32, &Molecule)> = Vec::new();
    let mut alike: HashMap<u64, Vec<usize>> = HashMap::new();
    let mut count = 0;
    let of: Vec<usize> = molecules
        .iter()
        .map(|molecule| {
            let alike = alike.entry(molecule.digest()).or_default();
            let known = alike.iter().find(|&&k| different[k].1.is(molecule));
            known.copied().unwrap_or_else(|| {
                alike.push(different.len());
                different.push((count, molecule));
                count += molecule.elements.len() as u32;
                different.len() - 1
            })
        })
        .collect();

    let each = || different.iter().copied();
    let several = different.len() > 1;
    let numbered = |(k, (_, molecule)): (usize, (u32, &Molecule))| {
        let residue = |label: &AtomLabel| (label.residue.clone(), label.number.clone());
        let first = molecule.labels.first().map(residue);
        let mut residues = molecule.labels.iter().map(residue);
        // A ligand by its place among them: two may be called the same, and have the same number.
        let place = (several && residues.all(|of| Some(of) == first)).then(|| (k + 1).to_string());
        let labels = molecule.labels.iter().cloned();
        let labels = labels.map(move |label| AtomLabel {
            number: place.clone().unwrap_or(label.number),
            ..label
        });
        labels.collect::<Vec<_>>()
    };
    let mut labels: Vec<AtomLabel> = each().enumerate().flat_map(numbered).collect();
    if labels.iter().all(AtomLabel::is_blank) {
        labels.clear();
    }
    let mut charges: Vec<f32> = each()
        .flat_map(|(_, m)| m.charges.iter().copied())
        .collect();
    if charges.iter().all(|&q| q == 0.0) {
        charges.clear();
    }
    let bonds = || {
        each().flat_map(|(start, molecule)| {
            let moved = move |(&(i, j), &order): (&(u32, u32), &Option<Order>)| {
                ((start + i, start + j), order)
            };
            molecule.bonds.iter().map(moved)
        })
    };
    let made = Trajectory {
        labels,
        charges,
        bonds: bonds().map(|(bond, _)| bond).collect(),
        orders: bonds()
            .filter_map(|(bond, order)| Some((bond, order?)))
            .collect(),
        states_bonds: bonds().next().is_some(),
        ..Trajectory::single("", Vec::new(), Vec::new())
    };
    let elements = each()
        .flat_map(|(_, m)| m.elements.iter().copied())
        .collect();
    let starts: Vec<u32> = of.iter().map(|&k| different[k].0).collect();
    let one = One {
        count: count as usize,
        each: starts.into_iter().zip(molecules).map(placed).collect(),
    };
    let size = one.each.len() * one.count * std::mem::size_of::<[f64; 3]>();
    let frames = match several && size > HELD {
        true => Frames::read(Box::new(one)),
        false => (0..one.count())
            .map(|k| one.read(k))
            .collect::<Result<_, _>>()
            .map(Frames::held),
    };
    Trajectory {
        elements,
        frames: frames.expect("what is in memory is read"),
        ..made
    }
}

/// Frames of one molecule each, of the atoms of all.
struct One {
    /// How many atoms all of them have.
    count: usize,
    /// Where each frame's begin, and the frame as it has them alone.
    each: Vec<(usize, Frame)>,
}

fn placed((start, molecule): (u32, Molecule)) -> (usize, Frame) {
    let frame = Frame {
        comment: molecule.caption,
        positions: molecule.positions,
        cell: molecule.cell,
        ..Frame::default()
    };
    (start as usize, frame)
}

impl Source for One {
    fn count(&self) -> usize {
        self.each.len()
    }

    fn read(&self, k: usize) -> Result<Frame, String> {
        let (start, own) = &self.each[k];
        let mut positions = vec![NOWHERE; self.count];
        positions[*start..start + own.positions.len()].copy_from_slice(&own.positions);
        Ok(Frame {
            positions,
            comment: own.comment.clone(),
            cell: own.cell,
            ..Frame::default()
        })
    }
}

/// The caption of a molecule called `title` of which its file says `said`, each thing by its name: how
/// well it is docked, then as much of the rest as there is room for.
pub(super) fn caption(title: &str, said: &[(String, String)]) -> String {
    let rank = |name: &str| {
        let name = name.to_ascii_lowercase();
        let known = FIRST.iter().position(|first| name.contains(first));
        known.unwrap_or(FIRST.len())
    };
    let mut said: Vec<&(String, String)> = said.iter().filter(|(_, v)| !v.is_empty()).collect();
    said.sort_by_key(|(name, _)| rank(name));
    let mut caption = title.to_string();
    for (name, value) in said {
        // Not what is shown already, nor what would be cut.
        let part = format!("{name} {value}");
        let letters = caption.chars().count() + part.chars().count();
        if value == title || value.chars().count() > SAID.1 || letters > SAID.0 {
            continue;
        }
        if !caption.is_empty() {
            caption += " · ";
        }
        caption += &part;
    }
    caption
}

/// What is said of a molecule whose file has every atom of it at a `z` of 0: a drawing of it as on
/// paper, most often, and not its shape.
pub(super) fn is_flat(positions: &[[f64; 3]]) -> bool {
    positions.len() > 3 && positions.iter().all(|p| p[2] == 0.0)
}
