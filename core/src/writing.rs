//! A structure written as a file, for another program to read: some of a system's atoms, where they are
//! in one frame, as PDB or as mmCIF.
//!
//! What a file needs and the system may not have is made here, for both formats:
//!
//! - **Chains told apart.** Chain `A` of one structure and chain `A` of another laid over it are two
//!   chains, and in a file they need two names. The first keeps its own; the others are given free ones
//!   ([`Written::renamed`] says which). In PDB a name is one letter, so that an assembly's `A-2` is
//!   given one too.
//! - **Atoms named.** In a file that names none, as SDF or XYZ, each is called by its element and a
//!   number (`C1`), in a residue `UNL`, the archive's name for a ligand it does not know. So is one that
//!   has the same name as another of its residue, as bonds are stated by the names.
//! - **Residues in PDB's columns.** One whose name is longer than four letters, as an SDF's molecule has
//!   its title for one, is `UNL` there too.
//! - **Bonds other programs would not find**: those of ligands and of beads, and those between residues
//!   but for the chain's own. The rest go by the residues' names everywhere; mmCIF, which states the
//!   bonds of a kind of residue once, has them all.
//!
//! The frame's box is written where it is a simulation's and lies as the formats have it. A crystal's
//! cell is not: with no symmetry beside it, it would say that what is written fills the crystal.

use std::collections::{HashMap, HashSet};
use std::path::Path;

use crate::bonds::Order;
use crate::polymer::{is_water, Polymer};
use crate::secondary::Secondary;
use crate::vector::{length, sub};
use crate::{dictionary, Element, Filling, Frame, Trajectory, UnitCell};

mod mmcif;
mod pdb;

/// The most atoms PDB has numbers for.
pub const MOST_IN_PDB: usize = 99_999;

/// A format that structures are written in.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    /// The PDB's old format, of fixed columns: read everywhere, and too narrow for a large system.
    Pdb,
    /// mmCIF, which has room for any.
    Mmcif,
}

impl Format {
    /// The extensions its files have, the first of them the usual.
    pub const fn extensions(self) -> &'static [&'static str] {
        match self {
            Format::Pdb => &["pdb", "ent"],
            Format::Mmcif => &["cif", "mmcif"],
        }
    }

    /// The format a file called `path` is to be in.
    pub fn of(path: &Path) -> Option<Format> {
        let extension = path.extension()?.to_str()?;
        let is_its = |format: &Format| {
            let mut all = format.extensions().iter();
            all.any(|e| e.eq_ignore_ascii_case(extension))
        };
        [Format::Pdb, Format::Mmcif].into_iter().find(is_its)
    }
}

/// A structure written.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Written {
    /// The file.
    pub text: String,
    /// How many atoms it has.
    pub atoms: usize,
    /// What has another name there: chains, each as `chain A of 1ake is B`, and residues, as `residue
    /// imatinib is UNL`.
    pub renamed: Vec<String>,
}

/// The atoms `marked` of `trajectory`, where they are in frame `frame`, as `format` has them; or why it
/// cannot. `bonds` are those drawn ([`crate::bonds::of`]).
pub fn write(
    trajectory: &Trajectory,
    polymer: &Polymer,
    bonds: &[(u32, u32)],
    marked: &[bool],
    frame: usize,
    format: Format,
) -> Result<Written, String> {
    let shown = trajectory.frames.at(frame);
    write_frames(trajectory, polymer, bonds, marked, &[&shown], format)
}

/// The same in each of `frames`, which have the atoms of `trajectory`, as the models of one file. What the first
/// has is written of all.
pub fn write_frames(
    trajectory: &Trajectory,
    polymer: &Polymer,
    bonds: &[(u32, u32)],
    marked: &[bool],
    frames: &[&Frame],
    format: Format,
) -> Result<Written, String> {
    let (first, others) = frames.split_first().ok_or("there is no frame to write")?;
    let mut listed = List::new(trajectory, polymer, bonds, marked, first, format)?;
    let is_written = |i: &usize| marked[*i] && first.has(*i);
    let written: Vec<usize> = (0..marked.len()).filter(is_written).collect();
    let places = others.iter().map(|frame| {
        let at = frame.exact();
        written.iter().map(|&i| at[i]).collect()
    });
    listed.models.extend(places);
    let text = match format {
        Format::Pdb => pdb::text(&listed)?,
        Format::Mmcif => mmcif::text(&listed),
    };
    Ok(Written {
        text,
        atoms: listed.atoms.len(),
        renamed: listed.renamed(trajectory),
    })
}

/// An atom as it is written.
struct Atom {
    element: Element,
    name: String,
    /// The letter of its conformation.
    alternate: Option<char>,
    /// Its residue, by its place in [`List::residues`].
    residue: usize,
    occupancy: f32,
    b_factor: f32,
    /// Its charge, e, where the file gives whole ones; else 0.
    charge: i32,
}

/// What a residue is in a file.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum Kind {
    /// Of a chain of amino acids or nucleotides.
    Polymer,
    Water,
    /// Anything else.
    Ligand,
}

struct Residue {
    name: String,
    number: String,
    /// The letter after its number, which tells `52` from `52A`.
    insertion: Option<char>,
    /// Its chain, by its place in [`List::chains`].
    chain: usize,
    kind: Kind,
    /// Whether it is one of the dictionary's, whose atoms and bonds every program knows.
    is_standard: bool,
    /// Whether it is bonded to the residue before it as a chain is: it is in the middle of one.
    follows: bool,
}

struct Chain {
    /// Which of the system's structures it is of, and its name there.
    structure: usize,
    was: String,
    /// Its name in the file.
    name: String,
}

/// A helix or a strand, by the places of its first and last residue.
struct Span {
    kind: Secondary,
    ends: [usize; 2],
}

struct Bond {
    /// Its atoms, by their places in [`List::atoms`].
    ends: [usize; 2],
    /// Its order, if it is not single.
    order: Option<Order>,
    /// Whether it goes without saying.
    is_known: bool,
    /// Whether it is between beads, which no program knows.
    is_of_beads: bool,
}

/// What is written, as both formats need it.
struct List {
    title: String,
    /// What the first structure is called.
    called: String,
    atoms: Vec<Atom>,
    /// Where they are in each frame, the first of them first.
    models: Vec<Vec<[f64; 3]>>,
    residues: Vec<Residue>,
    chains: Vec<Chain>,
    /// The bonds between what is written.
    bonds: Vec<Bond>,
    spans: Vec<Span>,
    cell: Option<UnitCell>,
    /// Whether the B factors are a prediction's confidence.
    confidence: bool,
    /// The residues' names that the format has no room for.
    too_long: Vec<String>,
}

impl List {
    fn new(
        t: &Trajectory,
        polymer: &Polymer,
        bonds: &[(u32, u32)],
        marked: &[bool],
        frame: &Frame,
        format: Format,
    ) -> Result<List, String> {
        let is_written = |i: &usize| marked[*i] && frame.has(*i);
        let written: Vec<usize> = (0..marked.len()).filter(is_written).collect();
        let Some(&first) = written.first() else {
            return Err("there is nothing in this frame to write".into());
        };
        // Each atom's residue among the system's; of atoms with no names, a structure's are one.
        let runs: Vec<_> = t.residues().collect();
        let mut run = 0;
        let mut residue_of = |i: usize| match runs.is_empty() {
            true => t.structure_of(i),
            false => {
                while runs[run].end as usize <= i {
                    run += 1;
                }
                run
            }
        };
        let starts: HashSet<u32> = first_residues(polymer);
        let blank = crate::AtomLabel::default();
        let positions = frame.exact();
        let whole = |q: &f32| !q.is_finite() || (q.fract() == 0.0 && q.abs() < 100.0);
        let has_whole_charges = !t.charges.is_empty() && t.charges.iter().all(whole);

        let mut list = List {
            title: ascii(&frame.comment),
            called: t.structures.first().map_or("", |s| &s.name).into(),
            atoms: Vec::with_capacity(written.len()),
            models: vec![written.iter().map(|&i| positions[i]).collect()],
            residues: Vec::new(),
            chains: Vec::new(),
            bonds: Vec::new(),
            spans: Vec::new(),
            cell: frame.cell.filter(is_stated),
            confidence: !t.b_factors.is_empty() && written.iter().all(|&i| t.is_confidence(i)),
            too_long: Vec::new(),
        };
        let mut chains: HashMap<(usize, &str), usize> = HashMap::new();
        let mut places: Vec<Option<usize>> = vec![None; marked.len()];
        let (mut last, mut before) = (None, first);
        for &i in &written {
            let label = t.labels.get(i).unwrap_or(&blank);
            let residue = residue_of(i);
            if last != Some(residue) {
                let chain = (t.structure_of(i), label.chain.as_str());
                let next = list.chains.len();
                let chain = *chains.entry(chain).or_insert_with(|| {
                    list.chains.push(Chain {
                        structure: chain.0,
                        was: chain.1.into(),
                        name: String::new(),
                    });
                    next
                });
                let is_next = last.is_some_and(|last| last + 1 == residue)
                    && polymer.members[before]
                    && polymer.members[i]
                    && !starts.contains(&runs.get(residue).map_or(0, |run| run.start));
                list.residues
                    .push(residue_named(label, polymer.members[i], chain, is_next));
                last = Some(residue);
            }
            before = i;
            places[i] = Some(list.atoms.len());
            list.atoms.push(Atom {
                element: t.elements[i],
                name: ascii(&label.name).replace(' ', ""),
                alternate: label.alternate,
                residue: list.residues.len() - 1,
                occupancy: t.occupancies.get(i).copied().unwrap_or(1.0),
                b_factor: t.b_factors.get(i).copied().unwrap_or(0.0),
                charge: match t.charges.get(i) {
                    Some(q) if has_whole_charges && q.is_finite() => *q as i32,
                    _ => 0,
                },
            });
        }
        if format == Format::Pdb {
            list.shorten_residues();
        }
        list.name_atoms();
        list.name_chains(format)?;
        list.state_bonds(t, bonds, &places);
        list.state_spans(t);
        Ok(list)
    }

    /// Calls each residue whose name PDB has no room for as one that has none.
    fn shorten_residues(&mut self) {
        for residue in self.residues.iter_mut().filter(|r| r.name.len() > 4) {
            let was = std::mem::replace(&mut residue.name, UNKNOWN.into());
            if !self.too_long.contains(&was) {
                self.too_long.push(was);
            }
        }
    }

    /// Gives each atom with no name one, and each that has another's in its residue and conformation.
    fn name_atoms(&mut self) {
        let mut from = 0;
        while from < self.atoms.len() {
            let residue = self.atoms[from].residue;
            let of_it = self.atoms[from..]
                .iter()
                .take_while(|a| a.residue == residue);
            let to = from + of_it.count();
            let atoms = &mut self.atoms[from..to];
            let mut taken: HashSet<(String, Option<char>)> = HashSet::new();
            let mut unnamed = Vec::new();
            for (k, atom) in atoms.iter().enumerate() {
                if atom.name.is_empty() || !taken.insert((atom.name.clone(), atom.alternate)) {
                    unnamed.push(k);
                }
            }
            let mut counts: HashMap<Element, usize> = HashMap::new();
            for k in unnamed {
                let atom = &mut atoms[k];
                let count = counts.entry(atom.element).or_default();
                atom.name = loop {
                    *count += 1;
                    let name = format!("{}{count}", atom.element.symbol().to_uppercase());
                    if taken.insert((name.clone(), atom.alternate)) {
                        break name;
                    }
                };
            }
            from = to;
        }
    }

    /// Gives each chain a name that no other has: its own, if the format has room for it and no chain
    /// before it has that.
    fn name_chains(&mut self, format: Format) -> Result<(), String> {
        let longest = match format {
            Format::Pdb => 1,
            Format::Mmcif => usize::MAX,
        };
        let mut taken: HashSet<String> = HashSet::new();
        let mut unnamed = Vec::new();
        for (k, chain) in self.chains.iter_mut().enumerate() {
            let own = ascii(&chain.was).replace(' ', "");
            // (with no name, mmCIF has the archive's for the authors')
            let has_room = own.len() <= longest && !(own.is_empty() && format == Format::Mmcif);
            match has_room && taken.insert(own.clone()) {
                true => chain.name = own,
                false => unnamed.push(k),
            }
        }
        let letters = ('A'..='Z').chain('a'..='z').chain('0'..='9');
        let mut letters = letters.map(String::from);
        for k in unnamed {
            let was = self.chains[k].was.clone();
            let mut numbered = (2..).map(|n| format!("{was}-{n}"));
            let mut is_free = |name: &String| taken.insert(name.clone());
            let free = match format {
                Format::Mmcif if !was.is_empty() => numbered.find(&mut is_free),
                _ => letters.find(&mut is_free),
            };
            self.chains[k].name = free.ok_or_else(|| {
                let count = self.chains.len();
                format!("PDB has one letter for a chain, and there are {count}: {ROOM}")
            })?;
        }
        Ok(())
    }

    fn renamed(&self, t: &Trajectory) -> Vec<String> {
        let renamed = self.chains.iter().filter(|chain| chain.name != chain.was);
        let said = renamed.map(
            |Chain {
                 structure,
                 was,
                 name,
             }| {
                let was = if was.is_empty() { "with no name" } else { was };
                match t
                    .structures
                    .get(*structure)
                    .filter(|_| t.structures.len() > 1)
                {
                    Some(of) => format!("chain {was} of {} is {name}", of.name),
                    None => format!("chain {was} is {name}"),
                }
            },
        );
        let residues = self.too_long.iter();
        said.chain(residues.map(|was| format!("residue {was} is {UNKNOWN}")))
            .collect()
    }

    /// Takes in those of `bonds` whose atoms are both written, at `places`.
    fn state_bonds(&mut self, t: &Trajectory, bonds: &[(u32, u32)], places: &[Option<usize>]) {
        for &(a, b) in bonds {
            let [Some(one), Some(other)] = [a, b].map(|i| places[i as usize]) else {
                continue;
            };
            let is_of_beads = [a, b].iter().any(|&i| t.bead(i as usize).is_some());
            self.bonds.push(Bond {
                ends: [one, other],
                order: t.orders.get(&(a.min(b), a.max(b))).copied(),
                is_known: !is_of_beads && self.is_known(one, other),
                is_of_beads,
            });
        }
    }

    /// Whether the bond of atoms `one` and `other` goes without saying: in a water or a standard
    /// residue, or from one residue of a chain to the next.
    fn is_known(&self, one: usize, other: usize) -> bool {
        let atoms = [one, other].map(|k| &self.atoms[k]);
        let [a, b] = atoms.map(|atom| &self.residues[atom.residue]);
        if atoms[0].residue == atoms[1].residue {
            return a.is_standard || a.kind == Kind::Water;
        }
        let names = atoms.map(|atom| atom.name.as_str());
        let links = [["C", "N"], ["O3'", "P"]];
        let is_link = links
            .iter()
            .any(|[x, y]| names == [*x, *y] || names == [*y, *x]);
        is_link && [a, b].iter().all(|r| r.kind == Kind::Polymer) && a.chain == b.chain
    }

    /// Takes in the helices and strands the files state whose ends are both written.
    fn state_spans(&mut self, t: &Trajectory) {
        if t.secondary.is_empty() {
            return;
        }
        let mut places: HashMap<(usize, &str, String), usize> = HashMap::new();
        for (k, residue) in self.residues.iter().enumerate() {
            let chain = &self.chains[residue.chain];
            let number = residue.numbered();
            let who = (chain.structure, chain.was.as_str(), number);
            places.entry(who).or_insert(k);
        }
        let spans = t.secondary.iter().filter_map(|span| {
            let end = |number: &String| {
                let who = (span.structure, span.chain.as_str(), number.clone());
                places.get(&who).copied()
            };
            Some(Span {
                kind: span.kind,
                ends: [end(&span.first)?, end(&span.last)?],
            })
        });
        self.spans = spans.collect();
    }
}

impl Residue {
    /// Its number and the letter after it.
    fn numbered(&self) -> String {
        let letter = self.insertion.map(String::from);
        self.number.clone() + &letter.unwrap_or_default()
    }
}

/// The archive's name for a ligand it does not know.
const UNKNOWN: &str = "UNL";

/// What to do about a system that PDB has no room for.
const ROOM: &str = "write it as mmCIF, into a .cif";

/// The residue of an atom that `label` names.
fn residue_named(
    label: &crate::AtomLabel,
    is_polymer: bool,
    chain: usize,
    follows: bool,
) -> Residue {
    let number = label.number.as_str();
    let letter = number.chars().last().filter(char::is_ascii_alphabetic);
    let letter = letter.filter(|_| number.len() > 1);
    let digits = letter.map_or(number, |_| &number[..number.len() - 1]);
    let name = ascii(&label.residue).replace(' ', "");
    Residue {
        kind: match () {
            () if is_polymer => Kind::Polymer,
            () if is_water(&name) => Kind::Water,
            () => Kind::Ligand,
        },
        is_standard: dictionary::is_standard(&name),
        name: if name.is_empty() {
            UNKNOWN.into()
        } else {
            name
        },
        number: if digits.is_empty() {
            "1".into()
        } else {
            digits.into()
        },
        insertion: letter,
        chain,
        follows,
    }
}

/// The first atom of the first residue of each unbroken piece of a chain.
fn first_residues(polymer: &Polymer) -> HashSet<u32> {
    let amino = polymer.backbones.iter().filter_map(|b| b.residues.first());
    let nucleic = polymer.nucleic.iter().filter_map(|b| b.nucleotides.first());
    let starts = amino.map(|r| r.atoms.start);
    starts.chain(nucleic.map(|n| n.atoms.start)).collect()
}

/// Whether the formats can state `cell`: a simulation's, and its edges as they have them, the first
/// along x and the second in the plane of x and y. One turned with the structure it is of is not.
fn is_stated(cell: &UnitCell) -> bool {
    let (sides, angles) = cell.sides();
    let usual = UnitCell::of_sides(sides, angles);
    let lies_so = usual.is_some_and(|usual| {
        let edges = usual.edges.into_iter().zip(cell.edges);
        edges.into_iter().all(|(a, b)| length(sub(a, b)) < 1e-2)
    });
    cell.filling != Filling::Crystal && lies_so
}

/// `text` in the letters the formats are written in, each other one a blank.
fn ascii(text: &str) -> String {
    let plain = |c: char| if c.is_ascii_graphic() { c } else { ' ' };
    let words: String = text.chars().map(plain).collect();
    words.split_whitespace().collect::<Vec<_>>().join(" ")
}
