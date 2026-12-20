//! What a file holds once read: atoms, who they are, and frames of their positions.

use std::collections::{BTreeMap, HashMap};
use std::fmt;
use std::ops::Range;
use std::sync::Arc;

use crate::assembly::{Assembly, Operation};
use crate::bead::Kind;
use crate::bonds::Order;
use crate::crystal::{Crystal, Neighbour};
use crate::frames::Frames;
use crate::polymer::{is_water, residues};
use crate::secondary::Span;
use crate::values::Values;
use crate::{Bead, Element, Name, Particle, UnitCell};

/// Who an atom is in a biomolecule, as PDB and mmCIF name it: which atom of which residue of
/// which chain. A part the file leaves out is empty.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct AtomLabel {
    /// The atom's name in its residue: `CA`, `OG1`, `FE`.
    pub name: Name,
    /// The residue's name, or the ligand's: `THR`, `HEM`, `HOH`.
    pub residue: Name,
    /// The residue's number as the file's authors numbered it, with its insertion code if it has
    /// one: `12`, `52A`.
    pub number: Name,
    /// The chain: `A`.
    pub chain: Name,
    /// The letter of the conformation it is of, where its residue was modelled in several and it is
    /// not in one place in all of them: `A` ([`crate::conformations`]).
    pub alternate: Option<char>,
}

impl AtomLabel {
    /// Whether the file says nothing of the atom, as an XYZ file.
    pub fn is_blank(&self) -> bool {
        let parts = [&self.name, &self.residue, &self.number, &self.chain];
        parts.iter().all(|p| p.is_empty())
    }
}

impl fmt::Display for AtomLabel {
    /// The parts the file gave, atom first: `OG1 THR 12 A`, `OG1 THR 12 A alt B`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let parts = [&self.name, &self.residue, &self.number, &self.chain];
        let mut first = true;
        for part in parts.into_iter().filter(|p| !p.is_empty()) {
            if !first {
                f.write_str(" ")?;
            }
            f.write_str(part)?;
            first = false;
        }
        if let Some(letter) = self.alternate {
            write!(f, "{}alt {letter}", if first { "" } else { " " })?;
        }
        Ok(())
    }
}

/// Where an atom is in a frame it is not in: no number, so that nothing is near it and nothing is
/// drawn there.
pub const NOWHERE: [f64; 3] = [f64::NAN; 3];

/// How far from the origin an atom may be, Å, in a file that is read: a millimetre, which no model of
/// molecules reaches. What is drawn is worked out in single precision about the middle of what is
/// shown, and there an atom would be off by its own width; farther still, the sums overflow and nothing
/// is drawn at all.
pub const FARTHEST: f64 = 1e7;

/// One snapshot of a system: where each atom is. One that is not in it is nowhere, as
/// [`Frame::has`] says: in a file of several molecules each frame is of one.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Frame {
    /// The frame's caption: an XYZ comment line (a step, an energy), a PDB model and title.
    pub comment: String,
    /// One position per atom, Å, in the order of [`Trajectory::elements`]; [`NOWHERE`] for one that is
    /// not in this frame.
    pub positions: Vec<[f64; 3]>,
    /// When in the simulation it is, ps, if the file says.
    pub time: Option<f64>,
    /// The periodic box the atoms are in, if the file has one.
    pub cell: Option<UnitCell>,
    /// Where the atoms are in this frame, if `positions` are means over several
    /// ([`Trajectory::smoothed`]); see [`exact`](Self::exact).
    pub unsmoothed: Option<Vec<[f64; 3]>>,
}

impl Frame {
    /// Whether atom `i` is in it, and not [`NOWHERE`].
    pub fn has(&self, i: usize) -> bool {
        self.positions[i].iter().all(|v| v.is_finite())
    }

    /// Where the atoms are in this frame, whether or not they are drawn at their means over several:
    /// what is measured is of these.
    pub fn exact(&self) -> &[[f64; 3]] {
        self.unsmoothed.as_ref().unwrap_or(&self.positions)
    }

    /// The same, moved by `operation`, with its box.
    pub(crate) fn moved(&self, operation: &Operation) -> Frame {
        let moved = |positions: &Vec<[f64; 3]>| {
            let each = positions.iter().map(|p| operation.apply(*p));
            each.collect()
        };
        Frame {
            comment: self.comment.clone(),
            positions: moved(&self.positions),
            time: self.time,
            cell: self.cell.map(|cell| cell.moved(operation)),
            unsmoothed: self.unsmoothed.as_ref().map(moved),
        }
    }
}

/// One of the structures a system is put together of ([`Trajectory::together`]).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Structure {
    /// What it is called: its file's name, without its extensions.
    pub name: String,
    /// Its atoms.
    pub atoms: Range<u32>,
    /// Whether its file states all of its bonds, as [`Trajectory::states_bonds`] says of one alone.
    pub states_bonds: bool,
    /// Whether its [`Trajectory::b_factors`] are a prediction's confidence, as
    /// [`Trajectory::confidence`] says of one structure alone.
    pub confidence: bool,
    /// Of one that is a frame of a run ([`Trajectory::ensemble`]), what that run is called.
    pub run: Option<String>,
}

impl Structure {
    /// Whether a name for which `is` holds is its own, or its run's.
    pub fn is_called(&self, is: impl Fn(&str) -> bool) -> bool {
        is(&self.name) || self.run.as_deref().is_some_and(is)
    }
}

/// Where a residue is in a protein of UniProt's, the database of sequences: which protein, and which of its
/// amino acids, as a file of the Protein Data Bank's or of a prediction says.
#[doc(alias("UniProt", "SIFTS", "DBREF", "struct_ref_seq"))]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub struct Reference {
    /// The protein's accession there: `P69905`. Empty for a residue that is of none: a ligand, a water, a
    /// tag that was added to the protein.
    pub protein: Name,
    /// The residue's number in that protein's sequence, from 1; 0 with no protein.
    pub position: u32,
}

impl Reference {
    /// It, if it is of a protein.
    pub fn known(self) -> Option<Reference> {
        (self.position > 0).then_some(self)
    }
}

/// A stretch of a chain that is a stretch of a protein of UniProt's, one residue to one amino acid.
///
/// Each chain has one more, [its own](Self::is_own), that is all of it along itself: its "protein" is the
/// entry and the chain, `1IGY:H`, and its numbers are the chain's places. What is said of a chain where it
/// is of no protein, the domains of an antibody's variable part, is kept by that.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Stretch {
    /// Which of the system's structures it is in, from 0.
    pub structure: usize,
    /// The chain, as its authors named it.
    pub chain: Name,
    /// Its first and its last residue, by their places in the chain's sequence
    /// ([`Trajectory::in_sequence`]).
    pub places: [u32; 2],
    /// The protein's accession: `P69905`.
    pub protein: Name,
    /// Which of the protein's amino acids the first of its residues is, from 1.
    pub at: u32,
    /// Whether SIFTS says so, which keeps up with UniProt, and not the file alone, whose numbers are as old
    /// as it is.
    pub is_checked: bool,
}

impl Stretch {
    /// Whether it is a chain along itself, and of no protein of UniProt's: none of those has a colon in
    /// its accession.
    pub fn is_own(&self) -> bool {
        self.protein.as_str().contains(':')
    }
}

/// What a file says it is in the public archives.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Archived {
    /// The entry's identifier, as the file writes it: `7A4M`.
    pub id: String,
    /// The maps that the Electron Microscopy Data Bank has of it, by their identifiers: `EMD-11638`. PDB
    /// files name in the same words those of other structures that are related to it.
    pub maps: Vec<String>,
}

impl Archived {
    /// It, unless a file says neither.
    pub(crate) fn stated(id: &str, maps: Vec<String>) -> Option<Archived> {
        let id = id.trim().to_string();
        (!id.is_empty() || !maps.is_empty()).then_some(Archived { id, maps })
    }
}

/// Which chain an atom is of: its structure's place among [`Trajectory::structures`], and the
/// chain's name. Two structures' chains `A` are two chains.
pub type ChainOf<'a> = (usize, &'a str);

/// A system's atoms and one or more frames of their positions. A single structure is a
/// trajectory of one frame. The atoms are the same in every frame: a file that changes them
/// between frames is refused when read. But for chemistry's files of molecules, a ligand docked
/// this way and that or a library of many: its atoms are those of all the molecules, and each frame
/// [has](Frame::has) those of one ([`is_of_several`](Self::is_of_several)).
#[derive(Clone, Debug, PartialEq)]
pub struct Trajectory {
    /// The atoms, in file order.
    pub elements: Vec<Element>,
    /// Who each atom is, in the order of [`elements`](Self::elements); empty for a file that names
    /// no atoms, such as XYZ. A file names them once, in its first model.
    pub labels: Vec<AtomLabel>,
    /// Each atom's B factor, Å², as the file's first model gives it, or what its writer put in that
    /// column: a fluctuation from a simulation, a prediction's [`confidence`](Self::confidence).
    /// Empty for a format that has none, and where every one is 0, as programs write it that have
    /// none to give.
    pub b_factors: Vec<f32>,
    /// Whether the file says its [`b_factors`](Self::b_factors) are a predicted structure's
    /// confidence in their place: pLDDT, 0 to 100, more being better.
    pub confidence: bool,
    /// How much of the crystal has each atom where it is, from 0 to 1. Empty where each is there in
    /// all of it, and for a format that does not say.
    pub occupancies: Vec<f32>,
    /// How many of its residues the file has in several conformations, whether the first of each was
    /// read or all ([`crate::conformations`]).
    pub alternates: usize,
    /// Each atom's charge, e, as the file gives it: a whole number, or the part of one a force field
    /// puts there. Empty for a file that gives none, or says that every one is 0; not a number for an
    /// atom it leaves out.
    pub charges: Vec<f32>,
    /// Each atom's bead, where the system is coarse-grained ([`crate::bead`]), its element then
    /// [`Element::UNKNOWN`]; none for one that is an atom. Empty for a system of atoms alone.
    pub beads: Vec<Option<Bead>>,
    /// Where the atoms are, at least once.
    pub frames: Frames,
    /// The bonds the file states, `(i, j)` with `i < j`, sorted, such as PDB's CONECT records.
    /// Empty for a format that states none. [`crate::bonds::of`] adds the ones distances show, unless
    /// these are all.
    pub bonds: Vec<(u32, u32)>,
    /// Whether [`bonds`](Self::bonds) are all there are, as SDF and MOL2 state them, so that atoms
    /// near one another that are not listed are not bonded.
    pub states_bonds: bool,
    /// The orders of bonds that are not single, `(i, j)` with `i < j`. As the file states them, for
    /// each kind of residue (mmCIF's `_chem_comp_bond`) or each bond (SDF, MOL2); for a file that
    /// states none, the standard amino acids' and nucleotides' from [`crate::dictionary`]. A bond not
    /// listed is single, or its order is not known. A file has its aromatic rings as such, or in their
    /// Kekulé form, as the Chemical Component Dictionary writes them.
    pub orders: BTreeMap<(u32, u32), Order>,
    /// The helices and strands the file states, such as PDB's HELIX and SHEET records; empty for
    /// one that states none, whose structure [`crate::secondary::assign`] works out.
    pub secondary: Vec<Span>,
    /// The biological assemblies the file states, in its order; [`assembled`](Self::assembled)
    /// makes one of them.
    pub assemblies: Vec<Assembly>,
    /// Which of the file's atoms each is, or is a copy of in an assembly made from them; empty where
    /// they are the file's, all of them in its order.
    pub copied: Vec<u32>,
    /// The structures it is of, in the order of their atoms, which are all of the atoms: one for a
    /// file read by its name, several for a system put together of several. Empty where it has no
    /// name; it is one structure then too.
    pub structures: Vec<Structure>,
    /// The symmetry of the crystal the file is of, where it names its space group.
    pub crystal: Option<Crystal>,
    /// What it is in the public archives, where the file says so.
    pub archived: Option<Archived>,
    /// Each atom's residue's place in the sequence of its chain as the archive counts it, from 1 (mmCIF's
    /// `label_seq_id`), 0 for one that is not of a polymer; empty for a file that has none.
    pub in_sequence: Vec<u32>,
    /// Which stretches of its chains are which stretches of proteins of UniProt's
    /// ([`references`](Self::references)), as the file says or as SIFTS does; none where neither names one.
    pub proteins: Vec<Stretch>,
    /// How it vibrates, where its file says: its normal modes ([`crate::vibrations`]).
    pub vibrations: Vec<crate::vibrations::Vibration>,
    /// The domains of those proteins, once they were fetched ([`crate::domains`]).
    pub domains: Vec<crate::domains::Domain>,
    /// What UniProt says of those proteins, once that was fetched ([`crate::features`]): of each, once.
    pub known: Vec<Arc<crate::features::Known>>,
    /// What such a symmetry put beside the other atoms ([`with_neighbours`](Self::with_neighbours)).
    pub neighbours: Vec<Neighbour>,
    /// Numbers of someone's own for its residues, where a table was given
    /// ([`with_values`](Self::with_values)).
    pub values: Option<Arc<Values>>,
    /// How well its residues fit a map, once that was worked out of one frame ([`crate::map_fit`]).
    pub fit: Option<Arc<Values>>,
    /// How far its residues lie from their like in the first structure, once that was measured in one frame
    /// ([`crate::displaced`]).
    pub displaced: Option<Arc<Values>>,
}

impl Trajectory {
    /// A single structure, with no stated bonds.
    pub fn single(
        comment: impl Into<String>,
        elements: Vec<Element>,
        positions: Vec<[f64; 3]>,
    ) -> Trajectory {
        Trajectory {
            elements,
            labels: Vec::new(),
            b_factors: Vec::new(),
            confidence: false,
            occupancies: Vec::new(),
            alternates: 0,
            charges: Vec::new(),
            beads: Vec::new(),
            frames: Frames::held(vec![Frame {
                comment: comment.into(),
                positions,
                ..Frame::default()
            }]),
            bonds: Vec::new(),
            states_bonds: false,
            orders: BTreeMap::new(),
            secondary: Vec::new(),
            assemblies: Vec::new(),
            copied: Vec::new(),
            structures: Vec::new(),
            crystal: None,
            archived: None,
            in_sequence: Vec::new(),
            proteins: Vec::new(),
            vibrations: Vec::new(),
            domains: Vec::new(),
            known: Vec::new(),
            neighbours: Vec::new(),
            values: None,
            fit: None,
            displaced: None,
        }
    }

    /// The centre of the box around every atom in every frame, and the radius of the sphere
    /// about it that holds them all, Å; of frames read as they are asked for, in the first.
    pub fn bounds(&self) -> ([f64; 3], f64) {
        self.bounds_of(&vec![true; self.elements.len()])
    }

    /// The same of the atoms `held` marks alone: what a camera that shows them frames.
    pub fn bounds_of(&self, held: &[bool]) -> ([f64; 3], f64) {
        let frames = self.frames.at_hand();
        let held = || {
            let all = frames.iter().flat_map(|f| f.positions.iter().zip(held));
            all.filter_map(|(p, &held)| held.then_some(p))
        };
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for p in held() {
            for i in 0..3 {
                lo[i] = lo[i].min(p[i]);
                hi[i] = hi[i].max(p[i]);
            }
        }
        if lo[0] > hi[0] {
            return ([0.0; 3], 0.0);
        }
        let centre = [0, 1, 2].map(|i| (lo[i] + hi[i]) / 2.0);
        let radius = held().map(|p| distance(*p, centre)).fold(0.0, f64::max);
        (centre, radius)
    }

    /// The same atoms where a run's `frames` have them, and not where its file does; or why that
    /// cannot be: `frames` are of another number of atoms. What the file says of the place it has
    /// them in is left out: its helices and strands, which may not last, and its assemblies.
    pub fn over(mut self, frames: Frames) -> Result<Trajectory, String> {
        let (own, theirs) = (self.elements.len(), frames.first().positions.len());
        if own != theirs {
            return Err(format!(
                "it is of {theirs} atoms and the structure of {own}"
            ));
        }
        self.frames = frames;
        self.secondary.clear();
        self.assemblies.clear();
        Ok(self)
    }

    /// What there is to show of it: each of its assemblies, then what the file lists, `None`,
    /// unless one of them is just that.
    pub fn showings(&self) -> Vec<Option<usize>> {
        let count = self.elements.len();
        let listed = self.assemblies.iter().any(|a| a.is_as_listed(count));
        let assemblies = (0..self.assemblies.len()).map(Some);
        assemblies.chain((!listed).then_some(None)).collect()
    }

    /// The number the file has atom `i` under, from 1: its place among the file's atoms, whose
    /// copy it may be.
    pub fn number_of(&self, i: usize) -> usize {
        self.copied.get(i).map_or(i, |&atom| atom as usize) + 1
    }

    /// Which of [`structures`](Self::structures) atom `i` is of, from 0.
    pub fn structure_of(&self, i: usize) -> usize {
        let before = |s: &Structure| s.atoms.end as usize <= i;
        self.structures.partition_point(before)
    }

    /// The chain atom `i` is of, in a file that names its atoms.
    pub fn chain_of(&self, i: usize) -> ChainOf<'_> {
        (self.structure_of(i), self.labels[i].chain.as_str())
    }

    /// Whether atom `i` is no atom but a place in a water where its model puts a charge: the fourth
    /// site of TIP4P, GROMACS' `MW`. Nothing is drawn there.
    pub fn is_massless(&self, i: usize) -> bool {
        let label = self.labels.get(i);
        self.elements[i] == Element::UNKNOWN
            && self.bead(i).is_none()
            && label.is_some_and(|l| is_water(&l.residue))
    }

    /// Atom `i`'s bead, if it is one.
    pub fn bead(&self, i: usize) -> Option<Bead> {
        self.beads.get(i).copied().flatten()
    }

    /// What atom `i` is drawn as: an atom of its element, or its bead.
    pub fn particle(&self, i: usize) -> Particle {
        match self.bead(i) {
            Some(bead) => Particle::Bead(bead),
            None => Particle::Atom(self.elements[i]),
        }
    }

    /// Whether atom `i` is of water: a molecule of it, or a bead of it.
    pub fn is_water(&self, i: usize) -> bool {
        let label = self.labels.get(i);
        label.is_some_and(|l| is_water(&l.residue))
            || self.bead(i).and_then(|b| b.kind) == Some(Kind::Water)
    }

    /// Whether atom `i`'s B factor is a prediction's confidence.
    pub fn is_confidence(&self, i: usize) -> bool {
        let own = self.structures.get(self.structure_of(i));
        own.map_or(self.confidence, |s| s.confidence)
    }

    /// Whether the file states every bond of atom `i`.
    pub fn states_bonds_of(&self, i: usize) -> bool {
        let own = self.structures.get(self.structure_of(i));
        own.map_or(self.states_bonds, |s| s.states_bonds)
    }

    /// Whether its frames are of several molecules, one each, and no run of one system: an atom of
    /// another than the first is not in the first frame.
    pub fn is_of_several(&self) -> bool {
        let first = self.frames.first();
        !(0..first.positions.len()).all(|i| first.has(i))
    }

    /// Each structure's atoms: all of them, where there is one.
    pub fn wholes(&self) -> Vec<Range<u32>> {
        if self.structures.is_empty() {
            return std::iter::once(0..self.elements.len() as u32).collect();
        }
        self.structures.iter().map(|s| s.atoms.clone()).collect()
    }

    /// The residues: runs of atoms that share a structure, a chain, a number and a residue name.
    /// None in a file that names no atoms.
    pub(crate) fn residues(&self) -> impl Iterator<Item = Range<u32>> + '_ {
        let named = self.labels.len() == self.elements.len();
        let wholes = self.wholes().into_iter().filter(move |_| named);
        wholes.flat_map(|whole| {
            let labels = &self.labels[whole.start as usize..whole.end as usize];
            residues(labels).map(move |r| whole.start + r.start..whole.start + r.end)
        })
    }

    /// Which of `residues`, all it has, each belongs to, by its place among them: itself; or of
    /// hydrogens alone, whose residue came before, that one; or of another residue's conformation in
    /// the same place, that other. Programs that add hydrogens to a protein (Open Babel) write them
    /// all after its other atoms.
    pub(crate) fn residues_owning(&self, residues: &[Range<u32>]) -> Vec<usize> {
        let mut owners: Vec<usize> = (0..residues.len()).collect();
        if self.has_letters() {
            for k in 1..residues.len() {
                let before = owners[k - 1];
                if self.is_another(residues[before].start, residues[k].start) {
                    owners[k] = before;
                }
            }
        }
        let hydrogens = |residue: &Range<u32>| {
            let mut elements = residue.clone().map(|atom| self.elements[atom as usize]);
            elements.all(|element| element == Element::H)
        };
        let strays: Vec<usize> = (0..residues.len())
            .filter(|&k| hydrogens(&residues[k]))
            .collect();
        // Most files have none, and the largest have hundreds of thousands of residues.
        if strays.is_empty() || strays.len() == residues.len() {
            return owners;
        }
        let who = |k: usize| {
            let first = residues[k].start as usize;
            let label = &self.labels[first];
            (
                self.structure_of(first),
                &label.chain,
                &label.number,
                &label.residue,
            )
        };
        let mut first = HashMap::new();
        let mut stray = strays.iter().copied().peekable();
        for (k, owner) in owners.iter_mut().enumerate() {
            match stray.next_if_eq(&k) {
                Some(_) => *owner = first.get(&who(k)).copied().unwrap_or(*owner),
                None => drop(first.entry(who(k)).or_insert(*owner)),
            }
        }
        owners
    }

    /// The same called `name`: as one structure, whatever it was put together of.
    pub fn named(mut self, name: impl Into<String>) -> Trajectory {
        self.structures = vec![Structure {
            name: name.into(),
            atoms: 0..self.elements.len() as u32,
            states_bonds: self.states_bonds,
            confidence: self.confidence,
            run: None,
        }];
        self
    }

    /// The same with only the frames `kept`, in that order: a copy of what is shown without the rest
    /// of a long trajectory.
    ///
    /// # Panics
    ///
    /// If `kept` is empty or names a frame the trajectory does not have.
    pub fn with_frames(&self, kept: &[usize]) -> Trajectory {
        Trajectory {
            elements: self.elements.clone(),
            labels: self.labels.clone(),
            b_factors: self.b_factors.clone(),
            confidence: self.confidence,
            occupancies: self.occupancies.clone(),
            alternates: self.alternates,
            charges: self.charges.clone(),
            beads: self.beads.clone(),
            frames: Frames::held(kept.iter().map(|&k| (*self.frames.at(k)).clone()).collect()),
            bonds: self.bonds.clone(),
            states_bonds: self.states_bonds,
            orders: self.orders.clone(),
            secondary: self.secondary.clone(),
            assemblies: self.assemblies.clone(),
            copied: self.copied.clone(),
            structures: self.structures.clone(),
            crystal: self.crystal.clone(),
            archived: self.archived.clone(),
            in_sequence: self.in_sequence.clone(),
            proteins: self.proteins.clone(),
            vibrations: self.vibrations.clone(),
            domains: self.domains.clone(),
            known: self.known.clone(),
            neighbours: self.neighbours.clone(),
            values: self.values.clone(),
            fit: None,
            displaced: None,
        }
    }
}

/// The distance between two points, Å.
pub fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn with_frames_keeps_the_atoms_and_the_frames_asked_for() {
        let t = crate::samples::water_stretch(10);
        let copy = t.with_frames(&[0, 7]);
        let frames = [0, 7].map(|k| (*t.frames.at(k)).clone());
        assert_eq!(copy.frames, Frames::held(frames.to_vec()));
        assert_eq!(
            (copy.elements, copy.labels, copy.bonds, copy.secondary),
            (t.elements, t.labels, t.bonds, t.secondary)
        );
    }

    #[test]
    fn a_label_shows_the_parts_the_file_gave() {
        let full = AtomLabel {
            name: "OG1".into(),
            residue: "THR".into(),
            number: "12".into(),
            chain: "A".into(),
            alternate: None,
        };
        assert_eq!(full.to_string(), "OG1 THR 12 A");
        let alternate = Some('B');
        let second = AtomLabel { alternate, ..full };
        assert_eq!(second.to_string(), "OG1 THR 12 A alt B");
        let water = AtomLabel {
            name: "O".into(),
            residue: "HOH".into(),
            ..AtomLabel::default()
        };
        assert_eq!(water.to_string(), "O HOH");
        assert_eq!(AtomLabel::default().to_string(), "");
    }
}
