//! GROMACS's run input (`.tpr`), which `grompp` writes for `mdrun`: the system — its atoms' names,
//! residues, elements and charges, its molecules' bonds — and where its atoms are, in its box. Of
//! the force field, the velocities and the run's settings, nothing is read.
//!
//! It begins with a head in XDR, as GROMACS's other files do: the version of GROMACS, whether its
//! numbers are of single or double precision, how many atoms, and what follows. From GROMACS 2020,
//! version 119 of the file, the rest is written otherwise: a flag, a character or a short number in
//! the bytes it needs and not XDR's four, a string after its length in eight bytes and unpadded.
//! What follows goes, in every version: the box, the topology, the positions, then what is not read.
//!
//! The topology is of types of molecule, each once, and blocks of so many molecules of a type: a
//! thousand waters are a water and a number. A type's interactions are in lists, one for each kind
//! GROMACS knows. Kinds have been added over the versions, each among the rest where it belongs, so
//! how a file numbers them, and which lists it has, are its version's ([`ADDED`]). Its bonds are the
//! interactions of kinds GROMACS counts as chemical bonds: bonds of each potential, constraints, and
//! the waters SETTLE holds ([`BONDS`]).
//!
//! An atom's element is the one its force field gives its type, by atomic number; a coarse-grained
//! bead, of none, has none.

use super::stored::Numbers;
use super::{error, ParseError};
use crate::bead;
use crate::dictionary;
use crate::frames::Frames;
use crate::{AtomLabel, Bead, Element, Frame, Trajectory, UnitCell};

/// The oldest version of the file that GROMACS reads, and gizmol: GROMACS 4.0's.
const OLDEST: i32 = 58;

/// The version from which what follows the head is written by GROMACS's own serialiser, not XDR.
const SERIALISED: i32 = 119;

/// The newest generation of the file known here. One of a later generation has kinds of interaction
/// in it that are not known, and is not read; a later version of the same generation is.
const GENERATION: i32 = 29;

/// How many kinds of interaction GROMACS knows, numbered as it numbers them today.
const KINDS: usize = 95;

/// The kinds of interaction added since [`OLDEST`], each with the version of the file it is first
/// in, in the order of their numbers. A file older than that has no list of it, and numbers the
/// kinds after it one less.
const ADDED: [(usize, i32); 25] = [
    (9, 70),   // restraint bonds
    (12, 98),  // restricted bending
    (13, 76),  // linear angles
    (21, 98),  // restricted torsions
    (22, 98),  // combined bending and torsion
    (27, 65),  // CMAP
    (28, 60),  // implicit solvent's, no longer used
    (29, 61),  // …
    (30, 61),  // …
    (31, 72),  // …
    (32, 72),  // …
    (46, 93),  // Lennard-Jones in reciprocal space
    (51, 76),  // anharmonic polarisation
    (53, 90),  // flat-bottomed position restraints
    (65, 121), // virtual sites of one atom
    (67, 118), // virtual sites of two at a fixed distance
    (76, 117), // density fitting
    (78, 137), // neural networks' potentials
    (84, 69),  // energies and the rest, of no atoms
    (85, 66),
    (90, 79),
    (91, 79),
    (92, 79),
    (93, 79),
    (94, 79),
];

/// The kinds of interaction GROMACS counts as chemical bonds, each with how many atoms it is of:
/// bonds (harmonic, GROMOS-96, Morse, cubic, connecting, FENE, tabulated), polarisation's,
/// constraints, and SETTLE's waters, an oxygen and its two hydrogens.
const BONDS: [(usize, usize); 11] = [
    (0, 2),
    (1, 2),
    (2, 2),
    (3, 2),
    (4, 2),
    (6, 2),
    (7, 2),
    (48, 2),
    (51, 2),
    (62, 2),
    (SETTLE, 3),
];

/// SETTLE's kind, before version 78 listed by its oxygen alone, the hydrogens after it.
const SETTLE: usize = 64;

/// How many kinds of group of atoms a run has: for temperature coupling, energies, output and more.
const GROUPS: usize = 10;

/// The parameters of an interaction of `kind` in a file of `version`: how many integers and how
/// many reals. None for a kind no interaction of a file is of.
fn parameters(kind: usize, version: i32) -> Option<(usize, usize)> {
    let since = |first: i32, n: usize| if version >= first { n } else { 0 };
    let before = |first: i32, n: usize| if version < first { n } else { 0 };
    Some(match kind {
        4 | 65 => (0, 0),
        48 | 66 | 67 => (0, 1),
        6 | 37 | 62..=64 | 68..=70 => (0, 2),
        3 | 14 | 38 | 51 | 71..=73 => (0, 3),
        0 | 1 | 5 | 10 | 11 | 13 | 15 | 24 | 33 | 36 => (0, 4),
        35 => (0, 5),
        17 | 49 => (0, 6),
        9 => (0, 8),
        20 | 23 | 52 => (0, 12),
        2 => (0, 3 + since(79, 3)),
        16 => (0, 4 + since(79, 4)),
        12 | 21 => (0, 2 + since(134, 2)),
        22 => (0, 6 + since(134, 6)),
        50 => (0, 3 + before(127, 1)),
        28..=30 => (0, before(68, 4) + before(113, 5)),
        74 => (1, 1),
        7 | 8 | 18 | 26 => (1, 2),
        19 | 25 | 58 | 59 => (1, 4),
        53 => (1, 5),
        27 => (2, 0),
        54 => (2, 4),
        56 => (3, 3),
        60 => (before(82, 2), 3 + since(82, 3)),
        _ => return None,
    })
}

/// Reads a run input: its atoms where they are.
pub fn parse(bytes: &[u8]) -> Result<Trajectory, ParseError> {
    read(bytes).map_err(|why| error(0, why))
}

/// What the head says.
struct Head {
    version: i32,
    atoms: usize,
    /// How many groups of atoms are coupled to a temperature.
    coupled: usize,
    has_box: bool,
    has_topology: bool,
    has_positions: bool,
}

/// A type of molecule, which the file has once for all its molecules.
struct Molecule {
    /// Its name, such as `Protein_chain_A` or `SOL`, among the file's strings.
    name: usize,
    atoms: Vec<Atom>,
    residues: Vec<Residue>,
    /// Its bonds, of its atoms in its order.
    bonds: Vec<(u32, u32)>,
}

struct Atom {
    name: usize,
    /// Its type's name, such as `CT` or Martini's `SN4a`, among the file's strings.
    kind: usize,
    mass: f64,
    charge: f64,
    /// Its atomic number, as its type has it; not more than 0 for none.
    number: i32,
    residue: usize,
}

struct Residue {
    name: usize,
    number: i32,
    insertion: u8,
}

/// So many molecules of a type.
struct Block {
    molecule: usize,
    count: usize,
}

/// The file's numbers, read as its part is written.
struct Reader<'a> {
    numbers: Numbers<'a>,
    /// How many bytes there are.
    size: usize,
    double: bool,
    /// Whether this part is in XDR: a flag, a character or a short number in four bytes, and a
    /// string padded to them after its length twice.
    xdr: bool,
}

impl Reader<'_> {
    fn int(&mut self) -> Result<i32, String> {
        self.numbers.i32()
    }

    /// A number of things of at least `bytes` each: not more than there is room for.
    fn count(&mut self, what: &str, bytes: usize) -> Result<usize, String> {
        let n = self.int()?;
        let count = usize::try_from(n).map_err(|_| format!("it has {n} {what}"))?;
        match count.saturating_mul(bytes) <= self.left() {
            true => Ok(count),
            false => Err(format!("it has {n} {what}, and no room for them")),
        }
    }

    /// How many bytes are still to be read.
    fn left(&self) -> usize {
        self.size - self.numbers.at()
    }

    fn real(&mut self) -> Result<f64, String> {
        self.numbers.real(self.double)
    }

    fn three(&mut self) -> Result<[f64; 3], String> {
        self.numbers.three(self.double)
    }

    fn real_size(&self) -> usize {
        if self.double {
            8
        } else {
            4
        }
    }

    /// Goes past `ints` integers and `reals` reals.
    fn skip(&mut self, ints: usize, reals: usize) -> Result<(), String> {
        let bytes = ints
            .checked_mul(4)
            .zip(reals.checked_mul(self.real_size()))
            .and_then(|(i, r)| i.checked_add(r));
        self.numbers.take(bytes.ok_or("it ends early")?).map(drop)
    }

    /// A flag, character or short number, of `bytes`, or XDR's four.
    fn small(&mut self, bytes: usize) -> Result<u32, String> {
        let taken = self.numbers.take(if self.xdr { 4 } else { bytes })?;
        Ok(taken.iter().fold(0, |n, &b| n << 8 | u32::from(b)))
    }

    fn flag(&mut self) -> Result<bool, String> {
        Ok(self.small(1)? != 0)
    }

    fn string(&mut self) -> Result<String, String> {
        let bytes = match self.xdr {
            true => {
                self.int()?; // (its length with the NUL that ends it in memory)
                let n = self.int()?;
                let n = usize::try_from(n).map_err(|_| "it ends early")?;
                let bytes = self.numbers.take(n)?;
                self.numbers.take(n.next_multiple_of(4) - n)?;
                bytes
            }
            false => {
                let n = self.numbers.i64()?;
                self.numbers
                    .take(usize::try_from(n).map_err(|_| "it ends early")?)?
            }
        };
        Ok(String::from_utf8_lossy(bytes).into_owned())
    }
}

fn read(bytes: &[u8]) -> Result<Trajectory, String> {
    let mut file = Reader {
        numbers: Numbers::big(bytes),
        size: bytes.len(),
        double: false,
        xdr: true,
    };
    let head = head(&mut file)?;
    if !head.has_topology {
        return Err("it has no topology, and says nothing of its atoms".into());
    }
    if !head.has_positions {
        return Err("it has no positions".into());
    }
    if head.atoms.saturating_mul(3 * file.real_size()) > file.left() {
        return Err(format!(
            "it has no room for {} atoms' positions",
            head.atoms
        ));
    }
    let version = head.version;

    let mut edges = [[0.0; 3]; 3];
    if head.has_box {
        for edge in &mut edges {
            *edge = file.three()?.map(|v| v * 10.0);
        }
        // How the box may change: relatively, how fast, and before version 56 something that was
        // not used.
        let more = if version >= 51 { 6 } else { 3 } + if version < 56 { 3 } else { 0 };
        file.skip(0, 3 * more)?;
    }
    let coupled = if version < 69 { 2 } else { 1 } * head.coupled;
    file.skip(0, coupled)?;

    let strings = (0..file.count("strings", 4)?)
        .map(|_| file.string())
        .collect::<Result<Vec<_>, _>>()?;
    let string = |file: &mut Reader| -> Result<usize, String> {
        let i = file.int()?;
        usize::try_from(i)
            .ok()
            .filter(|&i| i < strings.len())
            .ok_or_else(|| format!("it names string {i}, and has {}", strings.len()))
    };
    let title = string(&mut file)?;
    force_field(&mut file, version)?;

    let mut molecules = Vec::new();
    for _ in 0..file.count("types of molecule", 4)? {
        molecules.push(molecule(&mut file, version, &string)?);
    }
    let mut blocks = Vec::new();
    let mut atoms = 0usize;
    for _ in 0..file.count("blocks of molecules", 4)? {
        let i = file.int()?;
        let molecule = usize::try_from(i)
            .ok()
            .filter(|&i| i < molecules.len())
            .ok_or_else(|| {
                format!(
                    "a block is of molecule type {i}, and there are {}",
                    molecules.len()
                )
            })?;
        let count = file.count("molecules in a block", 0)?;
        let each = file.int()?;
        let of = molecules[molecule].atoms.len();
        if usize::try_from(each).ok() != Some(of) {
            return Err(format!(
                "a block's molecules are of {each} atoms each, and their type of {of}"
            ));
        }
        atoms = count
            .checked_mul(of)
            .and_then(|n| n.checked_add(atoms))
            .ok_or("it has too many atoms")?;
        // Where the atoms are held, if they are held, in the two states of free-energy runs.
        for _ in 0..2 {
            let held = file.count("positions to hold atoms at", 12)?;
            file.skip(0, 3 * held)?;
        }
        blocks.push(Block { molecule, count });
    }
    let said = file.int()?;
    if atoms != head.atoms || usize::try_from(said).ok() != Some(atoms) {
        return Err(format!(
            "its molecules are of {atoms} atoms, and it says {said}, and at its head {}",
            head.atoms
        ));
    }
    let mut between = Vec::new();
    if version >= 103 && file.flag()? {
        between = interactions(&mut file, version, atoms)?;
    }
    if version < 128 {
        // The types of atoms: their atomic numbers again, and before version 113 the sizes implicit
        // solvent gave them.
        let types = file.count("types of atom", 4)?;
        let solvent = if version < 113 {
            3 + if version >= 60 { 2 } else { 0 }
        } else {
            0
        };
        file.skip(types, solvent * types)?;
    }
    if version >= 65 {
        // CMAP's grids, of four numbers at each point.
        let grids = file.count("CMAP grids", 0)?;
        let side = file.count("points on a side of a CMAP grid", 0)?;
        let points = grids.checked_mul(side).and_then(|n| n.checked_mul(side));
        file.skip(
            0,
            points
                .and_then(|n| n.checked_mul(4))
                .ok_or("it ends early")?,
        )?;
    }
    groups(&mut file)?;
    if version >= 120 {
        // Atoms whose non-bonded interactions are left out: those a quantum calculation is of.
        let n = file.numbers.i64()?;
        file.skip(
            usize::try_from(n).map_err(|_| format!("it leaves out {n} atoms"))?,
            0,
        )?;
    }

    let mut positions = Vec::with_capacity(atoms);
    for _ in 0..atoms {
        positions.push(file.three()?.map(|v| v * 10.0));
    }
    let frame = Frame {
        comment: strings[title].clone(),
        positions,
        cell: UnitCell::new(edges),
        ..Frame::default()
    };
    Ok(system(&strings, &molecules, &blocks, between, frame))
}

/// Reads the head, and says how the rest is to be read.
fn head(file: &mut Reader) -> Result<Head, String> {
    const NOT: &str = "it does not begin as a GROMACS run input does";
    let said = file.string().map_err(|_| NOT)?;
    if !said.starts_with("VERSION") {
        return Err(NOT.into());
    }
    file.double = match file.int()? {
        4 => false,
        8 => true,
        n => return Err(format!("its reals are of {n} bytes, and not 4 or 8")),
    };
    let version = file.int()?;
    if version < OLDEST {
        return Err(format!(
            "it is of version {version} of the file, older than GROMACS 4.0's, which no GROMACS \
             reads now"
        ));
    }
    if (77..=79).contains(&version) {
        file.string()?;
    }
    let generation = file.int()?;
    if version >= 81 {
        file.string()?; // (whether a release wrote it)
    }
    if generation > GENERATION {
        return Err(format!(
            "it is of generation {generation} of the file, of a GROMACS newer than gizmol, which \
             reads them to generation {GENERATION}"
        ));
    }
    let atoms = file.count("atoms", 0)?;
    let coupled = file.count("groups coupled to a temperature", 0)?;
    if version < 62 {
        file.int()?;
        file.real()?;
    }
    if version >= 79 {
        file.int()?; // (the state of a free-energy run)
    }
    file.real()?; // (its λ)
    let mut has = [false; 6];
    for flag in &mut has {
        *flag = file.flag()?;
    }
    // (settings, topology, positions, velocities, forces, box)
    let [_, has_topology, has_positions, _, _, has_box] = has;
    if version >= SERIALISED && generation >= 27 {
        let size = file.numbers.i64()?;
        let left = file.left() as i64;
        if size > 0 && left == size.saturating_mul(4) {
            return Err("a beta of GROMACS 2020 wrote it, and no GROMACS released reads it".into());
        }
        if left < size {
            return Err("it ends early".into());
        }
        file.xdr = false;
    }
    Ok(Head {
        version,
        atoms,
        coupled,
        has_box,
        has_topology,
        has_positions,
    })
}

/// Goes past the force field's parameters, which are of each kind of interaction its own.
fn force_field(file: &mut Reader, version: i32) -> Result<(), String> {
    file.int()?; // (how many types of atom)
    let types = file.count("types of interaction", 4)?;
    let mut kinds = Vec::with_capacity(types);
    for _ in 0..types {
        kinds.push(file.int()?);
    }
    if version >= 66 {
        file.numbers.f64()?; // (the power of repulsion)
    }
    file.real()?; // (by how much charges are scaled at 1–4)
    for said in kinds {
        let unknown = || format!("an interaction is of kind {said}, of which no file's are");
        let kind = usize::try_from(said).map_err(|_| unknown())?;
        let (ints, reals) = parameters(numbered(kind, version), version).ok_or_else(unknown)?;
        file.skip(ints, reals)?;
    }
    Ok(())
}

/// The number GROMACS gives today to the kind of interaction a file of `version` numbers `kind`:
/// one more for each kind added since that is numbered before it.
fn numbered(kind: usize, version: i32) -> usize {
    let mut kind = kind;
    for (added, since) in ADDED {
        if version < since && kind >= added {
            kind += 1;
        }
    }
    kind
}

/// Reads a type of molecule.
fn molecule(
    file: &mut Reader,
    version: i32,
    string: &impl Fn(&mut Reader) -> Result<usize, String>,
) -> Result<Molecule, String> {
    let name = string(file)?;
    let count = file.count("atoms in a type of molecule", 4)?;
    let residues = file.count("residues in a type of molecule", 4)?;
    let mut atoms = Vec::new();
    for _ in 0..count {
        let mass = file.real()?;
        let charge = file.real()?;
        file.skip(0, 2)?; // (in a free-energy run's other state)
        file.small(2)?; // (its type, in the two states)
        file.small(2)?;
        file.int()?; // (whether it is an atom, a shell or a virtual site)
        let residue = file.int()?;
        let residue = usize::try_from(residue)
            .ok()
            .filter(|&r| r < residues)
            .ok_or_else(|| {
                format!("an atom is of residue {residue}, and its molecule has {residues}")
            })?;
        let number = file.int()?;
        atoms.push(Atom {
            name: 0,
            kind: 0,
            mass,
            charge,
            number,
            residue,
        });
    }
    for atom in &mut atoms {
        atom.name = string(file)?;
    }
    for atom in &mut atoms {
        atom.kind = string(file)?;
    }
    file.skip(count, 0)?; // (its type's name in a free-energy run's other state)
    let mut listed = Vec::with_capacity(residues);
    for r in 0..residues {
        let name = string(file)?;
        let (number, insertion) = match version >= 63 {
            true => (file.int()?, file.small(1)? as u8),
            false => (r as i32 + 1, b' '),
        };
        listed.push(Residue {
            name,
            number,
            insertion,
        });
    }
    let bonds = interactions(file, version, count)?;
    // (its charge groups, no longer used, and the atoms each one's non-bonded interactions leave out)
    let groups = file.count("charge groups", 4)?;
    file.skip(groups + 1, 0)?;
    let lists = file.count("lists of excluded atoms", 4)?;
    let excluded = file.count("excluded atoms", 4)?;
    file.skip(lists + 1 + excluded, 0)?;
    Ok(Molecule {
        name,
        atoms,
        residues: listed,
        bonds,
    })
}

/// Reads the lists of interactions, one for each kind the file's version has: the bonds of them
/// between `atoms`, each `(i, j)` with `i < j`.
fn interactions(file: &mut Reader, version: i32, atoms: usize) -> Result<Vec<(u32, u32)>, String> {
    let mut bonds = Vec::new();
    for kind in 0..KINDS {
        if ADDED
            .iter()
            .any(|&(added, since)| added == kind && version < since)
        {
            continue;
        }
        let n = file.count("numbers in a list of interactions", 4)?;
        let Some(&(_, of)) = BONDS.iter().find(|&&(bond, _)| bond == kind) else {
            file.skip(n, 0)?;
            continue;
        };
        let listed = if kind == SETTLE && version < 78 {
            1
        } else {
            of
        };
        if n % (listed + 1) != 0 {
            return Err(format!(
                "a list of interactions of {listed} atoms each has {n} numbers"
            ));
        }
        let mut ids = Vec::with_capacity(of);
        for _ in 0..n / (listed + 1) {
            file.int()?; // (its parameters)
            ids.clear();
            for _ in 0..listed {
                ids.push(file.int()?);
            }
            if listed < of {
                let first = ids[0];
                ids.extend([first.saturating_add(1), first.saturating_add(2)]);
            }
            let mut atom = ids.iter().map(|&i| {
                u32::try_from(i)
                    .ok()
                    .filter(|&i| (i as usize) < atoms)
                    .ok_or_else(|| format!("a bond is of atom {i}, of {atoms}"))
            });
            let first = atom.next().expect("one atom at least")?;
            for other in atom {
                let other = other?;
                if other != first {
                    bonds.push((first.min(other), first.max(other)));
                }
            }
        }
    }
    Ok(bonds)
}

/// Goes past the groups of atoms the run's settings are of.
fn groups(file: &mut Reader) -> Result<(), String> {
    for _ in 0..GROUPS {
        let atoms = file.count("atoms in a group", 4)?;
        file.skip(atoms, 0)?;
    }
    let names = file.count("names of groups", 4)?;
    file.skip(names, 0)?;
    for _ in 0..GROUPS {
        let atoms = file.count("atoms of groups", 1)?;
        file.numbers.take(atoms * if file.xdr { 4 } else { 1 })?;
    }
    Ok(())
}

/// The system the blocks of molecules make, numbered as GROMACS numbers them: a molecule of one
/// residue has its residue numbered on from those of the molecules of more, and these keep theirs,
/// unless the system is a single molecule.
fn system(
    strings: &[String],
    molecules: &[Molecule],
    blocks: &[Block],
    between: Vec<(u32, u32)>,
    frame: Frame,
) -> Trajectory {
    let atoms = frame.positions.len();
    let renumbered = !matches!(blocks, [Block { count: 1, .. }]);
    let kept = molecules.iter().filter(|m| m.residues.len() > 1);
    let mut next = kept
        .flat_map(|m| &m.residues)
        .map(|r| r.number)
        .fold(0, i32::max);
    let mut elements = Vec::with_capacity(atoms);
    let mut labels = Vec::with_capacity(atoms);
    let mut charges = Vec::with_capacity(atoms);
    let mut beads = Vec::with_capacity(atoms);
    let mut bonds = between;
    for block in blocks {
        let molecule = &molecules[block.molecule];
        let name = &strings[molecule.name];
        let chain = name.split_once("_chain_").map_or("", |(_, chain)| chain);
        // (an atom of no element is a bead, or a site of none)
        let kinds: Vec<(Element, Option<Bead>)> = molecule
            .atoms
            .iter()
            .map(|atom| {
                let z = u32::try_from(atom.number).ok().filter(|&z| z > 0);
                match z.and_then(Element::from_number) {
                    Some(element) => (element, None),
                    None => {
                        let kind = &strings[atom.kind];
                        let is_bead = bead::is_bead(kind, atom.mass);
                        let bead = is_bead.then(|| Bead::of_type(kind, atom.mass, atom.charge));
                        (Element::UNKNOWN, bead)
                    }
                }
            })
            .collect();
        // An elastic network, which martinize2 writes as bonds, holds the backbone's beads of
        // residues apart in the sequence where they are: it is no bond, and is not drawn.
        let is_elastic = |(i, j): (u32, u32)| {
            let (a, b) = (&molecule.atoms[i as usize], &molecule.atoms[j as usize]);
            let is_backbone =
                |k: u32, atom: &Atom| kinds[k as usize].1.is_some() && strings[atom.name] == "BB";
            is_backbone(i, a) && is_backbone(j, b) && a.residue.abs_diff(b.residue) > 1
        };
        for _ in 0..block.count {
            let numbers: Vec<String> = molecule
                .residues
                .iter()
                .map(|residue| {
                    let number = match renumbered && molecule.residues.len() <= 1 {
                        true => {
                            next = next.saturating_add(1);
                            next
                        }
                        false => residue.number,
                    };
                    match residue.insertion {
                        b' ' | 0 => number.to_string(),
                        letter => format!("{number}{}", letter as char),
                    }
                })
                .collect();
            let first = labels.len() as u32;
            for (atom, &(element, bead)) in molecule.atoms.iter().zip(&kinds) {
                let residue = &molecule.residues[atom.residue];
                elements.push(element);
                beads.push(bead);
                charges.push(atom.charge as f32);
                labels.push(AtomLabel {
                    name: strings[atom.name].as_str().into(),
                    residue: strings[residue.name].as_str().into(),
                    number: numbers[atom.residue].as_str().into(),
                    chain: chain.into(),
                    ..AtomLabel::default()
                });
            }
            let drawn = molecule.bonds.iter().filter(|&&bond| !is_elastic(bond));
            bonds.extend(drawn.map(|&(i, j)| (first + i, first + j)));
        }
    }
    bonds.sort_unstable();
    bonds.dedup();
    Trajectory {
        orders: dictionary::orders(&labels),
        labels,
        charges: if charges.iter().all(|&q| q == 0.0) {
            Vec::new()
        } else {
            charges
        },
        beads: match beads.iter().any(Option::is_some) {
            true => beads,
            false => Vec::new(),
        },
        bonds,
        states_bonds: true,
        frames: Frames::held(vec![frame]),
        ..Trajectory::single("", elements, Vec::new())
    }
}

#[cfg(test)]
mod tests {
    use std::io::Read;

    use super::*;

    /// A run input of the tests', as GROMACS wrote it.
    fn written(name: &str) -> Vec<u8> {
        let path = format!("{}/tests/data/gromacs/{name}", env!("CARGO_MANIFEST_DIR"));
        let zipped = std::fs::read(path).expect("a file of the tests");
        let mut bytes = Vec::new();
        let mut unzipped = flate2::read::GzDecoder::new(&zipped[..]);
        unzipped.read_to_end(&mut bytes).expect("gzipped");
        bytes
    }

    fn refused(bytes: &[u8]) -> String {
        match parse(bytes) {
            Ok(_) => panic!("read"),
            Err(e) => e.message,
        }
    }

    #[test]
    fn kinds_are_numbered_as_gromacs_numbers_them_today() {
        // GROMACS 4.6 had no restricted bending, restricted torsions, combined bending and torsion,
        // Lennard-Jones in reciprocal space nor flat-bottomed restraints: its SETTLE was 59.
        assert_eq!(numbered(59, 83), SETTLE);
        assert_eq!(numbered(SETTLE, 138), SETTLE);
        // Before restraint bonds, angles followed tabulated bonds.
        assert_eq!(numbered(9, 69), 10);
        assert_eq!(numbered(9, 70), 9);
    }

    #[test]
    fn what_is_no_run_input_or_is_of_a_newer_gromacs_is_said() {
        let not = "it does not begin as a GROMACS run input does";
        assert_eq!(refused(b"not a run input"), not);
        assert_eq!(refused(b""), not);
        let mut bytes = written("2026.3-water.tpr.gz");
        // Its version, then its generation, after its head's string and its precision.
        let said = u32::from_be_bytes(bytes[4..8].try_into().expect("four")) as usize;
        let version = 8 + said.next_multiple_of(4) + 4;
        assert_eq!(bytes[version..version + 4], 138i32.to_be_bytes());
        bytes[version + 4..version + 8].copy_from_slice(&30i32.to_be_bytes());
        let why = refused(&bytes);
        assert!(
            why.contains("generation 30") && why.contains("to generation 29"),
            "{why}"
        );
        bytes[version..version + 4].copy_from_slice(&57i32.to_be_bytes());
        assert!(refused(&bytes).contains("version 57"));
    }

    #[test]
    fn a_file_cut_short_is_refused() {
        // Whatever follows the head is as long as the head says.
        let bytes = written("2026.3-water.tpr.gz");
        for end in (0..bytes.len()).step_by(61) {
            let why = refused(&bytes[..end]);
            assert!(
                why == "it ends early" || why.starts_with("it does not begin"),
                "cut at {end}: {why}"
            );
        }
        // In XDR throughout, the end is that of the positions, before the settings.
        let bytes = written("2019.6-water.tpr.gz");
        for end in (0..bytes.len() / 3).step_by(7) {
            refused(&bytes[..end]);
        }
        assert!(parse(&bytes).is_ok());
    }
}
