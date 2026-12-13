//! Coarse-grained beads: atoms drawn as one, as Martini maps about four heavy atoms and their
//! hydrogens to a bead. A bead has no element. It has a size and a kind, which its force field's
//! type says: Martini 3's `SN4a` is a small bead of intermediate polarity, `TQ5` a tiny charged one,
//! `C1` a regular apolar one; Martini 2's `Qda`, `P4` and `SC1` are read the same way. A bead of a
//! type that is not Martini's is as large as its mass says, and of no kind. A bead read without a
//! type, from a GRO file, is regular, and of the kind its name says as Martini names beads.
//!
//! A bead is drawn as large as half the distance at which two beads of its size are as near as
//! they come: half of Martini 3's σ, 0.47, 0.41 and 0.34 nm.

use crate::model::distance;
use crate::polymer::residues;
use crate::{AtomLabel, Element, Trajectory};

/// What a ball stands for: an atom, of its element, or a bead.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Particle {
    /// An atom; of [`Element::UNKNOWN`] for a site of none, such as a water model's fourth.
    Atom(Element),
    /// A coarse-grained bead.
    Bead(Bead),
}

impl Particle {
    /// How large it is as a ball of space filling, Å: its element's van der Waals radius, or the
    /// bead's own.
    pub fn radius(self) -> f64 {
        match self {
            Particle::Atom(element) => element.vdw_radius(),
            Particle::Bead(bead) => bead.radius(),
        }
    }

    /// Its colour, sRGB 0..1: its element's, or its kind of bead's.
    pub fn color(self) -> [f32; 3] {
        match self {
            Particle::Atom(element) => element.color(),
            Particle::Bead(bead) => bead.color(),
        }
    }

    /// What a key and a description call it: its element's symbol, or its kind of bead.
    pub fn named(self) -> &'static str {
        match self {
            Particle::Atom(element) => element.symbol(),
            Particle::Bead(bead) => bead.named(),
        }
    }

    /// Whether a colouring by chain, by place along a chain or by structure gives it that colour:
    /// a carbon, or a bead. The rest keep their element's, so that oxygens and nitrogens are seen.
    pub fn is_painted(self) -> bool {
        matches!(self, Particle::Atom(Element::C) | Particle::Bead(_))
    }
}

/// How large a bead is: how many heavy atoms it stands for.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Size {
    /// Four, Martini's own: 72 u.
    Regular,
    /// Three, as in rings: 54 u (Martini 2's of rings, 45 u).
    Small,
    /// Two, as in aromatic rings and nucleobases: 36 u.
    Tiny,
}

/// What a bead is like, by its type: how it mixes with water.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Kind {
    /// Of no charge, and like alkanes (Martini's `C`).
    Apolar,
    /// Between apolar and polar (`N`), such as an ester.
    Intermediate,
    /// Polar (`P`), such as an alcohol or an amide.
    Polar,
    /// Charged, and positive: an amine, a choline, a sodium (`Q`, `D`).
    Positive,
    /// Charged, and negative: a phosphate, a carboxylate, a chloride.
    Negative,
    /// Halogenated (Martini 3's `X`).
    Halogen,
    /// Water: four molecules of it (`W`).
    Water,
}

/// A coarse-grained bead.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Bead {
    /// How many atoms it stands for.
    pub size: Size,
    /// What it is like; none for one whose type does not say.
    pub kind: Option<Kind>,
}

impl Bead {
    /// A bead of the force field's type `name` and of `mass`, u, and `charge`, e. Its size is the
    /// one its type says (Martini 3's `S` and `T` before the rest), or its mass does, where its type
    /// is not Martini's; its kind is its type's letter, a charged bead's the sign of its charge.
    pub fn of_type(name: &str, mass: f64, charge: f64) -> Bead {
        let martini = martini(name);
        let size = martini.map_or_else(|| Size::of_mass(mass), |(size, _)| size);
        let kind = martini.map(|(_, letter)| match letter {
            'C' => Kind::Apolar,
            'N' => Kind::Intermediate,
            'P' => Kind::Polar,
            'X' => Kind::Halogen,
            'W' => Kind::Water,
            // Q, and D, Martini 3's divalent ions
            _ if charge > 0.0 => Kind::Positive,
            _ if charge < 0.0 => Kind::Negative,
            _ => Kind::Polar,
        });
        Bead { size, kind }
    }

    /// A bead of no type, as a GRO file has it, of the kind its name says as Martini names beads:
    /// of water, of an ion, of an amino acid or of a lipid; of none for the rest. It is regular.
    pub fn of_name(name: &str, residue: &str) -> Bead {
        Bead {
            size: Size::Regular,
            kind: named(name, residue),
        }
    }

    /// How large it is drawn as a ball of space filling, Å.
    pub fn radius(self) -> f64 {
        match self.size {
            Size::Regular => 2.35,
            Size::Small => 2.05,
            Size::Tiny => 1.70,
        }
    }

    /// Its colour, sRGB 0..1: its kind's. Apolar is grey as carbon is, the charged are blue and red
    /// as a scale of charges has them, water is light blue; each told from the others by every eye
    /// (`sight.rs`).
    pub fn color(self) -> [f32; 3] {
        let rgb: u32 = match self.kind {
            None => 0x5D_40_37,
            Some(Kind::Apolar) => 0xC8_C8_C8,
            Some(Kind::Intermediate) => 0xFF_E0_66,
            Some(Kind::Polar) => 0xF5_9B_42,
            Some(Kind::Positive) => 0x3C_5A_E6,
            Some(Kind::Negative) => 0xE8_45_2C,
            Some(Kind::Halogen) => 0x00_89_7B,
            Some(Kind::Water) => 0x5D_AD_E2,
        };
        [rgb >> 16, rgb >> 8, rgb].map(|c| (c & 0xFF) as f32 / 255.0)
    }

    /// What a key says of beads of its kind.
    pub fn named(self) -> &'static str {
        match self.kind {
            None => "bead",
            Some(Kind::Apolar) => "apolar bead",
            Some(Kind::Intermediate) => "intermediate bead",
            Some(Kind::Polar) => "polar bead",
            Some(Kind::Positive) => "positive bead",
            Some(Kind::Negative) => "negative bead",
            Some(Kind::Halogen) => "halogen bead",
            Some(Kind::Water) => "water bead",
        }
    }
}

impl Size {
    /// The size of a bead of `mass`, u, where its type does not say.
    pub fn of_mass(mass: f64) -> Size {
        match mass {
            m if m >= 63.0 => Size::Regular,
            m if m >= 45.0 => Size::Small,
            _ => Size::Tiny,
        }
    }
}

/// Whether an atom of no element, of the type `name` and of `mass`, u, is a bead: of a type of
/// Martini's, whose virtual sites have no mass and are beads all the same, or of the mass of two
/// heavy atoms or more. The site of a water model has none, and the dummy masses that carry a
/// group's hydrogens, where they are virtual sites, have less.
pub(crate) fn is_bead(name: &str, mass: f64) -> bool {
    is_martini(name) || mass >= 24.0
}

/// Whether `name` is a type of Martini's.
pub(crate) fn is_martini(name: &str) -> bool {
    martini(name).is_some()
}

/// A Martini type's size and the letter of its kind: an `S` or `T` before it, then `Q`, `P`, `N`,
/// `C`, `X`, `D` or `W`, then a level and letters (`SN4a`, `Q5n`, `Qda`, `C1`, `TC5e`). Martini 2's
/// `AC1` of amino acids, and `BP4` of its antifreeze water, are regular. None for a type of none.
fn martini(name: &str) -> Option<(Size, char)> {
    let (size, rest) = match name.as_bytes() {
        [b'S', next, ..] if b"QPNCXDW".contains(next) => (Size::Small, &name[1..]),
        [b'T', next, ..] if b"QPNCXDW".contains(next) => (Size::Tiny, &name[1..]),
        [b'A' | b'B', next, ..] if b"PC".contains(next) => (Size::Regular, &name[1..]),
        _ => (Size::Regular, name),
    };
    let mut chars = rest.chars();
    let letter = chars.next().filter(|c| "QPNCXDW".contains(*c))?;
    let after: String = chars.collect();
    // A level, then letters of its sub-kind: `5`, `4a`, `1dq`; Martini 2's `da`, `0`.
    let level = after.trim_start_matches(|c: char| c.is_ascii_digit());
    let fits = match letter {
        'W' | 'D' => after.is_empty(),
        _ => after.len() > level.len() || matches!(after.as_str(), "da" | "d" | "a"),
    };
    (fits && level.chars().all(|c| c.is_ascii_lowercase())).then_some((size, letter))
}

/// The beads of a system whose file names no types, nor elements that can be trusted (a GRO
/// file, or a PDB file as martinize2 and insane write them): every atom a bead where the system is
/// coarse-grained, which its residues say. Most of those of more than one atom are of beads: each
/// of beads named as Martini names them ([`Bead::of_name`]), or of atoms no two of which are nearer
/// than [`APART`], as two bonded atoms are. Or there are none of those, and every atom is named as
/// Martini names beads, not every one an ion's. Empty for a system of atoms.
pub(crate) fn found(labels: &[AtomLabel], positions: &[[f64; 3]]) -> Vec<Option<Bead>> {
    if labels.len() != positions.len() || labels.is_empty() {
        return Vec::new();
    }
    let (mut apart, mut together) = (0, 0);
    for residue in residues(labels).filter(|r| r.len() > 1) {
        // (the first few say it: of atoms, some are bonded among them)
        let first =
            residue.start as usize..(residue.end as usize).min(residue.start as usize + FIRST);
        // (a system just built, by insane, has some beads near each other)
        if labels[first.clone()]
            .iter()
            .all(|l| named(&l.name, &l.residue).is_some())
        {
            apart += 1;
            continue;
        }
        let atoms = &positions[first];
        let pairs = (0..atoms.len()).flat_map(|i| (0..i).map(move |j| (i, j)));
        let nearest = pairs
            .map(|(i, j)| distance(atoms[i], atoms[j]))
            .fold(f64::INFINITY, f64::min);
        match nearest > APART {
            true => apart += 1,
            false => together += 1,
        }
    }
    // (of atoms alone in their residues, Martini's names say it, unless they are ions)
    let all_named = || {
        let is_named = |l: &AtomLabel| named(&l.name, &l.residue).is_some();
        let is_ion = |l: &AtomLabel| ion(&l.name, &l.residue).is_some();
        labels.iter().all(is_named) && !labels.iter().all(is_ion)
    };
    let is_coarse = match apart + together {
        0 => all_named(),
        _ => apart > together,
    };
    match is_coarse {
        true => labels
            .iter()
            .map(|l| Some(Bead::of_name(&l.name, &l.residue)))
            .collect(),
        false => Vec::new(),
    }
}

/// Makes `trajectory`, read from a file that names no types, of beads if it is coarse-grained
/// ([`found`]): of no elements, which were guessed from names such as `SC1`, and of no orders of
/// bonds.
pub(crate) fn tell(trajectory: &mut Trajectory) {
    let beads = found(&trajectory.labels, &trajectory.frames.at(0).positions);
    if !beads.is_empty() {
        trajectory.elements.fill(Element::UNKNOWN);
        trajectory.beads = beads;
        trajectory.orders.clear();
    }
}

/// Whether a bond of two beads named `names`, of residues `residues` along their molecule, is of an
/// elastic network, which martinize2 writes as bonds: of backbone beads of residues apart in the
/// sequence. It holds a protein's shape, is no bond, and is not drawn.
pub(crate) fn is_elastic(names: [&str; 2], residues: [usize; 2]) -> bool {
    names == ["BB", "BB"] && residues[0].abs_diff(residues[1]) > 1
}

/// How near two atoms of a residue may be, Å, if it is of beads: farther than any two bonded atoms
/// are, nearer than any two bonded beads.
const APART: f64 = 2.2;
/// How many atoms of a residue are looked at, from its first.
const FIRST: usize = 24;

/// The kind of a bead that its name says, in its residue, as Martini 2 and 3 name them: a bead of
/// water, an ion, an amino acid's backbone and side chain, a lipid's head, glycerol and tails, and
/// cholesterol's. The kinds are Martini 3's types' for amino acids, whose names stay the same
/// between Martini 2 and 3 while their types change; those of lipids have changed less.
fn named(name: &str, residue: &str) -> Option<Kind> {
    if matches!(residue, "W" | "WF" | "PW" | "SW" | "TW" | "BW" | "WN") {
        return Some(Kind::Water);
    }
    if let Some(kind) = ion(name, residue).or_else(|| amino_acid(name, residue)) {
        return Some(kind);
    }
    let tail = |s: &str| matches!(s.as_bytes(), [b'C' | b'D', b'1'..=b'6', b'A'..=b'D']);
    match name {
        "NC3" | "NH3" => Some(Kind::Positive),
        "PO4" => Some(Kind::Negative),
        "GL1" | "GL2" | "GL0" => Some(Kind::Intermediate),
        "ROH" => Some(Kind::Polar),
        "R1" | "R2" | "R3" | "R4" | "R5" if residue == "CHOL" => Some(Kind::Apolar),
        "C1" | "C2" if residue == "CHOL" => Some(Kind::Apolar),
        _ if tail(name) => Some(Kind::Apolar),
        _ => None,
    }
}

/// The kind of an ion, alone in a residue of its name or in Martini 2's `ION`: its charge's sign.
fn ion(name: &str, residue: &str) -> Option<Kind> {
    let bare = |s: &str| {
        s.trim_end_matches(['+', '-'])
            .trim_end_matches(|c: char| c.is_ascii_digit())
            .to_string()
    };
    if residue != "ION" && bare(residue) != bare(name) {
        return None;
    }
    let positive = name.ends_with('+')
        || matches!(
            bare(name).as_str(),
            "NA" | "K" | "CA" | "MG" | "ZN" | "LI" | "CS" | "RB"
        );
    let negative =
        name.ends_with('-') || matches!(bare(name).as_str(), "CL" | "BR" | "I" | "IOD" | "F");
    match (positive, negative) {
        (true, false) => Some(Kind::Positive),
        (false, true) => Some(Kind::Negative),
        _ => None,
    }
}

/// The kind of an amino acid's bead: its backbone's and each of its side chain's, as Martini 3's
/// types have them. None for a bead of no amino acid.
fn amino_acid(name: &str, residue: &str) -> Option<Kind> {
    use Kind::{Apolar, Intermediate, Negative, Polar, Positive};
    if name == "BB" {
        return Some(Polar);
    }
    let k: usize = name.strip_prefix("SC")?.parse().ok()?;
    let side: &[Kind] = match residue {
        "ALA" | "CYS" | "MET" | "VAL" | "LEU" | "ILE" | "PRO" | "PHE" => &[Apolar, Apolar, Apolar],
        "SER" | "THR" | "ASN" | "GLN" => &[Polar],
        "ASP" | "GLU" => &[Negative],
        "LYS" | "ARG" => &[Apolar, Positive],
        "HIS" | "HSD" | "HSE" | "HSP" | "HID" | "HIE" | "HIP" => {
            &[Apolar, Intermediate, Intermediate]
        }
        "TRP" => &[Apolar, Intermediate, Apolar, Apolar, Apolar],
        "TYR" => &[Apolar, Apolar, Apolar, Intermediate],
        _ => &[],
    };
    side.get(k.checked_sub(1)?).copied()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_martini_type_says_a_bead_s_size_and_kind() {
        let of = |name: &str, charge: f64| {
            let bead = Bead::of_type(name, 72.0, charge);
            (bead.size, bead.kind)
        };
        // Martini 3: POPC's choline, phosphate, glycerols and a tail; water, sodium, an aromatic's.
        assert_eq!(of("Q1", 1.0), (Size::Regular, Some(Kind::Positive)));
        assert_eq!(of("Q5", -1.0), (Size::Regular, Some(Kind::Negative)));
        assert_eq!(of("SN4a", 0.0), (Size::Small, Some(Kind::Intermediate)));
        assert_eq!(of("N4a", 0.0), (Size::Regular, Some(Kind::Intermediate)));
        assert_eq!(of("C4h", 0.0), (Size::Regular, Some(Kind::Apolar)));
        assert_eq!(of("W", 0.0), (Size::Regular, Some(Kind::Water)));
        assert_eq!(of("TQ5", 1.0), (Size::Tiny, Some(Kind::Positive)));
        assert_eq!(of("TC5", 0.0), (Size::Tiny, Some(Kind::Apolar)));
        assert_eq!(of("SX2", 0.0), (Size::Small, Some(Kind::Halogen)));
        assert_eq!(of("P2", 0.0), (Size::Regular, Some(Kind::Polar)));
        // Martini 2.
        assert_eq!(of("Qda", 1.0), (Size::Regular, Some(Kind::Positive)));
        assert_eq!(of("Q0", 1.0), (Size::Regular, Some(Kind::Positive)));
        assert_eq!(of("Na", 0.0), (Size::Regular, Some(Kind::Intermediate)));
        assert_eq!(of("SC1", 0.0), (Size::Small, Some(Kind::Apolar)));
        assert_eq!(of("AC2", 0.0), (Size::Regular, Some(Kind::Apolar)));
        assert_eq!(of("BP4", 0.0), (Size::Regular, Some(Kind::Polar)));
        // Not Martini's: its size by its mass.
        assert_eq!(
            Bead::of_type("CT", 36.0, 0.0),
            Bead {
                size: Size::Tiny,
                kind: None
            }
        );
        assert_eq!(Bead::of_type("Sod", 72.0, 1.0).kind, None);
        assert_eq!(Bead::of_type("Q", 72.0, 1.0).kind, None);
    }

    #[test]
    fn a_bead_of_no_type_is_of_the_kind_its_name_says() {
        let kind = |name: &str, residue: &str| Bead::of_name(name, residue).kind;
        // Water and ions, as Martini 3 and 2 name them.
        assert_eq!(kind("W", "W"), Some(Kind::Water));
        assert_eq!(kind("WP", "PW"), Some(Kind::Water));
        assert_eq!(kind("NA", "NA"), Some(Kind::Positive));
        assert_eq!(kind("NA+", "ION"), Some(Kind::Positive));
        assert_eq!(kind("CA2+", "CA2+"), Some(Kind::Positive));
        assert_eq!(kind("CL-", "ION"), Some(Kind::Negative));
        // Amino acids: the backbone, and side chains charged, polar and not.
        assert_eq!(kind("BB", "GLY"), Some(Kind::Polar));
        assert_eq!(kind("SC2", "LYS"), Some(Kind::Positive));
        assert_eq!(kind("SC1", "ASP"), Some(Kind::Negative));
        assert_eq!(kind("SC1", "SER"), Some(Kind::Polar));
        assert_eq!(kind("SC3", "PHE"), Some(Kind::Apolar));
        assert_eq!(kind("SC4", "TYR"), Some(Kind::Intermediate));
        assert_eq!(kind("SC2", "SER"), None);
        // Lipids and cholesterol.
        assert_eq!(kind("NC3", "POPC"), Some(Kind::Positive));
        assert_eq!(kind("PO4", "POPE"), Some(Kind::Negative));
        assert_eq!(kind("GL2", "DPPC"), Some(Kind::Intermediate));
        assert_eq!(kind("D2A", "POPC"), Some(Kind::Apolar));
        assert_eq!(kind("ROH", "CHOL"), Some(Kind::Polar));
        assert_eq!(kind("R3", "CHOL"), Some(Kind::Apolar));
        // Not water in an amino acid, nor anything else not named so.
        assert_eq!(kind("W", "TRP"), None);
        assert_eq!(kind("X1", "LIG"), None);
    }

    /// Atoms named `names` in residues of one atom or more (`residues`, in order), `apart` Å apart
    /// along a line.
    fn system(residues: &[(&str, &[&str])], apart: f64) -> (Vec<AtomLabel>, Vec<[f64; 3]>) {
        let mut labels = Vec::new();
        for (number, (residue, names)) in residues.iter().enumerate() {
            for name in *names {
                labels.push(AtomLabel {
                    name: (*name).into(),
                    residue: (*residue).into(),
                    number: (number + 1).to_string().as_str().into(),
                    ..AtomLabel::default()
                });
            }
        }
        let positions = (0..labels.len())
            .map(|k| [k as f64 * apart, 0.0, 0.0])
            .collect();
        (labels, positions)
    }

    #[test]
    fn a_system_is_of_beads_where_its_residues_atoms_are_far_apart_or_named_as_martini_names_them()
    {
        let is_coarse = |(labels, positions): (Vec<AtomLabel>, Vec<[f64; 3]>)| {
            !found(&labels, &positions).is_empty()
        };
        // Of no name of Martini's, beads are far apart, and atoms are near.
        let ligand: &[(&str, &[&str])] =
            &[("LIG", &["A1", "A2", "A3"]), ("LIG", &["A1", "A2", "A3"])];
        assert!(is_coarse(system(ligand, 4.7)));
        assert!(!is_coarse(system(ligand, 1.5)));
        // Named as Martini names them, beads may be near, as insane builds lipids.
        let lipid: &[(&str, &[&str])] = &[("POPC", &["NC3", "PO4", "GL1", "GL2", "C1A", "C1B"])];
        assert!(is_coarse(system(lipid, 1.6)));
        // Of one atom each: Martini's water, its ions, a trace of backbone beads; not atoms.
        let water: &[(&str, &[&str])] = &[
            ("W", &["W"]),
            ("W", &["W"]),
            ("NA", &["NA"]),
            ("CL", &["CL"]),
        ];
        assert!(is_coarse(system(water, 4.7)));
        let trace: &[(&str, &[&str])] = &[("GLY", &["BB"]), ("ALA", &["BB"])];
        assert!(is_coarse(system(trace, 3.8)));
        let ions: &[(&str, &[&str])] = &[("NA", &["NA"]), ("CL", &["CL"])];
        assert!(!is_coarse(system(ions, 2.8)));
        let alphas: &[(&str, &[&str])] = &[("GLY", &["CA"]), ("ALA", &["CA"])];
        assert!(!is_coarse(system(alphas, 3.8)));
        // A protein's atoms are atoms.
        let crambin =
            crate::formats::pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("crambin");
        assert!(crambin.beads.is_empty());
    }

    #[test]
    fn beads_are_as_large_as_martini_3_has_them() {
        let radius = |size| Bead { size, kind: None }.radius();
        assert_eq!(
            [Size::Regular, Size::Small, Size::Tiny].map(radius),
            [2.35, 2.05, 1.70]
        );
        assert_eq!(Size::of_mass(72.0), Size::Regular);
        assert_eq!(Size::of_mass(54.0), Size::Small);
        assert_eq!(Size::of_mass(45.0), Size::Small);
        assert_eq!(Size::of_mass(36.0), Size::Tiny);
    }
}
