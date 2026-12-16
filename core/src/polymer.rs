//! Proteins as chains of amino acids, and DNA and RNA as chains of nucleotides: which atoms make
//! each one's backbone, and where a chain runs unbroken — what a cartoon is drawn along.
//!
//! A residue is the atoms, one after another in the file, that share a chain, a residue number
//! and a residue name ([`AtomLabel`]). It is an amino acid when it has a backbone nitrogen, alpha
//! carbon and carbonyl carbon (`N`, `CA`, `C`), whatever its name: a selenomethionine (`MSE`,
//! written as `HETATM`) is one too, and a calcium ion named `CA` is not. Consecutive amino acids of
//! a chain are one backbone while the peptide bond between them is there; a stretch the crystal
//! did not resolve breaks it.
//!
//! Of a coarse-grained protein, an amino acid is a residue with a backbone bead (`BB`, as Martini
//! names it), which stands for its nitrogen, alpha carbon and carbonyl carbon at once; consecutive
//! ones are one backbone while their beads are as near as bonded beads are.
//!
//! A residue is a nucleotide when it has a sugar — `C1'` and `C4'`, or `C1*` and `C4*` as older
//! files name them — and a phosphate or the 3′ oxygen that links to the next one's; a modified
//! one counts too. Consecutive nucleotides of a chain are one backbone while the phosphodiester
//! link between them is there.

use std::ops::Range;

use crate::dictionary::is_standard;
use crate::model::distance;
use crate::sugars::{self, Sugar};
use crate::{AtomLabel, Element, Trajectory};

/// The longest a peptide bond, carbonyl carbon to the next nitrogen, is taken to be, Å: 1.33 in a
/// structure, with room for a strained or poorly resolved one.
pub(crate) const PEPTIDE_BOND: f64 = 2.0;

/// The longest a phosphodiester link, a nucleotide's O3′ to the next one's phosphorus, is taken
/// to be, Å: 1.6 in a structure.
const PHOSPHODIESTER: f64 = 2.0;

/// The furthest apart two bonded backbone beads are taken to be, Å: 3.5 in Martini, with room for
/// one stretched.
const BACKBONE_BEADS: f64 = 5.0;

/// The furthest apart two linked nucleotides' C4′ are taken to be, where a file leaves out the
/// O3′ or the phosphorus between them, Å: 5.5–7 along a chain.
const LINKED_SUGARS: f64 = 8.0;

/// An amino acid, by its atoms' indices.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Residue {
    /// All its atoms, side chain and hydrogens too.
    pub atoms: Range<u32>,
    /// The backbone nitrogen.
    pub n: u32,
    /// The alpha carbon: where the cartoon passes.
    pub ca: u32,
    /// The carbonyl carbon.
    pub c: u32,
    /// The carbonyl oxygen, which turns a cartoon's ribbon; a file may leave it out, and a
    /// coarse-grained protein has none.
    pub o: Option<u32>,
    /// Whether it is a proline, whose nitrogen has no hydrogen for a hydrogen bond.
    pub proline: bool,
}

impl Residue {
    /// Whether it is a coarse-grained amino acid, of a backbone bead.
    pub fn is_bead(&self) -> bool {
        self.n == self.ca
    }
}

/// Amino acids joined by peptide bonds, in order: an unbroken stretch of a protein chain.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Backbone {
    /// At least two.
    pub residues: Vec<Residue>,
}

/// Which nucleic acid a nucleotide is of, by its sugar.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum NucleicAcid {
    /// Deoxyribose: no 2′ oxygen.
    Dna,
    /// Ribose: a 2′ oxygen.
    Rna,
}

/// A nucleotide of DNA or RNA, by its atoms' indices.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Nucleotide {
    /// All its atoms, base and hydrogens too.
    pub atoms: Range<u32>,
    /// The sugar's C4′: where the cartoon passes.
    pub c4: u32,
    /// The phosphorus, which a chain's first nucleotide often lacks.
    pub p: Option<u32>,
    /// The sugar's O3′, linked to the next nucleotide's phosphorus.
    pub o3: Option<u32>,
    /// The base's atom where it pairs with another, furthest from the backbone: a purine's N1, a
    /// pyrimidine's N3. None for a nucleotide without a base, or with one of neither kind.
    pub base: Option<u32>,
    /// DNA or RNA.
    pub acid: NucleicAcid,
}

/// Nucleotides joined by phosphodiester links, in order: an unbroken stretch of a DNA or RNA
/// chain.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NucleicBackbone {
    /// At least two.
    pub nucleotides: Vec<Nucleotide>,
}

/// A system's proteins, DNA and RNA.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Polymer {
    /// Each unbroken stretch of two amino acids or more, in file order.
    pub backbones: Vec<Backbone>,
    /// Each unbroken stretch of two nucleotides or more, in file order.
    pub nucleic: Vec<NucleicBackbone>,
    /// Whether each atom belongs to an amino acid or nucleotide of one of the backbones.
    pub members: Vec<bool>,
    /// The sugars that have a symbol ([`crate::sugars`]), in file order: alone, in a chain or a tree of their
    /// own, or on a protein.
    pub sugars: Vec<Sugar>,
}

impl Polymer {
    /// The proteins, DNA and RNA in `trajectory`, found from its atoms' labels and, for the
    /// breaks, frame 0. None for a file that labels no atoms.
    pub fn of(trajectory: &Trajectory) -> Polymer {
        let mut polymer = Polymer {
            members: vec![false; trajectory.elements.len()],
            ..Polymer::default()
        };
        if trajectory.labels.len() != trajectory.elements.len() {
            return polymer;
        }
        let now = trajectory.frames.at(0);
        let positions = &now.positions;
        let apart = |a: u32, b: u32| distance(positions[a as usize], positions[b as usize]);
        let chain_of = |atom: u32| trajectory.chain_of(atom as usize);
        let mut protein: Vec<Residue> = Vec::new();
        let mut nucleic: Vec<Nucleotide> = Vec::new();
        let sites = trajectory.sites();
        polymer.sugars = sugars::of(trajectory, &sites);
        for atoms in sites {
            if let Some(residue) = amino_acid(trajectory, atoms.clone()) {
                let bond = match residue.is_bead() {
                    true => BACKBONE_BEADS,
                    false => PEPTIDE_BOND,
                };
                let joined = protein.last().is_some_and(|last| {
                    chain_of(last.ca) == chain_of(residue.ca) && apart(last.c, residue.n) <= bond
                });
                if !joined && protein.len() >= 2 {
                    let residues = std::mem::take(&mut protein);
                    polymer.backbones.push(Backbone { residues });
                } else if !joined {
                    protein.clear();
                }
                protein.push(residue);
            } else if let Some(nucleotide) = nucleotide(trajectory, atoms) {
                let joined = nucleic.last().is_some_and(|last| {
                    chain_of(last.c4) == chain_of(nucleotide.c4)
                        && match (last.o3, nucleotide.p) {
                            (Some(o3), Some(p)) => apart(o3, p) <= PHOSPHODIESTER,
                            _ => apart(last.c4, nucleotide.c4) <= LINKED_SUGARS,
                        }
                });
                if !joined && nucleic.len() >= 2 {
                    let nucleotides = std::mem::take(&mut nucleic);
                    polymer.nucleic.push(NucleicBackbone { nucleotides });
                } else if !joined {
                    nucleic.clear();
                }
                nucleic.push(nucleotide);
            }
        }
        if protein.len() >= 2 {
            polymer.backbones.push(Backbone { residues: protein });
        }
        if nucleic.len() >= 2 {
            polymer.nucleic.push(NucleicBackbone {
                nucleotides: nucleic,
            });
        }
        let joined: Vec<Range<u32>> = polymer.monomers().map(|(atoms, _)| atoms).collect();
        for atom in joined.into_iter().flatten() {
            polymer.members[atom as usize] = true;
        }
        // Their hydrogens, where the file has those after everything else.
        let residues: Vec<Range<u32>> = trajectory.residues().collect();
        for (k, owner) in trajectory
            .residues_owning(&residues)
            .into_iter()
            .enumerate()
        {
            if owner != k && polymer.members[residues[owner].start as usize] {
                let (from, to) = (residues[k].start as usize, residues[k].end as usize);
                polymer.members[from..to].fill(true);
            }
            let is_owner = |s: &&mut Sugar| s.atoms.contains(&residues[owner].start);
            if owner != k && !polymer.sugars.is_empty() {
                let sugar = polymer.sugars.iter_mut().find(is_owner);
                let hydrogens = residues[k].clone();
                if let Some(sugar) = sugar.filter(|s| !s.atoms.contains(&hydrogens.start)) {
                    sugar.under.extend(hydrogens);
                }
            }
        }
        polymer
    }

    /// Whether it has no backbones of either kind.
    pub fn is_empty(&self) -> bool {
        self.backbones.is_empty() && self.nucleic.is_empty()
    }

    /// How many amino acids its backbones hold.
    pub fn residue_count(&self) -> usize {
        self.backbones.iter().map(|b| b.residues.len()).sum()
    }

    /// How many nucleotides its backbones hold.
    pub fn nucleotide_count(&self) -> usize {
        self.nucleic.iter().map(|b| b.nucleotides.len()).sum()
    }

    /// How many amino acids' ribbon a cartoon of it is as many triangles as: a nucleotide is two, its stretch
    /// of tube, and its rung, which is at most as many again.
    pub fn ribbon_size(&self) -> usize {
        self.residue_count() + 2 * self.nucleotide_count()
    }

    /// Every amino acid, then every nucleotide, backbone after backbone — the order a cartoon
    /// numbers them ([`crate::cartoon::ribbons`]): each one's atoms, and the atom the
    /// cartoon passes through (an alpha carbon, a C4′).
    pub fn monomers(&self) -> impl Iterator<Item = (Range<u32>, u32)> + '_ {
        let amino = self.backbones.iter().flat_map(|b| &b.residues);
        let nucleic = self.nucleic.iter().flat_map(|b| &b.nucleotides);
        amino
            .map(|r| (r.atoms.clone(), r.ca))
            .chain(nucleic.map(|n| (n.atoms.clone(), n.c4)))
    }
}

/// The residues in one structure's `labels`: runs of atoms sharing a chain, a number and a residue
/// name. An atom its file names nothing of is one of its own.
pub(crate) fn residues(labels: &[AtomLabel]) -> impl Iterator<Item = Range<u32>> + '_ {
    let same = |a: &AtomLabel, b: &AtomLabel| {
        a.chain == b.chain && a.number == b.number && a.residue == b.residue && !a.is_blank()
    };
    let mut start = 0;
    std::iter::from_fn(move || {
        if start >= labels.len() {
            return None;
        }
        let first = &labels[start];
        let end = (start + 1..labels.len())
            .find(|&i| !same(first, &labels[i]))
            .unwrap_or(labels.len());
        let run = start as u32..end as u32;
        start = end;
        Some(run)
    })
}

/// Whether the residue `atoms` is of a protein, of DNA or of RNA: by its backbone, or by its name
/// where a model has too few atoms to have one.
pub(crate) fn is_monomer(trajectory: &Trajectory, atoms: &Range<u32>) -> bool {
    let name = &trajectory.labels[atoms.start as usize].residue;
    let has_backbone = || {
        amino_acid(trajectory, atoms.clone()).is_some()
            || nucleotide(trajectory, atoms.clone()).is_some()
    };
    !is_water(name) && (is_standard(name) || has_backbone())
}

/// Those of a residue's `atoms` that are of its first conformation, or in all of them.
fn of_the_first(
    trajectory: &Trajectory,
    atoms: Range<u32>,
) -> impl Iterator<Item = u32> + Clone + '_ {
    let letter = |i: u32| trajectory.labels[i as usize].alternate;
    let first = atoms.clone().find_map(letter);
    atoms.filter(move |&i| letter(i).is_none() || letter(i) == first)
}

/// The residue `atoms` as an amino acid, if it has the backbone of one: of one in several
/// conformations, the first.
fn amino_acid(trajectory: &Trajectory, atoms: Range<u32>) -> Option<Residue> {
    let of_one = of_the_first(trajectory, atoms.clone());
    let is_backbone = |&i: &u32| {
        trajectory.bead(i as usize).is_some() && trajectory.labels[i as usize].name == "BB"
    };
    if let Some(bead) = of_one.clone().find(is_backbone) {
        return Some(Residue {
            n: bead,
            ca: bead,
            c: bead,
            o: None,
            proline: trajectory.labels[atoms.start as usize].residue == "PRO",
            atoms,
        });
    }
    let find = |names: &[&str], element: Element| {
        of_one.clone().find(|&i| {
            trajectory.elements[i as usize] == element
                && names.contains(&trajectory.labels[i as usize].name.as_str())
        })
    };
    Some(Residue {
        n: find(&["N"], Element::N)?,
        ca: find(&["CA"], Element::C)?,
        c: find(&["C"], Element::C)?,
        // A chain's last carbonyl is named apart by some programs (CHARMM's OT1, GROMACS' OC1).
        o: find(&["O"], Element::O).or_else(|| find(&["OT1", "OC1", "O1"], Element::O)),
        proline: trajectory.labels[atoms.start as usize].residue == "PRO",
        atoms,
    })
}

/// The residue `atoms` as a nucleotide, if it has the sugar of one and a link to the next: of one in
/// several conformations, the first.
fn nucleotide(trajectory: &Trajectory, atoms: Range<u32>) -> Option<Nucleotide> {
    let of_one = of_the_first(trajectory, atoms.clone());
    let find = |name: &str, element: Element| {
        // C4' as files name it today, C4* as they did before 2007.
        let old = name.replace('\'', "*");
        of_one.clone().find(|&i| {
            let label = &trajectory.labels[i as usize].name;
            trajectory.elements[i as usize] == element && (*label == name || *label == *old)
        })
    };
    find("C1'", Element::C)?;
    let (p, o3) = (find("P", Element::P), find("O3'", Element::O));
    if p.is_none() && o3.is_none() {
        return None;
    }
    // A purine (adenine, guanine) is joined to its sugar at N9 and pairs at N1; a pyrimidine
    // (cytosine, thymine, uracil) at N1, and pairs at N3.
    let base = match find("N9", Element::N) {
        Some(_) => find("N1", Element::N),
        None => find("N1", Element::N).and(find("N3", Element::N)),
    };
    Some(Nucleotide {
        c4: find("C4'", Element::C)?,
        p,
        o3,
        base,
        acid: if find("O2'", Element::O).is_some() {
            NucleicAcid::Rna
        } else {
            NucleicAcid::Dna
        },
        atoms,
    })
}

/// Whether a residue name is water's, as structure files and simulation programs write it.
pub fn is_water(residue: &str) -> bool {
    matches!(
        residue,
        "HOH"
            | "WAT"
            | "H2O"
            | "DOD"
            | "D2O"
            | "SOL"
            | "TIP"
            | "TIP3"
            | "TIP4"
            | "TIP5"
            | "T3P"
            | "T4P"
            | "SPC"
            | "TP3"
            | "TP4"
            | "TIP3P"
            | "TIP4P"
            | "TIP5P"
            | "OPC"
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats::pdb;

    fn crambin() -> Trajectory {
        pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("crambin reads")
    }

    #[test]
    fn crambin_is_one_backbone_of_46_amino_acids() {
        let t = crambin();
        let polymer = Polymer::of(&t);
        assert_eq!(polymer.backbones.len(), 1);
        assert_eq!(polymer.residue_count(), 46);
        assert!(
            polymer.members.iter().all(|&m| m),
            "every atom is the protein's"
        );
        let first = &polymer.backbones[0].residues[0];
        let name = |i: u32| t.labels[i as usize].name.as_str();
        assert_eq!(
            (
                name(first.n),
                name(first.ca),
                name(first.c),
                first.o.map(name)
            ),
            ("N", "CA", "C", Some("O"))
        );
        assert_eq!(t.labels[first.ca as usize].to_string(), "CA THR 1 A");
        let prolines = polymer.backbones[0]
            .residues
            .iter()
            .filter(|r| r.proline)
            .count();
        assert_eq!(prolines, 5);
    }

    #[test]
    fn a_gap_breaks_the_chain_and_a_lone_amino_acid_is_none() {
        let mut t = crambin();
        let polymer = Polymer::of(&t);
        // Residues 20 to 46 moved 20 Å away: the peptide bond from 19 to 20 is broken.
        let from = polymer.backbones[0].residues[19].atoms.start as usize;
        for p in &mut t.frames.edit(0).positions[from..] {
            p[0] += 20.0;
        }
        let broken = Polymer::of(&t);
        let lengths: Vec<usize> = broken.backbones.iter().map(|b| b.residues.len()).collect();
        assert_eq!(lengths, [19, 27]);
        // The last residue put in a chain of its own: one amino acid is no backbone, and its atoms
        // are not the protein's.
        let last = polymer.backbones[0].residues[45].atoms.clone();
        for i in last.clone() {
            t.labels[i as usize].chain = "B".into();
        }
        let alone = Polymer::of(&t);
        assert_eq!(alone.residue_count(), 45);
        assert!(last.clone().all(|i| !alone.members[i as usize]));
    }

    #[test]
    fn a_calcium_named_ca_is_no_alpha_carbon() {
        let label = |name: &str| AtomLabel {
            name: name.into(),
            residue: "CA".into(),
            number: "1".into(),
            chain: "A".into(),
            alternate: None,
        };
        let mut t = Trajectory::single(
            "",
            vec![
                Element::N,
                Element::parse("Ca").expect("calcium"),
                Element::C,
            ],
            vec![[0.0; 3], [1.5, 0.0, 0.0], [2.0, 1.0, 0.0]],
        );
        t.labels = vec![label("N"), label("CA"), label("C")];
        assert_eq!(Polymer::of(&t).residue_count(), 0);
        // And a file without labels has no proteins.
        assert_eq!(
            Polymer::of(&crate::samples::benzene()),
            Polymer {
                members: vec![false; 12],
                ..Polymer::default()
            }
        );
    }

    #[test]
    fn the_drew_dickerson_dodecamer_is_two_strands_of_twelve() {
        let t = pdb::parse(include_str!("../tests/data/1bna.pdb")).expect("1BNA reads");
        let polymer = Polymer::of(&t);
        assert!(polymer.backbones.is_empty());
        let lengths: Vec<usize> = polymer
            .nucleic
            .iter()
            .map(|b| b.nucleotides.len())
            .collect();
        assert_eq!(lengths, [12, 12]);
        let name = |i: u32| t.labels[i as usize].name.as_str();
        let residue = |i: u32| t.labels[i as usize].residue.as_str();
        // 5'-CGCGAATTCGCG-3': each strand begins without its phosphate.
        let first = &polymer.nucleic[0].nucleotides;
        assert_eq!(
            (name(first[0].c4), first[0].p, first[0].o3.map(name)),
            ("C4'", None, Some("O3'"))
        );
        assert_eq!(first[1].p.map(name), Some("P"));
        // The bases pair where their purines' N1 and pyrimidines' N3 are.
        let bases: Vec<(&str, &str)> = first
            .iter()
            .map(|n| (residue(n.c4), n.base.map_or("-", name)))
            .collect();
        assert_eq!(
            bases[..6],
            [
                ("DC", "N3"),
                ("DG", "N1"),
                ("DC", "N3"),
                ("DG", "N1"),
                ("DA", "N1"),
                ("DA", "N1")
            ]
        );
        assert!(first.iter().all(|n| n.acid == NucleicAcid::Dna));
        // The DNA's atoms are its own, the water's not.
        let dna = (0..t.elements.len())
            .filter(|&i| polymer.members[i])
            .count();
        assert_eq!(dna, 486);
        assert_eq!(polymer.monomers().count(), 24);
    }

    #[test]
    fn rna_by_its_2_oxygen_older_names_and_a_break() {
        let mut t = pdb::parse(include_str!("../tests/data/1bna.pdb")).expect("1BNA reads");
        // Each sugar given a 2′ oxygen, as a ribose has, in place of its O4′; names as before 2007.
        for label in &mut t.labels {
            if label.name == "O4'" {
                label.name = "O2'".into();
            }
            label.name = label.name.replace('\'', "*").into();
        }
        let polymer = Polymer::of(&t);
        assert_eq!(polymer.nucleotide_count(), 24);
        assert!(polymer
            .nucleic
            .iter()
            .flat_map(|b| &b.nucleotides)
            .all(|n| n.acid == NucleicAcid::Rna));
        // The first strand's last six moved away: the link from its 6th to its 7th is broken.
        let from = polymer.nucleic[0].nucleotides[6].atoms.start as usize;
        let to = polymer.nucleic[0].nucleotides[11].atoms.end as usize;
        for p in &mut t.frames.edit(0).positions[from..to] {
            p[2] += 30.0;
        }
        let lengths: Vec<usize> = Polymer::of(&t)
            .nucleic
            .iter()
            .map(|b| b.nucleotides.len())
            .collect();
        assert_eq!(lengths, [6, 6, 12]);
    }

    #[test]
    fn water_is_named_as_programs_name_it() {
        for name in ["HOH", "WAT", "SOL", "TIP3"] {
            assert!(is_water(name), "{name}");
        }
        assert!(!is_water("HEM"));
    }
}
