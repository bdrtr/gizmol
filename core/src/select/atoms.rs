//! Which atoms a selection is of, in a system and a frame: each of its words worked out over the
//! residues, chains and structures there are.

use super::*;
use crate::crystal::Neighbour;

/// What a selection is asked of.
pub(super) struct System<'a> {
    trajectory: &'a Trajectory,
    polymer: &'a Polymer,
    frame: usize,
    /// Whether the file names its residues.
    named: bool,
    residues: Vec<Range<u32>>,
    /// Which of them each belongs to, by its place ([`Trajectory::residues_owning`]).
    owners: Vec<usize>,
    /// What each residue is of, once asked.
    kinds: OnceCell<Vec<Kind>>,
}

impl<'a> System<'a> {
    /// The system of `trajectory`, whose proteins, DNA and RNA are `polymer`, in frame `frame`, or the
    /// last where it has not as many.
    pub(super) fn new(
        trajectory: &'a Trajectory,
        polymer: &'a Polymer,
        frame: usize,
    ) -> System<'a> {
        let named = trajectory.labels.len() == trajectory.elements.len();
        let residues: Vec<Range<u32>> = match named {
            true => trajectory.residues().collect(),
            // An atom the file puts in no residue is one of its own.
            false => (0..trajectory.elements.len() as u32)
                .map(|i| i..i + 1)
                .collect(),
        };
        System {
            trajectory,
            polymer,
            frame: frame.min(trajectory.frames.count() - 1),
            named,
            owners: match named {
                true => trajectory.residues_owning(&residues),
                false => (0..residues.len()).collect(),
            },
            residues,
            kinds: OnceCell::new(),
        }
    }
}

impl System<'_> {
    pub(super) fn atoms(&self, expression: &Expression) -> Result<Vec<bool>, SelectError> {
        let t = self.trajectory;
        let count = t.elements.len();
        let both = |a, b, join: fn(bool, bool) -> bool| -> Result<Vec<bool>, SelectError> {
            let mut a = self.atoms(a)?;
            for (a, b) in a.iter_mut().zip(self.atoms(b)?) {
                *a = join(*a, b);
            }
            Ok(a)
        };
        Ok(match expression {
            Expression::All => vec![true; count],
            Expression::None => vec![false; count],
            Expression::Not(x) => self.atoms(x)?.into_iter().map(|a| !a).collect(),
            Expression::And(a, b) => both(a, b, |a, b| a && b)?,
            Expression::Or(a, b) => both(a, b, |a, b| a || b)?,
            Expression::Kind(kind) => {
                self.needs_names()?;
                let kinds = self.kinds();
                self.of_residues(|r, _| kind.includes(kinds[r]))
            }
            Expression::Sugar => {
                self.needs_names()?;
                let mut atoms = vec![false; count];
                for sugar in &self.polymer.sugars {
                    mark(&mut atoms, &sugar.atoms);
                    sugar.under.iter().for_each(|&i| atoms[i as usize] = true);
                }
                atoms
            }
            Expression::Backbone | Expression::Sidechain => {
                self.needs_names()?;
                let wanted = *expression == Expression::Backbone;
                let atoms = t.labels.iter().zip(&self.polymer.members);
                let kinds = self.of_residues(|r, _| Kind::Nucleic.includes(self.kinds()[r]));
                atoms
                    .zip(kinds)
                    .map(|((label, &member), nucleic)| {
                        member && is_backbone(&label.name, nucleic) == wanted
                    })
                    .collect()
            }
            Expression::Metal => t
                .elements
                .iter()
                .map(|element| element.is_metal())
                .collect(),
            Expression::Paired(is_paired) => {
                self.needs_names()?;
                let now = t.frames.at(self.frame);
                let pairs = crate::base_pairs::of(t, self.polymer, now.exact());
                let paired = crate::base_pairs::paired(t, self.polymer, &pairs);
                let mut atoms = vec![false; count];
                let nucleotides = self.polymer.nucleic.iter().flat_map(|s| &s.nucleotides);
                for nucleotide in nucleotides {
                    if paired[nucleotide.c4 as usize] == *is_paired {
                        mark(&mut atoms, &nucleotide.atoms);
                    }
                }
                atoms
            }
            Expression::Structure(kind) => {
                self.needs_names()?;
                let mut atoms = vec![false; count];
                let structure = secondary::assign(t, self.polymer, self.frame);
                for (backbone, kinds) in self.polymer.backbones.iter().zip(structure) {
                    for (residue, _) in backbone.residues.iter().zip(kinds).filter(|r| r.1 == *kind)
                    {
                        mark(&mut atoms, &residue.atoms);
                    }
                }
                atoms
            }
            Expression::Chain(names) => {
                self.needs_names()?;
                self.of_residues(|_, label| names.iter().any(|n| n.matches(&label.chain)))
            }
            Expression::Of(names) => self.of_structures(names)?,
            Expression::Residue(names) => {
                self.needs_names()?;
                self.of_residues(|_, label| names.iter().any(|n| n.matches(&label.residue)))
            }
            Expression::Bare(name) => {
                self.needs_names()?;
                let atoms = self.of_residues(|_, label| label.residue.eq_ignore_ascii_case(name));
                if !atoms.contains(&true) {
                    return Err(SelectError {
                        message: format!(
                            "`{name}` is not a word of selections, nor a residue of this file"
                        ),
                        at: None,
                    });
                }
                atoms
            }
            Expression::Number(ranges) => {
                self.needs_names()?;
                self.of_residues(|_, label| {
                    let number = Number::parse(&label.number);
                    number.is_some_and(|n| ranges.iter().any(|r| r.contains(&n)))
                })
            }
            Expression::Atom(names) => {
                self.needs_names()?;
                let is_one = |l: &AtomLabel| names.iter().any(|n| n.matches(&l.name));
                t.labels.iter().map(is_one).collect()
            }
            Expression::Element(element) => t.elements.iter().map(|e| e == element).collect(),
            Expression::Alternate(letters) => {
                self.needs_names()?;
                let is_one = |label: &AtomLabel| {
                    let mut own = [0; 4];
                    let own = label.alternate.map(|letter| &*letter.encode_utf8(&mut own));
                    letters.iter().any(|l| l.matches(own.unwrap_or(NO_LETTER)))
                };
                t.labels.iter().map(is_one).collect()
            }
            Expression::Occupancy(comparison, value) => {
                self.needs_names()?;
                // (a file leaves them out where every atom is there in all of the crystal)
                let all = vec![1.0; count];
                let own = match t.occupancies.is_empty() {
                    true => &all,
                    false => &t.occupancies,
                };
                self.compared(own, "occupancies", *comparison, *value)?
            }
            Expression::Neighbours => {
                let mut is_one = vec![false; count];
                for Neighbour { atoms, .. } in &t.neighbours {
                    is_one[atoms.start as usize..atoms.end as usize].fill(true);
                }
                is_one
            }
            Expression::Serial(ranges) => (0..count)
                .map(|i| ranges.iter().any(|r| r.contains(&t.number_of(i))))
                .collect(),
            Expression::Domain(names) => t
                .of_domains(names)
                .map_err(|message| SelectError { message, at: None })?,
            Expression::Feature(kinds) => t
                .featured(kinds)
                .map_err(|message| SelectError { message, at: None })?,
            Expression::Protein(proteins, ranges) => {
                let references = t.references();
                if references.is_empty() {
                    return Err(SelectError {
                        message: "the file names no protein of UniProt's that its chains are of"
                            .into(),
                        at: None,
                    });
                }
                let is_it = |reference: &crate::Reference| {
                    reference.position > 0
                        && (proteins.is_empty()
                            || proteins.iter().any(|p| reference.protein == **p))
                        && (ranges.is_empty()
                            || ranges.iter().any(|r| r.contains(&reference.position)))
                };
                references.iter().map(is_it).collect()
            }
            Expression::BFactor(comparison, value) => {
                self.compared(&t.b_factors, "B factors", *comparison, *value)?
            }
            Expression::Charge(comparison, value) => {
                self.compared(&t.charges, "charges", *comparison, *value)?
            }
            Expression::Within(reach, x) => self.within(*reach, self.atoms(x)?),
            Expression::Residues(x) => {
                let atoms = self.atoms(x)?;
                let mut taken = vec![false; self.residues.len()];
                for (residue, &owner) in self.residues.iter().zip(&self.owners) {
                    taken[owner] |= any(&atoms, residue);
                }
                let mut whole = vec![false; count];
                let each = self.residues.iter().zip(&self.owners);
                each.filter(|(_, &owner)| taken[owner])
                    .for_each(|(residue, _)| mark(&mut whole, residue));
                whole
            }
            Expression::Chains(x) => {
                self.needs_names()?;
                let atoms = self.atoms(x)?;
                let chain = |r: &Range<u32>| t.chain_of(r.start as usize);
                let taken = self.residues.iter().filter(|r| any(&atoms, r)).map(chain);
                let taken: HashSet<ChainOf> = taken.collect();
                self.of_residues(|r, _| taken.contains(&chain(&self.residues[r])))
            }
        })
    }

    /// The atoms of the structures `names` says: by their names, or, where none has it, by their
    /// places from 1.
    fn of_structures(&self, names: &[Pattern]) -> Result<Vec<bool>, SelectError> {
        let structures = &self.trajectory.structures;
        let mut atoms = vec![false; self.trajectory.elements.len()];
        for pattern in names {
            let mut found: Vec<&Structure> = structures
                .iter()
                .filter(|s| s.is_called(|name| pattern.matches(name)))
                .collect();
            if found.is_empty() {
                let place = pattern.name.parse::<usize>().ok().filter(|_| !pattern.open);
                let there = place.and_then(|k| structures.get(k.checked_sub(1)?));
                found.extend(there);
            }
            if found.is_empty() {
                let there = structures.iter().map(|s| s.name.as_str());
                let there = there.collect::<Vec<_>>().join(", ");
                return Err(SelectError {
                    message: format!("no structure `{}` here: {there}", pattern.name),
                    at: None,
                });
            }
            found.iter().for_each(|s| mark(&mut atoms, &s.atoms));
        }
        Ok(atoms)
    }

    fn needs_names(&self) -> Result<(), SelectError> {
        match self.named {
            true => Ok(()),
            false => Err(SelectError {
                message: "this file does not say what residues and chains its atoms are in: \
                          `element`, `#` and `within` are what it can be asked"
                    .into(),
                at: None,
            }),
        }
    }

    /// The atoms of the residues `wanted` says, by their place and the label of their first atom.
    fn of_residues(&self, wanted: impl Fn(usize, &AtomLabel) -> bool) -> Vec<bool> {
        let mut atoms = vec![false; self.trajectory.elements.len()];
        for (r, range) in self.residues.iter().enumerate() {
            if wanted(r, &self.trajectory.labels[range.start as usize]) {
                mark(&mut atoms, range);
            }
        }
        atoms
    }

    /// What each residue is of.
    fn kinds(&self) -> &[Kind] {
        self.kinds.get_or_init(|| {
            let mut of_atom = vec![None; self.trajectory.elements.len()];
            for residue in self.polymer.backbones.iter().flat_map(|b| &b.residues) {
                of_atom[residue.atoms.start as usize] = Some(Kind::Protein);
            }
            for nucleotide in self.polymer.nucleic.iter().flat_map(|b| &b.nucleotides) {
                of_atom[nucleotide.atoms.start as usize] = Some(match nucleotide.acid {
                    crate::polymer::NucleicAcid::Dna => Kind::Dna,
                    crate::polymer::NucleicAcid::Rna => Kind::Rna,
                });
            }
            let labels = &self.trajectory.labels;
            let is_water = |r: &Range<u32>| self.trajectory.is_water(r.start as usize);
            let kind = |r: &Range<u32>| {
                of_atom[r.start as usize].unwrap_or(match &labels[r.start as usize].residue {
                    _ if is_water(r) => Kind::Water,
                    name if !name.is_empty() && self.trajectory.is_one_atom(r) => Kind::Ion,
                    _ => Kind::Ligand,
                })
            };
            let kinds: Vec<Kind> = self.residues.iter().map(kind).collect();
            self.owners.iter().map(|&owner| kinds[owner]).collect()
        })
    }

    /// The atoms whose one of `values`, which are `what` of them, holds against `value`.
    fn compared(
        &self,
        values: &[f32],
        what: &str,
        comparison: Comparison,
        value: f32,
    ) -> Result<Vec<bool>, SelectError> {
        if values.len() != self.trajectory.elements.len() {
            return Err(SelectError {
                message: format!("this file has no {what}"),
                at: None,
            });
        }
        let holds = |own: &f32| comparison.holds(*own, value);
        Ok(values.iter().map(holds).collect())
    }

    /// The atoms within `reach` Å of one of `atoms`, those included.
    fn within(&self, reach: f64, atoms: Vec<bool>) -> Vec<bool> {
        let now = self.trajectory.frames.at(self.frame);
        let positions = now.exact();
        let sources: Vec<[f64; 3]> = positions
            .iter()
            .zip(&atoms)
            .filter_map(|(p, &chosen)| chosen.then_some(*p))
            .collect();
        let cells = Cells::new(sources.iter().copied(), reach);
        let near = |p: &[f64; 3]| {
            let mut near = cells.near(*p);
            near.any(|s| distance(sources[s as usize], *p) <= reach)
        };
        let is_in = |(p, chosen): (&[f64; 3], bool)| chosen || near(p);
        positions.iter().zip(atoms).map(is_in).collect()
    }
}

impl Kind {
    /// Whether what is of kind `other` is of this one.
    fn includes(self, other: Kind) -> bool {
        match self {
            Kind::Nucleic => matches!(other, Kind::Dna | Kind::Rna),
            Kind::Polymer => matches!(other, Kind::Protein | Kind::Dna | Kind::Rna),
            kind => kind == other,
        }
    }
}

/// Whether an atom of a protein, or of DNA or RNA where `nucleic`, is of its backbone, by its name:
/// of a coarse-grained protein, its backbone bead (`BB`).
pub(crate) fn is_backbone(name: &str, nucleic: bool) -> bool {
    if nucleic {
        // The sugar's atoms end in a prime, or a star in older files; the rest is the phosphate's.
        let phosphate = [
            "P", "OP1", "OP2", "OP3", "O1P", "O2P", "O3P", "HOP2", "HOP3",
        ];
        return phosphate.contains(&name) || name.contains(['\'', '*']);
    }
    let hydrogens = ["H", "HN", "HA", "HA2", "HA3", "H1", "H2", "H3", "HXT"];
    ["N", "CA", "C", "O", "OXT", "BB"].contains(&name) || hydrogens.contains(&name)
}

fn mark(atoms: &mut [bool], range: &Range<u32>) {
    atoms[range.start as usize..range.end as usize].fill(true);
}

fn any(atoms: &[bool], range: &Range<u32>) -> bool {
    atoms[range.start as usize..range.end as usize].contains(&true)
}
