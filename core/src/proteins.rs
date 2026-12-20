//! Which protein each chain is, and where in it each residue lies: a file of the Protein Data Bank's, or
//! of a prediction, names the proteins of UniProt's that its chains are of, and which stretch of a chain is
//! which stretch of the protein ([`Trajectory::references`]). The numbers a structure's authors gave its
//! residues are often others than the protein's own; what is known of a protein, its sites and domains and
//! variants, is known by the protein's.
//!
//! A file's stretches are as old as the file: UniProt has since taken a methionine into a sequence, or made one
//! protein of two. SIFTS, which PDBe keeps, has each entry's as they are today ([`stated`]).

use std::collections::HashMap;

use crate::model::{Reference, Stretch};
use crate::tables::field;
use crate::{Name, Trajectory};

impl Trajectory {
    /// Whether a file or SIFTS names a protein of UniProt's that a chain of it is of.
    pub fn names_proteins(&self) -> bool {
        self.proteins.iter().any(|stretch| !stretch.is_own())
    }

    /// Where each atom's residue is in a protein of UniProt's, by its [stretches](Self::proteins); empty
    /// where it names no protein.
    pub fn references(&self) -> Vec<Reference> {
        self.references_by(false)
    }

    /// Where each atom's residue is in its chain taken as a protein of its own ([`Stretch::is_own`]); empty
    /// for a file that does not say where its residues are in their chains.
    pub fn own_references(&self) -> Vec<Reference> {
        self.references_by(true)
    }

    /// Has every chain stand for itself too: one stretch that is all of it, along itself, in place of those
    /// it had so. Of a file as it was read, before copies are made of its chains.
    pub fn own_its_chains(&mut self) {
        self.proteins.retain(|stretch| !stretch.is_own());
        let count = self.elements.len();
        if self.in_sequence.len() != count || self.labels.len() != count {
            return;
        }
        let entry = self
            .archived
            .as_ref()
            .map_or("", |archived| archived.id.as_str());
        let mut ends: Vec<((usize, Name), [u32; 2])> = Vec::new();
        for (atom, &place) in self
            .in_sequence
            .iter()
            .enumerate()
            .filter(|(_, place)| **place > 0)
        {
            let chain = (self.structure_of(atom), self.labels[atom].chain);
            match ends.last_mut().filter(|(last, _)| *last == chain) {
                Some((_, [first, last])) => {
                    (*first, *last) = ((*first).min(place), (*last).max(place))
                }
                None => match ends.iter_mut().find(|(other, _)| *other == chain) {
                    Some((_, [first, last])) => {
                        (*first, *last) = ((*first).min(place), (*last).max(place))
                    }
                    None => ends.push((chain, [place; 2])),
                },
            }
        }
        let own = ends
            .into_iter()
            .map(|((structure, chain), places)| Stretch {
                structure,
                chain,
                places,
                protein: format!("{}:{chain}", entry.to_ascii_uppercase())
                    .as_str()
                    .into(),
                at: places[0],
                is_checked: true,
            });
        self.proteins.extend(own);
    }

    fn references_by(&self, own: bool) -> Vec<Reference> {
        let count = self.elements.len();
        let any = self.proteins.iter().any(|stretch| stretch.is_own() == own);
        if !any || self.in_sequence.len() != count || self.labels.len() != count {
            return Vec::new();
        }
        let mut of_chain: HashMap<(usize, Name), Vec<&Stretch>> = HashMap::new();
        for stretch in self
            .proteins
            .iter()
            .filter(|stretch| stretch.is_own() == own)
        {
            let chain = (stretch.structure, stretch.chain);
            of_chain.entry(chain).or_default().push(stretch);
        }
        let mut references = vec![Reference::default(); count];
        for atoms in self.wholes() {
            let structure = self.structure_of(atoms.start as usize);
            // (the atoms of a chain lie together: its stretches are looked up once for all of them)
            let mut chain: Option<(Name, Option<&Vec<&Stretch>>)> = None;
            for atom in atoms.start as usize..atoms.end as usize {
                let (named, place) = (self.labels[atom].chain, self.in_sequence[atom]);
                let stretches = match chain {
                    Some((name, stretches)) if name == named => stretches,
                    _ => {
                        let stretches = of_chain.get(&(structure, named));
                        chain = Some((named, stretches));
                        stretches
                    }
                };
                let along =
                    |stretch: &&&Stretch| (stretch.places[0]..=stretch.places[1]).contains(&place);
                if let Some(stretch) = stretches.and_then(|all| all.iter().find(along)) {
                    references[atom] = Reference {
                        protein: stretch.protein,
                        position: stretch.at + place - stretch.places[0],
                    };
                }
            }
        }
        references
    }
}

impl Trajectory {
    /// Where the residue of atom `atom` is in a protein of UniProt's, if it is of one.
    pub fn reference_of(&self, atom: usize) -> Option<Reference> {
        let place = *self.in_sequence.get(atom)?;
        let (structure, chain) = (self.structure_of(atom), self.labels.get(atom)?.chain);
        let mut stretches = self.proteins.iter().filter(|stretch| {
            let is_along = (stretch.places[0]..=stretch.places[1]).contains(&place);
            stretch.structure == structure
                && stretch.chain == chain
                && is_along
                && !stretch.is_own()
        });
        stretches.next().map(|stretch| Reference {
            protein: stretch.protein,
            position: stretch.at + place - stretch.places[0],
        })
    }
}

/// The stretches that SIFTS has for an entry of the Protein Data Bank's, out of PDBe's `answer` to
/// `mappings/uniprot_segments/` and the entry's name: each stretch of a chain's sequence with the stretch of
/// a protein it lies along. None for an entry that is of no protein there, a DNA's. An isoform's numbers are
/// its own (`P12345-2`).
#[doc(alias("SIFTS"))]
pub fn stated(answer: &str) -> Result<Vec<Stretch>, String> {
    let wrong = || String::from("this is not what PDBe answers for an entry's proteins");
    let answer: serde_json::Value = serde_json::from_str(answer).map_err(|_| wrong())?;
    let entries = answer.as_object().ok_or_else(wrong)?;
    let mut stretches = Vec::new();
    let proteins = entries
        .values()
        .filter_map(|entry| entry.get("UniProt")?.as_object());
    for (protein, said) in proteins.flatten() {
        let mappings = said.get("mappings").and_then(|m| m.as_array());
        for mapping in mappings.ok_or_else(wrong)? {
            let number = |of: &serde_json::Value| of.as_u64().and_then(|n| u32::try_from(n).ok());
            let place = |end: &str| number(mapping.get(end)?.get("residue_number")?);
            let chain = mapping.get("chain_id").and_then(|c| c.as_str());
            let at = mapping.get("unp_start").and_then(number);
            let (Some(chain), Some(at), Some(first), Some(last)) =
                (chain, at, place("start"), place("end"))
            else {
                return Err(wrong());
            };
            if at >= 1 && first >= 1 && last >= first {
                stretches.push(Stretch {
                    structure: 0,
                    chain: chain.into(),
                    places: [first, last],
                    protein: protein.as_str().into(),
                    at,
                    is_checked: true,
                });
            }
        }
    }
    Ok(stretches)
}

/// A protein some chains are of, and how much of it they have.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Protein {
    /// Its accession in UniProt: `P69905`.
    pub accession: Name,
    /// The chains that are of it, by their structures and names, in the order of their atoms.
    pub chains: Vec<(usize, Name)>,
    /// The first and the last of its amino acids that a chain here has.
    pub ends: [u32; 2],
    /// How many residues here are of it.
    pub residues: usize,
}

/// The proteins that the atoms `marked` are of, in the order they are met.
pub fn of(trajectory: &Trajectory, marked: &[bool]) -> Vec<Protein> {
    let mut found: Vec<Protein> = Vec::new();
    for (first, reference) in residues(trajectory, marked) {
        let chain = (
            trajectory.structure_of(first),
            trajectory.labels[first].chain,
        );
        let at = found.iter().position(|p| p.accession == reference.protein);
        let at = at.unwrap_or_else(|| {
            found.push(Protein {
                accession: reference.protein,
                chains: Vec::new(),
                ends: [reference.position; 2],
                residues: 0,
            });
            found.len() - 1
        });
        let protein = &mut found[at];
        if !protein.chains.contains(&chain) {
            protein.chains.push(chain);
        }
        protein.ends = [
            protein.ends[0].min(reference.position),
            protein.ends[1].max(reference.position),
        ];
        protein.residues += 1;
    }
    found
}

/// The residues with an atom `marked` that are of a protein: the first atom of each, and where it is.
fn residues<'a>(
    trajectory: &'a Trajectory,
    marked: &'a [bool],
) -> impl Iterator<Item = (usize, Reference)> + 'a {
    let references = trajectory.references();
    let residues = trajectory
        .residues()
        .filter(move |_| !references.is_empty());
    let references = trajectory.references();
    residues.filter_map(move |atoms| {
        let first = atoms.start as usize;
        let is_marked = marked[first..atoms.end as usize].iter().any(|&m| m);
        let reference = references[first].known()?;
        is_marked.then_some((first, reference))
    })
}

/// What is said of `proteins` in a line: `chains A, C: P69905, 1 to 141 of it · chains B, D: P68871, 1 to
/// 146`. With several structures the chains have theirs before them.
pub fn said(trajectory: &Trajectory, proteins: &[Protein]) -> String {
    if proteins.is_empty() {
        return "none of its chains is named as a protein of UniProt's".into();
    }
    let several = trajectory.structures.len() > 1;
    let each = proteins.iter().map(|protein| {
        let chain = |&(structure, chain): &(usize, Name)| match trajectory.structures.get(structure)
        {
            Some(of) if several => format!("{} {chain}", of.name),
            _ => chain.to_string(),
        };
        let chains: Vec<String> = protein.chains.iter().map(chain).collect();
        let word = match chains.len() {
            1 => "chain",
            _ => "chains",
        };
        let [from, to] = protein.ends;
        format!(
            "{word} {}: {}, {from} to {to} of it",
            chains.join(", "),
            protein.accession
        )
    });
    let said = each.collect::<Vec<_>>().join(" · ");
    // Whose word that is: a file's own numbers are as old as the file.
    let mut named = trajectory
        .proteins
        .iter()
        .filter(|stretch| !stretch.is_own());
    let by = match named.all(|stretch| stretch.is_checked) {
        true => "as SIFTS has them",
        false => "as the file says, which may be older than UniProt's numbers",
    };
    format!("{said} ({by})")
}

/// A table of the residues with an atom `marked` that are of a protein: who each is, and where in which.
pub fn table(trajectory: &Trajectory, marked: &[bool]) -> String {
    let mut table = String::from("chain,residue,number,structure,protein,position\n");
    for (first, reference) in residues(trajectory, marked) {
        let label = &trajectory.labels[first];
        let structure = trajectory.structures.get(trajectory.structure_of(first));
        for part in [&label.chain, &label.residue, &label.number] {
            table += &field(part);
            table.push(',');
        }
        table += &structure.map_or(String::new(), |s| field(&s.name));
        table += &format!(",{},{}\n", reference.protein, reference.position);
    }
    table
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::assembly::Operation;
    use crate::formats::mmcif;
    use crate::polymer::Polymer;
    use crate::select::Selection;

    fn crambin() -> Trajectory {
        mmcif::parse(include_str!("../tests/data/1crn.cif")).expect("it reads")
    }

    fn selected(t: &Trajectory, of: &str) -> Result<usize, String> {
        let of = Selection::parse(of).map_err(|e| e.to_string())?;
        let atoms = of.atoms(t, &Polymer::of(t), 0).map_err(|e| e.to_string())?;
        let residues = t.residues().filter(|r| atoms[r.start as usize]);
        Ok(residues.count())
    }

    #[test]
    fn a_file_says_which_protein_its_chain_is_and_residues_are_selected_by_the_protein_s_numbers() {
        let t = crambin();
        let all = vec![true; t.elements.len()];
        let proteins = of(&t, &all);
        assert_eq!(proteins.len(), 1);
        assert_eq!(proteins[0].accession, "P01542");
        assert_eq!((proteins[0].ends, proteins[0].residues), ([1, 46], 46));
        let said = said(&t, &proteins);
        assert!(
            said.starts_with("chain A: P01542, 1 to 46 of it (as the file says"),
            "{said}"
        );
        assert_eq!(table(&t, &all).lines().nth(3), Some("A,CYS,3,,P01542,3"));
        assert_eq!(t.reference_of(0).map(|r| r.position), Some(1));
        assert_eq!(selected(&t, "uniprot 10-12, 40"), Ok(4));
        assert_eq!(selected(&t, "uniprot P01542"), Ok(46));
        assert_eq!(selected(&t, "uniprot p01542, 46-60"), Ok(1));
        assert_eq!(selected(&t, "uniprot Q00000"), Ok(0));
        assert!(selected(&t, "uniprot 12-10").is_err_and(|e| e.contains("ends before")));
        // A file that names none says so.
        let mut unnamed = t.clone();
        unnamed.proteins.clear();
        assert!(selected(&unnamed, "uniprot 3").is_err_and(|e| e.contains("names no protein")));
        assert!(of(&unnamed, &all).is_empty() && unnamed.references().is_empty());
    }

    #[test]
    fn what_sifts_says_takes_the_place_of_what_the_file_does() {
        // As PDBe answers: the chain's 2nd to 46th residue are the 11th to 55th of another protein.
        let answer = r#"{"1crn": {"UniProt": {"Q00001": {"identifier": "X_Y", "mappings": [
            {"entity_id": 1, "chain_id": "A", "struct_asym_id": "A", "unp_start": 11, "unp_end": 55,
             "start": {"author_residue_number": null, "author_insertion_code": null, "residue_number": 2},
             "end": {"author_residue_number": 46, "author_insertion_code": "", "residue_number": 46}}]}}}}"#;
        let mut t = crambin();
        t.proteins = stated(answer).expect("it is read");
        let all = vec![true; t.elements.len()];
        let proteins = of(&t, &all);
        assert_eq!((proteins[0].ends, proteins[0].residues), ([11, 55], 45));
        assert!(said(&t, &proteins).ends_with("(as SIFTS has them)"));
        assert_eq!(t.reference_of(0), None, "the first residue is of none");
        assert_eq!(selected(&t, "uniprot 11"), Ok(1));
        assert_eq!(selected(&t, "uniprot 11 and residue 2"), Ok(1));
        // An entry with no protein, and what is no answer.
        assert_eq!(stated("{}"), Ok(Vec::new()));
        assert!(
            stated("<html>").is_err() && stated(r#"{"1crn": {"UniProt": {"P1": {}}}}"#).is_err()
        );
    }

    #[test]
    fn copies_and_structures_side_by_side_keep_their_proteins() {
        let t = crambin();
        let aside = Operation {
            translation: [40.0, 0.0, 0.0],
            ..Operation::IDENTITY
        };
        let two = Trajectory::together(&[(&t, Operation::IDENTITY), (&t, aside)]);
        let all = vec![true; two.elements.len()];
        let proteins = of(&two, &all);
        assert_eq!(proteins.len(), 1);
        assert_eq!((proteins[0].chains.len(), proteins[0].residues), (2, 92));
        assert_eq!(
            two.reference_of(two.elements.len() - 200)
                .map(|r| r.protein.to_string()),
            Some("P01542".into())
        );
        assert_eq!(selected(&two, "uniprot 5"), Ok(2));
    }
}
