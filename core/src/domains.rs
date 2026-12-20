//! The domains of a protein, as Pfam and CATH have them: the stretches of it that fold by themselves, or
//! are found again in other proteins. PDBe's SIFTS says where each lies along the chains of an entry of the
//! Protein Data Bank's ([`stated`]); here each lies along its protein, in the protein's own numbers, so that
//! every chain that is of the protein has it ([`crate::proteins`]).

use std::collections::HashMap;

use crate::model::Stretch;
use crate::tables::field;
use crate::{Name, Reference, Trajectory};

/// Who says that a stretch of a protein is a domain.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Classified {
    /// Pfam: families of sequences that are alike.
    Pfam,
    /// CATH: domains of structures, by their folds.
    Cath,
}

impl Classified {
    /// Both of them.
    pub const ALL: [Classified; 2] = [Classified::Pfam, Classified::Cath];

    /// Its name, as it writes it.
    pub fn name(self) -> &'static str {
        match self {
            Classified::Pfam => "Pfam",
            Classified::Cath => "CATH",
        }
    }
}

/// A domain of a protein.
#[doc(alias("Pfam", "CATH"))]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Domain {
    /// Who says so.
    pub by: Classified,
    /// What it is there: Pfam's family, `PF00186`; CATH's superfamily, `3.40.430.10`.
    pub accession: String,
    /// Its name: `DHFR_1`; of CATH's, the fold's.
    pub name: String,
    /// The protein, by its accession in UniProt.
    pub protein: Name,
    /// The stretches of the protein it is, each by its first and its last amino acid, in their order: one,
    /// or several where the chain leaves the domain and comes back.
    pub pieces: Vec<[u32; 2]>,
}

impl Domain {
    /// Whether it has the protein's amino acid `position`.
    pub fn has(&self, position: u32) -> bool {
        let mut pieces = self.pieces.iter();
        pieces.any(|piece| (piece[0]..=piece[1]).contains(&position))
    }

    /// How many amino acids it has.
    fn length(&self) -> u32 {
        self.pieces.iter().map(|[from, to]| to - from + 1).sum()
    }

    /// Whether `word` names it, in any case: its accession, its name, or whose it is (`pfam`).
    fn is_called(&self, word: &str) -> bool {
        let is = |name: &str| name.eq_ignore_ascii_case(word);
        is(&self.accession) || is(&self.name) || is(self.by.name())
    }

    /// Where it is, in words: `4-185`, `8-95, 120-131`.
    fn placed(&self) -> String {
        let pieces = self.pieces.iter().map(|[from, to]| format!("{from}-{to}"));
        pieces.collect::<Vec<_>>().join(" ")
    }
}

/// The domains of an entry of the Protein Data Bank's, out of PDBe's `answer` to `mappings/` and the entry's
/// name, which has them along the chains: each along its protein, by the `stretches` of the chains that are
/// stretches of proteins. What two chains of one protein both have is one domain. A part of a domain that is
/// of no protein, a tag's, is left out.
#[doc(alias("SIFTS"))]
pub fn stated(answer: &str, stretches: &[Stretch]) -> Result<Vec<Domain>, String> {
    let wrong = || String::from("this is not what PDBe answers for an entry's domains");
    let answer: serde_json::Value = serde_json::from_str(answer).map_err(|_| wrong())?;
    let entries = answer.as_object().ok_or_else(wrong)?;
    let mut domains: Vec<Domain> = Vec::new();
    for entry in entries.values() {
        for by in Classified::ALL {
            let Some(families) = entry.get(by.name()).and_then(|of| of.as_object()) else {
                continue;
            };
            for (accession, family) in families {
                let text = |key: &str| family.get(key).and_then(|value| value.as_str());
                let name = match by {
                    Classified::Pfam => text("name").or(text("identifier")),
                    Classified::Cath => text("topology").or(text("identifier")),
                };
                let mappings = family.get("mappings").and_then(|m| m.as_array());
                // (the pieces of each domain: CATH names the domain a piece is of, Pfam has one a row)
                let mut found: Vec<(String, Name, Vec<[u32; 2]>)> = Vec::new();
                for (row, mapping) in mappings.ok_or_else(wrong)?.iter().enumerate() {
                    let number = |end: &str| {
                        let place = mapping.get(end)?.get("residue_number")?.as_u64()?;
                        u32::try_from(place).ok()
                    };
                    let chain = mapping.get("chain_id").and_then(|c| c.as_str());
                    let (Some(chain), Some(first), Some(last)) =
                        (chain, number("start"), number("end"))
                    else {
                        return Err(wrong());
                    };
                    let of = mapping.get("domain").and_then(|d| d.as_str());
                    let of = of.map_or(format!("{chain} {row}"), String::from);
                    for stretch in stretches.iter().filter(|s| s.chain == chain) {
                        let from = first.max(stretch.places[0]);
                        let to = last.min(stretch.places[1]);
                        if from > to {
                            continue;
                        }
                        let along = |place: u32| stretch.at + place - stretch.places[0];
                        let piece = [along(from), along(to)];
                        let same = |d: &&mut (String, Name, Vec<[u32; 2]>)| {
                            d.0 == of && d.1 == stretch.protein
                        };
                        match found.iter_mut().find(same) {
                            Some(domain) => domain.2.push(piece),
                            None => found.push((of.clone(), stretch.protein, vec![piece])),
                        }
                    }
                }
                for (_, protein, pieces) in found {
                    let domain = Domain {
                        by,
                        accession: accession.clone(),
                        name: name.unwrap_or_default().trim().to_string(),
                        protein,
                        // (stretches that follow one another without a gap are one piece)
                        pieces: united(&pieces, &[]),
                    };
                    // What another chain of the protein has as well is the same domain, also where its
                    // ends are a residue or two from the other's: the two are one, as far as either goes.
                    let alike = |other: &&mut Domain| {
                        let same = (other.by, &other.accession, other.protein);
                        same == (domain.by, &domain.accession, domain.protein)
                            && 2 * shared(other, &domain) >= other.length().min(domain.length())
                    };
                    match domains.iter_mut().find(alike) {
                        Some(other) => other.pieces = united(&other.pieces, &domain.pieces),
                        None => domains.push(domain),
                    }
                }
            }
        }
    }
    let order = |d: &Domain| (d.by == Classified::Cath, d.protein, d.pieces[0][0]);
    domains.sort_by_key(order);
    Ok(domains)
}

/// How many amino acids two domains both have.
fn shared(one: &Domain, other: &Domain) -> u32 {
    let pairs = one
        .pieces
        .iter()
        .flat_map(|a| other.pieces.iter().map(move |b| (a, b)));
    let both = pairs.map(|(a, b)| (a[1].min(b[1]) + 1).saturating_sub(a[0].max(b[0])));
    both.sum()
}

/// The stretches that are in one of two lists of them, in their order.
fn united(one: &[[u32; 2]], other: &[[u32; 2]]) -> Vec<[u32; 2]> {
    let mut all: Vec<[u32; 2]> = one.iter().chain(other).copied().collect();
    all.sort_unstable();
    let mut joined: Vec<[u32; 2]> = Vec::new();
    for piece in all {
        match joined.last_mut() {
            Some(last) if piece[0] <= last[1] + 1 => last[1] = last[1].max(piece[1]),
            _ => joined.push(piece),
        }
    }
    joined
}

/// Why no domains are known of `trajectory`, in words for someone who asked.
fn none_known(trajectory: &Trajectory) -> String {
    match trajectory.proteins.is_empty() {
        true => "none of its chains is named as a protein of UniProt's".into(),
        false => "the domains of its proteins are not here yet: `domains` fetches them".into(),
    }
}

impl Trajectory {
    /// Which of [its domains](Self::domains) each atom's residue is in, of those `is_wanted`: the first that
    /// has it; none for one that is in none.
    pub fn in_domains(&self, is_wanted: impl Fn(&Domain) -> bool) -> Vec<Option<usize>> {
        let mut of_protein: HashMap<Name, Vec<usize>> = HashMap::new();
        for (k, domain) in self
            .domains
            .iter()
            .enumerate()
            .filter(|(_, d)| is_wanted(d))
        {
            of_protein.entry(domain.protein).or_default().push(k);
        }
        let mut atoms = vec![None; self.elements.len()];
        if of_protein.is_empty() {
            return atoms;
        }
        let references = self.references();
        let mut last = (Reference::default(), None);
        for (atom, reference) in atoms.iter_mut().zip(&references) {
            if reference.position == 0 {
                continue;
            }
            if *reference != last.0 {
                let domains = of_protein.get(&reference.protein);
                let has = |k: &&usize| self.domains[**k].has(reference.position);
                last = (
                    *reference,
                    domains.and_then(|d| d.iter().find(has)).copied(),
                );
            }
            *atom = last.1;
        }
        atoms
    }

    /// The atoms of the residues in the domains that one of `names` names: an accession, a name, or whose
    /// they are, as `pfam`. Or why there are none, and then which there are.
    pub fn of_domains(&self, names: &[String]) -> Result<Vec<bool>, String> {
        if self.domains.is_empty() {
            return Err(none_known(self));
        }
        let is_wanted = |domain: &Domain| names.iter().any(|name| domain.is_called(name));
        if !self.domains.iter().any(is_wanted) {
            let mut there: Vec<String> = Vec::new();
            for domain in &self.domains {
                let called = format!("{} ({})", domain.accession, domain.name);
                if !there.contains(&called) {
                    there.push(called);
                }
            }
            return Err(format!(
                "there is no domain {} here; there are: {}",
                names.join(", "),
                there.join(", ")
            ));
        }
        Ok(self
            .in_domains(is_wanted)
            .iter()
            .map(Option::is_some)
            .collect())
    }
}

/// What is said of the domains of `trajectory` in a line; or why nothing is.
pub fn said(trajectory: &Trajectory) -> Result<String, String> {
    if trajectory.domains.is_empty() {
        return Err(none_known(trajectory));
    }
    let of = |by: Classified| {
        let its: Vec<String> = trajectory
            .domains
            .iter()
            .filter(|domain| domain.by == by)
            .map(|d| format!("{} {} ({} {})", d.accession, d.name, d.protein, d.placed()))
            .collect();
        (!its.is_empty()).then(|| format!("{}: {}", by.name(), its.join(", ")))
    };
    let said: Vec<String> = Classified::ALL.into_iter().filter_map(of).collect();
    Ok(said.join(" · "))
}

/// A table of the domains of the proteins that the atoms `marked` are of: whose each is, what, where in its
/// protein, and how many of its residues are among those atoms.
pub fn table(trajectory: &Trajectory, marked: &[bool]) -> Result<String, String> {
    if trajectory.domains.is_empty() {
        return Err(none_known(trajectory));
    }
    let mut table = String::from("of,domain,name,protein,where,residues here\n");
    for (k, domain) in trajectory.domains.iter().enumerate() {
        let its = trajectory.in_domains(|d| d == domain);
        let mut count = 0;
        for residue in trajectory.residues() {
            let first = residue.start as usize;
            let is_marked = marked[first..residue.end as usize].contains(&true);
            count += usize::from(is_marked && its[first] == Some(k));
        }
        table += &format!(
            "{},{},{},{},{},{count}\n",
            domain.by.name(),
            field(&domain.accession),
            field(&domain.name),
            domain.protein,
            domain.placed(),
        );
    }
    Ok(table)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::colour::{Colouring, CHAINS, OUTSIDE};
    use crate::formats::mmcif;
    use crate::polymer::Polymer;
    use crate::select::Selection;

    /// Crambin with domains as PDBe would answer, but that its real one is cut in two for the test: the
    /// first of CATH's leaves the chain at 20 and comes back at 31.
    fn crambin() -> Trajectory {
        let mut t = mmcif::parse(include_str!("../tests/data/1crn.cif")).expect("it reads");
        let answer = include_str!("../tests/data/pdbe/1crn-mappings.json");
        t.domains = stated(answer, &t.proteins).expect("it reads");
        t
    }

    fn selected(t: &Trajectory, of: &str) -> Result<usize, String> {
        let of = Selection::parse(of).map_err(|e| e.to_string())?;
        let atoms = of.atoms(t, &Polymer::of(t), 0).map_err(|e| e.to_string())?;
        Ok(t.residues().filter(|r| atoms[r.start as usize]).count())
    }

    #[test]
    fn the_domains_of_an_entry_lie_along_its_protein() {
        let t = crambin();
        let said = said(&t).expect("there are some");
        let expected =
            "Pfam: PF00321 Thionin (P01542 2-45) · CATH: 3.30.1350.10 Thionin-like (P01542 1-20 \
                        31-42), 3.30.1350.10 Thionin-like (P01542 21-30)";
        assert_eq!(said, expected);
        assert_eq!(selected(&t, "domain PF00321"), Ok(44));
        assert_eq!(selected(&t, "domain thionin"), Ok(44));
        assert_eq!(selected(&t, "domain cath"), Ok(42));
        assert_eq!(selected(&t, "domain pfam, cath"), Ok(45));
        let none = selected(&t, "domain PF00001").expect_err("there is none");
        assert!(
            none.contains("there are: PF00321 (Thionin), 3.30.1350.10 (Thionin-like)"),
            "{none}"
        );
        let all = vec![true; t.elements.len()];
        let table = table(&t, &all).expect("there are some");
        assert_eq!(
            table.lines().nth(2),
            Some("CATH,3.30.1350.10,Thionin-like,P01542,1-20 31-42,32")
        );
        // Along the protein: with the chain a stretch further along it, so are they; and a part that is of
        // no protein is left out.
        let mut moved = t.proteins.clone();
        (moved[0].places, moved[0].at) = ([11, 46], 111);
        let further = stated(
            include_str!("../tests/data/pdbe/1crn-mappings.json"),
            &moved,
        );
        assert_eq!(further.expect("it reads")[0].pieces, [[111, 145]]);
        // Before they are fetched, how to; what is no answer; an entry with none.
        let mut unasked = t.clone();
        unasked.domains.clear();
        assert!(selected(&unasked, "domain pfam").is_err_and(|e| e.contains("`domains`")));
        assert!(stated("<html>", &t.proteins).is_err());
        assert_eq!(stated("{}", &t.proteins), Ok(Vec::new()));
    }

    #[test]
    fn each_domain_has_a_colour_of_its_own_and_what_is_in_none_is_white() {
        let t = crambin();
        let polymer = Polymer::of(&t);
        assert!(Colouring::Cath.suits(&t) && Colouring::Pfam.suits(&t));
        let by_cath = Colouring::Cath.residues(&t, &polymer, &[]);
        assert_eq!(
            (by_cath[0], by_cath[19], by_cath[35]),
            (CHAINS[0], CHAINS[0], CHAINS[0])
        );
        assert_eq!((by_cath[20], by_cath[29]), (CHAINS[1], CHAINS[1]));
        assert_eq!(by_cath[45], OUTSIDE);
        let by_pfam = Colouring::Pfam.residues(&t, &polymer, &[]);
        assert_eq!(
            (by_pfam[0], by_pfam[1], by_pfam[45]),
            (OUTSIDE, CHAINS[0], OUTSIDE)
        );
        // Carbons take it, and the other elements keep theirs.
        let atoms = Colouring::Pfam.atoms(&t, &polymer);
        let second = t.residues().nth(1).expect("it is there");
        for atom in second.start as usize..second.end as usize {
            let is_carbon = t.elements[atom] == crate::Element::C;
            assert_eq!(atoms[atom] == CHAINS[0], is_carbon);
        }
        assert_eq!(Colouring::read("pfam"), Ok(Colouring::Pfam));
        assert_eq!(Colouring::read("CATH"), Ok(Colouring::Cath));
        let mut none = t.clone();
        none.domains.clear();
        assert!(!Colouring::Cath.suits(&none));
        assert!(Colouring::Cath
            .legend(&none)
            .is_some_and(|said| said.contains("`domains`")));
    }
}
