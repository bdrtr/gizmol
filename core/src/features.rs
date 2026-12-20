//! What UniProt says of a protein, on the structure: where its active site is, what binds where, its
//! domains and regions, the residues that are modified, those that vary. UniProt writes each as a feature, a
//! kind and a stretch of the protein's sequence, in its own numbers ([`crate::proteins`] has which residue
//! here is which of those).

use std::collections::HashMap;
use std::sync::Arc;

use crate::tables::field;
use crate::{Name, Trajectory};

/// What UniProt says of one protein.
#[doc(alias("UniProt"))]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Known {
    /// Its accession: `P00374`.
    pub accession: Name,
    /// Its name there: `DYR_HUMAN`.
    pub name: String,
    /// What it is called in full: `Dihydrofolate reductase`.
    pub called: String,
    /// Its features, in UniProt's order.
    pub features: Vec<Feature>,
}

/// One thing UniProt says of a stretch of a protein.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Feature {
    /// What kind of thing, in UniProt's words: `Active site`, `Binding site`, `Domain`.
    pub kind: String,
    /// The first and the last amino acid it is of, from 1.
    pub ends: [u32; 2],
    /// Whether it is of those two alone, which a bond joins, and not of what lies between: a disulfide.
    pub is_pair: bool,
    /// What is said of it: a domain's name, what binds, what a variant does.
    pub note: String,
    /// What a variant has there and in place of what: `L` and `F`; empty for a feature that is none.
    pub change: [String; 2],
}

impl Feature {
    /// Whether it is of the protein's amino acid `position`.
    pub fn has(&self, position: u32) -> bool {
        match self.is_pair {
            true => self.ends.contains(&position),
            false => (self.ends[0]..=self.ends[1]).contains(&position),
        }
    }

    /// Its kind as a selection writes it: `active-site`.
    pub fn word(&self) -> String {
        word(&self.kind)
    }

    /// Whether it says where the protein's chain lies in space, which a structure shows itself, or is the
    /// whole of it.
    fn is_of_a_structure(&self) -> bool {
        matches!(
            self.kind.as_str(),
            "Helix" | "Beta strand" | "Turn" | "Chain"
        )
    }
}

/// A kind as it is written within a line: `binding site`, but `DNA binding`.
fn in_a_line(kind: &str) -> String {
    let mut letters = kind.chars();
    match (letters.next(), letters.next()) {
        (Some(first), Some(second)) if second.is_lowercase() => {
            format!("{}{}", first.to_lowercase(), &kind[first.len_utf8()..])
        }
        _ => kind.to_string(),
    }
}

/// A kind as a selection writes it: lower case, a dash for a space.
pub fn word(kind: &str) -> String {
    kind.trim().to_ascii_lowercase().replace([' ', '_'], "-")
}

/// What UniProt's entry of a protein says, out of its JSON (`rest.uniprot.org/uniprotkb/P00374.json`). An
/// entry that is there no more, as UniProt made another of it, is an error that names the other.
pub fn read(text: &str) -> Result<Known, String> {
    let wrong = || String::from("this is not an entry of UniProt's as JSON");
    let entry: serde_json::Value = serde_json::from_str(text).map_err(|_| wrong())?;
    let text_at = |of: &serde_json::Value, path: &[&str]| {
        let found = path.iter().try_fold(of, |at, key| at.get(key));
        found.and_then(|value| value.as_str()).map(String::from)
    };
    let accession = text_at(&entry, &["primaryAccession"]).ok_or_else(wrong)?;
    if let Some(reason) = entry.get("inactiveReason") {
        let others = reason.get("mergeDemergeTo").and_then(|to| to.as_array());
        let others: Vec<&str> = others
            .into_iter()
            .flatten()
            .filter_map(|o| o.as_str())
            .collect();
        return Err(match others.is_empty() {
            true => format!("UniProt has {accession} no more"),
            false => format!(
                "UniProt has {accession} no more: it is {} now",
                others.join(", ")
            ),
        });
    }
    let description = entry.get("proteinDescription");
    let named = |how: &str| {
        let of = description?.get(how)?;
        let of = of.as_array().and_then(|all| all.first()).unwrap_or(of);
        text_at(of, &["fullName", "value"])
    };
    let called = named("recommendedName").or_else(|| named("submissionNames"));
    let mut features = Vec::new();
    let stated = entry.get("features").and_then(|f| f.as_array());
    for feature in stated.into_iter().flatten() {
        let end = |which: &str| {
            let value = feature
                .get("location")?
                .get(which)?
                .get("value")?
                .as_u64()?;
            u32::try_from(value).ok().filter(|&value| value >= 1)
        };
        let (Some(kind), Some(first), Some(last)) =
            (text_at(feature, &["type"]), end("start"), end("end"))
        else {
            continue;
        };
        let said = text_at(feature, &["description"]).unwrap_or_default();
        let bound = text_at(feature, &["ligand", "name"]).unwrap_or_default();
        let note = match (bound.is_empty(), said.is_empty()) {
            (false, false) => format!("{bound}; {said}"),
            (false, true) => bound,
            (true, _) => said,
        };
        let changed = feature.get("alternativeSequence");
        let original = changed.and_then(|c| text_at(c, &["originalSequence"]));
        let others = changed.and_then(|c| c.get("alternativeSequences")?.as_array());
        let others: Vec<&str> = others
            .into_iter()
            .flatten()
            .filter_map(|o| o.as_str())
            .collect();
        features.push(Feature {
            is_pair: matches!(kind.as_str(), "Disulfide bond" | "Cross-link") && first < last,
            kind,
            ends: [first.min(last), first.max(last)],
            note: note.split_whitespace().collect::<Vec<_>>().join(" "),
            change: [original.unwrap_or_default(), others.join("/")],
        });
    }
    Ok(Known {
        accession: accession.as_str().into(),
        name: text_at(&entry, &["uniProtkbId"]).unwrap_or_default(),
        called: called.unwrap_or_default(),
        features,
    })
}

impl Known {
    /// It in a line: `P00374 DYR_HUMAN, Dihydrofolate reductase: 8 binding sites, 1 domain`; without what a
    /// structure shows itself, its helices and strands.
    pub fn said(&self) -> String {
        let mut kinds: Vec<(&str, usize)> = Vec::new();
        for feature in self.features.iter().filter(|f| !f.is_of_a_structure()) {
            match kinds.iter_mut().find(|(kind, _)| *kind == feature.kind) {
                Some((_, count)) => *count += 1,
                None => kinds.push((&feature.kind, 1)),
            }
        }
        let counted = kinds.iter().map(|(kind, count)| {
            let kind = in_a_line(kind);
            match (count, kind.ends_with('s')) {
                (1, _) | (_, true) => format!("{count} {kind}"),
                _ => format!("{count} {kind}s"),
            }
        });
        let counted: Vec<String> = counted.collect();
        let mut line = format!("{} {}", self.accession, self.name);
        if !self.called.is_empty() {
            line += &format!(", {}", self.called);
        }
        match counted.is_empty() {
            true => line + ": UniProt says nothing of its residues",
            false => format!("{line}: {}", counted.join(", ")),
        }
    }
}

/// Why nothing is known of the proteins of `trajectory`, in words for someone who asked.
fn none_known(trajectory: &Trajectory) -> String {
    match trajectory.proteins.is_empty() {
        true => "none of its chains is named as a protein of UniProt's".into(),
        false => "what UniProt says of its proteins is not here yet: `features` fetches it".into(),
    }
}

impl Trajectory {
    /// What UniProt says of protein `accession`, if that is here.
    pub fn known_of(&self, accession: Name) -> Option<&Arc<Known>> {
        self.known.iter().find(|known| known.accession == accession)
    }

    /// The atoms of the residues that UniProt has a feature of one of `kinds` for, each as a selection writes
    /// it (`active-site`); or why there are none: nothing is known, or no protein here has such a feature,
    /// and then which it has.
    pub fn featured(&self, kinds: &[String]) -> Result<Vec<bool>, String> {
        if self.known.is_empty() {
            return Err(none_known(self));
        }
        let wanted: Vec<String> = kinds.iter().map(|kind| word(kind)).collect();
        let mut of_protein: HashMap<Name, Vec<&Feature>> = HashMap::new();
        for known in &self.known {
            let features = known.features.iter().filter(|f| wanted.contains(&f.word()));
            of_protein.insert(known.accession, features.collect());
        }
        if of_protein.values().all(|features| features.is_empty()) {
            let mut there: Vec<String> = self
                .known
                .iter()
                .flat_map(|k| &k.features)
                .map(Feature::word)
                .collect();
            there.sort();
            there.dedup();
            return Err(format!(
                "UniProt has no {} for the proteins here; it has: {}",
                wanted.join(", "),
                there.join(", ")
            ));
        }
        let references = self.references();
        let mut atoms = vec![false; self.elements.len()];
        // (the atoms of a residue lie together and are of one amino acid: it is looked up once)
        let mut last = (crate::Reference::default(), false);
        for (atom, reference) in atoms.iter_mut().zip(&references) {
            if reference.position == 0 {
                continue;
            }
            if *reference != last.0 {
                let features = of_protein.get(&reference.protein);
                let is_one = features.is_some_and(|f| f.iter().any(|f| f.has(reference.position)));
                last = (*reference, is_one);
            }
            *atom = last.1;
        }
        Ok(atoms)
    }

    /// What UniProt says of the residue of atom `atom`, but for what a structure shows itself: `active
    /// site: Proton acceptor`, at most `most` of them.
    pub fn features_at(&self, atom: usize, most: usize) -> Vec<String> {
        let Some(reference) = self.reference_of(atom) else {
            return Vec::new();
        };
        let features = self
            .known_of(reference.protein)
            .map_or(&[][..], |k| &k.features);
        let here = features
            .iter()
            .filter(|f| !f.is_of_a_structure() && f.has(reference.position));
        let said = here.map(|feature| {
            let kind = match &feature.change {
                [from, to] if !from.is_empty() || !to.is_empty() => {
                    format!("{} {from}→{to}", in_a_line(&feature.kind))
                }
                _ => in_a_line(&feature.kind),
            };
            match feature.note.is_empty() {
                true => kind,
                false => format!("{kind}: {}", feature.note),
            }
        });
        said.take(most).collect()
    }
}

/// The kind of feature that is a variant of the protein, as people or strains have it.
pub const VARIANT: &str = "Natural variant";

/// A table of the variants UniProt knows of the proteins that the atoms `marked` are of: where each is in
/// its protein, what is changed into what and what is said of it, and the residue of each chain that lies
/// there, as its authors numbered it, with whether it is what the protein has, or what the variant has. A
/// variant that no residue here lies at has a line without one.
pub fn variants(trajectory: &Trajectory, marked: &[bool]) -> Result<String, String> {
    if trajectory.known.is_empty() {
        return Err(none_known(trajectory));
    }
    // The residues of each protein among the atoms marked, by where they are in it: the first atom of each.
    let mut here: HashMap<(Name, u32), Vec<usize>> = HashMap::new();
    let mut shown: Vec<Name> = Vec::new();
    let references = trajectory.references();
    for residue in trajectory.residues() {
        let first = residue.start as usize;
        let reference = references.get(first).copied().unwrap_or_default();
        if reference.position > 0 && marked[first..residue.end as usize].contains(&true) {
            here.entry((reference.protein, reference.position))
                .or_default()
                .push(first);
            if !shown.contains(&reference.protein) {
                shown.push(reference.protein);
            }
        }
    }
    let mut table =
        String::from("protein,from,to,was,is,what,chain,residue,number,structure,here it is\n");
    let known = trajectory
        .known
        .iter()
        .filter(|known| shown.contains(&known.accession));
    for known in known {
        for variant in known.features.iter().filter(|f| f.kind == VARIANT) {
            let [from, to] = variant.ends;
            let [was, is] = &variant.change;
            let said = format!(
                "{},{from},{to},{},{},{}",
                known.accession,
                field(was),
                field(is),
                field(&variant.note)
            );
            let residues = (from..=to).flat_map(|position| {
                let at = here.get(&(known.accession, position));
                at.into_iter().flatten().map(move |&atom| (position, atom))
            });
            let mut lines = 0;
            for (position, atom) in residues {
                let label = &trajectory.labels[atom];
                let structure = trajectory.structures.get(trajectory.structure_of(atom));
                let letter = crate::sequence::letter(&label.residue, false).to_string();
                // (of a stretch that varies, each residue against its own letter)
                let along = (position - from) as usize;
                let one = |letters: &str| letters.chars().nth(along).map(String::from);
                let as_what = match (to - from + 1) as usize == was.chars().count() {
                    true if one(was).as_ref() == Some(&letter) => "as the protein",
                    true if is.split('/').any(|is| one(is).as_ref() == Some(&letter)) => {
                        "as the variant"
                    }
                    true => "another",
                    false => "",
                };
                table += &format!(
                    "{said},{},{},{},{},{letter} {as_what}\n",
                    field(&label.chain),
                    field(&label.residue),
                    field(&label.number),
                    structure.map_or(String::new(), |s| field(&s.name)),
                );
                lines += 1;
            }
            if lines == 0 {
                table += &format!("{said},,,,,\n");
            }
        }
    }
    Ok(table)
}

/// What is said of the proteins of `trajectory` in lines, one a protein; or why nothing is.
pub fn said(trajectory: &Trajectory) -> Result<String, String> {
    if trajectory.known.is_empty() {
        return Err(none_known(trajectory));
    }
    let lines: Vec<String> = trajectory.known.iter().map(|known| known.said()).collect();
    Ok(lines.join("\n"))
}

/// A table of what UniProt says of the proteins that the atoms `marked` are of: every feature, where it is in
/// the protein, and how many of its residues are among those atoms.
pub fn table(trajectory: &Trajectory, marked: &[bool]) -> Result<String, String> {
    if trajectory.known.is_empty() {
        return Err(none_known(trajectory));
    }
    // The amino acids of each protein that are here, among the atoms marked.
    let mut here: HashMap<Name, Vec<u32>> = HashMap::new();
    let references = trajectory.references();
    for residue in trajectory.residues() {
        let first = residue.start as usize;
        let reference = references.get(first).copied().unwrap_or_default();
        if reference.position > 0 && marked[first..residue.end as usize].contains(&true) {
            here.entry(reference.protein)
                .or_default()
                .push(reference.position);
        }
    }
    let mut table =
        String::from("protein,name,kind,from,to,what,from what,to what,residues here\n");
    for known in trajectory.known.iter() {
        let Some(positions) = here.get(&known.accession) else {
            continue;
        };
        for feature in &known.features {
            let count = positions.iter().filter(|&&p| feature.has(p)).count();
            let [from, to] = feature.ends;
            let [original, changed] = &feature.change;
            let fields = [&known.name, &feature.kind].map(|text| field(text));
            table += &format!(
                "{},{},{},{from},{to},{},{},{},{count}\n",
                known.accession,
                fields[0],
                fields[1],
                field(&feature.note),
                field(original),
                field(changed),
            );
        }
    }
    Ok(table)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats::mmcif;
    use crate::polymer::Polymer;
    use crate::select::Selection;

    /// Crambin with what UniProt says of it, or something like that: the test's own file.
    fn crambin() -> Trajectory {
        let mut t = mmcif::parse(include_str!("../tests/data/1crn.cif")).expect("it reads");
        let known = read(include_str!("../tests/data/uniprot/P01542.json")).expect("it reads");
        t.known = vec![Arc::new(known)];
        t
    }

    fn selected(t: &Trajectory, of: &str) -> Result<Vec<String>, String> {
        let of = Selection::parse(of).map_err(|e| e.to_string())?;
        let atoms = of.atoms(t, &Polymer::of(t), 0).map_err(|e| e.to_string())?;
        let residues = t.residues().filter(|r| atoms[r.start as usize]);
        Ok(residues
            .map(|r| t.labels[r.start as usize].number.to_string())
            .collect())
    }

    #[test]
    fn an_entry_of_uniprot_s_is_read_for_its_features() {
        let known = read(include_str!("../tests/data/uniprot/P01542.json")).expect("it reads");
        assert_eq!(
            (known.accession.as_str(), known.name.as_str()),
            ("P01542", "CRAM_CRAAB")
        );
        // (one whose beginning is not known is left out)
        assert_eq!(known.features.len(), 8);
        let said =
            "P01542 CRAM_CRAAB, Crambin: 3 disulfide bonds, 1 binding site, 2 natural variants";
        assert_eq!(known.said(), said);
        let variant = &known.features[5];
        assert_eq!(
            (variant.word().as_str(), variant.ends),
            ("natural-variant", [22, 22])
        );
        assert_eq!(variant.change, ["P".to_string(), "S".to_string()]);
        assert_eq!(known.features[4].note, "something");
        // What is no entry, and one that UniProt has made others of.
        assert!(read("{}").is_err() && read("<html>").is_err());
        let gone = r#"{"entryType": "Inactive", "primaryAccession": "P62158",
            "inactiveReason": {"inactiveReasonType": "DEMERGED", "mergeDemergeTo": ["P0DP23", "P0DP24"]}}"#;
        assert_eq!(
            read(gone),
            Err("UniProt has P62158 no more: it is P0DP23, P0DP24 now".into())
        );
    }

    #[test]
    fn residues_are_selected_by_what_uniprot_says_of_them() {
        let t = crambin();
        assert_eq!(
            selected(&t, "feature binding-site"),
            Ok(vec!["12".into(), "13".into(), "14".into()])
        );
        // A disulfide is its two cysteines, not what lies between them.
        let bonded = selected(&t, "feature disulfide-bond").expect("there are some");
        assert_eq!(bonded, ["3", "4", "16", "26", "32", "40"]);
        assert_eq!(
            selected(&t, "feature Natural-Variant, binding-site").map(|r| r.len()),
            Ok(5)
        );
        let none = selected(&t, "feature active-site").expect_err("it has none");
        assert!(
            none.contains("it has: binding-site, chain, disulfide-bond, helix, natural-variant"),
            "{none}"
        );
        // What is said at a click: not that it is of the chain, nor of a helix.
        let of_13 = t.residues().nth(12).expect("it is there").start as usize;
        assert_eq!(t.features_at(of_13, 3), ["binding site: something"]);
        let line = crate::measure::describe(&t, 0, of_13 as u32);
        assert!(
            line.contains("  P01542 13  binding site: something"),
            "{line}"
        );
        // Before it is fetched, how to; and for what is of no protein, that.
        let mut unasked = t.clone();
        unasked.known.clear();
        assert!(selected(&unasked, "feature binding-site").is_err_and(|e| e.contains("`features`")));
        assert!(said(&unasked).is_err() && table(&unasked, &[]).is_err());
        unasked.proteins.clear();
        assert!(said(&unasked).is_err_and(|e| e.contains("none of its chains")));
    }

    #[test]
    fn the_table_has_every_feature_and_how_much_of_it_is_here() {
        let t = crambin();
        let all = vec![true; t.elements.len()];
        let whole = table(&t, &all).expect("it is known");
        let rows: Vec<&str> = whole.lines().collect();
        assert_eq!(rows.len(), 9);
        assert_eq!(rows[1], "P01542,CRAM_CRAAB,Chain,1,46,Crambin,,,46");
        assert_eq!(rows[2], "P01542,CRAM_CRAAB,Disulfide bond,3,40,,,,2");
        assert_eq!(
            rows[6],
            "P01542,CRAM_CRAAB,Natural variant,22,22,in isoform SI,P,S,1"
        );
        // Of the first ten residues alone.
        let ten = t.residues().nth(9).expect("it is there").end as usize;
        let first: Vec<bool> = (0..t.elements.len()).map(|atom| atom < ten).collect();
        let part = table(&t, &first).expect("it is known");
        assert_eq!(
            part.lines().nth(2),
            Some("P01542,CRAM_CRAAB,Disulfide bond,3,40,,,,1")
        );
        assert_eq!(
            part.lines().nth(5),
            Some("P01542,CRAM_CRAAB,Binding site,12,14,something,,,0")
        );
    }

    #[test]
    fn the_variants_are_listed_with_the_residues_that_lie_there() {
        let t = crambin();
        let all = vec![true; t.elements.len()];
        let listed = variants(&t, &all).expect("it is known");
        let rows: Vec<&str> = listed.lines().collect();
        assert_eq!(rows.len(), 3);
        assert_eq!(
            rows[1],
            "P01542,22,22,P,S,in isoform SI,A,PRO,22,,P as the protein"
        );
        assert_eq!(
            rows[2],
            "P01542,25,25,L,I,in isoform SI,A,ILE,25,,I as the variant"
        );
        assert_eq!(selected(&t, "variant"), Ok(vec!["22".into(), "25".into()]));
        // A structure of the other form, and one that has neither there; a variant that is not here at all.
        let mut other = t.clone();
        let (pro, ile) = (
            t.residues().nth(21).expect("there"),
            t.residues().nth(24).expect("there"),
        );
        for label in &mut other.labels[pro.start as usize..pro.end as usize] {
            label.residue = "SER".into();
        }
        for label in &mut other.labels[ile.start as usize..ile.end as usize] {
            label.residue = "VAL".into();
        }
        let listed = variants(&other, &all).expect("it is known");
        assert!(listed
            .lines()
            .nth(1)
            .is_some_and(|row| row.ends_with(",S as the variant")));
        assert!(listed
            .lines()
            .nth(2)
            .is_some_and(|row| row.ends_with(",V another")));
        let first: Vec<bool> = (0..t.elements.len())
            .map(|atom| atom < pro.end as usize)
            .collect();
        let listed = variants(&t, &first).expect("it is known");
        assert_eq!(
            listed.lines().nth(2),
            Some("P01542,25,25,L,I,in isoform SI,,,,,")
        );
        // At a click, what is changed into what.
        assert_eq!(
            t.features_at(pro.start as usize, 3),
            ["natural variant P→S: in isoform SI"]
        );
    }
}
