//! Atoms said as a selection: by their chains, by their residues, one atom by its name and its
//! residue's; and what is selected once the residues of some are added or taken away.

use super::*;

/// The selection of the chains `atoms` are in: `chain A, B`. None for no atoms, or in a file that
/// names no chains.
pub fn of_chains(trajectory: &Trajectory, atoms: &[u32]) -> Option<String> {
    if trajectory.labels.len() != trajectory.elements.len() {
        return None;
    }
    let mut chains: Vec<ChainOf> = atoms
        .iter()
        .map(|&a| trajectory.chain_of(a as usize))
        .collect();
    chains.sort_unstable();
    chains.dedup();
    let of_structure = |own: &[ChainOf]| {
        let names: Vec<String> = own.iter().map(|c| language::quoted(c.1)).collect();
        in_structure(
            trajectory,
            own[0].0,
            &[format!("chain {}", names.join(", "))],
        )
    };
    let said: Vec<String> = chains
        .chunk_by(|a, b| a.0 == b.0)
        .map(of_structure)
        .collect();
    (!said.is_empty()).then(|| said.join(" or "))
}

/// `said`, one or the other, of the structure in place `k`, which is named where there are several.
fn in_structure(trajectory: &Trajectory, k: usize, said: &[String]) -> String {
    let text = said.join(" or ");
    if trajectory.structures.len() < 2 {
        return text;
    }
    let name = language::quoted(&trajectory.structures[k].name);
    match said.len() {
        1 => format!("structure {name} and {text}"),
        _ => format!("structure {name} and ({text})"),
    }
}

/// What is selected once the residues of `atoms` are added to `selected` — a selection, and whether
/// each atom is in it — or, without `add`, taken from it. None if that is nothing.
pub fn changed(
    trajectory: &Trajectory,
    selected: Option<(&Selection, &[bool])>,
    atoms: &[u32],
    add: bool,
) -> Option<Selection> {
    let count = trajectory.elements.len();
    // The atoms that come and go together: a residue's, or each alone where a file names none.
    let groups: Vec<Range<usize>> = match trajectory.labels.len() == count {
        true => (trajectory.sites().into_iter())
            .map(|r| r.start as usize..r.end as usize)
            .collect(),
        false => (0..count).map(|i| i..i + 1).collect(),
    };
    let mut marked = selected.map_or_else(|| vec![false; count], |(_, atoms)| atoms.to_vec());
    let whole = groups.iter().all(|g| {
        let first = marked[g.start];
        marked[g.clone()].iter().all(|&m| m == first)
    });
    let text = if whole {
        for &atom in atoms {
            let at = groups.partition_point(|g| g.end <= atom as usize);
            marked[groups[at].clone()].fill(add);
        }
        let firsts = groups.iter().filter(|g| marked[g.start]);
        let firsts: Vec<u32> = firsts.map(|g| g.start as u32).collect();
        of_residues(trajectory, &firsts)?
    } else {
        // Some of a residue's atoms, as `atom CA` has: said as it was, with the rest after it.
        let (said, _) = selected?;
        let Some(those) = of_residues(trajectory, atoms) else {
            return Some(said.clone());
        };
        let join = if add { "or" } else { "and not" };
        format!("({}) {join} ({those})", said.text())
    };
    let parsed = Selection::parse(&text);
    Some(parsed.expect("what is written of residues is read again"))
}

/// The selection of the residues `atoms` are in, as someone would write it: `chain A and 40-42, 45
/// or chain B and 7`. What clicks in the molecule or the sequence say. In a file that names no
/// residues, the atoms: `#1, 7`. Of several structures, with which: `structure 4hhb and chain A and
/// 40`. None for no atoms.
pub fn of_residues(trajectory: &Trajectory, atoms: &[u32]) -> Option<String> {
    let mut atoms = atoms.to_vec();
    atoms.sort_unstable();
    atoms.dedup();
    let of = |atom: &u32| trajectory.structure_of(*atom as usize);
    let of_structure = |own: &[u32]| {
        let said = residues_of_one(trajectory, own);
        in_structure(trajectory, of(&own[0]), &said)
    };
    let said: Vec<String> = atoms
        .chunk_by(|a, b| of(a) == of(b))
        .map(of_structure)
        .collect();
    (!said.is_empty()).then(|| said.join(" or "))
}

/// The selection of atom `atom` alone: by its residue and its name, `chain A and 87 and atom NE2`, so
/// that it is found again in another version of the file; by its number where that is not enough.
pub fn of_atom(trajectory: &Trajectory, polymer: &Polymer, atom: u32) -> Selection {
    let i = atom as usize;
    let [residue] = &residues_of_one(trajectory, &[atom])[..] else {
        unreachable!("one atom is in one residue");
    };
    let number = format!("#{}", trajectory.number_of(i));
    let chain = trajectory.labels.get(i).filter(|l| !l.chain.is_empty());
    let chain = chain.map(|l| format!("chain {} and ", language::quoted(&l.chain)));
    let name = trajectory.labels.get(i).filter(|l| !l.name.is_empty());
    let name = name.map(|l| {
        // (its conformation's letter too, so that it is this one with every one of them read)
        let letter = l.alternate.map(|letter| format!(" and alt {letter}"));
        let letter = letter.unwrap_or_default();
        format!("{residue} and atom {}{letter}", language::quoted(&l.name))
    });
    let ways = name.into_iter().chain([
        number.clone(),
        format!("{}{number}", chain.unwrap_or_default()),
    ]);
    let structure = trajectory.structure_of(i);
    let ways = ways.map(|said| in_structure(trajectory, structure, &[said]));
    let ways: Vec<Selection> = ways
        .filter_map(|said| Selection::parse(&said).ok())
        .collect();
    let is_it_alone = |of: &&Selection| {
        let found = of.atoms(trajectory, polymer, 0);
        found.is_ok_and(|atoms| atoms[i] && atoms.iter().filter(|&&a| a).count() == 1)
    };
    let last = ways.last().expect("a number is a selection");
    ways.iter().find(is_it_alone).unwrap_or(last).clone()
}

/// The residues `atoms` are in, in their order and of one structure: a text for each chain.
fn residues_of_one(trajectory: &Trajectory, atoms: &[u32]) -> Vec<String> {
    let label = trajectory.labels.get(atoms[0] as usize);
    if label.is_none_or(AtomLabel::is_blank) {
        let mut numbers: Vec<usize> = atoms
            .iter()
            .map(|&a| trajectory.number_of(a as usize))
            .collect();
        numbers.sort_unstable();
        numbers.dedup();
        return vec![format!("#{}", runs(&numbers))];
    }
    let wanted = |r: &Range<u32>| {
        let at = atoms.partition_point(|&a| a < r.start);
        atoms.get(at).is_some_and(|a| r.contains(a))
    };
    // Each chain in the order it is met, with its residues in theirs: a run of residues one after
    // another in the file is written as its ends if the numbers between say no other.
    // (two residues in one place, of two conformations, are one to its number)
    let mut chains: Vec<(&str, Vec<(usize, &str)>)> = Vec::new();
    for (place, range) in trajectory.sites().into_iter().enumerate() {
        if wanted(&range) {
            let label = &trajectory.labels[range.start as usize];
            let of_chain = match chains.iter_mut().find(|(c, _)| label.chain == *c) {
                Some((_, residues)) => residues,
                None => {
                    chains.push((&label.chain, Vec::new()));
                    &mut chains.last_mut().expect("just pushed").1
                }
            };
            of_chain.push((place, &label.number));
        }
    }
    let said = chains.into_iter().map(|(chain, residues)| {
        let mut spans: Vec<(usize, &str, usize, &str)> = Vec::new();
        for (place, number) in residues {
            let rises = |from: &str| {
                let ends = (Number::parse(from), Number::parse(number));
                matches!(ends, (Some(a), Some(b)) if a < b && b.0 - a.0 <= 1)
            };
            match spans.last_mut() {
                Some((_, _, end, last)) if *end + 1 == place && rises(last) => {
                    (*end, *last) = (place, number);
                }
                _ => spans.push((place, number, place, number)),
            }
        }
        let spans: Vec<String> = spans
            .into_iter()
            .map(|(_, first, _, last)| match first == last {
                true => first.to_string(),
                false => format!("{first}-{last}"),
            })
            .collect();
        format!("chain {} and {}", language::quoted(chain), spans.join(", "))
    });
    said.collect()
}

/// `1, 3-5` for 1, 3, 4, 5.
fn runs(numbers: &[usize]) -> String {
    let mut spans: Vec<(usize, usize)> = Vec::new();
    for &n in numbers {
        match spans.last_mut() {
            Some((_, end)) if *end + 1 == n => *end = n,
            _ => spans.push((n, n)),
        }
    }
    let said = spans.into_iter().map(|(a, b)| match a == b {
        true => a.to_string(),
        false => format!("{a}-{b}"),
    });
    said.collect::<Vec<_>>().join(", ")
}
