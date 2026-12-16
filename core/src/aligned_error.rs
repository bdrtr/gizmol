//! How far a prediction of AlphaFold's trusts where its parts lie to one another: its predicted aligned
//! error (PAE).
//!
//! For every two residues it is how far, in Å, the one is expected to be from where it truly is, once the
//! prediction is laid on the truth by the other. Small numbers among the residues of a domain say that the
//! domain is right; small ones between two domains, that they lie as drawn. Where those are large, how the
//! two lie says nothing, however sure each is of itself.
//!
//! Read as [AlphaFold's database](https://alphafold.ebi.ac.uk) has it, as ColabFold writes it and as
//! AlphaFold 3 does, whose tokens are residues, or the atoms of a ligand. The last says which residue each
//! is of; of the others they are the amino acids, in order.

use std::collections::HashMap;
use std::ops::Range;
use std::path::{Path, PathBuf};

use serde::Deserialize;

use crate::files;
use crate::model::AtomLabel;
use crate::polymer::Polymer;
use crate::Trajectory;

/// The error that the last colour is for, Å: the most AlphaFold ever says.
pub const MOST: f32 = 31.75;

/// The colours, sRGB 0–1, from no error to [`MOST`], in even steps: dark where it is sure, as in
/// AlphaFold's database, and each lighter than the one before to every eye.
const SCALE: [[f32; 3]; 5] = [
    [0.000, 0.235, 0.075],
    [0.075, 0.455, 0.200],
    [0.380, 0.680, 0.410],
    [0.715, 0.875, 0.705],
    [1.000, 1.000, 1.000],
];

/// The predicted aligned error of a prediction.
#[doc(alias("PAE", "predicted aligned error", "predicted_aligned_error"))]
#[derive(Clone, Debug, PartialEq)]
pub struct AlignedError {
    /// How many residues, or tokens, it has.
    count: usize,
    /// Row after row: those of the first row are of each residue, once laid by the first.
    errors: Vec<f32>,
    /// The chain and the number of the residue that each token is of, where the file says.
    tokens: Vec<(String, String)>,
}

/// What the file has, by any of its writers.
#[derive(Default, Deserialize)]
struct Written {
    #[serde(alias = "pae")]
    predicted_aligned_error: Option<Vec<Vec<f32>>>,
    /// As the database had it until 2022: a list of pairs, numbered from 1.
    residue1: Option<Vec<usize>>,
    residue2: Option<Vec<usize>>,
    distance: Option<Vec<f32>>,
    token_chain_ids: Option<Vec<String>>,
    token_res_ids: Option<Vec<i64>>,
}

impl AlignedError {
    /// Reads the file at `path`, or says why it is none.
    pub fn read(path: &Path) -> Result<AlignedError, String> {
        let bytes = files::read(path).map_err(|e| e.to_string());
        let read = bytes.and_then(|bytes| AlignedError::of(&bytes));
        read.map_err(|why| format!("{}: {why}", path.display()))
    }

    /// What the JSON `bytes` have.
    fn of(bytes: &[u8]) -> Result<AlignedError, String> {
        let not_json = |e: serde_json::Error| format!("not a predicted aligned error: {e}");
        let is_list = bytes.iter().find(|b| !b.is_ascii_whitespace()) == Some(&b'[');
        let written: Written = match is_list {
            true => {
                let each: Vec<Written> = serde_json::from_slice(bytes).map_err(not_json)?;
                each.into_iter().next().unwrap_or_default()
            }
            false => serde_json::from_slice(bytes).map_err(not_json)?,
        };
        let (count, errors) = match written {
            Written {
                predicted_aligned_error: Some(ref rows),
                ..
            } => {
                let count = rows.len();
                if let Some(k) = rows.iter().position(|row| row.len() != count) {
                    let has = rows[k].len();
                    return Err(format!("row {} has {has} errors, not {count}", k + 1));
                }
                (count, rows.concat())
            }
            Written {
                residue1: Some(ref by),
                residue2: Some(ref of),
                distance: Some(ref errors),
                ..
            } => listed(by, of, errors)?,
            _ => return Err("it has no predicted aligned error".into()),
        };
        if count == 0 {
            return Err("its predicted aligned error is empty".into());
        }
        if errors.iter().any(|e| !e.is_finite() || *e < 0.0) {
            return Err("it has an error that is no distance".into());
        }
        let tokens = match (written.token_chain_ids, written.token_res_ids) {
            (Some(chains), Some(numbers)) => {
                if (chains.len(), numbers.len()) != (count, count) {
                    return Err(format!(
                        "it does not say what each of its {count} rows is of"
                    ));
                }
                let numbers = numbers.iter().map(i64::to_string);
                chains.into_iter().zip(numbers).collect()
            }
            _ => Vec::new(),
        };
        Ok(AlignedError {
            count,
            errors,
            tokens,
        })
    }

    /// How many residues, or tokens, it has.
    pub fn count(&self) -> usize {
        self.count
    }

    /// How far residue `of` is expected to be from where it is, once laid by residue `by`, Å.
    pub fn at(&self, by: usize, of: usize) -> f32 {
        self.errors[by * self.count + of]
    }

    /// The mean error of the residues `of`, laid by each of `by`, Å; none where either is empty.
    pub fn mean(&self, by: Range<usize>, of: Range<usize>) -> Option<f64> {
        let pairs = by.len() * of.len();
        let row = |k: usize| &self.errors[k * self.count..][of.clone()];
        let sum: f64 = by.flat_map(row).map(|&error| f64::from(error)).sum();
        (pairs > 0).then(|| sum / pairs as f64)
    }

    /// The atom of `trajectory` that stands for each residue, or token: of those in `atoms`, which are a
    /// structure's, and by whose `polymer` it is the alpha carbon. Or why it is not of that structure.
    pub fn fit(
        &self,
        trajectory: &Trajectory,
        polymer: &Polymer,
        atoms: Range<u32>,
    ) -> Result<Vec<u32>, String> {
        let is_its = |range: &Range<u32>| atoms.contains(&range.start);
        if self.tokens.is_empty() {
            let amino = polymer.backbones.iter().flat_map(|b| &b.residues);
            let mut amino: Vec<u32> = amino.filter(|r| is_its(&r.atoms)).map(|r| r.ca).collect();
            amino.sort_unstable();
            return match amino.len() == self.count {
                true => Ok(amino),
                false => Err(format!(
                    "the predicted aligned error is of {} residues, and it has {}",
                    self.count,
                    amino.len()
                )),
            };
        }
        let traces: HashMap<u32, u32> = (polymer.monomers().filter(|(range, _)| is_its(range)))
            .map(|(range, trace)| (range.start, trace))
            .collect();
        let mut named = HashMap::new();
        for range in trajectory.residues().filter(is_its) {
            let label: &AtomLabel = &trajectory.labels[range.start as usize];
            let atom = traces.get(&range.start).copied().unwrap_or(range.start);
            let name = (label.chain.as_str(), label.number.as_str());
            named.entry(name).or_insert(atom);
        }
        let of = |(chain, number): &(String, String)| {
            let atom = named.get(&(chain.as_str(), number.as_str())).copied();
            atom.ok_or_else(|| {
                format!("the predicted aligned error is also of residue {number} of chain {chain}, which it has not")
            })
        };
        self.tokens.iter().map(of).collect()
    }

    /// Where one chain ends and the next begins: the places of the first residue of each but the first,
    /// the residues being at `atoms` of `trajectory` ([`fit`](Self::fit)).
    pub fn bounds(trajectory: &Trajectory, atoms: &[u32]) -> Vec<usize> {
        let chain = |k: usize| trajectory.chain_of(atoms[k] as usize);
        let is_another = |&k: &usize| chain(k - 1) != chain(k);
        (1..atoms.len()).filter(is_another).collect()
    }

    /// It as a picture, `side` pixels wide and high, sRGB with no transparency: laid by the first residue
    /// along the top, and the first residue's down the left. Where there are more residues than pixels,
    /// one is of their mean.
    pub fn picture(&self, side: usize) -> Vec<u8> {
        let cells: Vec<Range<usize>> = (0..side)
            .map(|k| {
                let from = k * self.count / side;
                from..((k + 1) * self.count / side).max(from + 1)
            })
            .collect();
        let mut picture = Vec::with_capacity(side * side * 4);
        for by in &cells {
            for of in &cells {
                let mean = self.mean(by.clone(), of.clone()).unwrap_or_default();
                let colour = colour(mean as f32);
                picture.extend(colour.map(|c| (c * 255.0).round() as u8));
                picture.push(255);
            }
        }
        picture
    }
}

/// The colour of an `error`, sRGB 0–1.
pub fn colour(error: f32) -> [f32; 3] {
    let last = (SCALE.len() - 1) as f32;
    crate::colour::between(&SCALE, (error / MOST).clamp(0.0, 1.0) * last)
}

/// How many residues the pairs `by` and `of` are of, and their `errors`, row after row.
fn listed(by: &[usize], of: &[usize], errors: &[f32]) -> Result<(usize, Vec<f32>), String> {
    let count = by.iter().copied().max().unwrap_or(0);
    let is_whole = by.len() == of.len() && by.len() == errors.len();
    if !is_whole || count.checked_mul(count) != Some(errors.len()) {
        return Err(format!("it has not every two of its {count} residues once"));
    }
    let mut rows = vec![f32::NAN; errors.len()];
    for ((&by, &of), &error) in by.iter().zip(of).zip(errors) {
        if !(1..=count).contains(&by) || !(1..=count).contains(&of) {
            return Err(format!("it has an error of residue {of} by residue {by}"));
        }
        rows[(by - 1) * count + of - 1] = error;
    }
    Ok((count, rows))
}

/// What the file with the predicted aligned error of the structure at `path` is called beside it, as its
/// maker names the two: the likeliest first.
pub fn beside(path: &Path) -> Vec<PathBuf> {
    let Some(name) = path.file_name().and_then(|name| name.to_str()) else {
        return Vec::new();
    };
    let name = name.strip_suffix(".gz").unwrap_or(name);
    let stem = name.rsplit_once('.').map_or(name, |(stem, _)| stem);
    let mut names = Vec::new();
    // AlphaFold's database: AF-P69905-F1-model_v6.cif.
    if let Some((of, version)) = stem.rsplit_once("-model_v") {
        names.push(format!("{of}-predicted_aligned_error_v{version}.json"));
    }
    // ColabFold: X_unrelaxed_rank_001_….pdb, X_relaxed_rank_001_….pdb.
    for made in ["_unrelaxed_", "_relaxed_"] {
        if let Some((of, which)) = stem.split_once(made) {
            names.push(format!("{of}_scores_{which}.json"));
        }
    }
    // AlphaFold's server, fold_X_model_0.cif, and AlphaFold 3 itself, X_model.cif.
    if let Some((of, which)) = stem.rsplit_once("_model_") {
        names.push(format!("{of}_full_data_{which}.json"));
    }
    if let Some(of) = stem.strip_suffix("_model") {
        names.push(format!("{of}_confidences.json"));
    }
    names.into_iter().map(|n| path.with_file_name(n)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn of(text: &str) -> Result<AlignedError, String> {
        AlignedError::of(text.as_bytes())
    }

    #[test]
    fn every_maker_s_file_is_read_the_same() {
        // The first residue's row is what the others are, laid by it.
        let database = of(
            r#"[{"predicted_aligned_error":[[0,5,30],[6,0,29],[28,27,0.5]],
            "max_predicted_aligned_error":31.75}]"#,
        )
        .expect("the database's");
        assert_eq!(database.count(), 3);
        assert_eq!((database.at(0, 2), database.at(2, 0)), (30.0, 28.0));
        let colabfold = of(
            r#"{"plddt":[90.1,80.2,70.3],"max_pae":30,"pae":[[0,5,30],[6,0,29],[28,27,0.5]],
            "ptm":0.5}"#,
        );
        assert_eq!(colabfold.as_ref(), Ok(&database));
        let first = of(
            r#"[{"residue1":[1,1,1,2,2,2,3,3,3],"residue2":[1,2,3,1,2,3,1,2,3],
            "distance":[0,5,30,6,0,29,28,27,0.5],"max_predicted_aligned_error":31.75}]"#,
        );
        assert_eq!(first.as_ref(), Ok(&database));
        let third = of(r#"{"atom_chain_ids":["A","A","B"],"atom_plddts":[90,80,70],
            "pae":[[0,5,30],[6,0,29],[28,27,0.5]],
            "token_chain_ids":["A","A","B"],"token_res_ids":[1,2,1]}"#)
        .expect("AlphaFold 3's");
        assert_eq!(third.errors, database.errors);
        assert_eq!(third.tokens[2], ("B".into(), "1".into()));
    }

    #[test]
    fn what_is_wrong_with_a_file_is_said() {
        for (text, why) in [
            ("<html>", "not a predicted aligned error"),
            ("[]", "has no predicted aligned error"),
            (r#"{"plddt":[1,2]}"#, "has no predicted aligned error"),
            (r#"{"pae":[]}"#, "empty"),
            (r#"{"pae":[[0,1],[2]]}"#, "row 2 has 1 errors, not 2"),
            (r#"{"pae":[[0,-1],[2,0]]}"#, "no distance"),
            (
                r#"[{"residue1":[1,1],"residue2":[1,2],"distance":[0,1]}]"#,
                "1 residues once",
            ),
            (
                r#"[{"residue1":[1,1,2,2],"residue2":[1,2,1,1],"distance":[0,1,1,0]}]"#,
                "no distance",
            ),
            (
                r#"{"pae":[[0]],"token_chain_ids":["A","B"],"token_res_ids":[1]}"#,
                "what each of its 1 rows",
            ),
        ] {
            let said = of(text).expect_err(text);
            assert!(said.contains(why), "{text}: {said}");
        }
    }

    #[test]
    fn its_residues_are_found_in_the_structure_or_it_is_not_of_it() {
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/1crn.pdb");
        let crambin = crate::read(Path::new(path)).expect("it is read");
        let polymer = Polymer::of(&crambin);
        let all = 0..crambin.elements.len() as u32;
        let even = |count: usize| AlignedError {
            count,
            errors: vec![1.0; count * count],
            tokens: Vec::new(),
        };
        let atoms = even(46).fit(&crambin, &polymer, all.clone());
        let atoms = atoms.expect("as many");
        let label = |atom: u32| &crambin.labels[atom as usize];
        assert!(atoms.iter().all(|&atom| label(atom).name == "CA"));
        assert_eq!(label(atoms[29]).number, "30");
        assert!(AlignedError::bounds(&crambin, &atoms).is_empty());
        let other = even(45).fit(&crambin, &polymer, all.clone());
        assert!(other.is_err_and(|why| why.contains("45 residues, and it has 46")));

        let of = |numbers: [&str; 2]| AlignedError {
            tokens: numbers.map(|n| ("A".into(), n.into())).to_vec(),
            ..even(2)
        };
        let found = of(["7", "9"]).fit(&crambin, &polymer, all.clone());
        assert_eq!(found, Ok(vec![atoms[6], atoms[8]]));
        let other = of(["7", "47"]).fit(&crambin, &polymer, all);
        assert!(other.is_err_and(|why| why.contains("residue 47 of chain A")));
    }

    #[test]
    fn a_rectangle_has_its_mean_and_a_picture_every_residue() {
        let error = of(r#"{"pae":[[0,5,30],[6,0,29],[28,27,0.5]]}"#).expect("it is read");
        assert_eq!(error.mean(0..2, 2..3), Some(29.5));
        assert_eq!(error.mean(2..3, 0..2), Some(27.5));
        assert_eq!(error.mean(0..0, 0..2), None);
        let sides = |side: usize| error.picture(side).len();
        assert_eq!((sides(1), sides(2), sides(7)), (4, 16, 196));
        // Two pixels to a residue: row 0, from the surest to the least.
        let picture = error.picture(6);
        let green = |x: usize, y: usize| picture[(y * 6 + x) * 4 + 1];
        assert_eq!([green(0, 0), green(1, 1)], [60, 60]);
        assert!(green(2, 0) < green(4, 0) && green(4, 0) > 240);
        assert!(green(0, 2) > green(2, 0), "its rows are down");
    }

    #[test]
    fn the_colours_grow_lighter_all_the_way() {
        let light = |[r, g, b]: [f32; 3]| 0.2126 * r + 0.7152 * g + 0.0722 * b;
        let each = (0..=32).map(|error| light(colour(error as f32)));
        let each: Vec<f32> = each.collect();
        assert!(each.windows(2).all(|pair| pair[1] >= pair[0]), "{each:?}");
        assert_eq!(colour(100.0), [1.0; 3]);
    }

    #[test]
    fn its_file_is_looked_for_beside_the_structure_s() {
        let of = |name: &str| beside(&Path::new("/runs").join(name));
        for (structure, errors) in [
            (
                "AF-P69905-F1-model_v6.cif",
                "AF-P69905-F1-predicted_aligned_error_v6.json",
            ),
            (
                "pair_unrelaxed_rank_001_alphafold2_multimer_v3_model_1_seed_000.pdb",
                "pair_scores_rank_001_alphafold2_multimer_v3_model_1_seed_000.json",
            ),
            ("fold_pair_model_0.cif", "fold_pair_full_data_0.json"),
            ("pair_model.cif", "pair_confidences.json"),
        ] {
            assert_eq!(of(structure)[0], Path::new("/runs").join(errors));
        }
        assert!(of("1crn.pdb").is_empty());
    }
}
