//! PDBx/mmCIF: the wwPDB's archive format since 2014, and the only one for structures too large
//! for PDB's fixed columns. What is read:
//!
//! - `_atom_site`: the atoms. The element is `type_symbol` (its letters: some writers append a
//!   charge, `FE2+`), or, in a file that leaves it out, the first letter of `label_atom_id`; the
//!   position `Cartn_x`, `Cartn_y`, `Cartn_z`. Who the atom is: `auth_atom_id`, `auth_comp_id`,
//!   `auth_seq_id` with `pdbx_PDB_ins_code`, `auth_asym_id` — the authors' names and numbers, a
//!   PDB file's — each from its `label_` column where the file has no author's. Its B factor is
//!   `B_iso_or_equiv`, 0 where there is none; they are a predicted structure's confidence in a file
//!   whose `_ma_qa_metric` names pLDDT, as AlphaFold's do.
//! - Alternate locations (`label_alt_id`) and `occupancy`: of each residue the first listed is kept,
//!   or all are, as for PDB.
//! - `pdbx_PDB_model_num`: one frame per model, each holding the first model's atoms.
//! - `_struct_conn`: the bonds the file states — covalent links, disulfides, metal coordination —
//!   drawn with the ones distances show. Hydrogen bonds and mismatched base pairs are listed
//!   there too and are not bonds; nor is a link to an atom of another copy of the asymmetric unit
//!   (a symmetry other than `1_555`). Both are left out, as is a partner that names no atom read.
//! - `_chem_comp_bond`: the bonds of each kind of residue, double and triple ones as such
//!   (`value_order` `doub`, `trip`), between atoms it names (`comp_id`, `atom_id_1`, `atom_id_2`),
//!   given to every residue of that kind by its atoms' `label_comp_id` and `label_atom_id`. A
//!   ligand's single bonds are bonds whatever their length, as a PDB file's CONECT has them; a
//!   standard residue's are the ones distances show. The wwPDB's files list there
//!   every kind of residue in the entry, from the Chemical Component Dictionary. A file without
//!   the category has the standard residues' from [`crate::dictionary`], as a PDB file does.
//! - `_struct_conf` and `_struct_sheet_range`: the helices (`conf_type_id` `HELX…`) and strands
//!   (`STRN`, and every sheet range), from their first residue to their last: `beg_auth_asym_id`,
//!   `beg_auth_seq_id` and `pdbx_beg_PDB_ins_code`, then the same for `end` — the authors'
//!   numbers, as the atoms' labels have them, else the archive's. Turns are passed over, and so
//!   is a span whose ends are in two chains. A category written as one row of items, as a file
//!   with a single helix writes it, is read too.
//! - `_pdbx_struct_assembly`, `_pdbx_struct_assembly_gen` and `_pdbx_struct_oper_list`: the
//!   biological assemblies ([`crate::assembly`]) — each one's `id` and what it is, the chains it
//!   is made of (`label_asym_id`s) and the operations that place them.
//! - `_cell`: the crystal's unit cell, by its lengths and angles.
//! - `_struct.title`: the frames' comment.
//!
//! Only the first data block is read. A small-molecule CIF, whose atoms are in fractional
//! coordinates (`_atom_site_fract_x`), is refused by name: it is not read yet.

use std::collections::{HashMap, HashSet};
use std::ops::Range;

use super::cif::{Reader, Statement};
use super::common::{assemble, gather, stated_cell, symbol, Alternates, Model};
use super::rows::Rows;
use super::{error, ParseError};
use crate::assembly::{Assembly, Operation};
use crate::bonds::Order;
use crate::conformations::Conformations;
use crate::dictionary;
use crate::secondary::{Secondary, Span};
use crate::{AtomLabel, Element, Filling, Name, Trajectory, UnitCell};

/// The bonds of each kind of residue, a standard one's double and triple ones alone, by its name
/// and the name of the atom at one end: the other end's name, and the order where it is not single.
type Templates = HashMap<(Name, Name), Vec<(Name, Option<Order>)>>;

/// The `_struct_conn` types that are bonds.
const BOND_TYPES: [&str; 6] = [
    "covale",
    "covale_base",
    "covale_phosphate",
    "covale_sugar",
    "disulf",
    "metalc",
];

/// The categories that state helices and strands.
const CONF: &str = "_struct_conf";
const SHEET_RANGE: &str = "_struct_sheet_range";

/// The categories that state the biological assemblies: which there are, what each is made of, and
/// the operations that place it.
const ASSEMBLY: &str = "_pdbx_struct_assembly";
const ASSEMBLY_GEN: &str = "_pdbx_struct_assembly_gen";
const OPER: &str = "_pdbx_struct_oper_list";

/// The category that states the unit cell.
const CELL: &str = "_cell";

/// The small categories, each read into a [`Table`].
const TABLES: [&str; 6] = [CONF, SHEET_RANGE, ASSEMBLY, ASSEMBLY_GEN, OPER, CELL];

/// The category that states how a predicted structure's quality is measured (ModelCIF).
const METRIC: &str = "_ma_qa_metric";

/// How `_struct_conn` names a residue: chain (`label_asym_id`), kind (`label_comp_id`), its number
/// (`label_seq_id`, `.` for a ligand or a water), and the author's number (`auth_seq_id`, which
/// tells apart the sugars of one glycan, alike in the rest). Missing parts are empty.
type Residue = [Name; 4];

/// The same without the author's number, for a file that does not give it on both sides.
fn short([chain, kind, number, _]: Residue) -> [Name; 3] {
    [chain, kind, number]
}

/// An atom of the first model, as links and templates name it.
struct Known {
    /// Its residue, by its place in [`Atoms::residues`].
    residue: u32,
    /// Its name, `label_atom_id`.
    name: Name,
    /// The letter of its conformation, empty for none.
    letter: Name,
}

/// What `_atom_site` held, as it is read.
struct Atoms {
    models: Vec<Model>,
    model_names: Vec<Name>,
    alternates: Alternates<Name>,
    /// How many atoms the first model lists, those that are left out too.
    listed: u32,
    /// The first model's atoms.
    known: Vec<Known>,
    /// Their residues, as they were met, and the place of each.
    residues: Vec<Residue>,
    places: HashMap<Residue, u32>,
    /// The letters the atoms that have one were read under, as they were met: of the atom of a name
    /// in a residue.
    letters: HashMap<([Name; 3], Name), Vec<Name>>,
    has_auth_seq: bool,
    /// Each atom's chain as the archive names it, `label_asym_id`, in the first model: what the
    /// assemblies are stated in.
    chains: Vec<Name>,
}

/// One partner of a `_struct_conn` row.
struct Partner {
    residue: Residue,
    name: Name,
    alt: Option<Name>,
    /// Whether it is in the asymmetric unit drawn, and not a copy of it that symmetry makes.
    is_here: bool,
}

impl Atoms {
    fn new(conformations: Conformations) -> Atoms {
        Atoms {
            models: Vec::new(),
            model_names: Vec::new(),
            alternates: Alternates::new(conformations),
            listed: 0,
            known: Vec::new(),
            residues: Vec::new(),
            places: HashMap::new(),
            letters: HashMap::new(),
            has_auth_seq: false,
            chains: Vec::new(),
        }
    }

    /// Where each residue's atoms are, by its place in `residues` and sorted by that: mostly all in
    /// one run.
    fn runs(&self) -> Vec<(u32, Range<u32>)> {
        let mut runs: Vec<(u32, Range<u32>)> = Vec::new();
        for (i, atom) in (0..).zip(&self.known) {
            match runs.last_mut() {
                Some((residue, atoms)) if *residue == atom.residue => atoms.end = i + 1,
                _ => runs.push((atom.residue, i..i + 1)),
            }
        }
        runs.sort_by_key(|&(residue, _)| residue);
        runs
    }

    /// The bonds `templates` give each residue read, by its atoms' names, with their orders, sorted:
    /// in each conformation, its own atoms' and those with what is in one place alone. Atoms of one
    /// residue that have the same name and letter are passed over, as for links.
    fn template_bonds(&self, templates: &Templates) -> Vec<((u32, u32), Option<Order>)> {
        let mut bonds = Vec::new();
        if templates.is_empty() {
            return bonds;
        }
        // Of the residue in hand: the atom of each name and letter, `None` once two have them, and
        // the letters.
        let mut named: HashMap<(Name, Name), Option<u32>> = HashMap::new();
        let mut letters: Vec<Name> = Vec::new();
        for runs in self.runs().chunk_by(|(a, _), (b, _)| a == b) {
            named.clear();
            letters.clear();
            let atoms = || runs.iter().flat_map(|(_, atoms)| atoms.clone());
            for i in atoms() {
                let Known { name, letter, .. } = self.known[i as usize];
                let first = named.entry((name, letter));
                first.and_modify(|seen| *seen = None).or_insert(Some(i));
                if !letter.is_empty() && !letters.contains(&letter) {
                    letters.push(letter);
                }
            }
            let [_, kind, _, _] = self.residues[runs[0].0 as usize];
            for i in atoms() {
                let Known { name, letter, .. } = self.known[i as usize];
                let Some(others) = templates.get(&(kind, name)) else {
                    continue;
                };
                if named[&(name, letter)] != Some(i) {
                    continue;
                }
                let with = match letter.is_empty() {
                    true => letters.as_slice(),
                    false => std::slice::from_ref(&letter),
                };
                for &(other, order) in others {
                    for &letter in with.iter().chain([&Name::default()]) {
                        if let Some(&Some(j)) = named.get(&(other, letter)) {
                            if i != j {
                                bonds.push(((i.min(j), i.max(j)), order));
                            }
                        }
                    }
                }
            }
        }
        bonds.sort_by_key(|&(bond, _)| bond);
        bonds.dedup_by_key(|&mut (bond, _)| bond);
        bonds
    }

    /// The first model's next atom: of a residue, under a name, and the letter of its conformation.
    fn know(&mut self, [chain, kind, number, auth, name]: [Name; 5], letter: Name) {
        let residue = [chain, kind, number, auth];
        // (mostly the last one's)
        let last = self.known.last().map(|atom| atom.residue);
        let same = last.filter(|&last| self.residues[last as usize] == residue);
        let place = same.unwrap_or_else(|| {
            let next = self.residues.len() as u32;
            let place = *self.places.entry(residue).or_insert(next);
            if place == next {
                self.residues.push(residue);
            }
            place
        });
        if !letter.is_empty() {
            let letters = self.letters.entry((short(residue), name)).or_default();
            if !letters.contains(&letter) {
                letters.push(letter);
            }
        }
        self.known.push(Known {
            residue: place,
            name,
            letter,
        });
    }

    /// Has the conformations of each residue together ([`gather`]), and knows where each atom went.
    fn gather(&mut self) {
        let Some(order) = gather(&mut self.models) else {
            return;
        };
        let mut now = vec![0; order.len()];
        (0..).zip(&order).for_each(|(k, &i)| now[i as usize] = k);
        let mut known: Vec<(u32, Known)> = now.into_iter().zip(self.known.drain(..)).collect();
        known.sort_unstable_by_key(|&(now, _)| now);
        self.known = known.into_iter().map(|(_, atom)| atom).collect();
        self.chains = order.iter().map(|&i| self.chains[i as usize]).collect();
    }

    /// Whether atom `i` of the first model is of a residue of [`dictionary`]'s.
    fn is_standard(&self, i: u32) -> bool {
        let labels = self.models.first().map_or(&[][..], |m| &m.labels);
        let label = labels.get(i as usize);
        label.is_some_and(|l| dictionary::is_standard(&l.residue))
    }

    /// The bonds `links` state: between two atoms that were read, in the asymmetric unit drawn.
    fn linked(&self, links: &[[Partner; 2]]) -> Vec<(u32, u32)> {
        if links.is_empty() {
            return Vec::new();
        }
        let runs = self.runs();
        let atoms_of = |residue: u32| {
            let from = runs.partition_point(|&(r, _)| r < residue);
            let of_it = runs[from..].iter().take_while(move |&&(r, _)| r == residue);
            of_it.flat_map(|(_, atoms)| atoms.clone())
        };
        let mut alike: HashMap<[Name; 3], Vec<u32>> = HashMap::new();
        for (place, residue) in (0..).zip(&self.residues) {
            alike.entry(short(*residue)).or_default().push(place);
        }
        let index = |partner: &Partner| {
            let Partner { residue, name, .. } = *partner;
            let residues: &[u32] = match self.has_auth_seq && !residue[3].is_empty() {
                true => std::slice::from_ref(self.places.get(&residue)?),
                false => alike.get(&short(residue))?,
            };
            let named: Vec<u32> = residues
                .iter()
                .flat_map(|&residue| atoms_of(residue))
                .filter(|&i| self.known[i as usize].name == name)
                .collect();
            // One alone: a link naming one of two alike is not given to the other.
            let under = |letter: Name| {
                let mut of_it = named
                    .iter()
                    .filter(|&&i| self.known[i as usize].letter == letter);
                of_it.next().filter(|_| of_it.next().is_none()).copied()
            };
            // (one of a conformation that was left out is not the atom of that name that was read)
            under(Name::default()).or_else(|| match partner.alt {
                Some(letter) => under(letter),
                None => {
                    let letters = self.letters.get(&(short(residue), name))?;
                    letters.iter().find_map(|&letter| under(letter))
                }
            })
        };
        let here = links.iter().filter(|link| link.iter().all(|p| p.is_here));
        here.filter_map(|[a, b]| Some((index(a)?, index(b)?)))
            .collect()
    }
}

fn element(
    row: &impl Rows,
    type_symbol: Option<usize>,
    name: Option<usize>,
) -> Result<Element, ParseError> {
    if let Some(text) = type_symbol.and_then(|c| row.text(c)) {
        let letters = text.trim_end_matches(|c: char| !c.is_ascii_alphabetic());
        let refused = || format!("type_symbol `{text}` is not an element");
        return symbol(letters).ok_or_else(|| error(row.line(), refused()));
    }
    if let Some(text) = name.and_then(|c| row.text(c)) {
        let first = text.chars().find(|c| c.is_ascii_alphabetic());
        let refused = || format!("no element in the atom name `{text}`");
        return first
            .and_then(|c| symbol(&c.to_string()))
            .ok_or_else(|| error(row.line(), refused()));
    }
    Err(error(
        row.line(),
        "an atom with no type_symbol and no label_atom_id",
    ))
}

fn coordinate(row: &impl Rows, column: usize, item: &str) -> Result<f64, ParseError> {
    let value = row.number(column).filter(|v| v.is_finite());
    value.ok_or_else(|| {
        let said = row.said(column);
        error(row.line(), format!("{item} is `{said}`, not a coordinate"))
    })
}

fn read_atoms(rows: &mut impl Rows, atoms: &mut Atoms) -> Result<(), ParseError> {
    let axes = ["Cartn_x", "Cartn_y", "Cartn_z"];
    let [Some(x), Some(y), Some(z)] = axes.map(|item| rows.numbers(item)) else {
        let line = rows.line();
        // (why, if it has them and they cannot be read)
        rows.advance()?;
        return Err(error(
            line,
            "_atom_site has no Cartn_x, Cartn_y and Cartn_z columns",
        ));
    };
    let [b_factor, occupancy] = ["B_iso_or_equiv", "occupancy"].map(|item| rows.numbers(item));
    let mut col = |item: &str| rows.texts(item);
    let (type_symbol, name) = (col("type_symbol"), col("label_atom_id"));
    let alt = col("label_alt_id");
    let model = col("pdbx_PDB_model_num");
    let label_chain = col("label_asym_id");
    let label_kind = col("label_comp_id");
    let label_seq = col("label_seq_id");
    let auth_seq = col("auth_seq_id");
    let key_columns = [label_chain, label_kind, label_seq, auth_seq, name];
    atoms.has_auth_seq = auth_seq.is_some();
    // Who each atom is, as its authors numbered it (what a PDB file of the entry says), else as
    // the archive does.
    let auth_chain = col("auth_asym_id");
    let label_columns = [
        [col("auth_atom_id"), name],
        [col("auth_comp_id"), label_kind],
        [auth_seq, label_seq],
        [auth_chain, label_chain],
    ];
    let insertion = col("pdbx_PDB_ins_code");
    let residue_columns = [
        auth_chain.or(label_chain),
        auth_seq.or(label_seq),
        insertion,
    ];
    if type_symbol.is_none() && name.is_none() {
        let line = rows.line();
        rows.advance()?;
        return Err(error(
            line,
            "_atom_site has neither type_symbol nor label_atom_id: no elements",
        ));
    }

    let first_name = Name::new("1");
    while rows.advance()? {
        let row = &*rows;
        let get = |c: Option<usize>| c.and_then(|c| row.name(c));
        let number = |c: Option<usize>| c.and_then(|c| row.number(c));
        let letter = get(alt);
        let model_name = get(model).unwrap_or(first_name);
        let place = atoms.listed;
        let is_of_first = atoms.model_names.first().is_none_or(|m| *m == model_name);
        atoms.listed += u32::from(is_of_first);
        if let Some(letter) = letter {
            let residue = residue_columns.map(|c| get(c).unwrap_or_default());
            if !atoms.alternates.reads(residue, letter) {
                continue;
            }
        }
        let element = element(row, type_symbol, name)?;
        let mut position = [0.0; 3];
        for (k, c) in [x, y, z].into_iter().enumerate() {
            position[k] = coordinate(row, c, axes[k])?;
        }
        if atoms.model_names.last() != Some(&model_name) {
            if atoms.model_names.contains(&model_name) {
                return Err(error(
                    row.line(),
                    format!("model {model_name}'s atoms go on after another model's"),
                ));
            }
            atoms.model_names.push(model_name);
            atoms
                .models
                .push(Model::new(Some(model_name.to_string()), row.line()));
        }
        let first_model = atoms.models.len() == 1;
        let model = atoms
            .models
            .last_mut()
            .expect("a model was just found or made");
        if first_model {
            let part = |[auth, label]: [Option<usize>; 2]| get(auth).or_else(|| get(label));
            let [name, residue, number_of, chain] =
                label_columns.map(|columns| part(columns).unwrap_or_default());
            model.labels.push(AtomLabel {
                name,
                residue,
                number: match get(insertion) {
                    Some(code) => format!("{number_of}{code}").into(),
                    None => number_of,
                },
                chain,
                alternate: letter.and_then(|l| l.chars().next()),
            });
            let b = number(b_factor).map(|b| b as f32);
            model
                .b_factors
                .push(b.filter(|b| b.is_finite()).unwrap_or(0.0));
            let occupancy = number(occupancy).map(|o| o as f32);
            model.occupancies.push(occupancy.unwrap_or(1.0));
            model.places.push(place);
            let chain = get(label_chain).or_else(|| get(auth_chain));
            atoms.chains.push(chain.unwrap_or_default());
        }
        model.elements.push(element);
        model.positions.push(position);
        if first_model {
            let key = key_columns.map(|c| get(c).unwrap_or_default());
            atoms.know(key, letter.unwrap_or_default());
        }
    }
    Ok(())
}

fn read_links(rows: &mut impl Rows, links: &mut Vec<[Partner; 2]>) -> Result<(), ParseError> {
    let mut col = |item: String| rows.texts(&item);
    let kind = col("conn_type_id".into());
    let partner_columns = [1, 2].map(|p| {
        let residue = [
            col(format!("ptnr{p}_label_asym_id")),
            col(format!("ptnr{p}_label_comp_id")),
            col(format!("ptnr{p}_label_seq_id")),
            col(format!("ptnr{p}_auth_seq_id")),
        ];
        let name = col(format!("ptnr{p}_label_atom_id"));
        let alt = col(format!("pdbx_ptnr{p}_label_alt_id"));
        let symmetry = col(format!("ptnr{p}_symmetry"));
        (residue, name, alt, symmetry)
    });
    // Without a chain and an atom name a partner cannot be found: these rows only add bonds, so
    // the category is passed over.
    if partner_columns
        .iter()
        .any(|(residue, name, ..)| residue[0].is_none() || name.is_none())
    {
        return Ok(());
    }
    while rows.advance()? {
        let row = &*rows;
        let get = |c: Option<usize>| c.and_then(|c| row.name(c));
        if let Some(k) = kind.and_then(|c| row.text(c)) {
            if !BOND_TYPES.iter().any(|b| b.eq_ignore_ascii_case(k)) {
                continue;
            }
        }
        links.push(
            partner_columns.map(|(residue, name, alt, symmetry)| Partner {
                residue: residue.map(|c| get(c).unwrap_or_default()),
                name: get(name).unwrap_or_default(),
                alt: get(alt),
                is_here: get(symmetry).is_none_or(|s| s == "1_555"),
            }),
        );
    }
    Ok(())
}

/// The bonds of `_chem_comp_bond` that [`Templates`] hold.
fn read_templates(rows: &mut impl Rows, templates: &mut Templates) -> Result<(), ParseError> {
    let items = ["comp_id", "atom_id_1", "atom_id_2", "value_order"].map(|item| rows.texts(item));
    // Without these, no bond can be placed; they only add to the drawing, so the category is passed over.
    let [Some(residue), Some(one), Some(other), Some(order)] = items else {
        return Ok(());
    };
    while rows.advance()? {
        let order = match rows.text(order).map(str::to_ascii_lowercase).as_deref() {
            Some("doub") => Some(Order::Double),
            Some("trip") => Some(Order::Triple),
            Some("arom") => Some(Order::Aromatic),
            _ if rows.text(residue).is_some_and(dictionary::is_standard) => continue,
            _ => None,
        };
        let named = [residue, one, other].map(|c| rows.name(c));
        if let [Some(residue), Some(one), Some(other)] = named {
            templates
                .entry((residue, one))
                .or_default()
                .push((other, order));
        }
    }
    Ok(())
}

/// Whether a `_ma_qa_metric` category names pLDDT.
fn read_metrics(rows: &mut impl Rows) -> Result<bool, ParseError> {
    let names = ["name", "type"].map(|item| rows.texts(item));
    let mut found = false;
    while rows.advance()? {
        let mut named = names.into_iter().flatten().filter_map(|c| rows.text(c));
        found |= named.any(is_plddt);
    }
    Ok(found)
}

fn is_plddt(metric: &str) -> bool {
    metric.eq_ignore_ascii_case("pLDDT")
}

/// A small category read whole, its items looked up by name once the file has been read.
#[derive(Default)]
struct Table {
    /// The columns' names, lower case: `id`.
    items: Vec<String>,
    /// Each row's values, none where the file has none.
    rows: Vec<Vec<Option<String>>>,
}

impl Table {
    fn read(rows: &mut impl Rows) -> Result<Table, ParseError> {
        let mut table = Table::default();
        let mut columns = Vec::new();
        for item in rows.items() {
            if let Some(column) = rows.texts(&item) {
                columns.push(column);
                table.items.push(item);
            }
        }
        while rows.advance()? {
            let row = columns.iter().map(|&c| rows.text(c).map(String::from));
            table.rows.push(row.collect());
        }
        Ok(table)
    }

    /// Each row, as a look-up of its items by name.
    fn rows<'a>(&'a self) -> impl Iterator<Item = impl Fn(&str) -> Option<&'a str> + 'a> + 'a {
        self.rows.iter().map(|row| {
            |item: &str| {
                let is_it = |i: &String| i.eq_ignore_ascii_case(item);
                let at = self.items.iter().position(is_it)?;
                row.get(at)?.as_deref()
            }
        })
    }
}

/// A `_struct_conf` row's helix or strand, or a `_struct_sheet_range` row's strand; `get` reads the
/// row's items by name.
fn span<'a>(category: &str, get: impl Fn(&str) -> Option<&'a str>) -> Option<Span> {
    let kind = if category.eq_ignore_ascii_case(SHEET_RANGE) {
        Secondary::Sheet
    } else {
        let conf = get("conf_type_id")?.to_ascii_uppercase();
        if conf.starts_with("HELX") {
            Secondary::Helix
        } else if conf.starts_with("STRN") {
            Secondary::Sheet
        } else {
            return None;
        }
    };
    let end = |side: &str| -> Option<(String, String)> {
        let item = |name: &str| {
            get(&format!("{side}_auth_{name}")).or_else(|| get(&format!("{side}_label_{name}")))
        };
        let code = get(&format!("pdbx_{side}_PDB_ins_code")).unwrap_or("");
        Some((
            item("asym_id")?.to_string(),
            format!("{}{code}", item("seq_id")?),
        ))
    };
    let ((chain, first), (end_chain, last)) = (end("beg")?, end("end")?);
    (chain == end_chain).then_some(Span {
        structure: 0,
        kind,
        chain,
        first,
        last,
    })
}

/// The `_cell` row's unit cell, if it has the whole of one.
fn unit_cell<'a>(get: impl Fn(&str) -> Option<&'a str>) -> Option<UnitCell> {
    // (a number's uncertainty may follow it, in brackets)
    let number = |item: &str| get(item)?.split('(').next()?.parse::<f64>().ok();
    let sides = [
        number("length_a")?,
        number("length_b")?,
        number("length_c")?,
    ];
    let angles = ["angle_alpha", "angle_beta", "angle_gamma"].map(number);
    // (right angles where the file leaves them out, as the dictionary has it)
    let angles = angles.map(|angle| angle.unwrap_or(90.0));
    stated_cell(sides, angles).map(|cell| cell.filled(Filling::Crystal))
}

/// The assemblies the tables of [`ASSEMBLY`], [`ASSEMBLY_GEN`] and [`OPER`] state, of atoms whose
/// `label_asym_id`s are `chains`. One that cannot be made as stated — an operation the file does
/// not give, or no atoms — is left out: a part of a molecule would be taken for the whole.
fn assemblies([named, made_of, operations]: [&Table; 3], chains: &[Name]) -> Vec<Assembly> {
    let operations: HashMap<&str, Operation> = operations
        .rows()
        .filter_map(|get| Some((get("id")?, operation(&get)?)))
        .collect();
    let made = named.rows().filter_map(|get| {
        let name = get("id")?;
        // `dimeric`; for a virus, whose count says little, `complete icosahedral assembly`.
        let described = get("details").filter(|d| !d.ends_with("_defined_assembly"));
        let details = described.or_else(|| get("oligomeric_details"));
        let mut assembly = Assembly::new(name, details.unwrap_or(""));
        let parts = made_of
            .rows()
            .filter(|get| get("assembly_id") == Some(name));
        for get in parts {
            let listed = get("asym_id_list")?.split(',').map(|id| id.trim().into());
            let listed: HashSet<Name> = listed.collect();
            for operation in placed(get("oper_expression")?, &operations)? {
                assembly.add(operation, chains.len(), |i| listed.contains(&chains[i]));
            }
        }
        (assembly.atom_count() > 0).then_some(assembly)
    });
    made.collect()
}

/// A `_pdbx_struct_oper_list` row's operation.
fn operation<'a>(get: &impl Fn(&str) -> Option<&'a str>) -> Option<Operation> {
    let number = |item: String| get(&item)?.parse::<f64>().ok().filter(|v| v.is_finite());
    let mut operation = Operation::IDENTITY;
    let rows = operation
        .rotation
        .iter_mut()
        .zip(&mut operation.translation);
    for (i, (row, shift)) in rows.enumerate() {
        for (j, entry) in row.iter_mut().enumerate() {
            *entry = number(format!("matrix[{}][{}]", i + 1, j + 1))?;
        }
        *shift = number(format!("vector[{}]", i + 1))?;
    }
    Some(operation).filter(Operation::is_rigid)
}

/// The operations an `oper_expression` asks for: `1`, `1,2,5`, `(1-60)`, or groups one after
/// another, `(X0)(1-5,8)`, for every operation of the first after every one of the second. None
/// if it is not such an expression, names one there is not, or asks for more than
/// [`MOST_COPIES`].
fn placed(expression: &str, operations: &HashMap<&str, Operation>) -> Option<Vec<Operation>> {
    let expression: String = expression.split_whitespace().collect();
    let groups: Vec<&str> = match expression.strip_prefix('(') {
        Some(inner) => inner.strip_suffix(')')?.split(")(").collect(),
        None => vec![&expression],
    };
    let mut all = vec![Operation::IDENTITY];
    for group in groups {
        let mut of_group = Vec::new();
        for item in group.split(',') {
            if let Some(&operation) = operations.get(item) {
                of_group.push(operation);
                continue;
            }
            let (first, last) = item.split_once('-')?;
            let (first, last) = (first.parse::<u32>().ok()?, last.parse::<u32>().ok()?);
            if first > last || (last - first) as usize >= MOST_COPIES {
                return None;
            }
            for id in first..=last {
                of_group.push(*operations.get(id.to_string().as_str())?);
            }
        }
        if all.len() * of_group.len() > MOST_COPIES {
            return None;
        }
        let pairs = all.iter().flat_map(|a| of_group.iter().map(|b| a.after(b)));
        all = pairs.collect();
    }
    Some(all)
}

/// More copies than any entry asks for, by far: an expression wanting more is not believed.
const MOST_COPIES: usize = 100_000;

/// Reads an mmCIF file: its atoms, one frame per model, its `_struct_conn` bonds, the orders of
/// its residues' double and triple bonds, and its helices and strands. Of a residue in several
/// conformations, the first.
pub fn parse(text: &str) -> Result<Trajectory, ParseError> {
    read(text, Conformations::First)
}

/// The same with every conformation of its residues.
pub fn parse_all(text: &str) -> Result<Trajectory, ParseError> {
    read(text, Conformations::All)
}

fn read(text: &str, conformations: Conformations) -> Result<Trajectory, ParseError> {
    let mut reader = Reader::new(text);
    if !matches!(reader.statement(), Ok(Some(Statement::Data(_)))) {
        return Err(error(
            1,
            "not a CIF file: it does not begin with a data_ block",
        ));
    }
    let mut entry = Entry::new(conformations);
    while let Some(mut category) = reader.category()? {
        let mut tags = category.tags.iter();
        if tags.any(|t| t.text.eq_ignore_ascii_case("_atom_site_fract_x")) {
            return Err(error(
                category.tags[0].line,
                "a small-molecule CIF (fractional coordinates, _atom_site_fract_x): not read yet",
            ));
        }
        entry.take(category.name(), &mut category)?;
    }
    entry.finish()
}

/// An entry as its categories are read, in any order.
pub(super) struct Entry {
    title: String,
    atoms: Atoms,
    links: Vec<[Partner; 2]>,
    templates: Templates,
    confidence: bool,
    tables: [Table; TABLES.len()],
}

impl Entry {
    pub fn new(conformations: Conformations) -> Entry {
        Entry {
            title: String::new(),
            atoms: Atoms::new(conformations),
            links: Vec::new(),
            templates: Templates::new(),
            confidence: false,
            tables: Default::default(),
        }
    }

    /// Reads what `category` has, if that is of use.
    pub fn take(&mut self, category: &str, rows: &mut impl Rows) -> Result<(), ParseError> {
        let is = |name: &str| category.eq_ignore_ascii_case(name);
        if let Some(k) = TABLES.iter().position(|name| is(name)) {
            self.tables[k] = Table::read(rows)?;
        } else if is("_atom_site") {
            read_atoms(rows, &mut self.atoms)?;
        } else if is("_struct_conn") {
            read_links(rows, &mut self.links)?;
        } else if is("_chem_comp_bond") {
            read_templates(rows, &mut self.templates)?;
        } else if is(METRIC) {
            self.confidence |= read_metrics(rows)?;
        } else if is("_struct") {
            let title = rows.texts("title");
            if rows.advance()? {
                let words = title.and_then(|c| rows.text(c)).unwrap_or("");
                self.title = words.split_whitespace().collect::<Vec<_>>().join(" ");
            }
        }
        Ok(())
    }

    /// What it comes to once all of them have been read.
    pub fn finish(self) -> Result<Trajectory, ParseError> {
        let Entry {
            title,
            mut atoms,
            links,
            templates,
            confidence,
            tables,
        } = self;
        atoms.gather();
        let mut stated = atoms.linked(&links);
        let [conf, sheets, named, made_of, operations, cell] = &tables;
        let cell = cell.rows().next().and_then(unit_cell);
        atoms.models.iter_mut().for_each(|model| model.cell = cell);
        let spans = [(CONF, conf), (SHEET_RANGE, sheets)]
            .into_iter()
            .flat_map(|(category, table)| table.rows().filter_map(move |get| span(category, get)));
        let spans = spans.collect();
        let assemblies = assemblies([named, made_of, operations], &atoms.chains);
        let orders = atoms.template_bonds(&templates);
        let bonds = orders.iter().map(|&(bond, _)| bond);
        stated.extend(bonds.filter(|&(a, _)| !atoms.is_standard(a)));
        let alternates = atoms.alternates.count();
        let mut trajectory = assemble(atoms.models, &title, stated, spans, "_atom_site rows")?;
        let states_orders = templates
            .values()
            .flatten()
            .any(|(_, order)| order.is_some());
        trajectory.orders = match states_orders {
            true => orders
                .into_iter()
                .filter_map(|(bond, order)| Some((bond, order?)))
                .collect(),
            false => dictionary::orders(&trajectory.labels),
        };
        trajectory.confidence = confidence;
        trajectory.alternates = alternates;
        trajectory.assemblies = assemblies;
        Ok(trajectory)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn b_factors_are_read_and_a_prediction_s_are_its_confidence() {
        let t = parse(include_str!("../../tests/data/1crn.cif")).expect("crambin reads");
        assert_eq!((t.b_factors.len(), t.b_factors[0]), (327, 13.79));
        assert!(!t.confidence);
        let atoms = "loop_
_atom_site.type_symbol
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.B_iso_or_equiv
C 0 0 0 91.5
C 3 0 0 ?
";
        let of = |metric: &str| {
            let t = parse(&format!("data_x\n{metric}{atoms}")).expect("it reads");
            (t.b_factors, t.confidence)
        };
        assert_eq!(of(""), (vec![91.5, 0.0], false));
        // As AlphaFold's database writes it, and with a single metric written as items.
        let looped = "loop_
_ma_qa_metric.id
_ma_qa_metric.mode
_ma_qa_metric.name
1 global pLDDT
2 local pLDDT
";
        assert!(of(looped).1);
        assert!(of("_ma_qa_metric.id 1\n_ma_qa_metric.name pLDDT\n").1);
        assert!(!of("_ma_qa_metric.id 1\n_ma_qa_metric.name QMEANDisCo\n").1);
    }

    #[test]
    fn a_residue_modelled_under_a_second_letter_alone_is_read() {
        let atoms = "\
HETATM 1 C C1 A LIG B . 1 0 0 1 1
HETATM 2 C C1 B LIG B . 2 0 0 1 1
HETATM 3 C C1 B LIG C . 3 0 0 2 1
HETATM 4 C C2 B LIG C . 4 0 0 2 1
HETATM 5 C C2 A LIG C . 5 0 0 2 1
";
        let t = parse(&format!("data_x\n{ATOM_SITE}{atoms}")).expect("it reads");
        let xs: Vec<f64> = t.frames.at(0).positions.iter().map(|p| p[0]).collect();
        assert_eq!(xs, [1.0, 3.0, 4.0]);
    }

    #[test]
    fn a_ligand_s_bonds_are_the_file_s_whatever_their_length() {
        // 2.4 Å apart, which distances alone would not bond; glycine's are left to distances.
        let bonds = "loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
LIG C1 C2 sing
LIG C2 O1 doub
GLY N CA sing
GLY C O doub
";
        let atoms = "\
HETATM 1 C C1 . LIG B . 0 0 0 1 1
HETATM 2 C C2 . LIG B . 2.4 0 0 1 1
HETATM 3 O O1 . LIG B . 3.6 0 0 1 1
ATOM 4 N N . GLY A 1 9 0 0 2 1
ATOM 5 C CA . GLY A 1 11.4 0 0 2 1
ATOM 6 C C . GLY A 1 12.8 0 0 2 1
ATOM 7 O O . GLY A 1 14 0 0 2 1
";
        let t = parse(&format!("data_x\n{bonds}{ATOM_SITE}{atoms}")).expect("it reads");
        assert_eq!(t.bonds, [(0, 1), (1, 2)]);
        let double = Order::Double;
        assert_eq!(t.orders, [((1, 2), double), ((5, 6), double)].into());
        assert!(!crate::bonds::of(&t).contains(&(3, 4)));
    }

    #[test]
    fn a_category_of_one_row_is_read_as_its_items() {
        // As the archive writes a file's one link, and an ion's one atom.
        let looped = zinc_site();
        let (atoms, links) = looped
            .split_once("loop_\n_struct_conn.id")
            .expect("its links");
        let mut lines = links.lines().skip(1);
        let tags: Vec<&str> = lines.by_ref().take(15).collect();
        let one = lines.next().expect("its first link");
        let values = one.split_whitespace().skip(1);
        let items = tags
            .iter()
            .zip(values)
            .map(|(tag, value)| format!("{tag} {value}\n"));
        let items = format!(
            "{atoms}_struct_conn.id metalc1\n{}",
            items.collect::<String>()
        );
        assert_eq!(parse(&items).expect("it reads").bonds, [(2, 3)]);
        let items = "data_x
_atom_site.type_symbol ZN
_atom_site.label_atom_id ZN
_atom_site.Cartn_x 1.5
_atom_site.Cartn_y 0
_atom_site.Cartn_z -2
_cell.length_a 10
";
        let t = parse(items).expect("it reads");
        assert_eq!(t.frames.at(0).positions, [[1.5, 0.0, -2.0]]);
    }

    #[test]
    fn assemblies_from_their_three_categories() {
        // A loop of operations: two half turns and the identity, `P` a virus's own frame.
        let atoms = "loop_
_atom_site.type_symbol
_atom_site.label_asym_id
_atom_site.auth_asym_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
C A X 1 0 0
C B Y 2 0 0
ZN C X 3 0 0
";
        let row = |id: &str, x: i32, y: i32, shift: i32| {
            format!("{id} {x} 0 0 {shift} 0 {y} 0 0 0 0 {} 0\n", x * y)
        };
        let mut operations = String::from("loop_\n_pdbx_struct_oper_list.id\n");
        for i in 1..=3 {
            for j in 1..=3 {
                operations += &format!("_pdbx_struct_oper_list.matrix[{i}][{j}]\n");
            }
            operations += &format!("_pdbx_struct_oper_list.vector[{i}]\n");
        }
        operations += &[
            row("1", 1, 1, 0),
            row("2", -1, -1, 0),
            row("3", 1, -1, 0),
            row("P", 1, 1, 10),
            row("S", 2, 1, 0),
        ]
        .concat();
        let file = |named: &str, made_of: &str| {
            let t = parse(&format!("data_x\n{named}{made_of}{operations}{atoms}"));
            t.expect("it reads")
        };

        // Written as single rows: a dimer of chain A (the archive's name; the authors' is X) and
        // its zinc, C.
        let t = file(
            "_pdbx_struct_assembly.id 1
_pdbx_struct_assembly.details author_defined_assembly
_pdbx_struct_assembly.oligomeric_details dimeric
",
            "_pdbx_struct_assembly_gen.assembly_id 1
_pdbx_struct_assembly_gen.oper_expression 1,2
_pdbx_struct_assembly_gen.asym_id_list A,C
",
        );
        let [dimer] = &t.assemblies[..] else {
            panic!("{:?}", t.assemblies)
        };
        assert_eq!(
            (dimer.name.as_str(), dimer.details.as_str()),
            ("1", "dimeric")
        );
        let made = t.assembled(0);
        let xs: Vec<f64> = made.frames.at(0).positions.iter().map(|p| p[0]).collect();
        assert_eq!(xs, [1.0, 3.0, -1.0, -3.0]);
        let chains: Vec<&str> = made.labels.iter().map(|l| l.chain.as_str()).collect();
        assert_eq!(chains, ["X", "X", "X-2", "X-2"]);

        // As loops: a range and groups, the right-hand one first; one asking for an operation there
        // is not is left out, and so is one that is no expression, and one that stretches (S).
        let t = file(
            "loop_
_pdbx_struct_assembly.id
_pdbx_struct_assembly.details
_pdbx_struct_assembly.oligomeric_details
1 'complete icosahedral assembly' 60-meric
2 software_defined_assembly ?
3 ? ?
4 ? ?
5 ? ?
",
            "loop_
_pdbx_struct_assembly_gen.assembly_id
_pdbx_struct_assembly_gen.oper_expression
_pdbx_struct_assembly_gen.asym_id_list
1 (2)(P) B
2 '(1-3)' A
2 1 B
3 1-9 A
4 (1 A
5 S A
",
        );
        let names: Vec<&str> = t.assemblies.iter().map(|a| a.name.as_str()).collect();
        assert_eq!(names, ["1", "2"]);
        assert_eq!(t.assemblies[0].details, "complete icosahedral assembly");
        assert_eq!(t.assemblies[1].details, "");
        // Moved 10 along x, then turned half round about z.
        assert_eq!(t.assembled(0).frames.at(0).positions, [[-12.0, 0.0, 0.0]]);
        // The identity's part has both chains; the other two only A.
        assert_eq!(t.assembled(1).copied, [0, 1, 0, 0]);
    }

    #[test]
    fn helices_and_strands_from_a_loop_or_a_single_row() {
        let atom = "ATOM 1 C CA . GLY A 1 0 0 0 1 1\n";
        let span = |kind, chain: &str, first: &str, last: &str| Span {
            structure: 0,
            kind,
            chain: chain.into(),
            first: first.into(),
            last: last.into(),
        };
        // One helix, written as items: the authors' chain and numbers, an insertion code at its
        // end. Strands in a loop, the archive's numbers only; one spans two chains.
        let single = format!(
            "data_x
_struct_conf.conf_type_id HELX_P
_struct_conf.beg_label_asym_id A
_struct_conf.beg_label_seq_id 2
_struct_conf.beg_auth_asym_id B
_struct_conf.beg_auth_seq_id 12
_struct_conf.pdbx_beg_PDB_ins_code ?
_struct_conf.end_label_asym_id A
_struct_conf.end_label_seq_id 10
_struct_conf.end_auth_asym_id B
_struct_conf.end_auth_seq_id 20
_struct_conf.pdbx_end_PDB_ins_code A
loop_
_struct_sheet_range.sheet_id
_struct_sheet_range.beg_label_asym_id
_struct_sheet_range.beg_label_seq_id
_struct_sheet_range.end_label_asym_id
_struct_sheet_range.end_label_seq_id
S1 A 1 A 4
S1 A 5 C 9
{ATOM_SITE}{atom}"
        );
        let t = parse(&single).expect("it reads");
        assert_eq!(
            t.secondary,
            [
                span(Secondary::Helix, "B", "12", "20A"),
                span(Secondary::Sheet, "A", "1", "4")
            ]
        );
        // In a loop, a turn is passed over and a strand listed with the helices is one.
        let looped = format!(
            "data_x
loop_
_struct_conf.conf_type_id
_struct_conf.beg_auth_asym_id
_struct_conf.beg_auth_seq_id
_struct_conf.end_auth_asym_id
_struct_conf.end_auth_seq_id
HELX_RH_AL_P A 3 A 9
TURN_P A 10 A 12
STRN A 14 A 17
{ATOM_SITE}{atom}"
        );
        let t = parse(&looped).expect("it reads");
        assert_eq!(
            t.secondary,
            [
                span(Secondary::Helix, "A", "3", "9"),
                span(Secondary::Sheet, "A", "14", "17")
            ]
        );
    }

    const ATOM_SITE: &str = "\
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.auth_seq_id
_atom_site.pdbx_PDB_model_num
";

    /// A cysteine whose sulphur was modelled twice, a zinc beside it, and links to the zinc of
    /// every kind the reader must tell apart.
    fn zinc_site() -> String {
        format!(
            "data_TEST
_struct.title
;A cysteine
   and a zinc
;
{ATOM_SITE}ATOM   1 N  N   . CYS A 1 0.000 0.000 0.000 1 1
ATOM   2 C  CA  . CYS A 1 1.458 0.000 0.000 1 1
ATOM   3 S  SG  A CYS A 1 2.000 1.500 0.000 1 1
ATOM   4 S  SG  B CYS A 1 2.100 1.400 0.300 1 1
HETATM 5 ZN ZN  . ZN  B . 2.000 5.000 0.000 101 1
#
loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_comp_id
_struct_conn.ptnr1_label_seq_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.pdbx_ptnr1_label_alt_id
_struct_conn.ptnr1_auth_seq_id
_struct_conn.ptnr1_symmetry
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_comp_id
_struct_conn.ptnr2_label_seq_id
_struct_conn.ptnr2_label_atom_id
_struct_conn.pdbx_ptnr2_label_alt_id
_struct_conn.ptnr2_auth_seq_id
_struct_conn.ptnr2_symmetry
metalc1 metalc A CYS 1 SG A 1 1_555 B ZN . ZN ? 101 1_555
metalc2 metalc A CYS 1 SG B 1 1_555 B ZN . ZN ? 101 1_555
hydrog1 hydrog A CYS 1 N  ? 1 1_555 B ZN . ZN ? 101 1_555
covale1 covale A CYS 1 N  ? 1 1_555 B ZN . ZN ? 101 2_655
metalc3 metalc A CYS 1 CA ? 1 1_555 C HOH . O  ? 9 1_555
"
        )
    }

    #[test]
    fn atoms_the_first_alternate_location_the_title_and_the_bonds_stated() {
        let t = parse(&zinc_site()).unwrap();
        let symbols: Vec<&str> = t.elements.iter().map(|e| e.symbol()).collect();
        assert_eq!(symbols, ["N", "C", "S", "Zn"]);
        assert_eq!(t.frames.at(0).positions[2], [2.0, 1.5, 0.0]);
        assert_eq!(t.frames.at(0).comment, "A cysteine and a zinc");
        // Only metalc1: metalc2 is the other location, hydrog1 no bond, covale1 a symmetry mate,
        // metalc3 names a water that is not there.
        assert_eq!(t.bonds, [(2, 3)]);
        // With both locations, each's own.
        let t = parse_all(&zinc_site()).unwrap();
        assert_eq!((t.elements.len(), t.alternates), (5, 1));
        assert_eq!(t.bonds, [(2, 4), (3, 4)]);
    }

    #[test]
    fn a_ligand_s_bonds_are_of_each_of_its_conformations() {
        let bonds = "loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
LIG C1 C2 sing
LIG C2 O1 doub
LIG O1 C3 sing
";
        let atoms = "\
HETATM 1 C C1 . LIG B . 0 0 0 1 1
HETATM 2 C C2 A LIG B . 2.4 0 0 1 1
HETATM 3 C C2 B LIG B . 0 2.4 0 1 1
HETATM 4 O O1 A LIG B . 4.8 0 0 1 1
HETATM 5 O O1 B LIG B . 0 4.8 0 1 1
HETATM 6 C C3 . LIG B . 4.8 4.8 0 1 1
";
        let t = parse_all(&format!("data_x\n{bonds}{ATOM_SITE}{atoms}")).expect("it reads");
        let all = [(0, 1), (0, 2), (1, 3), (2, 4), (3, 5), (4, 5)];
        assert_eq!(t.bonds, all);
        let double: Vec<(u32, u32)> = t.orders.keys().copied().collect();
        assert_eq!(double, [(1, 3), (2, 4)]);
    }

    #[test]
    fn models_are_frames() {
        let rows = "\
ATOM 1 O O . HOH A . 0.0 0.0 0.0 1 1
ATOM 2 H H1 . HOH A . 0.96 0.0 0.0 1 1
ATOM 3 O O . HOH A . 0.5 0.0 0.0 1 2
ATOM 4 H H1 . HOH A . 1.46 0.0 0.0 1 2
";
        let t = parse(&format!("data_x\n{ATOM_SITE}{rows}")).unwrap();
        assert_eq!(t.frames.count(), 2);
        assert_eq!(t.frames.at(1).comment, "model 2");
        assert_eq!(t.frames.at(1).positions[1], [1.46, 0.0, 0.0]);

        let other = rows.replace("ATOM 4 H H1", "ATOM 4 F F1");
        let e = parse(&format!("data_x\n{ATOM_SITE}{other}")).unwrap_err();
        assert_eq!(
            (e.line, e.message.as_str()),
            (18, "atom 2 of model 2 is F and H in the first model")
        );
        let resumed = format!("{rows}ATOM 5 O O . HOH A . 0.0 0.0 0.0 1 1\n");
        let e = parse(&format!("data_x\n{ATOM_SITE}{resumed}")).unwrap_err();
        assert_eq!(
            (e.line, e.message.as_str()),
            (20, "model 1's atoms go on after another model's")
        );
    }

    #[test]
    fn the_unit_cell_is_the_crystal_s() {
        let cell = |items: &str| {
            let row = "ATOM 1 O O . HOH A . 0.0 0.0 0.0 1 1\n";
            let text = format!("data_x\n{items}\n#\n{ATOM_SITE}{row}");
            parse(&text).expect("it reads").frames.first().cell
        };
        let sides = "_cell.length_a 40.960\n_cell.length_b 18.650(3)\n_cell.length_c 22.520\n";
        let found = cell(&format!("{sides}_cell.angle_beta 90.77")).expect("a cell");
        assert_eq!(found.filling, Filling::Crystal);
        let stated = UnitCell::of_sides([40.96, 18.65, 22.52], [90.0, 90.77, 90.0]);
        assert_eq!(Some(found.edges), stated.map(|cell| cell.edges));
        assert_eq!(
            cell("_cell.length_a ?\n_cell.length_b ?\n_cell.length_c ?"),
            None
        );
    }

    #[test]
    fn who_each_atom_is_the_authors_names_first() {
        // Only label_ columns: the archive's names. With auth_ columns and an insertion code, the
        // authors' — where a row leaves one out (`?`), the label_ value stands in.
        let t = parse(&format!(
            "data_x\n{ATOM_SITE}ATOM 1 O OG1 . THR A 12 0.0 0.0 0.0 12 1\n"
        ))
        .unwrap();
        assert_eq!(t.labels[0].to_string(), "OG1 THR 12 A");
        let authors = "\
loop_
_atom_site.group_PDB
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.auth_atom_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
ATOM O OG1 THR C 40 OG1 THR B 52 A 0.0 0.0 0.0
HETATM O O HOH D . ? HOH ? 301 ? 3.0 0.0 0.0
";
        let t = parse(&format!("data_x\n{authors}")).unwrap();
        let labels: Vec<String> = t.labels.iter().map(|l| l.to_string()).collect();
        assert_eq!(labels, ["OG1 THR 52A B", "O HOH 301 D"]);
    }

    #[test]
    fn a_charge_after_the_symbol_is_not_part_of_it() {
        let row = "HETATM 1 FE2+ FE . HEM C . 1.0 2.0 3.0 1 1\n";
        let t = parse(&format!("data_x\n{ATOM_SITE}{row}")).unwrap();
        assert_eq!(t.elements[0].symbol(), "Fe");
    }

    #[test]
    fn errors_name_the_line() {
        let bad_x = "ATOM 1 C CA . GLY A 1 1.0x 2.0 3.0 1 1\n";
        let e = parse(&format!("data_x\n{ATOM_SITE}{bad_x}")).unwrap_err();
        assert_eq!(
            (e.line, e.message.as_str()),
            (16, "Cartn_x is `1.0x`, not a coordinate")
        );

        let bad_symbol = "ATOM 1 Qq CA . GLY A 1 1.0 2.0 3.0 1 1\n";
        let e = parse(&format!("data_x\n{ATOM_SITE}{bad_symbol}")).unwrap_err();
        assert_eq!(e.message, "type_symbol `Qq` is not an element");

        let e = parse("data_x\nloop_\n_atom_site.id\n_atom_site.type_symbol\n1 C\n").unwrap_err();
        assert_eq!(
            (e.line, e.message.as_str()),
            (3, "_atom_site has no Cartn_x, Cartn_y and Cartn_z columns")
        );

        let small = "data_salt\nloop_\n_atom_site_label\n_atom_site_fract_x\nNa1 0.0\n";
        assert!(parse(small)
            .unwrap_err()
            .message
            .contains("small-molecule CIF"));

        assert!(parse("HEADER    1ABC\n")
            .unwrap_err()
            .message
            .starts_with("not a CIF file"));
        let e = parse("data_x\n_struct.title nothing\n").unwrap_err();
        assert_eq!(e.message, "no atoms: the file has no _atom_site rows");
    }
}
