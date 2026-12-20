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
//!   drawn with the ones distances show, and double or triple where `pdbx_value_order` says so.
//!   Hydrogen bonds and mismatched base pairs are listed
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
//! - `_cell`: the crystal's unit cell, by its lengths and angles; or a simulation's box, in a file that
//!   names the space group `P 1` (`_symmetry`) and no experiment (`_exptl`), as for PDB.
//!   The group, and whether the atoms are on the cell's usual axes (`_atom_sites`), are for what the
//!   crystal has beside them ([`crate::crystal`]).
//! - `_struct.title`: the frames' comment.
//!
//! Only the first data block is read. A crystal as chemistry writes it, whose atoms are in fractions of
//! the cell's edges (`_atom_site_fract_x`), is another reader's ([`super::crystals`]).

use std::collections::{HashMap, HashSet};
use std::ops::Range;

use super::cif::{Reader, Statement};
use super::common::{assemble, gather, stated_cell, symbol, Alternates, Model};
use super::rows::Rows;
use super::{error, ParseError};
use crate::assembly::{Assembly, Operation};
use crate::bonds::Order;
use crate::conformations::Conformations;
use crate::crystal::Crystal;
use crate::dictionary;
use crate::model::{Archived, Stretch};
use crate::secondary::{Secondary, Span};
use crate::{AtomLabel, Element, Filling, Name, Trajectory, UnitCell};

mod atoms;
mod tables;

use atoms::{read_atoms, Atoms, Link, Partner};
use tables::{assemblies, axes, proteins, span, unit_cell, Table};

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

/// The category that says where the atoms are in it.
const SITES: &str = "_atom_sites";

/// The small categories, each read into a [`Table`].
const REF: &str = "_struct_ref";
const REF_SEQ: &str = "_struct_ref_seq";
const REF_SEQ_DIF: &str = "_struct_ref_seq_dif";
const TABLES: [&str; 10] = [
    CONF,
    SHEET_RANGE,
    ASSEMBLY,
    ASSEMBLY_GEN,
    OPER,
    CELL,
    SITES,
    REF,
    REF_SEQ,
    REF_SEQ_DIF,
];

/// The category that states how a predicted structure's quality is measured (ModelCIF).
const METRIC: &str = "_ma_qa_metric";

fn read_links(rows: &mut impl Rows, links: &mut Vec<Link>) -> Result<(), ParseError> {
    let mut col = |item: String| rows.texts(&item);
    let kind = col("conn_type_id".into());
    let order = col("pdbx_value_order".into());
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
        links.push(Link {
            partners: partner_columns.map(|(residue, name, alt, symmetry)| Partner {
                residue: residue.map(|c| get(c).unwrap_or_default()),
                name: get(name).unwrap_or_default(),
                alt: get(alt),
                is_here: get(symmetry).is_none_or(|s| s == "1_555"),
            }),
            order: order.and_then(|c| row.text(c)).and_then(order_called),
        });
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
        let order = rows.text(order).and_then(order_called);
        if order.is_none() && rows.text(residue).is_some_and(dictionary::is_standard) {
            continue;
        }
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

/// The order `value_order` calls so; none for a single bond.
fn order_called(value: &str) -> Option<Order> {
    match value.to_ascii_lowercase().as_str() {
        "doub" => Some(Order::Double),
        "trip" => Some(Order::Triple),
        "arom" => Some(Order::Aromatic),
        _ => None,
    }
}

/// The entries of the Electron Microscopy Data Bank that are the maps the atoms were built in, not
/// others that have to do with them.
fn read_volumes(rows: &mut impl Rows) -> Result<Vec<String>, ParseError> {
    let columns = ["db_name", "db_id", "content_type"].map(|item| rows.texts(item));
    let mut volumes = Vec::new();
    while rows.advance()? {
        let [name, id, content] = columns.map(|c| c.and_then(|c| rows.text(c)).unwrap_or(""));
        let is_its = content.eq_ignore_ascii_case("associated EM volume");
        if name.eq_ignore_ascii_case("EMDB") && is_its && !volumes.iter().any(|v| v == id) {
            volumes.push(id.to_string());
        }
    }
    Ok(volumes)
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
    if text.contains("_atom_site_fract_x") {
        return super::crystals::parse(text);
    }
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
        // A crystal as chemistry writes it, with its atoms in fractions of the cell: another reader's.
        if tags.any(|t| t.text.eq_ignore_ascii_case("_atom_site_fract_x")) {
            return super::crystals::parse(text);
        }
        entry.take(category.name(), &mut category)?;
    }
    entry.finish()
}

/// An entry as its categories are read, in any order.
pub(super) struct Entry {
    title: String,
    atoms: Atoms,
    links: Vec<Link>,
    templates: Templates,
    confidence: bool,
    /// The space group it names, and whether it names an experiment.
    group: String,
    is_found: bool,
    /// What it is in the archives, and the maps of it there.
    id: String,
    volumes: Vec<String>,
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
            group: String::new(),
            is_found: false,
            id: String::new(),
            volumes: Vec::new(),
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
        } else if is("_entry") {
            let id = rows.texts("id");
            if rows.advance()? {
                self.id = id.and_then(|c| rows.text(c)).unwrap_or("").into();
            }
        } else if is("_pdbx_database_related") {
            self.volumes = read_volumes(rows)?;
        } else if is("_exptl") {
            self.is_found = true;
        } else if is("_symmetry") {
            let group = rows.texts("space_group_name_H-M");
            if rows.advance()? {
                let group = group.and_then(|c| rows.text(c)).unwrap_or("");
                self.group = group.trim().into();
            }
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
            group,
            is_found,
            id,
            volumes,
            tables,
        } = self;
        atoms.gather();
        let linked = atoms.linked(&links);
        let mut stated: Vec<(u32, u32)> = linked.iter().map(|&(bond, _)| bond).collect();
        let [conf, sheets, named, made_of, operations, cell, sites, referred, aligned, differing] =
            &tables;
        let cell = cell.rows().next().and_then(unit_cell);
        let is_p1 = group.replace(' ', "") == "P1";
        let cell = cell.map(|cell| match is_p1 && !is_found {
            true => cell.filled(Filling::Box),
            false => cell,
        });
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
        let proteins = proteins([referred, aligned, differing]);
        let in_sequence = std::mem::take(&mut atoms.sequence);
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
        for ((a, b), order) in linked {
            if let Some(order) = order {
                let bond = (a.min(b), a.max(b));
                trajectory.orders.entry(bond).or_insert(order);
            }
        }
        trajectory.confidence = confidence;
        trajectory.alternates = alternates;
        trajectory.assemblies = assemblies;
        trajectory.archived = Archived::stated(&id, volumes);
        if in_sequence.iter().any(|&place| place > 0) {
            trajectory.in_sequence = in_sequence;
        }
        trajectory.proteins = proteins;
        trajectory.own_its_chains();
        trajectory.crystal = Crystal::stated(&group, cell, sites.rows().next().and_then(axes));
        Ok(trajectory)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn it_says_which_entry_it_is_and_which_map_is_its_own() {
        let row = "ATOM 1 C CA . GLY A 1 1.0 2.0 3.0 1 1\n";
        let says = "_entry.id 7A4M
loop_
_pdbx_database_related.db_name
_pdbx_database_related.details
_pdbx_database_related.db_id
_pdbx_database_related.content_type
EMDB 'the one' EMD-11638 'associated EM volume'
EMDB 'a focused one' EMD-11639 'other EM volume'
PDB . 7A6A unspecified
";
        let t = parse(&format!("data_x\n{says}{ATOM_SITE}{row}")).expect("it reads");
        let archived = t.archived.expect("it says so");
        assert_eq!(archived.id, "7A4M");
        assert_eq!(archived.maps, ["EMD-11638"]);
        let t = parse(&format!("data_x\n{ATOM_SITE}{row}")).expect("it reads");
        assert_eq!(t.archived, None);
        // An assembly, a run over it and neighbours are of the same entry.
        let t = parse(include_str!("../../tests/data/1crn.cif")).expect("crambin reads");
        assert_eq!(t.assembled(0).archived.expect("it stays").id, "1CRN");
    }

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
        assert!(parse(small).unwrap_err().message.contains("no atoms"));

        assert!(parse("HEADER    1ABC\n")
            .unwrap_err()
            .message
            .starts_with("not a CIF file"));
        let e = parse("data_x\n_struct.title nothing\n").unwrap_err();
        assert_eq!(e.message, "no atoms: the file has no _atom_site rows");
    }
}
