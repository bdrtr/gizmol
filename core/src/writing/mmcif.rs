//! mmCIF written, as [`crate::formats::mmcif`] reads it: the categories that say where each atom is and
//! who it is, which molecule it is of, its ligands' bonds and orders, and the helices and strands.
//!
//! The names and numbers a person knows are the authors' (`auth_…`). The archive's own (`label_…`) are
//! made anew: each chain, each ligand, and each chain's water a letter of its own, as its files have it.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fmt::Write;

use super::{Bond, Kind, List};
use crate::bonds::Order;
use crate::secondary::Secondary;
use crate::{dictionary, Element};

/// Who a residue is to the archive.
struct Archived {
    /// `label_asym_id`.
    asym: String,
    /// `label_entity_id`.
    entity: usize,
    /// `label_seq_id`: its place in its chain, from 1; none for what is in no chain.
    place: Option<i64>,
}

pub(super) fn text(list: &List) -> String {
    let archived = archived(list);
    let mut text = format!("data_{}\n#\n", block(&list.called));
    let _ = writeln!(text, "_entry.id {}\n#", block(&list.called));
    if !list.title.is_empty() {
        let _ = writeln!(text, "_struct.title {}\n#", value(&list.title));
    }
    if let Some(cell) = &list.cell {
        let (sides, angles) = cell.sides();
        for (item, side) in ["a", "b", "c"].iter().zip(sides) {
            let _ = writeln!(text, "_cell.length_{item} {side:.4}");
        }
        for (item, angle) in ["alpha", "beta", "gamma"].iter().zip(angles) {
            let _ = writeln!(text, "_cell.angle_{item} {angle:.4}");
        }
        text += "#\n_symmetry.space_group_name_H-M 'P 1'\n#\n";
    }
    if list.confidence {
        text += "_ma_qa_metric.id 1\n_ma_qa_metric.mode local\n_ma_qa_metric.name pLDDT\n";
        text += "_ma_qa_metric.type pLDDT\n#\n";
    }
    entities(&mut text, list, &archived);
    let templates = templates(list);
    kinds(&mut text, &templates);
    links(&mut text, list, &archived, &templates);
    spans(&mut text, list, &archived);
    atoms(&mut text, list, &archived);
    text
}

/// A block's name: the letters of `called` that one may have.
fn block(called: &str) -> String {
    let plain = |c: &char| c.is_ascii_alphanumeric() || "-_.".contains(*c);
    let name: String = called.chars().filter(plain).collect();
    if name.is_empty() {
        "structure".into()
    } else {
        name
    }
}

/// `text` as a value: in quotation marks where it needs them, `.` for none.
fn value(text: &str) -> String {
    if text.is_empty() {
        return ".".into();
    }
    let lower = text.to_ascii_lowercase();
    let is_reserved = ["data_", "save_", "loop_", "stop_", "global_"]
        .iter()
        .any(|word| lower.starts_with(word));
    let is_plain = !is_reserved
        && !["?", "."].contains(&text)
        && !text.starts_with(['_', '#', '$', '[', ']', ';', '\'', '"'])
        && !text.contains(char::is_whitespace);
    if is_plain {
        return text.into();
    }
    // A mark ends a value where a blank follows it alone.
    let ends = |mark: char| text.contains(&format!("{mark} ")) || text.ends_with(mark);
    match (ends('\''), ends('"')) {
        (false, _) => format!("'{text}'"),
        (true, false) => format!("\"{text}\""),
        (true, true) => format!("'{}'", text.replace('\'', " ")),
    }
}

/// Begins a loop of `category`'s `items`.
fn begin(text: &mut String, category: &str, items: &[&str]) {
    text.push_str("loop_\n");
    for item in items {
        let _ = writeln!(text, "{category}.{item}");
    }
}

/// The `k`th name of the archive's chains: `A` to `Z`, then `AA`.
fn asym(mut k: usize) -> String {
    let mut letters = Vec::new();
    loop {
        letters.push(char::from(b'A' + (k % 26) as u8));
        match k / 26 {
            0 => break,
            more => k = more - 1,
        }
    }
    letters.iter().rev().collect()
}

fn archived(list: &List) -> Vec<Archived> {
    let mut count = 0;
    let mut next = || {
        count += 1;
        asym(count - 1)
    };
    // One for each chain, one for each chain's water.
    let mut asyms: HashMap<(usize, Kind), String> = HashMap::new();
    let mut entities: HashMap<String, usize> = HashMap::new();
    // Each chain's last residue: its place, and its author's number.
    let mut last: HashMap<usize, (i64, Option<i64>)> = HashMap::new();
    let each = list.residues.iter().map(|residue| {
        let asym = match residue.kind {
            Kind::Ligand => next(),
            kind => {
                let of_chain = asyms.entry((residue.chain, kind));
                of_chain.or_insert_with(&mut next).clone()
            }
        };
        let entity = match residue.kind {
            Kind::Polymer => format!("polymer {}", residue.chain),
            Kind::Water => "water".into(),
            Kind::Ligand => format!("ligand {}", residue.name),
        };
        let later = entities.len() + 1;
        let entity = *entities.entry(entity).or_insert(later);
        let place = (residue.kind == Kind::Polymer).then(|| {
            let number = residue.number.parse::<i64>().ok();
            let place = match last.get(&residue.chain) {
                None => 1,
                Some((before, _)) if residue.follows => before + 1,
                // Where the chain is broken, the residues missing are missing here too.
                Some((before, theirs)) => {
                    let missing = number.zip(*theirs).map_or(1, |(now, then)| now - then);
                    before + missing.max(1)
                }
            };
            last.insert(residue.chain, (place, number));
            place
        });
        Archived {
            asym,
            entity,
            place,
        }
    });
    each.collect()
}

fn entities(text: &mut String, list: &List, archived: &[Archived]) {
    let mut entities: BTreeMap<usize, &str> = BTreeMap::new();
    let mut asyms: Vec<(&str, usize)> = Vec::new();
    for (residue, who) in list.residues.iter().zip(archived) {
        entities.entry(who.entity).or_insert(match residue.kind {
            Kind::Polymer => "polymer",
            Kind::Water => "water",
            Kind::Ligand => "non-polymer",
        });
        if asyms.last().is_none_or(|(last, _)| *last != who.asym) {
            asyms.push((&who.asym, who.entity));
        }
    }
    asyms.sort_unstable_by_key(|(asym, _)| (asym.len(), *asym));
    asyms.dedup();
    begin(text, "_entity", &["id", "type"]);
    for (id, kind) in entities {
        let _ = writeln!(text, "{id} {kind}");
    }
    text.push_str("#\n");
    begin(text, "_struct_asym", &["id", "entity_id"]);
    for (asym, entity) in asyms {
        let _ = writeln!(text, "{asym} {entity}");
    }
    text.push_str("#\n");
}

/// The bonds that each residue of a kind has, if it has both atoms, by the kind's name and the atoms'.
type Templates<'a> = BTreeMap<[&'a str; 3], Option<Order>>;

/// What a bond is called in its [template](Templates): its residue's kind and its atoms' names.
fn key<'a>(list: &'a List, bond: &Bond) -> [&'a str; 3] {
    let [one, other] = bond.ends.map(|k| &list.atoms[k]);
    let names = [one.name.as_str(), other.name.as_str()];
    let kind = list.residues[one.residue].name.as_str();
    [kind, names[0].min(names[1]), names[0].max(names[1])]
}

/// Whether `bond` is within one residue.
fn is_within(list: &List, bond: &Bond) -> bool {
    let [one, other] = bond.ends.map(|k| list.atoms[k].residue);
    one == other
}

/// A bond of a kind of residue: the orders it has in them, and which they are.
#[derive(Default)]
struct Found {
    orders: Vec<Option<Order>>,
    residues: BTreeSet<usize>,
}

/// The bonds that are the same in every residue of a kind. One that a residue alone has, as of two atoms
/// that are too near one another there, is no bond of its kind; nor is one of beads, whose residues have
/// the names of those of atoms.
fn templates(list: &List) -> Templates<'_> {
    let mut found: BTreeMap<[&str; 3], Found> = BTreeMap::new();
    let within = list.bonds.iter().filter(|bond| is_within(list, bond));
    for bond in within.filter(|bond| !bond.is_of_beads) {
        let Found { orders, residues } = found.entry(key(list, bond)).or_default();
        if !orders.contains(&bond.order) {
            orders.push(bond.order);
        }
        residues.insert(list.atoms[bond.ends[0]].residue);
    }
    // How many residues of a kind have each two atoms that are bonded in one.
    let mut partners: HashMap<[&str; 2], Vec<&str>> = HashMap::new();
    for [kind, one, other] in found.keys() {
        partners.entry([kind, one]).or_default().push(other);
    }
    let mut have: HashMap<[&str; 3], usize> = HashMap::new();
    for atoms in list.atoms.chunk_by(|a, b| a.residue == b.residue) {
        let kind = list.residues[atoms[0].residue].name.as_str();
        let names: BTreeSet<&str> = atoms.iter().map(|atom| atom.name.as_str()).collect();
        for one in &names {
            let others = partners.get(&[kind, one]).into_iter().flatten();
            for other in others.filter(|other| names.contains(*other)) {
                *have.entry([kind, one, other]).or_default() += 1;
            }
        }
    }
    let common = found.into_iter().filter(|([kind, one, other], of)| {
        let having = have.get(&[*kind, *one, *other]).copied();
        let having = having.unwrap_or_default();
        // (what a standard residue has is known, and one drawn badly does not change it)
        match dictionary::is_standard(kind) {
            true => 2 * of.residues.len() > having,
            false => of.residues.len() == having && of.orders.len() == 1,
        }
    });
    let order = |of: Found| of.orders.into_iter().flatten().next();
    common.map(|(key, of)| (key, order(of))).collect()
}

/// What `value_order` calls `order`.
fn called(order: Option<Order>) -> &'static str {
    match order {
        None => "sing",
        Some(Order::Double) => "doub",
        Some(Order::Triple) => "trip",
        Some(Order::Aromatic) => "arom",
    }
}

fn kinds(text: &mut String, templates: &Templates) {
    if templates.is_empty() {
        return;
    }
    let items = ["comp_id", "atom_id_1", "atom_id_2", "value_order"];
    begin(text, "_chem_comp_bond", &items);
    for (key, order) in templates {
        let order = called(*order);
        let [kind, one, other] = key.map(value);
        let _ = writeln!(text, "{kind} {one} {other} {order}");
    }
    text.push_str("#\n");
}

/// The bonds that go without saying nowhere: those between residues, and those of a residue that are no
/// part of its template.
fn links(text: &mut String, list: &List, archived: &[Archived], templates: &Templates) {
    let between = list.bonds.iter().filter(|bond| {
        let is_of_kind = is_within(list, bond) && templates.contains_key(&key(list, bond));
        !bond.is_known && (bond.is_of_beads || !is_of_kind)
    });
    let mut between = between.peekable();
    if between.peek().is_none() {
        return;
    }
    let mut items: Vec<String> = vec![
        "id".into(),
        "conn_type_id".into(),
        "pdbx_value_order".into(),
    ];
    for k in 1..=2 {
        let of_one = [
            "label_asym_id",
            "label_comp_id",
            "label_seq_id",
            "label_atom_id",
        ];
        items.extend(of_one.map(|item| format!("ptnr{k}_{item}")));
        items.push(format!("pdbx_ptnr{k}_label_alt_id"));
        items.push(format!("pdbx_ptnr{k}_PDB_ins_code"));
        let of_one = ["auth_asym_id", "auth_comp_id", "auth_seq_id", "symmetry"];
        items.extend(of_one.map(|item| format!("ptnr{k}_{item}")));
    }
    let items: Vec<&str> = items.iter().map(String::as_str).collect();
    begin(text, "_struct_conn", &items);
    for (k, bond) in (1..).zip(between) {
        let atoms = bond.ends.map(|k| &list.atoms[k]);
        let is_metal = atoms.iter().any(|atom| is_metal(atom.element));
        let is_sulphurs = atoms.iter().all(|atom| atom.element.symbol() == "S");
        let kind = match () {
            () if is_metal => "metalc",
            () if is_sulphurs => "disulf",
            () => "covale",
        };
        let order = if is_metal { "?" } else { called(bond.order) };
        let _ = write!(text, "{kind}{k} {kind} {order}");
        for atom in atoms {
            let (residue, who) = (&list.residues[atom.residue], &archived[atom.residue]);
            let _ = write!(
                text,
                " {} {} {} {} {} {} {} {} {} 1_555",
                who.asym,
                value(&residue.name),
                placed(who.place),
                value(&atom.name),
                letter(atom.alternate, "?"),
                letter(residue.insertion, "?"),
                value(&list.chains[residue.chain].name),
                value(&residue.name),
                value(&residue.number),
            );
        }
        text.push('\n');
    }
    text.push_str("#\n");
}

fn placed(place: Option<i64>) -> String {
    place.map_or(".".into(), |place| place.to_string())
}

fn letter(letter: Option<char>, none: &str) -> String {
    letter.map_or(none.into(), |letter| value(&letter.to_string()))
}

/// Whether `element` is a metal, whose bonds are coordination.
fn is_metal(element: Element) -> bool {
    matches!(element.number(), 3 | 4 | 11..=13 | 19..=31 | 37..=50 | 55..=83 | 87..=118)
}

fn spans(text: &mut String, list: &List, archived: &[Archived]) {
    const ENDS: [&str; 14] = [
        "beg_label_comp_id",
        "beg_label_asym_id",
        "beg_label_seq_id",
        "pdbx_beg_PDB_ins_code",
        "end_label_comp_id",
        "end_label_asym_id",
        "end_label_seq_id",
        "pdbx_end_PDB_ins_code",
        "beg_auth_comp_id",
        "beg_auth_asym_id",
        "beg_auth_seq_id",
        "end_auth_comp_id",
        "end_auth_asym_id",
        "end_auth_seq_id",
    ];
    for (kind, category, first) in [
        (Secondary::Helix, "_struct_conf", &["conf_type_id", "id"]),
        (Secondary::Sheet, "_struct_sheet_range", &["sheet_id", "id"]),
    ] {
        let mut of_kind = list.spans.iter().filter(|s| s.kind == kind).peekable();
        if of_kind.peek().is_none() {
            continue;
        }
        begin(text, category, &[&first[..], &ENDS].concat());
        for (k, span) in (1..).zip(of_kind) {
            let _ = match kind {
                Secondary::Helix => write!(text, "HELX_P HELX_P{k}"),
                // Which strands lie side by side is not said: each is a sheet of its own.
                _ => write!(text, "S{k} 1"),
            };
            let ends = span.ends.map(|k| (&list.residues[k], &archived[k]));
            for (residue, who) in ends {
                let name = value(&residue.name);
                let insertion = letter(residue.insertion, "?");
                let _ = write!(
                    text,
                    " {name} {} {} {insertion}",
                    who.asym,
                    placed(who.place)
                );
            }
            for (residue, _) in ends {
                let chain = value(&list.chains[residue.chain].name);
                let (name, number) = (value(&residue.name), value(&residue.number));
                let _ = write!(text, " {name} {chain} {number}");
            }
            text.push('\n');
        }
        text.push_str("#\n");
    }
}

fn atoms(text: &mut String, list: &List, archived: &[Archived]) {
    let items = [
        "group_PDB",
        "id",
        "type_symbol",
        "label_atom_id",
        "label_alt_id",
        "label_comp_id",
        "label_asym_id",
        "label_entity_id",
        "label_seq_id",
        "pdbx_PDB_ins_code",
        "Cartn_x",
        "Cartn_y",
        "Cartn_z",
        "occupancy",
        "B_iso_or_equiv",
        "pdbx_formal_charge",
        "auth_seq_id",
        "auth_comp_id",
        "auth_asym_id",
        "auth_atom_id",
        "pdbx_PDB_model_num",
    ];
    begin(text, "_atom_site", &items);
    let models = (1..).zip(&list.models);
    let each = models.flat_map(|(model, places)| {
        let atoms = list.atoms.iter().zip(places);
        atoms.map(move |(atom, place)| (model, atom, place))
    });
    for (k, (model, atom, [x, y, z])) in (1..).zip(each) {
        let (residue, who) = (&list.residues[atom.residue], &archived[atom.residue]);
        let group = match residue.kind == Kind::Polymer && residue.is_standard {
            true => "ATOM",
            false => "HETATM",
        };
        let (name, kind) = (value(&atom.name), value(&residue.name));
        let charge = match atom.charge {
            0 => "?".into(),
            charge => charge.to_string(),
        };
        let _ = writeln!(
            text,
            "{group} {k} {} {name} {} {kind} {} {} {} {} {x:.3} {y:.3} {z:.3} {:.2} {:.2} {charge} \
             {} {kind} {} {name} {model}",
            atom.element.symbol().to_uppercase(),
            letter(atom.alternate, "."),
            who.asym,
            who.entity,
            placed(who.place),
            letter(residue.insertion, "?"),
            atom.occupancy,
            atom.b_factor,
            value(&residue.number),
            value(&list.chains[residue.chain].name),
        );
    }
    text.push_str("#\n");
}
