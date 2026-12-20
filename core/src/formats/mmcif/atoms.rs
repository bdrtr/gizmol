//! `_atom_site` as it is read: each model's atoms, their elements, labels and conformations, and the
//! atoms of the first model as `_struct_conn` and `_chem_comp_bond` name them, for their bonds.

use super::*;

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
pub(super) struct Atoms {
    pub(super) models: Vec<Model>,
    model_names: Vec<Name>,
    pub(super) alternates: Alternates<Name>,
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
    pub(super) chains: Vec<Name>,
    /// Each atom's place in the sequence of its chain as the archive counts it, `label_seq_id`, in the first
    /// model, 0 for one that has none: what the proteins of other databases are stated by.
    pub(super) sequence: Vec<u32>,
}

/// One partner of a `_struct_conn` row.
pub(super) struct Partner {
    pub(super) residue: Residue,
    pub(super) name: Name,
    pub(super) alt: Option<Name>,
    /// Whether it is in the asymmetric unit drawn, and not a copy of it that symmetry makes.
    pub(super) is_here: bool,
}

/// A `_struct_conn` row: the bond of two atoms, and its order if it is not single.
pub(super) struct Link {
    pub(super) partners: [Partner; 2],
    pub(super) order: Option<Order>,
}

impl Atoms {
    pub(super) fn new(conformations: Conformations) -> Atoms {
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
            sequence: Vec::new(),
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
    pub(super) fn template_bonds(&self, templates: &Templates) -> Vec<((u32, u32), Option<Order>)> {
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
    pub(super) fn gather(&mut self) {
        let Some(order) = gather(&mut self.models) else {
            return;
        };
        let mut now = vec![0; order.len()];
        (0..).zip(&order).for_each(|(k, &i)| now[i as usize] = k);
        let mut known: Vec<(u32, Known)> = now.into_iter().zip(self.known.drain(..)).collect();
        known.sort_unstable_by_key(|&(now, _)| now);
        self.known = known.into_iter().map(|(_, atom)| atom).collect();
        self.chains = order.iter().map(|&i| self.chains[i as usize]).collect();
        self.sequence = order.iter().map(|&i| self.sequence[i as usize]).collect();
    }

    /// Whether atom `i` of the first model is of a residue of [`dictionary`]'s.
    pub(super) fn is_standard(&self, i: u32) -> bool {
        let labels = self.models.first().map_or(&[][..], |m| &m.labels);
        let label = labels.get(i as usize);
        label.is_some_and(|l| dictionary::is_standard(&l.residue))
    }

    /// The bonds `links` state: between two atoms that were read, in the asymmetric unit drawn.
    pub(super) fn linked(&self, links: &[Link]) -> Vec<((u32, u32), Option<Order>)> {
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
        let here = links
            .iter()
            .filter(|link| link.partners.iter().all(|p| p.is_here));
        let bond = |Link { partners, order }: &Link| {
            let [a, b] = partners;
            Some(((index(a)?, index(b)?), *order))
        };
        here.filter_map(bond).collect()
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

pub(super) fn read_atoms(rows: &mut impl Rows, atoms: &mut Atoms) -> Result<(), ParseError> {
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
            let place = number(label_seq).filter(|n| *n >= 1.0);
            atoms.sequence.push(place.map_or(0, |n| n as u32));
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
