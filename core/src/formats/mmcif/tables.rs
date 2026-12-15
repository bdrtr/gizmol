//! The small categories, read whole and looked up once the file has been read: the helices and
//! strands, the unit cell, and the assemblies with the operations that place their chains.

use super::*;

/// A small category read whole, its items looked up by name once the file has been read.
#[derive(Default)]
pub(super) struct Table {
    /// The columns' names, lower case: `id`.
    items: Vec<String>,
    /// Each row's values, none where the file has none.
    rows: Vec<Vec<Option<String>>>,
}

impl Table {
    pub(super) fn read(rows: &mut impl Rows) -> Result<Table, ParseError> {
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
    pub(super) fn rows<'a>(
        &'a self,
    ) -> impl Iterator<Item = impl Fn(&str) -> Option<&'a str> + 'a> + 'a {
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
pub(super) fn span<'a>(category: &str, get: impl Fn(&str) -> Option<&'a str>) -> Option<Span> {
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
pub(super) fn unit_cell<'a>(get: impl Fn(&str) -> Option<&'a str>) -> Option<UnitCell> {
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

/// What the `_atom_sites` row says tells how far along the cell's edges a point is, if it does.
pub(super) fn axes<'a>(get: impl Fn(&str) -> Option<&'a str>) -> Option<[[f64; 4]; 3]> {
    let number = |item: String| get(&item)?.parse::<f64>().ok();
    let mut rows = [[0.0; 4]; 3];
    for (i, row) in (1..).zip(&mut rows) {
        for (j, entry) in (1..).zip(&mut row[..3]) {
            *entry = number(format!("fract_transf_matrix[{i}][{j}]"))?;
        }
        row[3] = number(format!("fract_transf_vector[{i}]"))?;
    }
    Some(rows)
}

/// The assemblies the tables of [`ASSEMBLY`], [`ASSEMBLY_GEN`] and [`OPER`] state, of atoms whose
/// `label_asym_id`s are `chains`. One that cannot be made as stated — an operation the file does
/// not give, or no atoms — is left out: a part of a molecule would be taken for the whole.
pub(super) fn assemblies(
    [named, made_of, operations]: [&Table; 3],
    chains: &[Name],
) -> Vec<Assembly> {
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
