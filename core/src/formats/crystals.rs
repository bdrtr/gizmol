//! A crystal as chemistry and materials write it: a CIF of a small molecule or a mineral, whose atoms are
//! in fractions of the cell's edges and of which the file lists one of each kind that the crystal's symmetry
//! repeats. Read are the cell, the symmetry and the atoms of the first data block that has atoms:
//!
//! - `_cell_length_a` to `_cell_angle_gamma`: the unit cell.
//! - `_space_group_symop_operation_xyz` or `_symmetry_equiv_pos_as_xyz`: the operations of the symmetry, a
//!   loop; where a file has none, those of the group it names (`_space_group_name_H-M_alt`,
//!   `_symmetry_space_group_name_H-M`), and with neither, none.
//! - `_atom_site_label`, `_atom_site_type_symbol`, `_atom_site_fract_x`, `_y`, `_z`,
//!   `_atom_site_occupancy`: the atoms. An element is its type symbol's letters (`Fe3+`), or the label's
//!   (`Fe1`).
//!
//! What comes of it is the cell's contents: every atom the symmetry makes of each one listed, brought into
//! the cell, one that lies on an axis or a plane once. A number's uncertainty in brackets is passed over.

use super::cif::{Reader, Statement, Token};
use super::common::symbol;
use super::{error, ParseError};
use crate::crystal::{Crystal, Symmetry};
use crate::frames::Frames;
use crate::unit_cell::Lattice;
use crate::{AtomLabel, Element, Filling, Frame, Trajectory, UnitCell};

/// Two atoms that symmetry makes of one are that one if they are nearer than this, Å: it lies on an axis,
/// a plane or a centre.
const SAME: f64 = 0.05;

/// One atom the file lists.
struct Site {
    label: String,
    element: Element,
    at: [f64; 3],
    occupancy: f32,
}

/// A number, without the uncertainty that may follow it in brackets.
fn number(text: &str) -> Option<f64> {
    let number = text.split('(').next()?.trim().parse::<f64>().ok();
    number.filter(|number| number.is_finite())
}

/// The element a type symbol or a label begins with: `Fe3+`, `O2-`, `Ti1`, `C12A`.
fn element(text: &str) -> Option<Element> {
    let letters: String = text
        .chars()
        .take_while(|c| c.is_ascii_alphabetic())
        .collect();
    let two = letters.get(..2).and_then(|two| {
        let mut two = two.to_ascii_lowercase();
        two[..1].make_ascii_uppercase();
        symbol(&two)
    });
    two.or_else(|| symbol(&letters.get(..1)?.to_ascii_uppercase()))
}

/// Reads a crystal's CIF: the contents of its unit cell.
pub fn parse(text: &str) -> Result<Trajectory, ParseError> {
    let mut reader = Reader::new(text);
    let mut title = String::new();
    let mut sides = [None; 3];
    let mut angles = [None; 3];
    let mut group = String::new();
    let mut operations: Vec<Symmetry> = Vec::new();
    let mut sites: Vec<Site> = Vec::new();
    let mut row: Vec<Token> = Vec::new();
    while let Some(statement) = reader.statement()? {
        match statement {
            // The first block that has atoms is the crystal: what a block before it said is not of it.
            Statement::Data(_) if !sites.is_empty() => break,
            Statement::Data(_) => {
                (sides, angles, operations) = ([None; 3], [None; 3], Vec::new());
                (title, group) = (String::new(), String::new());
            }
            Statement::Item(tag, value) => {
                let Some(value) = value.value() else {
                    continue;
                };
                let tag = tag.text.to_ascii_lowercase();
                let lengths = ["_cell_length_a", "_cell_length_b", "_cell_length_c"];
                let turns = ["_cell_angle_alpha", "_cell_angle_beta", "_cell_angle_gamma"];
                if let Some(k) = lengths.iter().position(|name| *name == tag) {
                    sides[k] = number(value);
                } else if let Some(k) = turns.iter().position(|name| *name == tag) {
                    angles[k] = number(value);
                } else if tag == "_space_group_name_h-m_alt"
                    || tag == "_symmetry_space_group_name_h-m"
                {
                    group = value.trim().to_string();
                } else {
                    // (its name, or with none what it is made of)
                    let names = matches!(
                        tag.as_str(),
                        "_chemical_name_mineral" | "_chemical_name_common"
                    );
                    if names || (tag == "_chemical_formula_sum" && title.is_empty()) {
                        title = value.split_whitespace().collect::<Vec<_>>().join(" ");
                    }
                }
            }
            Statement::Loop(tags) => {
                let line = tags[0].line;
                let names: Vec<String> = tags.iter().map(|t| t.text.to_ascii_lowercase()).collect();
                let column = |name: &str| names.iter().position(|n| n == name);
                let symmetry = column("_space_group_symop_operation_xyz")
                    .or_else(|| column("_symmetry_equiv_pos_as_xyz"));
                let fractions =
                    ["x", "y", "z"].map(|axis| column(&format!("_atom_site_fract_{axis}")));
                if let Some(at) = symmetry {
                    while reader.row(&mut row)? {
                        let said = row[at].value().unwrap_or("");
                        let operation = Symmetry::parse(said).ok_or_else(|| {
                            error(
                                row[at].line,
                                format!("`{said}` is no operation of a symmetry: x,y,z"),
                            )
                        })?;
                        operations.push(operation);
                    }
                } else if let [Some(x), Some(y), Some(z)] = fractions {
                    let (label, kind) =
                        (column("_atom_site_label"), column("_atom_site_type_symbol"));
                    let occupancy = column("_atom_site_occupancy");
                    if label.is_none() && kind.is_none() {
                        return Err(error(
                            line,
                            "the atoms have neither a label nor a type symbol: no elements",
                        ));
                    }
                    while reader.row(&mut row)? {
                        let get = |at: Option<usize>| at.and_then(|at| row[at].value());
                        let mut at = [0.0; 3];
                        for (k, column) in [x, y, z].into_iter().enumerate() {
                            let said = row[column].value().unwrap_or("?");
                            at[k] = number(said).ok_or_else(|| {
                                error(
                                    row[column].line,
                                    format!("`{said}` is no fraction of the cell"),
                                )
                            })?;
                        }
                        let named = get(label).unwrap_or("");
                        let of = get(kind).and_then(element).or_else(|| element(named));
                        let element = of.ok_or_else(|| {
                            error(
                                row[0].line,
                                format!("atom `{named}`: no element is known by that"),
                            )
                        })?;
                        sites.push(Site {
                            label: named.to_string(),
                            element,
                            at,
                            occupancy: get(occupancy).and_then(number).unwrap_or(1.0) as f32,
                        });
                    }
                }
            }
        }
    }
    if sites.is_empty() {
        return Err(error(1, "no atoms: the file has no _atom_site_fract_x"));
    }
    let [Some(a), Some(b), Some(c)] = sides else {
        return Err(error(
            1,
            "no cell: its atoms are in fractions of one, _cell_length_a",
        ));
    };
    let angles = angles.map(|angle| angle.unwrap_or(90.0));
    let cell = UnitCell::of_sides([a, b, c], angles)
        .ok_or_else(|| error(1, "its cell is none: three edges that lie in a plane"))?;
    let cell = cell.filled(Filling::Crystal);
    if operations.is_empty() {
        operations = Crystal::of(&group, angles).operations().to_vec();
    }
    if operations.is_empty() {
        operations.push(Symmetry::IDENTITY);
    }

    let lattice = Lattice::of(&cell);
    let within = |fraction: f64| {
        let part = fraction - fraction.floor();
        // (0.9999999 is 0: a third written to six decimals, three times)
        match part > 1.0 - 1e-6 {
            true => 0.0,
            false => part,
        }
    };
    let along = |fractions: [f64; 3]| {
        let mut at = cell.corner;
        for (edge, part) in cell.edges.iter().zip(fractions) {
            (0..3).for_each(|k| at[k] += part * edge[k]);
        }
        at
    };
    let (mut elements, mut positions, mut labels, mut occupancies) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for site in &sites {
        let first = positions.len();
        for operation in &operations {
            let mut moved = [0.0; 3];
            for (k, to) in moved.iter_mut().enumerate() {
                let turned: f64 = (0..3)
                    .map(|j| f64::from(operation.turn[k][j]) * site.at[j])
                    .sum();
                *to = within(turned + operation.by[k]);
            }
            let at = along(moved);
            let is_there = positions[first..].iter().any(|other: &[f64; 3]| {
                let apart = lattice.nearest([at[0] - other[0], at[1] - other[1], at[2] - other[2]]);
                apart.iter().map(|d| d * d).sum::<f64>() < SAME * SAME
            });
            if !is_there {
                positions.push(at);
                elements.push(site.element);
                occupancies.push(site.occupancy);
                labels.push(AtomLabel {
                    name: site.label.as_str().into(),
                    ..AtomLabel::default()
                });
            }
        }
    }
    let frame = Frame {
        comment: title,
        positions,
        cell: Some(cell),
        ..Frame::default()
    };
    let mut trajectory = Trajectory {
        frames: Frames::held(vec![frame]),
        ..Trajectory::single("", elements, Vec::new())
    };
    trajectory.labels = labels;
    if occupancies.iter().any(|&part| part != 1.0) {
        trajectory.occupancies = occupancies;
    }
    Ok(trajectory)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Rutile, as the Crystallography Open Database has such: two atoms listed, six in the cell.
    const RUTILE: &str = "\
data_global
_journal_name_full 'A journal'
data_rutile
_chemical_name_mineral 'Rutile'
_chemical_formula_sum 'O2 Ti'
_cell_length_a 4.5937(2)
_cell_length_b 4.5937(2)
_cell_length_c 2.9587(1)
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'P 42/m n m'
loop_
_symmetry_equiv_pos_as_xyz
x,y,z
-y+1/2,x+1/2,z+1/2
y+1/2,-x+1/2,z+1/2
x+1/2,-y+1/2,-z+1/2
-x+1/2,y+1/2,-z+1/2
y,x,-z
-x,-y,z
-y,-x,-z
-x,-y,-z
y+1/2,-x+1/2,-z+1/2
-y+1/2,x+1/2,-z+1/2
-x+1/2,y+1/2,z+1/2
x+1/2,-y+1/2,z+1/2
-y,-x,z
x,y,-z
y,x,z
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Ti1 Ti4+ 0 0 0 1
O1 O2- 0.3049(3) 0.3049(3) 0 1.0
";

    #[test]
    fn the_cell_is_filled_by_the_symmetry_and_an_atom_on_an_axis_is_there_once() {
        let t = parse(RUTILE).expect("it reads");
        let symbols: Vec<&str> = t.elements.iter().map(|e| e.symbol()).collect();
        assert_eq!(symbols, ["Ti", "Ti", "O", "O", "O", "O"]);
        assert_eq!(t.labels[0].name, "Ti1");
        let frame = t.frames.at(0);
        assert_eq!(frame.comment, "Rutile");
        let cell = frame.cell.expect("it has one");
        assert_eq!(cell.filling, Filling::Crystal);
        let near = |a: [f64; 3], b: [f64; 3]| (0..3).all(|k| (a[k] - b[k]).abs() < 1e-9);
        // The titanium at the corner, the one at the middle; an oxygen 1.95 Å from it.
        assert!(near(frame.positions[0], [0.0; 3]));
        assert!(near(frame.positions[1], [2.29685, 2.29685, 1.47935]));
        let apart = crate::model::distance(frame.positions[0], frame.positions[2]);
        assert!((apart - 1.9808).abs() < 1e-3, "{apart}");
        assert!(t.occupancies.is_empty());
        // Read as any CIF is.
        let read = crate::formats::mmcif::parse(RUTILE).expect("a CIF with fractions");
        assert_eq!(read.elements.len(), 6);
    }

    #[test]
    fn the_group_s_name_stands_for_its_operations_and_what_is_wrong_is_said() {
        // No loop of operations: those of the group it names.
        let from = RUTILE.find("loop_\n_symmetry_equiv").expect("the loop");
        let to = RUTILE.find("loop_\n_atom_site_label").expect("the atoms");
        let named = format!("{}{}", &RUTILE[..from], &RUTILE[to..]);
        assert_eq!(parse(&named).expect("it reads").elements.len(), 6);
        // A group that nobody knows: the atoms as they are listed.
        let unknown = named.replace("'P 42/m n m'", "'Q 9'");
        assert_eq!(parse(&unknown).expect("it reads").elements.len(), 2);
        let no_cell = RUTILE.replace("_cell_length_a 4.5937(2)\n", "");
        assert!(parse(&no_cell).is_err_and(|e| e.to_string().contains("no cell")));
        let odd = RUTILE.replace("Ti1 Ti4+", "Q1 Qq");
        assert!(parse(&odd).is_err_and(|e| e.to_string().contains("no element")));
        assert_eq!(element("Fe3+"), element("FE1"));
        assert_eq!(element("O12A").map(|e| e.symbol()), Some("O"));
    }
}
