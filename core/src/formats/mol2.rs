//! MOL2, Tripos's format: what docking programs (DOCK, Chemgauss), Amber's antechamber and tools that
//! prepare proteins write, with every bond and a charge for each atom. Each molecule of a file is a
//! frame, as in an SDF ([`super::sdf`]).
//!
//! - `ATOM`: the name, `x y z` in Å, the type, the substructure and the charge, e. The type says the
//!   element, before its dot (`C.ar`); one that is a force field's and not Sybyl's (`c3`, `hc`, `CT`)
//!   by its first letter, or with the atom's name. A lone pair (`LP`) is no atom and is left out; a
//!   dummy (`Du`) is of no known element.
//! - `BOND`: all there are: `1`, `2`, `3` and aromatic ones (`ar`) as such; an amide's (`am`) is
//!   single, and `nc`, not connected, is none.
//! - `SUBSTRUCTURE`: the residues' names, numbers and chains. Where it does not say, a substructure
//!   called `ARA1` is residue 1, ARA.
//! - `CRYSIN`: the unit cell.
//! - DOCK's `########## Grid_Score: -29.19` before a molecule is in the frame's caption, as an SDF's
//!   data are.

use std::collections::HashMap;

use super::common::{guessed, stated_cell, symbol};
use super::molecules::{caption, is_flat, trajectory, Molecule};
use super::{error, ParseError};
use crate::bonds::Order;
use crate::{AtomLabel, Element, Filling, Trajectory};

/// What begins a section.
const SECTION: &str = "@<TRIPOS>";
/// What begins a line DOCK says something of the next molecule in.
const SAID: &str = "##########";
/// What stands for nothing.
const NONE: &str = "****";

/// Reads a MOL2 file.
pub fn parse(text: &str) -> Result<Trajectory, ParseError> {
    let mut made = Vec::new();
    let mut now = Reading::default();
    let mut section = "";
    // How many lines of the section there were.
    let mut within = 0;
    let mut lines = text.lines().enumerate();
    while let Some((k, line)) = lines.next() {
        let number = k + 1;
        if let Some(said) = line.strip_prefix(SAID) {
            if let Some((name, value)) = said.split_once(':') {
                now.said_of_next
                    .push((name.trim().into(), value.trim().into()));
            }
            continue;
        }
        if line.starts_with('#') {
            continue;
        }
        if let Some(name) = line.strip_prefix(SECTION) {
            (section, within) = (name.trim(), 0);
            if section == "MOLECULE" {
                let last = std::mem::take(&mut now);
                now.said = last.said_of_next.clone();
                now.begun = number;
                if last.begun > 0 {
                    made.push(last.molecule()?);
                }
            }
            continue;
        }
        within += 1;
        // One that ends in a backslash goes on in the next.
        let mut whole = line.trim_end().to_string();
        while whole.ends_with('\\') {
            whole.pop();
            whole += lines.next().map_or("", |(_, next)| next).trim_end();
        }
        let words: Vec<&str> = whole.split_whitespace().collect();
        match (section, &words[..]) {
            // (what it is called may be nothing)
            ("MOLECULE", _) if within == 1 => now.title = whole.trim().to_string(),
            (_, []) => {}
            ("ATOM", words) => now.atom(words, number)?,
            ("BOND", words) => now.bond(words, number)?,
            ("SUBSTRUCTURE", words) => now.substructure(words),
            ("CRYSIN", words) => {
                let six: Vec<f64> = words.iter().map_while(|word| word.parse().ok()).collect();
                if let [a, b, c, alpha, beta, gamma, ..] = six[..] {
                    let cell = stated_cell([a, b, c], [alpha, beta, gamma]);
                    now.molecule.cell = cell.map(|cell| cell.filled(Filling::Crystal));
                }
            }
            _ => {}
        }
    }
    if now.begun == 0 {
        return Err(error(1, "no `@<TRIPOS>MOLECULE`: the file has no molecule"));
    }
    made.push(now.molecule()?);
    Ok(trajectory(made))
}

/// A molecule as it is read.
#[derive(Default)]
struct Reading {
    /// The line it begins at; 0 before the first.
    begun: usize,
    title: String,
    molecule: Molecule,
    /// Which atom the file's number is of; none for a lone pair.
    numbered: HashMap<String, Option<u32>>,
    /// Each atom's substructure, by its number and its name.
    of: Vec<(String, String)>,
    /// What `SUBSTRUCTURE` says of each, by its number.
    residues: HashMap<String, Residue>,
    said: Vec<(String, String)>,
    said_of_next: Vec<(String, String)>,
}

/// A substructure's residue and chain, empty where the file says neither.
#[derive(Clone, Default)]
struct Residue {
    kind: String,
    chain: String,
}

impl Reading {
    /// `number name x y z type [substructure's number [its name [charge]]]`.
    fn atom(&mut self, words: &[&str], line: usize) -> Result<(), ParseError> {
        let place = |k: usize| words.get(k)?.parse::<f64>().ok().filter(|v| v.is_finite());
        let read = (place(2), place(3), place(4), words.get(5));
        let (Some(x), Some(y), Some(z), Some(kind)) = read else {
            let found = words.join(" ");
            let what = "an atom's number, name, x, y, z and type";
            return Err(error(line, format!("expected {what}, found `{found}`")));
        };
        let word = |k: usize| words.get(k).copied().filter(|w| *w != NONE).unwrap_or("");
        if kind.eq_ignore_ascii_case("LP") {
            self.numbered.insert(words[0].into(), None);
            return Ok(());
        }
        let (name, substructure) = (word(1), word(7));
        let unknown = || error(line, format!("`{kind}` is the type of no element"));
        let element = element(kind, name, substructure).ok_or_else(unknown)?;
        let molecule = &mut self.molecule;
        let atom = molecule.elements.len() as u32;
        self.numbered.insert(words[0].into(), Some(atom));
        molecule.elements.push(element);
        molecule.positions.push([x, y, z]);
        let charge = word(8).parse().ok().filter(|q: &f32| q.is_finite());
        molecule.charges.push(charge.unwrap_or(0.0));
        molecule.labels.push(AtomLabel {
            name: name.into(),
            ..AtomLabel::default()
        });
        self.of.push((word(6).into(), substructure.into()));
        Ok(())
    }

    /// `number atom atom type`.
    fn bond(&mut self, words: &[&str], line: usize) -> Result<(), ParseError> {
        let &[_, a, b, kind, ..] = words else {
            let found = words.join(" ");
            let message = format!("expected a bond's number, two atoms and type, found `{found}`");
            return Err(error(line, message));
        };
        let of = |atom: &str| {
            let missing = || error(line, format!("a bond of atom {atom}, which is not listed"));
            self.numbered.get(atom).copied().ok_or_else(missing)
        };
        let order = match kind.to_ascii_lowercase().as_str() {
            "2" => Some(Order::Double),
            "3" => Some(Order::Triple),
            "ar" => Some(Order::Aromatic),
            "nc" => return Ok(()),
            _ => None,
        };
        if let (Some(a), Some(b)) = (of(a)?, of(b)?) {
            if a != b {
                self.molecule.bonds.insert((a.min(b), a.max(b)), order);
            }
        }
        Ok(())
    }

    /// `number name root [type [dictionary [chain [residue ...]]]]`.
    fn substructure(&mut self, words: &[&str]) {
        let word = |k: usize| words.get(k).copied().filter(|w| *w != NONE);
        let residue = Residue {
            chain: word(5).unwrap_or("").into(),
            kind: word(6).unwrap_or("").into(),
        };
        self.residues.insert(words[0].into(), residue);
    }

    /// What was read.
    fn molecule(self) -> Result<Molecule, ParseError> {
        let mut molecule = self.molecule;
        if molecule.elements.is_empty() {
            return Err(error(self.begun, "a molecule of 0 atoms"));
        }
        let alone = self.of.iter().all(|of| *of == self.of[0]);
        for (label, (number, name)) in molecule.labels.iter_mut().zip(&self.of) {
            let said = self.residues.get(number).cloned().unwrap_or_default();
            let (kind, own) = named(name, &said.kind);
            label.residue = kind.into();
            label.chain = said.chain.into();
            label.number = match own.is_empty() && !alone {
                // Which of the file's substructures it is, where its name has no number.
                true => number.as_str().into(),
                false => own.into(),
            };
        }
        let mut said = self.said;
        if is_flat(&molecule.positions) {
            said.insert(0, ("flat:".into(), "every z is 0".into()));
        }
        let title = Some(self.title.as_str()).filter(|title| *title != NONE);
        molecule.caption = caption(title.unwrap_or(""), &said);
        Ok(molecule)
    }
}

/// The residue's name and number in a substructure's `name`, `kind` being what the file says it is
/// of: `ARA1` is ARA 1, and `STI` has no number.
fn named<'a>(name: &'a str, kind: &'a str) -> (&'a str, &'a str) {
    let is_number = |rest: &str| {
        let digits = rest
            .trim_start_matches('-')
            .trim_end_matches(|c: char| c.is_alphabetic());
        rest.is_empty() || !digits.is_empty() && digits.bytes().all(|b| b.is_ascii_digit())
    };
    if !kind.is_empty() {
        let own = name.strip_prefix(kind).filter(|rest| is_number(rest));
        return (kind, own.unwrap_or(""));
    }
    let own = name.split_at_checked(3).filter(|(_, rest)| is_number(rest));
    own.unwrap_or((name, ""))
}

/// The element of an atom of type `kind` called `name` in a residue called `residue`.
fn element(kind: &str, name: &str, residue: &str) -> Option<Element> {
    let (of, is_sybyl) = match kind.split_once('.') {
        Some((of, _)) => (of, true),
        None => (kind, false),
    };
    let mut letters = of.chars();
    let shape = (letters.next()?, letters.next(), letters.next());
    match (shape, of) {
        (_, "Du" | "DU" | "Any" | "Hal" | "Het" | "Hev") => Some(Element::UNKNOWN),
        _ if is_sybyl => symbol(of),
        // GAFF's and the like: `cl` and `br`, and else the first letter: `ca` is a ring's carbon.
        ((first, ..), _) if first.is_ascii_lowercase() => match of.get(..2) {
            Some("cl" | "br") => symbol(&of[..2]),
            _ => symbol(&of[..1]),
        },
        // Sybyl's without a dot: `H`, `Cl`, `Na`.
        ((_, None, _), _) => symbol(of),
        ((_, Some(second), None), _) if second.is_ascii_lowercase() => symbol(of),
        // Amber's: `CT`, `HC`, `N3`.
        _ => Some(guessed(name, residue)).filter(|e| *e != Element::UNKNOWN),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const LIGAND: &str = "# written by someone
##########                                Name:             LIG
##########                          Grid_Score:          -29.18
@<TRIPOS>MOLECULE
ligand 7
 5 5 1 0 0
SMALL
USER_CHARGES

@<TRIPOS>ATOM
      1 N1      0.0000    0.0000    0.1000 N.ar   1  LIG7   -0.3500
      2 C1      1.3400    0.0000    0.0000 C.ar   1  LIG7    0.2000
      3 C2      2.0100    1.1600    0.0000 C.ar   1  LIG7    0.1000
      4 LP1     2.5000    1.5000    0.0000 LP     1  LIG7    0.0000
      5 CL1     3.7000    1.1600    0.0000 Cl     1  LIG7    0.0500
@<TRIPOS>BOND
     1    1    2 ar
     2    2    3 ar
     3    3    4 1
     4    3    5 1
     5    1    5 nc
";

    #[test]
    fn a_ligand_s_atoms_bonds_and_charges() {
        let t = parse(LIGAND).expect("it reads");
        let symbols: Vec<&str> = t.elements.iter().map(|e| e.symbol()).collect();
        assert_eq!(symbols, ["N", "C", "C", "Cl"], "a lone pair is no atom");
        assert_eq!(t.charges, [-0.35, 0.2, 0.1, 0.05]);
        assert_eq!(t.bonds, [(0, 1), (1, 2), (2, 3)]);
        let aromatic = Order::Aromatic;
        assert_eq!(t.orders, [((0, 1), aromatic), ((1, 2), aromatic)].into());
        assert_eq!(t.labels[3].to_string(), "CL1 LIG 7");
        assert_eq!(
            t.frames.first().comment,
            "ligand 7 · Grid_Score -29.18 · Name LIG"
        );
    }

    #[test]
    fn a_protein_s_residues_and_chains_are_what_its_substructures_say() {
        let text = "@<TRIPOS>MOLECULE
protein
 3 0 3 0 0
PROTEIN
NO_CHARGES


@<TRIPOS>ATOM
 1 CA 0.0 0.0 0.0 C.3 1 ALA12 0.0000
 2 CA 3.8 0.0 0.5 C.3 2 GLY   0.0000
 3 ZN 9.0 0.0 0.0 Zn  3 ZN301 0.0000
@<TRIPOS>SUBSTRUCTURE
 1 ALA12 1 RESIDUE 4 A ALA 1 ROOT
 2 GLY   2 RESIDUE 4 B GLY 1
 3 ZN301 3 RESIDUE 4 B ZN  0
@<TRIPOS>CRYSIN
 30.0 40.0 50.0 90.0 90.0 90.0 19 1
";
        let t = parse(text).expect("it reads");
        let labels: Vec<String> = t.labels.iter().map(|l| l.to_string()).collect();
        assert_eq!(labels, ["CA ALA 12 A", "CA GLY 2 B", "ZN ZN 301 B"]);
        assert!(t.charges.is_empty(), "every one is 0");
        let cell = t.frames.first().cell.expect("it has a cell");
        assert_eq!(cell.filling, Filling::Crystal);
    }

    #[test]
    fn an_atom_s_element_is_its_type_s() {
        let of = |kind: &str, name: &str| element(kind, name, "LIG").map(|e| e.symbol());
        for (kind, name, symbol) in [
            ("C.ar", "C1", "C"),
            ("O.co2", "O1", "O"),
            ("Ca", "CA", "Ca"),
            ("Na", "NA", "Na"),
            ("H", "H1", "H"),
            ("Co.oh", "CO", "Co"),
            // Amber's force fields name types otherwise.
            ("ca", "C1", "C"),
            ("cl", "CL1", "Cl"),
            ("na", "N1", "N"),
            ("c3", "C2", "C"),
            ("ho", "H9", "H"),
            ("CT", "C2", "C"),
            ("HC", "H2", "H"),
            ("Du", "X", "X"),
        ] {
            assert_eq!(of(kind, name), Some(symbol), "{kind} {name}");
        }
        assert_eq!(of("?.3", "C1"), None);
    }

    #[test]
    fn molecules_one_after_another_are_frames() {
        let second = LIGAND.replace("0.0000    0.0000    0.1000", "5.0000    0.0000    0.1000");
        let t = parse(&(LIGAND.to_string() + &second.replace("-29.18", "-25.07"))).expect("both");
        assert_eq!((t.elements.len(), t.frames.count()), (4, 2));
        assert_eq!(t.frames.at(1).positions[0], [5.0, 0.0, 0.1]);
        assert!(t.frames.at(1).comment.contains("Grid_Score -25.07"));
    }

    #[test]
    fn what_is_not_a_molecule_is_refused_with_its_line() {
        let refused = |text: &str| parse(text).expect_err("it is refused").to_string();
        assert_eq!(
            refused("nothing\n"),
            "line 1: no `@<TRIPOS>MOLECULE`: the file has no molecule"
        );
        assert_eq!(
            refused(&LIGAND.replace("3    5 1", "3    8 1")),
            "line 20: a bond of atom 8, which is not listed"
        );
        assert_eq!(
            refused(&LIGAND.replace("1.3400", "1.34.0")),
            "line 12: expected an atom's number, name, x, y, z and type, found `2 C1 1.34.0 0.0000 \
             0.0000 C.ar 1 LIG7 0.2000`"
        );
        assert_eq!(
            refused("@<TRIPOS>MOLECULE\nempty\n"),
            "line 1: a molecule of 0 atoms"
        );
    }
}
