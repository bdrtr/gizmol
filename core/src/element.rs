//! Chemical elements: symbols, radii and display colours.
//!
//! Sources, so a number here can be checked rather than trusted:
//! - **Covalent radii:** B. Cordero et al., "Covalent radii revisited", *Dalton Trans.* 2008,
//!   2832–2838. Carbon is the sp³ value (0.76 Å); Mn, Fe and Co are the low-spin values.
//! - **Van der Waals radii:** A. Bondi, *J. Phys. Chem.* 1964, 68, 441; where Bondi gives none,
//!   M. Mantina et al., *J. Phys. Chem. A* 2009, 113, 5806 (Be, B, Al, Ca, Ge). Sc–Fe and Co have
//!   no value in either and take [`FALLBACK_VDW`].
//! - **Colours:** Jmol's CPK palette (sRGB).
//!
//! The table covers H–Kr and I. Every element parses, but one outside the table draws with the
//! fallbacks below — magenta, so it is seen — until its data is added from a source.

/// Covalent radius, Å, of an element with no data in the table.
pub const FALLBACK_COVALENT: f64 = 1.5;
/// Van der Waals radius, Å, of an element with no value in the table.
pub const FALLBACK_VDW: f64 = 2.0;
/// Colour of an element with no data in the table (sRGB): magenta, to stand out.
pub const FALLBACK_COLOR: [f32; 3] = [1.0, 0.078, 0.576];

const SYMBOLS: [&str; 118] = [
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl",
    "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As",
    "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In",
    "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb",
    "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl",
    "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk",
    "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh",
    "Fl", "Mc", "Lv", "Ts", "Og",
];

/// `(covalent Å, van der Waals Å if known, Jmol colour 0xRRGGBB)` by atomic number.
fn data(z: u8) -> Option<(f64, Option<f64>, u32)> {
    Some(match z {
        1 => (0.31, Some(1.20), 0xFFFFFF),
        2 => (0.28, Some(1.40), 0xD9FFFF),
        3 => (1.28, Some(1.82), 0xCC80FF),
        4 => (0.96, Some(1.53), 0xC2FF00),
        5 => (0.84, Some(1.92), 0xFFB5B5),
        6 => (0.76, Some(1.70), 0x909090),
        7 => (0.71, Some(1.55), 0x3050F8),
        8 => (0.66, Some(1.52), 0xFF0D0D),
        9 => (0.57, Some(1.47), 0x90E050),
        10 => (0.58, Some(1.54), 0xB3E3F5),
        11 => (1.66, Some(2.27), 0xAB5CF2),
        12 => (1.41, Some(1.73), 0x8AFF00),
        13 => (1.21, Some(1.84), 0xBFA6A6),
        14 => (1.11, Some(2.10), 0xF0C8A0),
        15 => (1.07, Some(1.80), 0xFF8000),
        16 => (1.05, Some(1.80), 0xFFFF30),
        17 => (1.02, Some(1.75), 0x1FF01F),
        18 => (1.06, Some(1.88), 0x80D1E3),
        19 => (2.03, Some(2.75), 0x8F40D4),
        20 => (1.76, Some(2.31), 0x3DFF00),
        21 => (1.70, None, 0xE6E6E6),
        22 => (1.60, None, 0xBFC2C7),
        23 => (1.53, None, 0xA6A6AB),
        24 => (1.39, None, 0x8A99C7),
        25 => (1.39, None, 0x9C7AC7),
        26 => (1.32, None, 0xE06633),
        27 => (1.26, None, 0xF090A0),
        28 => (1.24, Some(1.63), 0x50D050),
        29 => (1.32, Some(1.40), 0xC88033),
        30 => (1.22, Some(1.39), 0x7D80B0),
        31 => (1.22, Some(1.87), 0xC28F8F),
        32 => (1.20, Some(2.11), 0x668F8F),
        33 => (1.19, Some(1.85), 0xBD80E3),
        34 => (1.20, Some(1.90), 0xFFA100),
        35 => (1.20, Some(1.85), 0xA62929),
        36 => (1.16, Some(2.02), 0x5CB8D1),
        53 => (1.39, Some(1.98), 0x940094),
        _ => return None,
    })
}

/// A chemical element, by atomic number: 1 (H) to 118 (Og).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Element(u8);

impl Element {
    /// Hydrogen.
    pub const H: Element = Element(1);
    /// Carbon.
    pub const C: Element = Element(6);
    /// Nitrogen.
    pub const N: Element = Element(7);
    /// Oxygen.
    pub const O: Element = Element(8);

    /// The element with atomic number `z`, if there is one.
    pub fn from_number(z: u32) -> Option<Element> {
        (1..=118).contains(&z).then_some(Element(z as u8))
    }

    /// The element a file names: a symbol in any case (`Cl`, `CL`, `cl`), a symbol followed by a
    /// label's digits (`C12`, as some programs number their atoms), or an atomic number (`17`).
    pub fn parse(token: &str) -> Option<Element> {
        if let Ok(z) = token.parse::<u32>() {
            return Element::from_number(z);
        }
        let letters = token.len() - token.trim_start_matches(char::is_alphabetic).len();
        let (symbol, label) = token.split_at(letters);
        if symbol.is_empty() || !label.chars().all(|c| c.is_ascii_digit()) {
            return None;
        }
        SYMBOLS
            .iter()
            .position(|s| s.eq_ignore_ascii_case(symbol))
            .map(|i| Element(i as u8 + 1))
    }

    /// Atomic number.
    pub fn number(self) -> u32 {
        u32::from(self.0)
    }

    /// Symbol, as written in the periodic table (`Cl`).
    pub fn symbol(self) -> &'static str {
        SYMBOLS[usize::from(self.0) - 1]
    }

    /// Whether the table holds this element's radii and colour; if not, the fallbacks are used.
    pub fn has_data(self) -> bool {
        data(self.0).is_some()
    }

    /// Single-bond covalent radius, Å.
    pub fn covalent_radius(self) -> f64 {
        data(self.0).map_or(FALLBACK_COVALENT, |d| d.0)
    }

    /// Van der Waals radius, Å.
    pub fn vdw_radius(self) -> f64 {
        data(self.0).and_then(|d| d.1).unwrap_or(FALLBACK_VDW)
    }

    /// Display colour, sRGB, each channel 0..1.
    pub fn color(self) -> [f32; 3] {
        data(self.0).map_or(FALLBACK_COLOR, |d| {
            let c = d.2;
            [(c >> 16) & 0xFF, (c >> 8) & 0xFF, c & 0xFF].map(|v| v as f32 / 255.0)
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn symbols_run_from_hydrogen_to_oganesson_in_order() {
        assert_eq!(Element::from_number(1).unwrap().symbol(), "H");
        assert_eq!(Element::from_number(26).unwrap().symbol(), "Fe");
        assert_eq!(Element::from_number(53).unwrap().symbol(), "I");
        assert_eq!(Element::from_number(79).unwrap().symbol(), "Au");
        assert_eq!(Element::from_number(118).unwrap().symbol(), "Og");
        assert_eq!(Element::from_number(0), None);
        assert_eq!(Element::from_number(119), None);
    }

    #[test]
    fn a_file_names_an_element_in_any_case_with_a_label_or_by_number() {
        let cl = Element::from_number(17);
        for token in ["Cl", "CL", "cl", "Cl1", "CL12", "17"] {
            assert_eq!(Element::parse(token), cl, "{token}");
        }
        assert_eq!(Element::parse("C"), Some(Element::C));
        assert_eq!(Element::parse("Ca"), Element::from_number(20));
        for token in ["", "X", "Qq", "C-1", "1C", "0", "200"] {
            assert_eq!(Element::parse(token), None, "{token:?}");
        }
    }

    #[test]
    fn the_table_holds_hydrogen_to_krypton_and_iodine() {
        for z in (1..=36).chain([53]) {
            assert!(Element::from_number(z).unwrap().has_data(), "Z = {z}");
        }
        let gold = Element::from_number(79).unwrap();
        assert!(!gold.has_data());
        assert_eq!(gold.covalent_radius(), FALLBACK_COVALENT);
        assert_eq!(gold.color(), FALLBACK_COLOR);
        assert_eq!(Element::from_number(26).unwrap().vdw_radius(), FALLBACK_VDW);
    }

    #[test]
    fn colours_read_as_jmol_writes_them() {
        assert_eq!(Element::H.color(), [1.0, 1.0, 1.0]);
        assert_eq!(Element::O.color(), [1.0, 13.0 / 255.0, 13.0 / 255.0]);
    }
}
