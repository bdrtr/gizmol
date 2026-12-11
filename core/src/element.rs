//! Chemical elements: symbols, radii and display colours.
//!
//! Sources, so a number here can be checked rather than trusted. The table was generated from
//! the data files of ASE 3.30 (`ase/data/__init__.py`, `vdw.py`, `vdw_alvarez.py`, `colors.py`),
//! which cite them:
//! - **Covalent radii:** B. Cordero et al., "Covalent radii revisited", *Dalton Trans.* 2008,
//!   2832–2838, H–Cm. Carbon is the sp³ value (0.76 Å); Mn, Fe and Co are the low-spin values.
//! - **Van der Waals radii:** A. Bondi, *J. Phys. Chem.* 1964, 68, 441 (`B` in the table); where
//!   Bondi gives none, M. Mantina et al., *J. Phys. Chem. A* 2009, 113, 5806 (`M`); where neither
//!   does — the transition metals, lanthanides and actinides — S. Alvarez, *Dalton Trans.* 2013,
//!   42, 8617 (`A`). Bondi's set is the one space-filling pictures in the literature use, so it
//!   stays first where it has a value.
//! - **Colours:** Jmol's CPK palette (sRGB), H–Mt.
//!
//! Every element parses; one with a value missing (Z > 96 and Pm for radii, Z > 109 for colour) draws
//! with the fallbacks below, magenta when it is the colour, so it is seen. So does an atom whose
//! element its file says is not known ([`Element::UNKNOWN`]).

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

/// `(covalent Å, van der Waals Å, Jmol colour 0xRRGGBB)` by atomic number − 1; the comment
/// names the van der Waals radius's source (see the module's notes).
#[rustfmt::skip]
const TABLE: [(Option<f64>, Option<f64>, Option<u32>); 118] = [
    /*   1 H  */ (Some(0.31), Some(1.20), Some(0xFFFFFF)), // vdW B
    /*   2 He */ (Some(0.28), Some(1.40), Some(0xD9FFFF)), // vdW B
    /*   3 Li */ (Some(1.28), Some(1.82), Some(0xCC80FF)), // vdW B
    /*   4 Be */ (Some(0.96), Some(1.53), Some(0xC2FF00)), // vdW M
    /*   5 B  */ (Some(0.84), Some(1.92), Some(0xFFB5B5)), // vdW M
    /*   6 C  */ (Some(0.76), Some(1.70), Some(0x909090)), // vdW B
    /*   7 N  */ (Some(0.71), Some(1.55), Some(0x3050F8)), // vdW B
    /*   8 O  */ (Some(0.66), Some(1.52), Some(0xFF0D0D)), // vdW B
    /*   9 F  */ (Some(0.57), Some(1.47), Some(0x90E050)), // vdW B
    /*  10 Ne */ (Some(0.58), Some(1.54), Some(0xB3E3F5)), // vdW B
    /*  11 Na */ (Some(1.66), Some(2.27), Some(0xAB5CF2)), // vdW B
    /*  12 Mg */ (Some(1.41), Some(1.73), Some(0x8AFF00)), // vdW B
    /*  13 Al */ (Some(1.21), Some(1.84), Some(0xBFA6A6)), // vdW M
    /*  14 Si */ (Some(1.11), Some(2.10), Some(0xF0C8A0)), // vdW B
    /*  15 P  */ (Some(1.07), Some(1.80), Some(0xFF8000)), // vdW B
    /*  16 S  */ (Some(1.05), Some(1.80), Some(0xFFFF30)), // vdW B
    /*  17 Cl */ (Some(1.02), Some(1.75), Some(0x1FF01F)), // vdW B
    /*  18 Ar */ (Some(1.06), Some(1.88), Some(0x80D1E3)), // vdW B
    /*  19 K  */ (Some(2.03), Some(2.75), Some(0x8F40D4)), // vdW B
    /*  20 Ca */ (Some(1.76), Some(2.31), Some(0x3DFF00)), // vdW M
    /*  21 Sc */ (Some(1.70), Some(2.58), Some(0xE6E6E6)), // vdW A
    /*  22 Ti */ (Some(1.60), Some(2.46), Some(0xBFC2C7)), // vdW A
    /*  23 V  */ (Some(1.53), Some(2.42), Some(0xA6A6AB)), // vdW A
    /*  24 Cr */ (Some(1.39), Some(2.45), Some(0x8A99C7)), // vdW A
    /*  25 Mn */ (Some(1.39), Some(2.45), Some(0x9C7AC7)), // vdW A
    /*  26 Fe */ (Some(1.32), Some(2.44), Some(0xE06633)), // vdW A
    /*  27 Co */ (Some(1.26), Some(2.40), Some(0xF090A0)), // vdW A
    /*  28 Ni */ (Some(1.24), Some(1.63), Some(0x50D050)), // vdW B
    /*  29 Cu */ (Some(1.32), Some(1.40), Some(0xC88033)), // vdW B
    /*  30 Zn */ (Some(1.22), Some(1.39), Some(0x7D80B0)), // vdW B
    /*  31 Ga */ (Some(1.22), Some(1.87), Some(0xC28F8F)), // vdW B
    /*  32 Ge */ (Some(1.20), Some(2.11), Some(0x668F8F)), // vdW M
    /*  33 As */ (Some(1.19), Some(1.85), Some(0xBD80E3)), // vdW B
    /*  34 Se */ (Some(1.20), Some(1.90), Some(0xFFA100)), // vdW B
    /*  35 Br */ (Some(1.20), Some(1.85), Some(0xA62929)), // vdW B
    /*  36 Kr */ (Some(1.16), Some(2.02), Some(0x5CB8D1)), // vdW B
    /*  37 Rb */ (Some(2.20), Some(3.03), Some(0x702EB0)), // vdW M
    /*  38 Sr */ (Some(1.95), Some(2.49), Some(0x00FF00)), // vdW M
    /*  39 Y  */ (Some(1.90), Some(2.75), Some(0x94FFFF)), // vdW A
    /*  40 Zr */ (Some(1.75), Some(2.52), Some(0x94E0E0)), // vdW A
    /*  41 Nb */ (Some(1.64), Some(2.56), Some(0x73C2C9)), // vdW A
    /*  42 Mo */ (Some(1.54), Some(2.45), Some(0x54B5B5)), // vdW A
    /*  43 Tc */ (Some(1.47), Some(2.44), Some(0x3B9E9E)), // vdW A
    /*  44 Ru */ (Some(1.46), Some(2.46), Some(0x248F8F)), // vdW A
    /*  45 Rh */ (Some(1.42), Some(2.44), Some(0x0A7D8C)), // vdW A
    /*  46 Pd */ (Some(1.39), Some(1.63), Some(0x006985)), // vdW B
    /*  47 Ag */ (Some(1.45), Some(1.72), Some(0xC0C0C0)), // vdW B
    /*  48 Cd */ (Some(1.44), Some(1.58), Some(0xFFD98F)), // vdW B
    /*  49 In */ (Some(1.42), Some(1.93), Some(0xA67573)), // vdW B
    /*  50 Sn */ (Some(1.39), Some(2.17), Some(0x668080)), // vdW B
    /*  51 Sb */ (Some(1.39), Some(2.06), Some(0x9E63B5)), // vdW M
    /*  52 Te */ (Some(1.38), Some(2.06), Some(0xD47A00)), // vdW B
    /*  53 I  */ (Some(1.39), Some(1.98), Some(0x940094)), // vdW B
    /*  54 Xe */ (Some(1.40), Some(2.16), Some(0x429EB0)), // vdW B
    /*  55 Cs */ (Some(2.44), Some(3.43), Some(0x57178F)), // vdW M
    /*  56 Ba */ (Some(2.15), Some(2.68), Some(0x00C900)), // vdW M
    /*  57 La */ (Some(2.07), Some(2.98), Some(0x70D4FF)), // vdW A
    /*  58 Ce */ (Some(2.04), Some(2.88), Some(0xFFFFC7)), // vdW A
    /*  59 Pr */ (Some(2.03), Some(2.92), Some(0xD9FFC7)), // vdW A
    /*  60 Nd */ (Some(2.01), Some(2.95), Some(0xC7FFC7)), // vdW A
    /*  61 Pm */ (Some(1.99), None, Some(0xA3FFC7)), // vdW -
    /*  62 Sm */ (Some(1.98), Some(2.90), Some(0x8FFFC7)), // vdW A
    /*  63 Eu */ (Some(1.98), Some(2.87), Some(0x61FFC7)), // vdW A
    /*  64 Gd */ (Some(1.96), Some(2.83), Some(0x45FFC7)), // vdW A
    /*  65 Tb */ (Some(1.94), Some(2.79), Some(0x30FFC7)), // vdW A
    /*  66 Dy */ (Some(1.92), Some(2.87), Some(0x1FFFC7)), // vdW A
    /*  67 Ho */ (Some(1.92), Some(2.81), Some(0x00FF9C)), // vdW A
    /*  68 Er */ (Some(1.89), Some(2.83), Some(0x00E675)), // vdW A
    /*  69 Tm */ (Some(1.90), Some(2.79), Some(0x00D452)), // vdW A
    /*  70 Yb */ (Some(1.87), Some(2.80), Some(0x00BF38)), // vdW A
    /*  71 Lu */ (Some(1.87), Some(2.74), Some(0x00AB24)), // vdW A
    /*  72 Hf */ (Some(1.75), Some(2.63), Some(0x4DC2FF)), // vdW A
    /*  73 Ta */ (Some(1.70), Some(2.53), Some(0x4DA6FF)), // vdW A
    /*  74 W  */ (Some(1.62), Some(2.57), Some(0x2194D6)), // vdW A
    /*  75 Re */ (Some(1.51), Some(2.49), Some(0x267DAB)), // vdW A
    /*  76 Os */ (Some(1.44), Some(2.48), Some(0x266696)), // vdW A
    /*  77 Ir */ (Some(1.41), Some(2.41), Some(0x175487)), // vdW A
    /*  78 Pt */ (Some(1.36), Some(1.75), Some(0xD0D0E0)), // vdW B
    /*  79 Au */ (Some(1.36), Some(1.66), Some(0xFFD123)), // vdW B
    /*  80 Hg */ (Some(1.32), Some(1.55), Some(0xB8B8D0)), // vdW B
    /*  81 Tl */ (Some(1.45), Some(1.96), Some(0xA6544D)), // vdW B
    /*  82 Pb */ (Some(1.46), Some(2.02), Some(0x575961)), // vdW B
    /*  83 Bi */ (Some(1.48), Some(2.07), Some(0x9E4FB5)), // vdW M
    /*  84 Po */ (Some(1.40), Some(1.97), Some(0xAB5C00)), // vdW M
    /*  85 At */ (Some(1.50), Some(2.02), Some(0x754F45)), // vdW M
    /*  86 Rn */ (Some(1.50), Some(2.20), Some(0x428296)), // vdW M
    /*  87 Fr */ (Some(2.60), Some(3.48), Some(0x420066)), // vdW M
    /*  88 Ra */ (Some(2.21), Some(2.83), Some(0x007D00)), // vdW M
    /*  89 Ac */ (Some(2.15), Some(2.80), Some(0x70ABFA)), // vdW A
    /*  90 Th */ (Some(2.06), Some(2.93), Some(0x00BAFF)), // vdW A
    /*  91 Pa */ (Some(2.00), Some(2.88), Some(0x00A1FF)), // vdW A
    /*  92 U  */ (Some(1.96), Some(1.86), Some(0x008FFF)), // vdW B
    /*  93 Np */ (Some(1.90), Some(2.82), Some(0x0080FF)), // vdW A
    /*  94 Pu */ (Some(1.87), Some(2.81), Some(0x006BFF)), // vdW A
    /*  95 Am */ (Some(1.80), Some(2.83), Some(0x545CF2)), // vdW A
    /*  96 Cm */ (Some(1.69), Some(3.05), Some(0x785CE3)), // vdW A
    /*  97 Bk */ (None, Some(3.40), Some(0x8A4FE3)), // vdW A
    /*  98 Cf */ (None, Some(3.05), Some(0xA136D4)), // vdW A
    /*  99 Es */ (None, Some(2.70), Some(0xB31FD4)), // vdW A
    /* 100 Fm */ (None, None, Some(0xB31FBA)), // vdW -
    /* 101 Md */ (None, None, Some(0xB30DA6)), // vdW -
    /* 102 No */ (None, None, Some(0xBD0D87)), // vdW -
    /* 103 Lr */ (None, None, Some(0xC70066)), // vdW -
    /* 104 Rf */ (None, None, Some(0xCC0059)), // vdW -
    /* 105 Db */ (None, None, Some(0xD1004F)), // vdW -
    /* 106 Sg */ (None, None, Some(0xD90045)), // vdW -
    /* 107 Bh */ (None, None, Some(0xE00038)), // vdW -
    /* 108 Hs */ (None, None, Some(0xE6002E)), // vdW -
    /* 109 Mt */ (None, None, Some(0xEB0026)), // vdW -
    /* 110 Ds */ (None, None, None), // vdW -
    /* 111 Rg */ (None, None, None), // vdW -
    /* 112 Cn */ (None, None, None), // vdW -
    /* 113 Nh */ (None, None, None), // vdW -
    /* 114 Fl */ (None, None, None), // vdW -
    /* 115 Mc */ (None, None, None), // vdW -
    /* 116 Lv */ (None, None, None), // vdW -
    /* 117 Ts */ (None, None, None), // vdW -
    /* 118 Og */ (None, None, None), // vdW -
];

/// Covalent radius, Å, of an atom of no known element (ASE's for `X`). Distances show it bonded to
/// nothing ([`crate::bonds`]).
const UNKNOWN_COVALENT: f64 = 0.2;

fn data(z: u8) -> (Option<f64>, Option<f64>, Option<u32>) {
    match usize::from(z).checked_sub(1) {
        Some(row) => TABLE[row],
        None => (Some(UNKNOWN_COVALENT), None, None),
    }
}

/// A chemical element, by atomic number: 1 (H) to 118 (Og), or [`UNKNOWN`](Self::UNKNOWN).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Element(u8);

impl Element {
    /// An atom its file does not know the element of, `X`: density a crystallographer saw and could
    /// not name (the PDB's `UNX`), or a dummy atom of a calculation.
    pub const UNKNOWN: Element = Element(0);
    /// Hydrogen.
    pub const H: Element = Element(1);
    /// Carbon.
    pub const C: Element = Element(6);
    /// Nitrogen.
    pub const N: Element = Element(7);
    /// Oxygen.
    pub const O: Element = Element(8);
    /// Phosphorus.
    pub const P: Element = Element(15);

    /// The element with atomic number `z`, if there is one.
    pub fn from_number(z: u32) -> Option<Element> {
        (1..=118).contains(&z).then_some(Element(z as u8))
    }

    /// The element a file names: a symbol in any case (`Cl`, `CL`, `cl`), a symbol followed by a
    /// label's digits (`C12`, as some programs number their atoms), or an atomic number (`17`); `X`
    /// is an [unknown](Self::UNKNOWN) one.
    pub fn parse(token: &str) -> Option<Element> {
        if let Ok(z) = token.parse::<u32>() {
            return Element::from_number(z);
        }
        let letters = token.len() - token.trim_start_matches(char::is_alphabetic).len();
        let (symbol, label) = token.split_at(letters);
        if symbol.is_empty() || !label.chars().all(|c| c.is_ascii_digit()) {
            return None;
        }
        if symbol.eq_ignore_ascii_case("X") {
            return Some(Element::UNKNOWN);
        }
        SYMBOLS
            .iter()
            .position(|s| s.eq_ignore_ascii_case(symbol))
            .map(|i| Element(i as u8 + 1))
    }

    /// Atomic number; 0 for an unknown element.
    pub fn number(self) -> u32 {
        u32::from(self.0)
    }

    /// Symbol, as written in the periodic table (`Cl`); `X` for an unknown element.
    pub fn symbol(self) -> &'static str {
        match usize::from(self.0).checked_sub(1) {
            Some(row) => SYMBOLS[row],
            None => "X",
        }
    }

    /// Whether the table holds this element's radii and colour; if not, a fallback stands in for
    /// what is missing. True for H–Cm but promethium, which none of the three van der Waals
    /// sources measured.
    pub fn has_data(self) -> bool {
        let (covalent, vdw, color) = data(self.0);
        covalent.is_some() && vdw.is_some() && color.is_some()
    }

    /// Single-bond covalent radius, Å.
    pub fn covalent_radius(self) -> f64 {
        data(self.0).0.unwrap_or(FALLBACK_COVALENT)
    }

    /// Van der Waals radius, Å.
    pub fn vdw_radius(self) -> f64 {
        data(self.0).1.unwrap_or(FALLBACK_VDW)
    }

    /// Display colour, sRGB, each channel 0..1.
    pub fn color(self) -> [f32; 3] {
        data(self.0).2.map_or(FALLBACK_COLOR, |c| {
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
        for token in ["", "Xq", "Qq", "C-1", "1C", "0", "200"] {
            assert_eq!(Element::parse(token), None, "{token:?}");
        }
    }

    #[test]
    fn an_atom_of_no_known_element_is_seen_and_bonds_to_nothing() {
        let x = Element::parse("X").expect("the PDB's UNX");
        assert_eq!((x, x.symbol(), x.number()), (Element::UNKNOWN, "X", 0));
        assert_eq!(Element::parse("x1"), Some(Element::UNKNOWN));
        assert_eq!((x.vdw_radius(), x.color()), (FALLBACK_VDW, FALLBACK_COLOR));
        assert!(!x.has_data());
        // As near to a carbon as another would be bonded to it.
        let near = [[0.0; 3], [1.5, 0.0, 0.0]];
        assert!(crate::bonds::detect(&[Element::C, x], &near).is_empty());
        assert_eq!(crate::bonds::detect(&[Element::C; 2], &near).len(), 1);
    }

    #[test]
    fn the_table_holds_hydrogen_to_curium_but_promethium() {
        for z in (1..=96).filter(|&z| z != 61) {
            assert!(Element::from_number(z).unwrap().has_data(), "Z = {z}");
        }
        let pm = Element::from_number(61).unwrap();
        assert!(!pm.has_data());
        assert_eq!(
            (pm.covalent_radius(), pm.vdw_radius()),
            (1.99, FALLBACK_VDW)
        );
        // Berkelium has Alvarez's radius and Jmol's colour but no covalent radius.
        let bk = Element::from_number(97).unwrap();
        assert!(!bk.has_data());
        assert_eq!(bk.covalent_radius(), FALLBACK_COVALENT);
        assert_eq!(bk.vdw_radius(), 3.40);
        let og = Element::from_number(118).unwrap();
        assert_eq!(og.color(), FALLBACK_COLOR);
        assert_eq!(og.vdw_radius(), FALLBACK_VDW);
    }

    #[test]
    fn spot_checks_against_the_papers() {
        let z = |n| Element::from_number(n).unwrap();
        // Cordero 2008, Table 2: Fe low-spin 1.32, Au 1.36, U 1.96.
        assert_eq!(z(26).covalent_radius(), 1.32);
        assert_eq!(z(79).covalent_radius(), 1.36);
        assert_eq!(z(92).covalent_radius(), 1.96);
        // Bondi: Au 1.66; Mantina: Cs 3.43; Alvarez: Fe 2.44.
        assert_eq!(z(79).vdw_radius(), 1.66);
        assert_eq!(z(55).vdw_radius(), 3.43);
        assert_eq!(z(26).vdw_radius(), 2.44);
    }

    #[test]
    fn colours_read_as_jmol_writes_them() {
        assert_eq!(Element::H.color(), [1.0, 1.0, 1.0]);
        assert_eq!(Element::O.color(), [1.0, 13.0 / 255.0, 13.0 / 255.0]);
    }
}
