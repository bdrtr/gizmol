//! A colour as someone says it: by one of the names that CSS has for colours, or as `#rrggbb`.

use std::fmt::{self, Display, Formatter};

use super::written;

/// A colour someone chose, sRGB: how much red, green and blue.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Rgb(pub [u8; 3]);

impl Rgb {
    /// The colour `said`: `orange`, `Dark Orange`, `#ff8c00`, `#f80`, or `ff8c00`, as a shell takes a `#`
    /// for a remark.
    pub fn read(said: &str) -> Option<Rgb> {
        let said = said.trim().to_ascii_lowercase();
        let plain = said.replace([' ', '-'], "");
        let named = NAMES.iter().find(|(name, _)| *name == plain);
        if let Some((_, colour)) = named {
            return Some(Rgb::of(*colour));
        }
        let digits = said.strip_prefix('#').unwrap_or(&said);
        if !digits.chars().all(|c| c.is_ascii_hexdigit()) {
            return None;
        }
        let number = u32::from_str_radix(digits, 16).ok()?;
        match digits.len() {
            6 => Some(Rgb::of(number)),
            // (each digit twice)
            3 if said.starts_with('#') => {
                let digit = |k: u32| (number >> (4 * k) & 0xF) as u8 * 0x11;
                Some(Rgb([digit(2), digit(1), digit(0)]))
            }
            _ => None,
        }
    }

    /// The colour `0xRRGGBB`.
    const fn of(colour: u32) -> Rgb {
        let [_, red, green, blue] = colour.to_be_bytes();
        Rgb([red, green, blue])
    }

    /// The same number.
    fn number(self) -> u32 {
        let [red, green, blue] = self.0;
        u32::from_be_bytes([0, red, green, blue])
    }

    /// It from 0 to 1, as everything is drawn in.
    pub fn shares(self) -> [f32; 3] {
        written(self.number())
    }
}

/// Its name, if it has one, or `#rrggbb`: [`read`](Rgb::read) has the same colour of it.
impl Display for Rgb {
    fn fmt(&self, f: &mut Formatter) -> fmt::Result {
        let number = self.number();
        match NAMES.iter().find(|(_, colour)| *colour == number) {
            Some((name, _)) => f.write_str(name),
            None => write!(f, "#{number:06x}"),
        }
    }
}

/// The colours CSS names (W3C, CSS Color Module Level 4, 6.1), in the order of the alphabet; but of two
/// names for one, the one it is written by first.
#[rustfmt::skip]
const NAMES: [(&str, u32); 148] = [
    ("aliceblue", 0xF0F8FF),
    ("antiquewhite", 0xFAEBD7),
    ("cyan", 0x00FFFF),
    ("aqua", 0x00FFFF),
    ("aquamarine", 0x7FFFD4),
    ("azure", 0xF0FFFF),
    ("beige", 0xF5F5DC),
    ("bisque", 0xFFE4C4),
    ("black", 0x000000),
    ("blanchedalmond", 0xFFEBCD),
    ("blue", 0x0000FF),
    ("blueviolet", 0x8A2BE2),
    ("brown", 0xA52A2A),
    ("burlywood", 0xDEB887),
    ("cadetblue", 0x5F9EA0),
    ("chartreuse", 0x7FFF00),
    ("chocolate", 0xD2691E),
    ("coral", 0xFF7F50),
    ("cornflowerblue", 0x6495ED),
    ("cornsilk", 0xFFF8DC),
    ("crimson", 0xDC143C),
    ("darkblue", 0x00008B),
    ("darkcyan", 0x008B8B),
    ("darkgoldenrod", 0xB8860B),
    ("darkgreen", 0x006400),
    ("darkgrey", 0xA9A9A9),
    ("darkgray", 0xA9A9A9),
    ("darkkhaki", 0xBDB76B),
    ("darkmagenta", 0x8B008B),
    ("darkolivegreen", 0x556B2F),
    ("darkorange", 0xFF8C00),
    ("darkorchid", 0x9932CC),
    ("darkred", 0x8B0000),
    ("darksalmon", 0xE9967A),
    ("darkseagreen", 0x8FBC8F),
    ("darkslateblue", 0x483D8B),
    ("darkslategrey", 0x2F4F4F),
    ("darkslategray", 0x2F4F4F),
    ("darkturquoise", 0x00CED1),
    ("darkviolet", 0x9400D3),
    ("deeppink", 0xFF1493),
    ("deepskyblue", 0x00BFFF),
    ("dimgrey", 0x696969),
    ("dimgray", 0x696969),
    ("dodgerblue", 0x1E90FF),
    ("firebrick", 0xB22222),
    ("floralwhite", 0xFFFAF0),
    ("forestgreen", 0x228B22),
    ("magenta", 0xFF00FF),
    ("fuchsia", 0xFF00FF),
    ("gainsboro", 0xDCDCDC),
    ("ghostwhite", 0xF8F8FF),
    ("gold", 0xFFD700),
    ("goldenrod", 0xDAA520),
    ("green", 0x008000),
    ("greenyellow", 0xADFF2F),
    ("grey", 0x808080),
    ("gray", 0x808080),
    ("honeydew", 0xF0FFF0),
    ("hotpink", 0xFF69B4),
    ("indianred", 0xCD5C5C),
    ("indigo", 0x4B0082),
    ("ivory", 0xFFFFF0),
    ("khaki", 0xF0E68C),
    ("lavender", 0xE6E6FA),
    ("lavenderblush", 0xFFF0F5),
    ("lawngreen", 0x7CFC00),
    ("lemonchiffon", 0xFFFACD),
    ("lightblue", 0xADD8E6),
    ("lightcoral", 0xF08080),
    ("lightcyan", 0xE0FFFF),
    ("lightgoldenrodyellow", 0xFAFAD2),
    ("lightgreen", 0x90EE90),
    ("lightgrey", 0xD3D3D3),
    ("lightgray", 0xD3D3D3),
    ("lightpink", 0xFFB6C1),
    ("lightsalmon", 0xFFA07A),
    ("lightseagreen", 0x20B2AA),
    ("lightskyblue", 0x87CEFA),
    ("lightslategrey", 0x778899),
    ("lightslategray", 0x778899),
    ("lightsteelblue", 0xB0C4DE),
    ("lightyellow", 0xFFFFE0),
    ("lime", 0x00FF00),
    ("limegreen", 0x32CD32),
    ("linen", 0xFAF0E6),
    ("maroon", 0x800000),
    ("mediumaquamarine", 0x66CDAA),
    ("mediumblue", 0x0000CD),
    ("mediumorchid", 0xBA55D3),
    ("mediumpurple", 0x9370DB),
    ("mediumseagreen", 0x3CB371),
    ("mediumslateblue", 0x7B68EE),
    ("mediumspringgreen", 0x00FA9A),
    ("mediumturquoise", 0x48D1CC),
    ("mediumvioletred", 0xC71585),
    ("midnightblue", 0x191970),
    ("mintcream", 0xF5FFFA),
    ("mistyrose", 0xFFE4E1),
    ("moccasin", 0xFFE4B5),
    ("navajowhite", 0xFFDEAD),
    ("navy", 0x000080),
    ("oldlace", 0xFDF5E6),
    ("olive", 0x808000),
    ("olivedrab", 0x6B8E23),
    ("orange", 0xFFA500),
    ("orangered", 0xFF4500),
    ("orchid", 0xDA70D6),
    ("palegoldenrod", 0xEEE8AA),
    ("palegreen", 0x98FB98),
    ("paleturquoise", 0xAFEEEE),
    ("palevioletred", 0xDB7093),
    ("papayawhip", 0xFFEFD5),
    ("peachpuff", 0xFFDAB9),
    ("peru", 0xCD853F),
    ("pink", 0xFFC0CB),
    ("plum", 0xDDA0DD),
    ("powderblue", 0xB0E0E6),
    ("purple", 0x800080),
    ("rebeccapurple", 0x663399),
    ("red", 0xFF0000),
    ("rosybrown", 0xBC8F8F),
    ("royalblue", 0x4169E1),
    ("saddlebrown", 0x8B4513),
    ("salmon", 0xFA8072),
    ("sandybrown", 0xF4A460),
    ("seagreen", 0x2E8B57),
    ("seashell", 0xFFF5EE),
    ("sienna", 0xA0522D),
    ("silver", 0xC0C0C0),
    ("skyblue", 0x87CEEB),
    ("slateblue", 0x6A5ACD),
    ("slategrey", 0x708090),
    ("slategray", 0x708090),
    ("snow", 0xFFFAFA),
    ("springgreen", 0x00FF7F),
    ("steelblue", 0x4682B4),
    ("tan", 0xD2B48C),
    ("teal", 0x008080),
    ("thistle", 0xD8BFD8),
    ("tomato", 0xFF6347),
    ("turquoise", 0x40E0D0),
    ("violet", 0xEE82EE),
    ("wheat", 0xF5DEB3),
    ("white", 0xFFFFFF),
    ("whitesmoke", 0xF5F5F5),
    ("yellow", 0xFFFF00),
    ("yellowgreen", 0x9ACD32),
];

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_colour_is_read_by_its_name_and_by_its_numbers() {
        let orange = Some(Rgb([0xFF, 0x8C, 0x00]));
        for said in [
            "darkorange",
            " Dark Orange",
            "dark-orange",
            "#FF8C00",
            "ff8c00",
        ] {
            assert_eq!(Rgb::read(said), orange, "{said}");
        }
        assert_eq!(Rgb::read("#f80"), Some(Rgb([0xFF, 0x88, 0x00])));
        assert_eq!(Rgb::read("gray"), Rgb::read("grey"));
        for said in [
            "", "#", "orangish", "#ff8c0", "#ff8c00f", "f80", "+12345", "#é12345",
        ] {
            assert_eq!(Rgb::read(said), None, "{said}");
        }
        assert_eq!(Rgb([255, 0, 51]).shares(), [1.0, 0.0, 0.2]);
    }

    #[test]
    fn a_colour_written_is_read_as_it_was() {
        for (name, colour) in NAMES {
            let colour = Rgb::of(colour);
            assert_eq!(Rgb::read(name), Some(colour));
            assert_eq!(Rgb::read(&colour.to_string()), Some(colour), "{name}");
        }
        let written = |said: &str| Rgb::read(said).map(|c| c.to_string()).unwrap_or_default();
        assert_eq!(written("#ffa500"), "orange");
        assert_eq!(written("gray"), "grey");
        assert_eq!(written("fuchsia"), "magenta");
        assert_eq!(written("#12AB0F"), "#12ab0f");
    }
}
