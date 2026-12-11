//! A picture's size on paper. A journal's column is 85 mm wide, not some number of pixels: how many
//! those are follows from how finely it prints, and how large letters are in it from its height.

use std::fmt;

/// How large a picture is on paper, and how finely it is drawn for it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Paper {
    /// Its width and height, mm.
    pub size: [f64; 2],
    /// Its pixels an inch.
    pub dpi: f64,
}

/// What is usual for a picture in print, pixels an inch.
pub const USUAL_DPI: f64 = 300.0;

/// An inch, mm, and the points in one: what letters are measured in.
const INCH: f64 = 25.4;
const POINTS: f64 = 72.0;

/// The shortest and the longest side a picture is drawn at, pixels.
pub const SIDES: (u32, u32) = (16, 8192);

/// A piece of what was written: a number, or a word.
#[derive(Clone, Debug, PartialEq)]
enum Piece {
    Number(f64),
    Word(String),
}

impl Paper {
    /// What `text` says: `85 x 60 mm`, `3.5x2.4in`, `17.4 x 10 cm at 600 dpi`.
    pub fn read(text: &str) -> Result<Paper, String> {
        use Piece::{Number, Word};
        let bad = || format!("{text}: give a width and a height, as 85x60mm, or 85x60mm 600dpi");
        let pieces = pieces(text).ok_or_else(bad)?;
        let (width, height, unit, dpi) = match &pieces[..] {
            [Number(w), Word(by), Number(h), Word(unit), rest @ ..] if by == "x" => {
                (w, h, unit, rest)
            }
            [Number(w), Word(one), Word(by), Number(h), Word(unit), rest @ ..]
                if by == "x" && one == unit =>
            {
                (w, h, unit, rest)
            }
            _ => return Err(bad()),
        };
        let unit = match unit.as_str() {
            "mm" => 1.0,
            "cm" => 10.0,
            "in" | "inch" | "inches" => INCH,
            _ => return Err(bad()),
        };
        let dpi = match dpi {
            [] => USUAL_DPI,
            [Number(dpi), Word(said)] if said == "dpi" => *dpi,
            _ => return Err(bad()),
        };
        // To a hundredth of a millimetre, as it is written.
        let paper = Paper {
            size: [width, height].map(|side| (side * unit * 100.0).round() / 100.0),
            dpi,
        };
        paper.check()
    }

    /// It, if a picture of it can be drawn; else why not.
    pub fn check(self) -> Result<Paper, String> {
        let [w, h] = self.sides();
        let (least, most) = (f64::from(SIDES.0), f64::from(SIDES.1));
        match [w, h].iter().all(|side| (least..=most).contains(side)) {
            true => Ok(self),
            false => Err(format!(
                "{self} is {w:.0} × {h:.0} pixels: {least} to {most} a side can be drawn"
            )),
        }
    }

    /// Its sides in pixels.
    fn sides(&self) -> [f64; 2] {
        self.size.map(|side| (side / INCH * self.dpi).round())
    }

    /// Its width and height, pixels.
    pub fn pixels(&self) -> (u32, u32) {
        let [w, h] = self.sides().map(|side| side as u32);
        (w, h)
    }

    /// How much of its height `points` are.
    pub fn share(&self, points: f64) -> f64 {
        points / POINTS * INCH / self.size[1]
    }

    /// Its width over its height.
    pub fn shape(&self) -> f64 {
        self.size[0] / self.size[1]
    }

    /// Its pixels a metre, as a PNG states them.
    pub fn pixels_a_metre(&self) -> u32 {
        (self.dpi / INCH * 1000.0).round() as u32
    }
}

impl fmt::Display for Paper {
    /// `85 × 60 mm, 300 dpi`, which [`Paper::read`] reads.
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        let [w, h] = self.size;
        write!(f, "{w} × {h} mm, {} dpi", self.dpi)
    }
}

/// The numbers and the words of `text`; none where it has something else.
fn pieces(text: &str) -> Option<Vec<Piece>> {
    let text = text.to_lowercase().replace(['×', '*'], "x");
    let text = text.replace('"', "in").replace('@', " at ");
    let mut pieces = Vec::new();
    let mut rest = text.trim_start();
    while let Some(first) = rest.chars().next() {
        let is_number = |c: char| c.is_ascii_digit() || c == '.';
        let alike = |c: char| match is_number(first) {
            true => is_number(c),
            false => c.is_ascii_alphabetic(),
        };
        let (piece, after) = rest.split_at(rest.find(|c| !alike(c)).unwrap_or(rest.len()));
        match piece {
            "" => return None,
            "at" => {}
            _ if is_number(first) => {
                let number = piece
                    .parse()
                    .ok()
                    .filter(|n: &f64| n.is_finite() && *n > 0.0);
                pieces.push(Piece::Number(number?));
            }
            _ => pieces.push(Piece::Word(piece.to_string())),
        }
        rest = after.trim_start_matches([' ', ',', '\t']);
    }
    Some(pieces)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_size_is_read_as_people_write_it() {
        let column = Paper {
            size: [85.0, 60.0],
            dpi: 300.0,
        };
        for text in [
            "85x60mm",
            "85 x 60 mm",
            "85 mm × 60 mm",
            "8.5X6cm",
            "85*60 MM at 300dpi",
            "85x60mm@300dpi",
        ] {
            assert_eq!(Paper::read(text), Ok(column), "{text}");
        }
        assert_eq!(column.pixels(), (1004, 709));
        let fine = Paper::read("3.5 x 2 in, 600 dpi").expect("inches");
        assert_eq!((fine.size, fine.dpi), ([88.9, 50.8], 600.0));
        assert_eq!(fine.pixels(), (2100, 1200));
        assert_eq!(Paper::read("3.5\" x 2\" 600dpi"), Ok(fine));
        // 7.2 points are a tenth of an inch, of two.
        assert!((fine.share(7.2) - 0.05).abs() < 1e-12);
        assert!((fine.shape() - 1.75).abs() < 1e-12);
        assert_eq!(column.pixels_a_metre(), 11811);
        for paper in [column, fine] {
            assert_eq!(Paper::read(&paper.to_string()), Ok(paper), "{paper}");
        }
    }

    #[test]
    fn what_is_no_size_says_so() {
        for text in [
            "",
            "85mm",
            "85x60",
            "85x60px",
            "85x-60mm",
            "0x60mm",
            "85cm x 60mm",
            "85x60mm 300",
            "x60mm",
        ] {
            let said = Paper::read(text).expect_err(text);
            assert!(said.contains("as 85x60mm"), "{said}");
        }
        let large = Paper::read("1 x 1 m");
        assert!(large.is_err());
        let large = Paper::read("500 x 400 mm 600dpi").expect_err("large");
        assert_eq!(
            large,
            "500 × 400 mm, 600 dpi is 11811 × 9449 pixels: 16 to 8192 a side can be drawn"
        );
    }
}
