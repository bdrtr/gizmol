//! What the wwPDB's validation report says of each residue of an entry: how well it fits the density, whether
//! its atoms clash with others, whether its bonds and angles, its backbone and its side chain are as hardly
//! any are. The report is the archive's own judgement of the entry, made when it was deposited and since;
//! [`crate::ramachandran`] and [`crate::rotamers`] work the same verdicts out of the structure shown.

use std::io::Read;

use crate::tables::field;
use crate::Trajectory;

/// What the report says of one residue.
#[derive(Clone, Debug, PartialEq)]
pub struct Residue {
    /// Its chain, as the authors named it.
    pub chain: String,
    /// Its number, as the authors gave it, with its insertion code.
    pub number: String,
    /// What kind it is: `LEU`.
    pub name: String,
    /// How far its fit to the density is from that of its kind at the entry's resolution, in standard
    /// deviations: over 2 is an outlier. None where the entry has no data, and for a residue without.
    #[doc(alias("RSRZ"))]
    pub fit: Option<f32>,
    /// How well the density worked out of the model alone agrees with the density measured, about it: 1 is
    /// all, under 0.8 is little.
    #[doc(alias("RSCC"))]
    pub agreement: Option<f32>,
    /// How many of its atoms are too near to another's.
    pub clashes: u32,
    /// How many of its bonds, angles, chiral centres and planes are far from what they should be.
    pub geometry: u32,
    /// What the report says of its backbone's angles: `Favored`, `Allowed`, `OUTLIER`; none where it says
    /// nothing, as of a chain's ends.
    pub backbone: Option<String>,
    /// Whether its side chain is bent as hardly any is.
    pub is_odd_rotamer: bool,
}

impl Residue {
    /// In how many of the report's ways it is an outlier, of five: its fit, clashes, geometry, backbone and
    /// side chain.
    pub fn outliers(&self) -> u32 {
        let kinds = [
            self.fit.is_some_and(|fit| fit > 2.0),
            self.clashes > 0,
            self.geometry > 0,
            self.backbone.as_deref() == Some("OUTLIER"),
            self.is_odd_rotamer,
        ];
        kinds.into_iter().map(u32::from).sum()
    }
}

/// The validation report of an entry, residue by residue.
#[doc(alias("wwPDB validation"))]
#[derive(Clone, Debug, PartialEq)]
pub struct Report {
    /// The entry it is of: `1IEP`.
    pub entry: String,
    /// Its residues, in the report's order: of the first model, each in its first conformation.
    pub residues: Vec<Residue>,
}

/// The value of attribute `name` in the start of an XML element, `tag`.
fn attribute<'a>(tag: &'a str, name: &str) -> Option<&'a str> {
    let mut rest = tag;
    loop {
        let at = rest.find(name)?;
        let (before, after) = (&rest[..at], &rest[at + name.len()..]);
        let begins = before.ends_with(|c: char| c.is_whitespace());
        if let (true, Some(value)) = (begins, after.strip_prefix("=\"")) {
            return value.split('"').next();
        }
        rest = after;
    }
}

impl Report {
    /// The report in the wwPDB's XML (`…_validation.xml`), gzipped or not.
    pub fn read(mut bytes: &[u8]) -> Result<Report, String> {
        let mut text = String::new();
        let read = match bytes.starts_with(&[0x1f, 0x8b]) {
            true => flate2::read::MultiGzDecoder::new(bytes).read_to_string(&mut text),
            false => bytes.read_to_string(&mut text),
        };
        read.map_err(|_| "this is not a validation report of the wwPDB's".to_string())?;
        Report::parse(&text)
    }

    /// The same out of the XML's text.
    pub fn parse(text: &str) -> Result<Report, String> {
        let wrong = || String::from("this is not a validation report of the wwPDB's");
        if !text.contains("<wwPDB-validation-information") {
            return Err(wrong());
        }
        let entry = text.find("<Entry ").and_then(|at| {
            let tag = &text[at..at + text[at..].find('>')?];
            attribute(tag, "pdbid").map(String::from)
        });
        const START: &str = "<ModelledSubgroup ";
        let mut residues: Vec<Residue> = Vec::new();
        let mut first_model: Option<&str> = None;
        let mut rest = text;
        while let Some(at) = rest.find(START) {
            let after = &rest[at..];
            let end = after.find('>').ok_or_else(wrong)?;
            let tag = &after[..end];
            // What is said of its atoms follows, unless the element ends where it began.
            let (within, next) = match tag.ends_with('/') {
                true => ("", end + 1),
                false => {
                    let close = after.find("</ModelledSubgroup>").ok_or_else(wrong)?;
                    (&after[end + 1..close], close)
                }
            };
            rest = &after[next..];
            let get = |name: &str| attribute(tag, name).map(str::trim);
            let (Some(chain), Some(number), Some(name)) =
                (get("chain"), get("resnum"), get("resname"))
            else {
                return Err(wrong());
            };
            let model = get("model").unwrap_or("1");
            if *first_model.get_or_insert(model) != model {
                continue;
            }
            let number = format!("{number}{}", get("icode").unwrap_or(""));
            // (another conformation of the residue before: the first is the one that is read)
            if residues
                .last()
                .is_some_and(|last| last.chain == chain && last.number == number)
            {
                continue;
            }
            let count = |element: &str| within.matches(element).count() as u32;
            let geometry = [
                "<bond-outlier",
                "<angle-outlier",
                "<chiral-outlier",
                "<plane-outlier",
            ];
            let numbered = |name: &str| get(name).and_then(|value| value.parse::<f32>().ok());
            residues.push(Residue {
                chain: chain.into(),
                number,
                name: name.into(),
                fit: numbered("rsrz"),
                agreement: numbered("rscc"),
                clashes: count("<clash "),
                geometry: geometry.into_iter().map(count).sum(),
                backbone: get("rama").map(String::from),
                is_odd_rotamer: get("rota") == Some("OUTLIER"),
            });
        }
        if residues.is_empty() {
            return Err("the report says nothing of any residue".into());
        }
        Ok(Report {
            entry: entry.unwrap_or_default(),
            residues,
        })
    }

    /// It in a line: of how many residues it is, and how many are outliers in each way.
    pub fn said(&self) -> String {
        let count = |is: &dyn Fn(&Residue) -> bool| self.residues.iter().filter(|r| is(r)).count();
        let fitted = count(&|r| r.fit.is_some());
        let fit = match fitted {
            0 => "no fit to the density, as the entry has no data".to_string(),
            _ => format!(
                "{} fit the density badly",
                count(&|r| r.fit.is_some_and(|fit| fit > 2.0))
            ),
        };
        format!(
            "{}: {} residues: {fit}, {} have clashes, {} odd bonds or angles, {} are Ramachandran outliers, \
             {} rotamer outliers",
            self.entry,
            self.residues.len(),
            count(&|r| r.clashes > 0),
            count(&|r| r.geometry > 0),
            count(&|r| r.backbone.as_deref() == Some("OUTLIER")),
            count(&|r| r.is_odd_rotamer),
        )
    }

    /// The names of the columns of [`table`](Self::table) that are numbers, which residues can be coloured
    /// by.
    pub const NUMBERS: [&str; 5] = ["RSRZ", "RSCC", "clashes", "geometry", "outliers"];

    /// It as a table, a line a residue, which [`crate::values`] reads: the chain and the number, then RSRZ
    /// and RSCC, how many clashes and odd bonds or angles, in how many ways it is an outlier, and what is
    /// said of its backbone and its side chain. Of the residues `wanted` alone.
    pub fn table(&self, wanted: impl Fn(&Residue) -> bool) -> String {
        let mut table = String::from(
            "chain,number,residue,RSRZ,RSCC,clashes,geometry,outliers,Ramachandran,rotamer\n",
        );
        let number = |value: Option<f32>| value.map_or(String::new(), |value| value.to_string());
        for residue in self.residues.iter().filter(|residue| wanted(residue)) {
            let rotamer = match residue.is_odd_rotamer {
                true => "OUTLIER",
                false => "",
            };
            table += &format!(
                "{},{},{},{},{},{},{},{},{},{rotamer}\n",
                field(&residue.chain),
                field(&residue.number),
                field(&residue.name),
                number(residue.fit),
                number(residue.agreement),
                residue.clashes,
                residue.geometry,
                residue.outliers(),
                residue.backbone.as_deref().unwrap_or(""),
            );
        }
        table
    }

    /// The same of the residues of `trajectory` with an atom `marked`, by their chains and numbers.
    pub fn table_of(&self, trajectory: &Trajectory, marked: &[bool]) -> String {
        let mut asked = std::collections::HashSet::new();
        for residue in trajectory.residues() {
            let first = residue.start as usize;
            if marked[first..residue.end as usize].contains(&true) {
                let label = &trajectory.labels[first];
                asked.insert((label.chain.to_string(), label.number.to_string()));
            }
        }
        self.table(|residue| asked.contains(&(residue.chain.clone(), residue.number.clone())))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A report as the wwPDB writes it, of four residues of crambin and what could be said of them: the
    /// tests' own.
    const REPORT: &str = include_str!("../tests/data/wwpdb/1crn_validation.xml");

    #[test]
    fn a_report_is_read_residue_by_residue() {
        let report = Report::parse(REPORT).expect("it reads");
        // (the first model's, each in its first conformation)
        assert_eq!((report.entry.as_str(), report.residues.len()), ("1CRN", 4));
        let second = &report.residues[1];
        assert_eq!((second.fit, second.agreement), (Some(3.25), Some(0.712)));
        assert_eq!(
            (second.clashes, second.geometry, second.outliers()),
            (2, 1, 5)
        );
        assert_eq!(report.residues[2].outliers(), 1);
        assert_eq!(
            (report.residues[3].number.as_str(), report.residues[3].fit),
            ("4A", None)
        );
        let said = "1CRN: 4 residues: 1 fit the density badly, 1 have clashes, 2 odd bonds or angles, 1 are \
                    Ramachandran outliers, 1 rotamer outliers";
        assert_eq!(report.said(), said);
        let table = report.table(|_| true);
        let rows: Vec<&str> = table.lines().collect();
        assert_eq!(rows[2], "A,2,THR,3.25,0.712,2,1,5,OUTLIER,OUTLIER");
        assert_eq!(rows[4], "A,4A,CYS,,,0,0,0,Allowed,");
        // The same gzipped, and what is none.
        let mut zipped = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        std::io::Write::write_all(&mut zipped, REPORT.as_bytes()).expect("in memory");
        assert_eq!(
            Report::read(&zipped.finish().expect("in memory")),
            Ok(report)
        );
        assert!(Report::read(b"<html>").is_err() && Report::parse("").is_err());
    }

    #[test]
    fn its_table_colours_residues_and_is_had_of_some_of_them() {
        let report = Report::parse(REPORT).expect("it reads");
        let crambin = include_str!("../tests/data/1crn.pdb");
        let t = crate::formats::pdb::parse(crambin).expect("crambin");
        // What the table of values reads: the fit of the first three, the fourth is another residue here.
        let table =
            crate::values::Table::read(&report.table(|_| true), Some("RSRZ")).expect("a table");
        let with = t.with_values(&table, "RSRZ", None).expect("some have one");
        assert_eq!(with.valued(&crate::polymer::Polymer::of(&with)).0, 3);
        let first: Vec<bool> = (0..t.elements.len()).map(|atom| atom < 10).collect();
        assert_eq!(report.table_of(&t, &first).lines().count(), 3);
    }
}
