//! The CIF syntax (CIF 1.1, which mmCIF is written in): data blocks of `_tag value` items and
//! `loop_` tables. This module reads the syntax only; what the tags mean is `mmcif.rs`'s.
//!
//! The reader streams: it hands out one statement, or one loop row, at a time, borrowing from
//! the text, so a structure of a million atoms is read without a token list of millions held at
//! once. A loop's rows the caller does not want are passed over by asking for the next statement.
//!
//! Values are bare words, `'single'` or `"double"` quoted (a quote closes only where whitespace
//! follows it, so `'O5''` is not closed early by the `'` in it), or text fields — lines between a
//! `;` at the start of a line and the next such `;`. `#` begins a comment where a value could.

use super::rows::Rows;
use super::{error, ParseError};
use crate::Name;

/// A tag or a value as the file writes it, with where it is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Token<'a> {
    /// The text, without quotes or a text field's semicolons.
    pub text: &'a str,
    /// The line it starts on, from 1.
    pub line: usize,
    /// Whether it was quoted or a text field: such a token is always a value, never a tag, a
    /// keyword, or CIF's `.` and `?`.
    pub quoted: bool,
}

impl<'a> Token<'a> {
    /// The value, or `None` for CIF's `.` (does not apply) and `?` (not known).
    pub fn value(&self) -> Option<&'a str> {
        let missing = !self.quoted && matches!(self.text, "." | "?");
        (!missing).then_some(self.text)
    }

    fn is_tag(&self) -> bool {
        !self.quoted && self.text.starts_with('_')
    }

    fn is_keyword(&self) -> bool {
        // (most values are numbers: asked of every one, and answered by its first letter)
        let first = self.text.bytes().next().map(|b| b.to_ascii_lowercase());
        if self.quoted || !matches!(first, Some(b'l' | b'd' | b's' | b'g')) {
            return false;
        }
        let starts = |prefix: &str| {
            self.text
                .get(..prefix.len())
                .is_some_and(|s| s.eq_ignore_ascii_case(prefix))
        };
        self.text.eq_ignore_ascii_case("loop_")
            || starts("data_")
            || starts("save_")
            || starts("global_")
            || starts("stop_")
    }

    fn is_value(&self) -> bool {
        !self.is_tag() && !self.is_keyword()
    }
}

/// What the file says next.
#[derive(Debug, PartialEq, Eq)]
pub enum Statement<'a> {
    /// `data_NAME`: a data block begins. The token is the whole keyword.
    Data(Token<'a>),
    /// `_tag value`.
    Item(Token<'a>, Token<'a>),
    /// `loop_` and its tags. Its rows follow: [`Reader::row`] reads them, and [`Reader::statement`]
    /// passes over the ones left.
    Loop(Vec<Token<'a>>),
}

/// Reads CIF text a statement at a time.
pub struct Reader<'a> {
    text: &'a str,
    position: usize,
    line: usize,
    peeked: Option<Token<'a>>,
    /// The open loop's tag count; 0 when no loop's rows are being read.
    columns: usize,
}

impl<'a> Reader<'a> {
    /// A reader at the start of `text`.
    pub fn new(text: &'a str) -> Reader<'a> {
        Reader {
            text,
            position: 0,
            line: 1,
            peeked: None,
            columns: 0,
        }
    }

    /// The next statement, `None` at the end of the text.
    pub fn statement(&mut self) -> Result<Option<Statement<'a>>, ParseError> {
        // The rows of a loop the caller stopped reading.
        while self.columns > 0 {
            match self.peek()? {
                Some(t) if t.is_value() => {
                    self.peeked = None;
                }
                _ => self.columns = 0,
            }
        }
        let Some(token) = self.take()? else {
            return Ok(None);
        };
        if token.is_tag() {
            return match self.take()? {
                Some(value) if value.is_value() => Ok(Some(Statement::Item(token, value))),
                _ => Err(error(token.line, format!("`{}` has no value", token.text))),
            };
        }
        if !token.is_keyword() {
            return Err(error(
                token.line,
                format!("`{}` is a value with no tag before it", token.text),
            ));
        }
        let keyword = token.text.to_ascii_lowercase();
        if keyword.starts_with("data_") {
            return Ok(Some(Statement::Data(token)));
        }
        if keyword != "loop_" {
            return Err(error(
                token.line,
                format!("`{}` frames are not read", token.text),
            ));
        }
        let mut tags = Vec::new();
        while let Some(tag) = self.peek()?.filter(|t| t.is_tag()) {
            tags.push(tag);
            self.peeked = None;
        }
        if tags.is_empty() {
            return Err(error(token.line, "`loop_` with no tags after it"));
        }
        self.columns = tags.len();
        Ok(Some(Statement::Loop(tags)))
    }

    /// The open loop's next row into `row`, one value per tag; `false` once its rows are done.
    pub fn row(&mut self, row: &mut Vec<Token<'a>>) -> Result<bool, ParseError> {
        row.clear();
        while row.len() < self.columns {
            match self.peek()? {
                Some(t) if t.is_value() => {
                    row.push(t);
                    self.peeked = None;
                }
                _ if row.is_empty() => {
                    self.columns = 0;
                    return Ok(false);
                }
                _ => {
                    return Err(error(
                        row[0].line,
                        format!(
                            "a loop row with {} of the loop's {} values",
                            row.len(),
                            self.columns
                        ),
                    ))
                }
            }
        }
        Ok(self.columns > 0)
    }

    /// The next category of the data block, whether it is a loop or, of one row, items; `None` once the
    /// block is done.
    pub(super) fn category(&mut self) -> Result<Option<Category<'_, 'a>>, ParseError> {
        let (tags, items) = match self.statement()? {
            None | Some(Statement::Data(_)) => return Ok(None),
            Some(Statement::Loop(tags)) => (tags, None),
            Some(Statement::Item(tag, value)) => {
                let (mut tags, mut values) = (vec![tag], vec![value]);
                let is_of_it =
                    |t: &Token| t.is_tag() && name_of(t).eq_ignore_ascii_case(name_of(&tag));
                while self.peek()?.as_ref().is_some_and(is_of_it) {
                    if let Some(Statement::Item(tag, value)) = self.statement()? {
                        tags.push(tag);
                        values.push(value);
                    }
                }
                (tags, Some(values))
            }
        };
        Ok(Some(Category {
            reader: self,
            tags,
            items,
            row: Vec::new(),
        }))
    }

    fn peek(&mut self) -> Result<Option<Token<'a>>, ParseError> {
        if self.peeked.is_none() {
            self.peeked = self.token()?;
        }
        Ok(self.peeked)
    }

    fn take(&mut self) -> Result<Option<Token<'a>>, ParseError> {
        self.peek()?;
        Ok(self.peeked.take())
    }

    /// The next token in the text.
    fn token(&mut self) -> Result<Option<Token<'a>>, ParseError> {
        let bytes = self.text.as_bytes();
        loop {
            let Some(&b) = bytes.get(self.position) else {
                return Ok(None);
            };
            match b {
                b'\n' => {
                    self.line += 1;
                    self.position += 1;
                }
                b'#' => {
                    self.position = self.text[self.position..]
                        .find('\n')
                        .map_or(self.text.len(), |n| self.position + n);
                }
                // (all that ends a word below: a form feed passed over as a word would be one of no
                // letters, and the reader would not move on from it)
                _ if b.is_ascii_whitespace() => self.position += 1,
                _ => break,
            }
        }
        let start = self.position;
        let line = self.line;
        let at_line_start = start == 0 || bytes[start - 1] == b'\n';
        let rest = &self.text[start..];

        if at_line_start && rest.starts_with(';') {
            // A text field ends at the next line that begins with `;`.
            let Some(end) = rest.find("\n;") else {
                return Err(error(line, "a text field (`;`) that is not closed"));
            };
            let body = rest[1..end].strip_suffix('\r').unwrap_or(&rest[1..end]);
            self.line += rest[..end + 1].matches('\n').count();
            self.position = start + end + 2;
            return Ok(Some(Token {
                text: body,
                line,
                quoted: true,
            }));
        }

        if let Some(quote) = rest.chars().next().filter(|&c| c == '\'' || c == '"') {
            let body = &rest[1..];
            let mut offset = 0;
            loop {
                let Some(found) = body[offset..].find([quote, '\n']) else {
                    return Err(error(
                        line,
                        format!("a {quote}-quoted value that is not closed"),
                    ));
                };
                let at = offset + found;
                if body.as_bytes()[at] == b'\n' {
                    return Err(error(
                        line,
                        format!("a {quote}-quoted value that is not closed on its line"),
                    ));
                }
                let after = body.as_bytes().get(at + 1);
                if after.is_none_or(|c| c.is_ascii_whitespace()) {
                    self.position = start + 1 + at + 1;
                    return Ok(Some(Token {
                        text: &body[..at],
                        line,
                        quoted: true,
                    }));
                }
                offset = at + 1;
            }
        }

        let length = rest
            .bytes()
            .position(|b| b.is_ascii_whitespace())
            .unwrap_or(rest.len());
        self.position = start + length;
        Ok(Some(Token {
            text: &rest[..length],
            line,
            quoted: false,
        }))
    }
}

/// The category a tag names, `_cell` of `_cell.length_a`: all of it in a tag without a dot.
fn name_of<'a>(tag: &Token<'a>) -> &'a str {
    tag.text.split_once('.').map_or(tag.text, |(name, _)| name)
}

/// A category as the text has it, whose [`Rows`] are read as they are asked for.
pub(super) struct Category<'r, 'a> {
    reader: &'r mut Reader<'a>,
    /// Its items' tags: one at least.
    pub tags: Vec<Token<'a>>,
    /// The values of one written as items, until its row is asked for.
    items: Option<Vec<Token<'a>>>,
    row: Vec<Token<'a>>,
}

impl<'a> Category<'_, 'a> {
    /// What it is called: `_atom_site`.
    pub fn name(&self) -> &'a str {
        name_of(&self.tags[0])
    }
}

impl Rows for Category<'_, '_> {
    fn items(&self) -> Vec<String> {
        let items = self.tags.iter().filter_map(|tag| tag.text.split_once('.'));
        items.map(|(_, item)| item.to_ascii_lowercase()).collect()
    }

    fn texts(&mut self, item: &str) -> Option<usize> {
        let name = self.name();
        let is_it = |(category, tagged): (&str, &str)| {
            category.eq_ignore_ascii_case(name) && tagged.eq_ignore_ascii_case(item)
        };
        let mut tags = self.tags.iter();
        tags.position(|tag| tag.text.split_once('.').is_some_and(is_it))
    }

    fn numbers(&mut self, item: &str) -> Option<usize> {
        self.texts(item)
    }

    fn advance(&mut self) -> Result<bool, ParseError> {
        if let Some(items) = self.items.take() {
            self.row = items;
            return Ok(true);
        }
        self.reader.row(&mut self.row)
    }

    fn text(&self, column: usize) -> Option<&str> {
        self.row[column].value()
    }

    fn name(&self, column: usize) -> Option<Name> {
        self.row[column].value().map(Name::new)
    }

    fn number(&self, column: usize) -> Option<f64> {
        self.row[column].value()?.parse().ok()
    }

    fn said(&self, column: usize) -> String {
        self.row[column].text.into()
    }

    fn line(&self) -> usize {
        self.row.first().unwrap_or(&self.tags[0]).line
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn statements(text: &str) -> Result<Vec<String>, ParseError> {
        let mut reader = Reader::new(text);
        let mut out = Vec::new();
        let mut row = Vec::new();
        while let Some(s) = reader.statement()? {
            out.push(match s {
                Statement::Data(t) => format!("data {}", t.text),
                Statement::Item(tag, value) => format!("{} = {:?}", tag.text, value.value()),
                Statement::Loop(tags) => {
                    let names: Vec<&str> = tags.iter().map(|t| t.text).collect();
                    let mut rows = Vec::new();
                    while reader.row(&mut row)? {
                        let values: Vec<String> = row
                            .iter()
                            .map(|t| format!("{}@{}", t.value().unwrap_or("-"), t.line))
                            .collect();
                        rows.push(values.join(" "));
                    }
                    format!("loop {} | {}", names.join(" "), rows.join(" | "))
                }
            });
        }
        Ok(out)
    }

    #[test]
    fn items_loops_quotes_text_fields_and_comments() {
        let text = "\
data_1ABC
# a comment
_struct.title 'Crystal structure of it''s'   # quoted, then a comment
_struct.pdbx_descriptor \"O5' and #3\"
_exptl.method
;X-RAY
DIFFRACTION
;
loop_
_atom_site.id
_atom_site.label_atom_id
_atom_site.label_alt_id
1 \"O5'\" . 2 C1' ?
3 'N1'
A
_cell.length_a 61.2
";
        assert_eq!(
            statements(text).unwrap(),
            [
                "data data_1ABC",
                "_struct.title = Some(\"Crystal structure of it''s\")",
                "_struct.pdbx_descriptor = Some(\"O5' and #3\")",
                "_exptl.method = Some(\"X-RAY\\nDIFFRACTION\")",
                "loop _atom_site.id _atom_site.label_atom_id _atom_site.label_alt_id \
                 | 1@13 O5'@13 -@13 | 2@13 C1'@13 -@13 | 3@14 N1@14 A@15",
                "_cell.length_a = Some(\"61.2\")",
            ]
        );
    }

    #[test]
    fn rows_left_unread_are_passed_over() {
        let text = "data_x\nloop_\n_a.b\n_a.c\n1 2\n3 4\n_d.e 5\n";
        let mut reader = Reader::new(text);
        let mut row = Vec::new();
        reader.statement().unwrap();
        assert!(matches!(
            reader.statement().unwrap(),
            Some(Statement::Loop(_))
        ));
        assert!(reader.row(&mut row).unwrap());
        assert_eq!(row[1].text, "2");
        let Some(Statement::Item(tag, value)) = reader.statement().unwrap() else {
            panic!("the item after the loop");
        };
        assert_eq!((tag.text, value.text, value.line), ("_d.e", "5", 7));
        assert_eq!(reader.statement().unwrap(), None);
    }

    #[test]
    fn a_form_feed_is_space_between_values() {
        // A spoiled file had one in a loop's row; the reader stayed on it for ever.
        let text = "data_x\nloop_\n_a.b\n_a.c\n1 \x0c2\n3\x0c4\n_d.e 5\n";
        assert_eq!(
            statements(text).unwrap()[1..],
            ["loop _a.b _a.c | 1@5 2@5 | 3@6 4@6", "_d.e = Some(\"5\")"]
        );
        let mut reader = Reader::new(text);
        while reader.statement().unwrap().is_some() {}
    }

    #[test]
    fn a_quoted_dot_is_a_value() {
        let text = "data_x\n_a.b '.'\n_a.c .\n";
        assert_eq!(
            statements(text).unwrap()[1..],
            ["_a.b = Some(\".\")", "_a.c = None"]
        );
    }

    #[test]
    fn errors_name_the_line() {
        let cases = [
            (
                "data_x\nloop_\n_a.b\n_a.c\n1 2\n3\n",
                6,
                "a loop row with 1 of the loop's 2 values",
            ),
            ("data_x\n_a.b\n_a.c 1\n", 2, "`_a.b` has no value"),
            (
                "data_x\n\n_a.b 'open\n",
                3,
                "a '-quoted value that is not closed on its line",
            ),
            (
                "data_x\n_a.b\n;never closed\n",
                3,
                "a text field (`;`) that is not closed",
            ),
            ("data_x\nloop_\n1 2\n", 2, "`loop_` with no tags after it"),
            (
                "data_x\n_a.b 1 2\n",
                2,
                "`2` is a value with no tag before it",
            ),
            (
                "data_x\nsave_frame\n",
                2,
                "`save_frame` frames are not read",
            ),
        ];
        for (text, line, message) in cases {
            let e = statements(text).unwrap_err();
            assert_eq!((e.line, e.message.as_str()), (line, message), "{text:?}");
        }
    }
}
