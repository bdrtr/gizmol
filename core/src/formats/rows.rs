//! A category of a CIF file, row by row, however the file has it: written out as text
//! ([`super::cif`]) or in columns of numbers ([`super::bcif`]). What its items mean is the same, and is
//! worked out once ([`super::mmcif`]).

use super::ParseError;
use crate::Name;

/// The rows of one category, one after another.
///
/// Its columns are asked for before its rows are, each by its item's name in any case and without the
/// category's: what comes back says which one a row is asked for. One that the file has and that cannot
/// be read is the error of the first row.
pub(super) trait Rows {
    /// Every item it has, lower case.
    fn items(&self) -> Vec<String>;

    /// The column of `item`, to read as text.
    fn texts(&mut self, item: &str) -> Option<usize>;

    /// The column of `item`, to read as numbers alone.
    fn numbers(&mut self, item: &str) -> Option<usize>;

    /// Goes to the next row, at first to the first; `false` when there are no more.
    fn advance(&mut self) -> Result<bool, ParseError>;

    /// What the row has in a column of texts, or `None` for CIF's `.` (does not apply) and `?` (not
    /// known).
    fn text(&self, column: usize) -> Option<&str>;

    /// The same as a name, for a text that many rows have.
    fn name(&self, column: usize) -> Option<Name>;

    /// What the row has in a column of numbers; `None` too for what is not one.
    fn number(&self, column: usize) -> Option<f64>;

    /// What a message says the row has in a column: as the file writes it, if it does.
    fn said(&self, column: usize) -> String;

    /// Where the row is, as [`ParseError::line`] says it; before the first, where the category is.
    fn line(&self) -> usize;
}
