//! The selections' language, read: words into an [`Expression`], or what is wrong and where.

use super::{Comparison, Expression, Kind, Number, Pattern, SelectError};
use crate::secondary::Secondary;
use crate::Element;

/// The longest a word that is none of the language's can be to be taken for a residue's name: the
/// archive's are up to 5 letters and digits, GROMACS's too.
const LONGEST_NAME: usize = 5;

/// How deep parentheses and `not`s may go, for a text of nothing else not to run out of stack.
const DEEPEST: usize = 200;

/// A piece of the text.
#[derive(Clone, Debug, PartialEq)]
struct Token<'a> {
    text: &'a str,
    /// Where it begins, characters.
    at: usize,
    kind: TokenKind,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum TokenKind {
    Word,
    /// Between double quotes: a name whatever it says.
    Quoted,
    /// A bracket, a comma, a comparison, or a sign for a word: `&`, `|`, `!`.
    Sign,
}

/// Reads a selection's text.
pub(super) fn parse(text: &str) -> Result<Expression, SelectError> {
    let tokens = tokens(text)?;
    let mut parser = Parser {
        tokens: &tokens,
        next: 0,
        end: text.trim_end().chars().count(),
        depth: 0,
    };
    let expression = parser.either()?;
    match parser.peek() {
        None => Ok(expression),
        Some(t) if t.text == ")" => Err(error(t.at, "this `)` closes nothing")),
        Some(t) => Err(unjoined(t)),
    }
}

/// `token` follows a whole selection, and nothing says how the two go together.
fn unjoined(token: &Token) -> SelectError {
    error(
        token.at,
        format!(
            "`and` or `or` is missing before `{}`: `chain A and 40-60`; a comma is between names \
             of one kind: `chain A, B`",
            token.text
        ),
    )
}

/// `name` as a selection has it after `chain` or `structure`: in quotes unless it is read as that name without.
pub(super) fn quoted(name: &str) -> String {
    let plain = |c: char| c.is_alphanumeric() || "-_'".contains(c);
    match !name.is_empty() && name.chars().all(plain) {
        true => name.to_string(),
        false => format!("\"{name}\""),
    }
}

fn error(at: usize, message: impl Into<String>) -> SelectError {
    SelectError {
        message: message.into(),
        at: Some(at),
    }
}

fn tokens(text: &str) -> Result<Vec<Token<'_>>, SelectError> {
    let mut found = Vec::new();
    let mut chars = text.char_indices().enumerate().peekable();
    while let Some((at, (start, c))) = chars.next() {
        let kind = match c {
            c if c.is_whitespace() => continue,
            '"' => {
                let end = chars.by_ref().find(|(_, (_, c))| *c == '"');
                let Some((_, (end, _))) = end else {
                    return Err(error(at, "this `\"` is not closed"));
                };
                found.push(Token {
                    text: &text[start + 1..end],
                    at,
                    kind: TokenKind::Quoted,
                });
                continue;
            }
            '(' | ')' | ',' | '&' | '|' | '!' => TokenKind::Sign,
            '<' | '>' | '=' => {
                chars.next_if(|(_, (_, c))| *c == '=');
                TokenKind::Sign
            }
            _ => {
                let in_word = |c: char| !c.is_whitespace() && !"\"(),&|!<>=".contains(c);
                while chars.next_if(|(_, (_, c))| in_word(*c)).is_some() {}
                TokenKind::Word
            }
        };
        let end = chars.peek().map_or(text.len(), |(_, (end, _))| *end);
        found.push(Token {
            text: &text[start..end],
            at,
            kind,
        });
    }
    Ok(found)
}

/// What a word of the language is followed by or stands for.
enum Word {
    /// It is a selection.
    Is(Expression),
    And,
    Or,
    Not,
    /// Chains' names follow.
    Chain,
    /// Structures' names or numbers follow.
    Structure,
    /// Residues' numbers or names follow.
    Residue,
    /// Residues' names follow.
    ResidueName,
    /// Atoms' names follow.
    Atom,
    /// Elements follow.
    Element,
    /// Conformations' letters follow.
    Alternate,
    /// A comparison and a number follow.
    Occupancy,
    /// Atoms' numbers in the file follow.
    Serial,
    /// A protein of UniProt's, and numbers in it, follow.
    Protein,
    /// Kinds of UniProt's features follow.
    Feature,
    /// Domains' names follow.
    Domain,
    /// A comparison and a number follow.
    BFactor,
    /// The same.
    Charge,
    /// A distance, `of` and a selection follow.
    Within,
    /// A selection follows, whose whole residues it is.
    Residues,
    /// A selection follows, whose whole chains it is; or, after all, chains' names.
    Chains,
    /// `same residue as`, `same chain as`.
    Same,
}

/// The word of the language `text` is, in any case.
fn word(text: &str) -> Option<Word> {
    let is = |expression| Some(Word::Is(expression));
    let kind = |kind| Some(Word::Is(Expression::Kind(kind)));
    let structure = |kind| Some(Word::Is(Expression::Structure(kind)));
    match text.to_ascii_lowercase().as_str() {
        "all" | "everything" => is(Expression::All),
        "none" | "nothing" => is(Expression::None),
        "protein" | "proteins" => kind(Kind::Protein),
        "dna" => kind(Kind::Dna),
        "rna" => kind(Kind::Rna),
        "nucleic" => kind(Kind::Nucleic),
        "polymer" | "polymers" => kind(Kind::Polymer),
        "water" | "waters" | "solvent" => kind(Kind::Water),
        "ion" | "ions" => kind(Kind::Ion),
        "ligand" | "ligands" => kind(Kind::Ligand),
        "sugar" | "sugars" => is(Expression::Sugar),
        "metal" | "metals" => is(Expression::Metal),
        "paired" => is(Expression::Paired(true)),
        "unpaired" => is(Expression::Paired(false)),
        "backbone" | "mainchain" => is(Expression::Backbone),
        "sidechain" | "sidechains" => is(Expression::Sidechain),
        "helix" | "helices" => structure(Secondary::Helix),
        "strand" | "strands" | "sheet" | "sheets" => structure(Secondary::Sheet),
        "coil" | "coils" | "loop" | "loops" => structure(Secondary::Coil),
        "neighbours" | "neighbors" => is(Expression::Neighbours),
        "hydrogen" | "hydrogens" => is(Expression::Element(Element::H)),
        "and" | "&" => Some(Word::And),
        "or" | "|" => Some(Word::Or),
        "not" | "!" => Some(Word::Not),
        "chain" | "segid" => Some(Word::Chain),
        "structure" | "structures" | "model" | "models" => Some(Word::Structure),
        "residue" | "resi" | "resid" | "resnum" => Some(Word::Residue),
        "resname" | "resn" => Some(Word::ResidueName),
        "atom" | "atoms" | "name" => Some(Word::Atom),
        "element" | "elem" => Some(Word::Element),
        "alt" | "altloc" => Some(Word::Alternate),
        "occupancy" => Some(Word::Occupancy),
        "serial" => Some(Word::Serial),
        "uniprot" => Some(Word::Protein),
        "feature" | "features" => Some(Word::Feature),
        "variant" | "variants" => is(Expression::Feature(vec![crate::features::VARIANT.into()])),
        "domain" | "domains" => Some(Word::Domain),
        "b" | "bfactor" | "beta" | "confidence" | "plddt" => Some(Word::BFactor),
        "charge" => Some(Word::Charge),
        "within" => Some(Word::Within),
        "residues" | "byres" => Some(Word::Residues),
        "chains" | "bychain" => Some(Word::Chains),
        "same" => Some(Word::Same),
        _ => None,
    }
}

/// Whether `text` says something other than a residue's name where a selection is expected.
fn is_word(text: &str) -> bool {
    word(text).is_some() || text.eq_ignore_ascii_case("of") || text.eq_ignore_ascii_case("as")
}

struct Parser<'a> {
    tokens: &'a [Token<'a>],
    next: usize,
    /// Where the text ends, characters.
    end: usize,
    depth: usize,
}

impl<'a> Parser<'a> {
    fn peek(&self) -> Option<&'a Token<'a>> {
        self.tokens.get(self.next)
    }

    /// The next token, if it is not a quoted name and `wanted` is true of it; it is passed.
    fn take_if(&mut self, wanted: impl Fn(&str) -> bool) -> Option<&'a Token<'a>> {
        let next = self.peek()?;
        let taken = next.kind != TokenKind::Quoted && wanted(next.text);
        self.next += usize::from(taken);
        taken.then_some(next)
    }

    fn takes(&mut self, text: &str) -> bool {
        self.take_if(|t| t.eq_ignore_ascii_case(text)).is_some()
    }

    /// Where the next token is, or the end.
    fn at(&self) -> usize {
        self.peek().map_or(self.end, |t| t.at)
    }

    /// `X or X…`.
    fn either(&mut self) -> Result<Expression, SelectError> {
        let mut left = self.both()?;
        while self
            .take_if(|t| matches!(word(t), Some(Word::Or)))
            .is_some()
        {
            left = Expression::Or(Box::new(left), Box::new(self.both()?));
        }
        Ok(left)
    }

    /// `X and X…`.
    fn both(&mut self) -> Result<Expression, SelectError> {
        let mut left = self.one()?;
        while self
            .take_if(|t| matches!(word(t), Some(Word::And)))
            .is_some()
        {
            left = Expression::And(Box::new(left), Box::new(self.one()?));
        }
        Ok(left)
    }

    /// One selection: a word and what follows it, or one in brackets.
    fn one(&mut self) -> Result<Expression, SelectError> {
        self.depth += 1;
        if self.depth > DEEPEST {
            return Err(error(self.at(), "this goes too deep"));
        }
        let read = self.one_of_any_depth();
        self.depth -= 1;
        read
    }

    fn one_of_any_depth(&mut self) -> Result<Expression, SelectError> {
        let Some(token) = self.peek() else {
            return Err(error(
                self.end,
                "a selection is missing here: `protein`, `chain A`, `40-60`, `HEM`…",
            ));
        };
        if self.takes("(") {
            let inner = self.either()?;
            return match self.peek() {
                _ if self.takes(")") => Ok(inner),
                Some(next) => Err(unjoined(next)),
                None => Err(error(token.at, "this `(` is not closed")),
            };
        }
        if token.kind == TokenKind::Quoted {
            return Ok(Expression::Residue(self.names("a residue's name", false)?));
        }
        if let Some(word) = word(token.text) {
            self.next += 1;
            return self.after(word, token);
        }
        if token.text.starts_with('#') {
            return self.serials();
        }
        if token.kind == TokenKind::Sign {
            return Err(error(
                token.at,
                format!("a selection is missing before `{}`", token.text),
            ));
        }
        self.residues_or_names()
    }

    /// What `word`, which was just read as `token`, says with what follows it.
    fn after(&mut self, word: Word, token: &Token) -> Result<Expression, SelectError> {
        let boxed = |x| Ok::<_, SelectError>(Box::new(x));
        Ok(match word {
            Word::Is(expression) => expression,
            Word::And | Word::Or => {
                return Err(error(
                    token.at,
                    format!("a selection is missing before `{}`", token.text),
                ))
            }
            Word::Not => Expression::Not(boxed(self.one()?)?),
            Word::Residues => Expression::Residues(boxed(self.one()?)?),
            Word::Chains => {
                let named = self.peek().is_some_and(|t| {
                    t.kind == TokenKind::Quoted || t.kind == TokenKind::Word && !is_word(t.text)
                });
                match named {
                    true => Expression::Chain(self.names("a chain's name", true)?),
                    false => Expression::Chains(boxed(self.one()?)?),
                }
            }
            Word::Same => {
                let residue = self.takes("residue");
                if !residue && !self.takes("chain") || !self.takes("as") {
                    return Err(error(
                        token.at,
                        "it is `same residue as` or `same chain as`, and a selection",
                    ));
                }
                let x = Box::new(self.one()?);
                match residue {
                    true => Expression::Residues(x),
                    false => Expression::Chains(x),
                }
            }
            Word::Chain => Expression::Chain(self.names("a chain's name", true)?),
            Word::Structure => Expression::Of(self.names("a structure's name or number", false)?),
            Word::ResidueName => Expression::Residue(self.names("a residue's name", false)?),
            Word::Residue => self.residues_or_names()?,
            Word::Atom => Expression::Atom(self.names("an atom's name", false)?),
            Word::Element => self.elements()?,
            Word::Alternate => {
                Expression::Alternate(self.names("a conformation's letter, or none,", false)?)
            }
            Word::Occupancy => {
                let (comparison, number) = self.compared(token, "occupancy < 1")?;
                Expression::Occupancy(comparison, number)
            }
            Word::Serial => self.serials()?,
            Word::Protein => self.proteins()?,
            Word::Domain => {
                let names = self.names("a domain's name or accession, or pfam or cath,", false)?;
                Expression::Domain(names.into_iter().map(|name| name.name).collect())
            }
            Word::Feature => {
                let kinds = self.names("a kind of UniProt's features, as active-site,", false)?;
                Expression::Feature(kinds.into_iter().map(|kind| kind.name).collect())
            }
            Word::BFactor => {
                let (comparison, number) = self.compared(token, "b > 50")?;
                Expression::BFactor(comparison, number)
            }
            Word::Charge => {
                let (comparison, number) = self.compared(token, "charge < 0")?;
                Expression::Charge(comparison, number)
            }
            Word::Within => self.within()?,
        })
    }

    /// Names with commas between them.
    fn names(&mut self, what: &str, exact_case: bool) -> Result<Vec<Pattern>, SelectError> {
        let mut names = Vec::new();
        loop {
            let token = self.name(what)?;
            let open = token.kind == TokenKind::Word && token.text.ends_with('*');
            names.push(Pattern {
                name: token.text[..token.text.len() - usize::from(open)].to_string(),
                open,
                exact_case,
            });
            if !self.takes(",") {
                return Ok(names);
            }
        }
    }

    /// The next token, which has to be a name.
    fn name(&mut self, what: &str) -> Result<&'a Token<'a>, SelectError> {
        match self.peek() {
            Some(token) if token.kind != TokenKind::Sign => {
                self.next += 1;
                Ok(token)
            }
            _ => Err(error(self.at(), format!("{what} is missing here"))),
        }
    }

    /// Residues by number or by name, with commas between them: `40-60, 75`, `HEM, HOH`.
    fn residues_or_names(&mut self) -> Result<Expression, SelectError> {
        let mut said: Option<Expression> = None;
        let mut numbers = Vec::new();
        loop {
            let token = self.name("a residue's number or name")?;
            let one = match range(token.text) {
                Some(Ok(range)) if token.kind == TokenKind::Word => {
                    numbers.push(range);
                    None
                }
                Some(Err(())) if token.kind == TokenKind::Word => {
                    return Err(error(
                        token.at,
                        format!("`{}` ends before it begins", token.text),
                    ))
                }
                _ => Some(residue(token)?),
            };
            said = match (said, one) {
                (Some(a), Some(b)) => Some(Expression::Or(Box::new(a), Box::new(b))),
                (a, b) => a.or(b),
            };
            if !self.takes(",") {
                break;
            }
        }
        let numbers = (!numbers.is_empty()).then_some(Expression::Number(numbers));
        Ok(match (said, numbers) {
            (Some(a), Some(b)) => Expression::Or(Box::new(a), Box::new(b)),
            (a, b) => a.or(b).expect("at least one was read"),
        })
    }

    fn elements(&mut self) -> Result<Expression, SelectError> {
        let mut said: Option<Expression> = None;
        loop {
            let token = self.name("an element")?;
            let letters = token.text.chars().all(|c| c.is_ascii_alphabetic());
            let element = Element::parse(token.text).filter(|_| letters);
            let element =
                element.ok_or_else(|| error(token.at, format!("no element `{}`", token.text)))?;
            let element = Expression::Element(element);
            said = Some(match said {
                Some(others) => Expression::Or(Box::new(others), Box::new(element)),
                None => element,
            });
            if !self.takes(",") {
                return Ok(said.expect("one was just read"));
            }
        }
    }

    /// Atoms' numbers: `#1-100, 120`; after `serial`, without the `#`.
    fn serials(&mut self) -> Result<Expression, SelectError> {
        let mut ranges = Vec::new();
        loop {
            let token = self.name("an atom's number")?;
            let text = token.text.strip_prefix('#').unwrap_or(token.text);
            let (first, last) = text.split_once('-').unwrap_or((text, text));
            let number = |t: &str| t.parse::<usize>().ok().filter(|&n| n > 0);
            let (Some(first), Some(last)) = (number(first), number(last)) else {
                return Err(error(
                    token.at,
                    format!(
                        "`{}` is not an atom's number in the file: `#120`, `#1-100`",
                        token.text
                    ),
                ));
            };
            if last < first {
                let message = format!("`{}` ends before it begins", token.text);
                return Err(error(token.at, message));
            }
            ranges.push(first..=last);
            if !self.takes(",") {
                return Ok(Expression::Serial(ranges));
            }
        }
    }

    /// Proteins of UniProt's and numbers in them, with commas between: `uniprot P69905`, `uniprot 58-87, 92`,
    /// `uniprot P69905, 58-87`.
    fn proteins(&mut self) -> Result<Expression, SelectError> {
        let (mut proteins, mut ranges) = (Vec::new(), Vec::new());
        loop {
            let token = self.name("a protein's accession in UniProt, or numbers in one,")?;
            let text = token.text;
            let (first, last) = text.split_once('-').unwrap_or((text, text));
            let number = |t: &str| t.parse::<u32>().ok().filter(|&n| n > 0);
            match (number(first), number(last)) {
                (Some(first), Some(last)) if last < first => {
                    return Err(error(token.at, format!("`{text}` ends before it begins")));
                }
                (Some(first), Some(last)) => ranges.push(first..=last),
                // (an isoform's accession has a dash too: P12345-2)
                _ if text.starts_with(|c: char| c.is_ascii_alphabetic()) => {
                    proteins.push(text.to_ascii_uppercase())
                }
                _ => {
                    let message = format!(
                        "`{text}` is neither a protein's accession nor a number in one: `uniprot P69905, 58-87`"
                    );
                    return Err(error(token.at, message));
                }
            }
            if !self.takes(",") {
                return Ok(Expression::Protein(proteins, ranges));
            }
        }
    }

    /// What `word` is compared with, and how, as in `example`.
    fn compared(&mut self, word: &Token, example: &str) -> Result<(Comparison, f32), SelectError> {
        let how = format!("`{}` is compared with a number: `{example}`", word.text);
        let sign = self.take_if(|t| t.starts_with(['<', '>', '=']));
        let comparison = match sign.map(|t| t.text) {
            Some("<") => Comparison::Less,
            Some("<=") => Comparison::LessOrEqual,
            Some(">") => Comparison::Greater,
            Some(">=") => Comparison::GreaterOrEqual,
            Some(_) => Comparison::Equal,
            None => return Err(error(self.at(), how)),
        };
        let at = self.at();
        let number = self.take_if(|t| t.parse::<f32>().is_ok_and(f32::is_finite));
        let number = number.and_then(|t| t.text.parse().ok());
        let number = number.ok_or_else(|| error(at, how))?;
        Ok((comparison, number))
    }

    fn within(&mut self) -> Result<Expression, SelectError> {
        let how = "it is `within`, a distance in Å, `of` and a selection: `within 5 of ligand`";
        let at = self.at();
        let reach = self.take_if(|_| true);
        let reach = reach.and_then(|t| t.text.trim_end_matches(['Å', 'Å']).parse::<f64>().ok());
        let reach = reach.filter(|r| r.is_finite() && *r > 0.0 && *r <= 10_000.0);
        let reach = reach.ok_or_else(|| error(at, how))?;
        self.takes("Å");
        if !self.takes("of") {
            return Err(error(self.at(), how));
        }
        Ok(Expression::Within(reach, Box::new(self.one()?)))
    }
}

/// A residue said by its name.
fn residue(token: &Token) -> Result<Expression, SelectError> {
    let open = token.kind == TokenKind::Word && token.text.ends_with('*');
    let name = &token.text[..token.text.len() - usize::from(open)];
    if token.kind == TokenKind::Quoted || open {
        return Ok(Expression::Residue(vec![Pattern {
            name: name.to_string(),
            open,
            exact_case: false,
        }]));
    }
    // A misspelt word is said to be one here, if it cannot be a name.
    if name.chars().count() > LONGEST_NAME || !name.chars().all(char::is_alphanumeric) {
        let message = format!(
            "`{name}` is not a word of selections, nor can it be a residue's number or name"
        );
        return Err(error(token.at, message));
    }
    Ok(Expression::Bare(name.to_string()))
}

/// `40-60` or `52A` as residues' numbers: none for what is no number, an error for a range that
/// ends before it begins.
fn range(text: &str) -> Option<Result<std::ops::RangeInclusive<Number>, ()>> {
    if let Some(one) = Number::parse(text) {
        return Some(Ok(one.clone()..=one));
    }
    // The dash between them is one after a digit or a code, not a minus.
    let (dash, _) = text.match_indices('-').find(|(at, _)| *at > 0)?;
    let (first, last) = (
        Number::parse(&text[..dash])?,
        Number::parse(&text[dash + 1..])?,
    );
    Some(match first <= last {
        true => Ok(first..=last),
        false => Err(()),
    })
}
