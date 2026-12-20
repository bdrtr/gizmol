//! What the colours of a drawing mean, as the key beside a figure says it: which chain, element,
//! kind of bead or structure has which colour, and what the ends of a scale are. Of what is drawn
//! alone, so that a key is as short as it can be: an element with no atom in the drawing is not in
//! it.

use std::collections::HashMap;

use crate::bead::{Kind, Size};
use crate::colour::hydrophobicity::{self, of_atoms};
use crate::colour::{self, Colouring, CHAINS};
use crate::contacts::{self, Contact};
use crate::contour::three_digits;
use crate::map::Unit;
use crate::measure::signed;
use crate::polymer::{NucleicAcid, Polymer};
use crate::scene::Plan;
use crate::secondary::Secondary;
use crate::sugars::{Symbol, SYMBOLS};
use crate::values;
use crate::{Bead, Element, Particle, Trajectory};

/// A line of a key.
#[derive(Clone, Debug, PartialEq)]
pub enum Entry {
    /// A colour, sRGB 0–1, and what has it.
    Colour([f32; 3], String),
    /// A scale of colours.
    Scale {
        /// What it is of, and in which unit.
        of: String,
        /// Its colours, sRGB 0–1, one after another from its lower end to its upper.
        colours: Vec<[f32; 3]>,
        /// What its ends are.
        ends: [String; 2],
    },
}

/// The potential that surfaces are coloured by, as far as a key says it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Potential {
    /// Its unit.
    pub unit: Unit,
    /// How far its colours go on either side of zero.
    pub ends: f64,
    /// Whether some of the surface is where its map does not reach.
    pub is_beyond: bool,
}

/// How many colours a scale is given as: enough that its steps are not seen.
const STEPS: usize = 48;

/// How many of one colour are named in its line, before it says that there are more.
const NAMED: usize = 6;

/// The key to what `plan` draws of `trajectory`, whose amino acids' `structure` is as
/// [`crate::secondary::assign`] gives it; `potential` is what its surfaces are coloured by, where
/// that is what colours them and there is one.
pub fn of(
    plan: &Plan,
    trajectory: &Trajectory,
    polymer: &Polymer,
    structure: &[Vec<Secondary>],
    potential: Option<Potential>,
) -> Vec<Entry> {
    let mut colourings: Vec<Colouring> = Vec::new();
    for part in plan.drawing() {
        let colouring = plan.look(part).1;
        if !colourings.contains(&colouring) {
            colourings.push(colouring);
        }
    }
    let (mut key, mut particles) = (Vec::new(), Vec::new());
    for colouring in colourings {
        let drawn = Drawn::in_colouring(colouring, plan, trajectory, polymer, potential);
        key.extend(drawn.entries(structure, potential));
        particles.extend(drawn.particles());
    }
    // Last, and each once: they are what every colouring leaves as it was.
    particles.sort_by_key(|p: &Particle| (place_of(*p), p.named()));
    let particles = particles.into_iter();
    key.extend(particles.map(|p| Entry::Colour(p.color(), p.named().to_string())));
    let drawn: Vec<&Symbol> = plan.symbols_drawn(polymer).map(|s| s.symbol).collect();
    let symbols = SYMBOLS.iter().filter(|symbol| drawn.contains(symbol));
    key.extend(symbols.map(|symbol| {
        let said = format!("{} ({})", symbol.name, symbol.shape.name());
        Entry::Colour(symbol.colour(), said)
    }));
    without_repeats(key)
}

/// The key to the lines drawn for `contacts`: each kind there is one of.
pub fn of_contacts(contacts: &[Contact]) -> Vec<Entry> {
    let drawn = &contacts[..contacts.len().min(contacts::MOST)];
    let kinds = contacts::Kind::ALL.into_iter();
    let kinds = kinds.filter(|kind| drawn.iter().any(|c| c.kind == *kind));
    kinds
        .map(|kind| Entry::Colour(kind.colour(), kind.name(1).to_string()))
        .collect()
}

/// `key`, each of its lines where it is first.
fn without_repeats(key: Vec<Entry>) -> Vec<Entry> {
    let mut kept: Vec<Entry> = Vec::new();
    for entry in key {
        if !kept.contains(&entry) {
            kept.push(entry);
        }
    }
    kept
}

/// Carbon first and hydrogen next, as formulas have them, and the rest by their symbols; beads
/// after the elements, in the order of their kinds, from apolar to water.
fn place_of(particle: Particle) -> (u8, Option<Option<Kind>>) {
    match particle {
        Particle::Atom(Element::C) => (0, None),
        Particle::Atom(Element::H) => (1, None),
        Particle::Atom(_) => (2, None),
        Particle::Bead(bead) => (3, Some(bead.kind)),
    }
}

/// What is drawn in one colouring.
struct Drawn<'a> {
    colouring: Colouring,
    trajectory: &'a Trajectory,
    polymer: &'a Polymer,
    /// Whether each atom is, as a ball or as a surface in the atoms' colours.
    atoms: Vec<bool>,
    /// Whether each amino acid and nucleotide is, as a ribbon.
    ribbons: Vec<bool>,
    /// Whether each sugar is, as its symbol: its links have this colouring.
    symbols: Vec<bool>,
    /// Whether a surface is.
    has_surface: bool,
    /// Whether each atom has a number this colours by; none for a colouring by no number.
    valued: Option<Vec<bool>>,
    /// Whether each atom drawn has the colour that someone chose for its part, or its residue's by its
    /// hydrophobicity or its value, and not its element's; and what the parts of the first are of.
    own: Vec<bool>,
    said: String,
}

impl<'a> Drawn<'a> {
    fn in_colouring(
        colouring: Colouring,
        plan: &Plan,
        trajectory: &'a Trajectory,
        polymer: &'a Polymer,
        potential: Option<Potential>,
    ) -> Drawn<'a> {
        let is_its = |part: usize| plan.look(part).1 == colouring;
        let is_of_its = |part: &Option<usize>| part.is_some_and(is_its);
        let mut atoms: Vec<bool> = plan.balls.iter().map(is_of_its).collect();
        let skins = plan.surfaces.iter().filter(|skin| is_its(skin.part));
        let has_surface = skins.clone().next().is_some();
        let is_own = matches!(colouring, Colouring::Own(_));
        let (mut own, mut said) = (Vec::new(), Vec::new());
        if is_own {
            let whole = plan.painted_whole(trajectory);
            let balls = plan.balls.iter().enumerate();
            own.extend(balls.map(|(i, part)| {
                let part = part.filter(|&k| is_its(k));
                part.is_some_and(|k| whole[k] || trajectory.particle(i).is_painted())
            }));
            let parts = plan.drawing().into_iter().filter(|&k| is_its(k));
            said.extend(parts.map(|k| plan.said(k)));
        }
        // Whether each atom is of a residue that is coloured by a number, or by having none.
        let of_residues: Option<Vec<bool>> = match colouring {
            Colouring::Hydrophobicity => {
                let numbers = of_atoms(trajectory);
                Some(numbers.iter().map(Option::is_some).collect())
            }
            Colouring::Values | Colouring::QScore | Colouring::Displacement => {
                colouring.given(trajectory).map(|given| {
                    let colours = values::colours(Some(given), trajectory, polymer);
                    colours.iter().map(Option::is_some).collect()
                })
            }
            _ => None,
        };
        if let Some(coloured) = &of_residues {
            // (of a ball its carbons have it, and of a surface every atom)
            let has = |(i, has): (usize, &bool)| {
                *has && (trajectory.particle(i).is_painted() || !atoms[i])
            };
            own.extend(coloured.iter().enumerate().map(has));
        }
        // A surface coloured by a potential has none of its atoms' colours, nor has one in a colour of
        // one's own.
        if !(is_own || colouring == Colouring::Potential && potential.is_some()) {
            for skin in skins {
                let covered = atoms.iter_mut().zip(skin.covers());
                covered.for_each(|(atom, covered)| *atom |= covered);
            }
        }
        let valued = match colouring {
            Colouring::BFactor | Colouring::Confidence => Some(colouring.valued(trajectory)),
            Colouring::Charge => Some(trajectory.charges.iter().map(|q| q.is_finite()).collect()),
            _ => of_residues,
        };
        Drawn {
            colouring,
            trajectory,
            polymer,
            atoms,
            ribbons: plan.ribbons.iter().map(is_of_its).collect(),
            symbols: plan.symbols.iter().map(is_of_its).collect(),
            has_surface,
            // (a file that gives none is drawn as standard)
            valued: valued.filter(|valued: &Vec<bool>| !valued.is_empty()),
            own,
            said: said.join(", "),
        }
    }

    /// The atoms drawn whose colour is their chain's, structure's or place's in a colouring by that:
    /// the carbons, and for each ribbon's residue the one that stands for it.
    fn grouping(&self) -> impl Iterator<Item = usize> + '_ {
        let carbons = (0..self.atoms.len()).filter(|&i| self.is_carbon(i));
        carbons.chain(self.traces())
    }

    /// Whether atom `i` is drawn, and a carbon or a bead: one a colouring by chain or structure
    /// gives its colour.
    fn is_carbon(&self, i: usize) -> bool {
        self.atoms[i] && self.trajectory.particle(i).is_painted()
    }

    /// The atoms drawn, and for each ribbon's residue the one that stands for it.
    fn shown(&self) -> impl Iterator<Item = usize> + '_ {
        let atoms = self.atoms.iter().enumerate().filter(|(_, drawn)| **drawn);
        atoms.map(|(i, _)| i).chain(self.traces())
    }

    /// Those of the ribbons' residues and the symbols' sugars alone.
    fn traces(&self) -> impl Iterator<Item = usize> + '_ {
        let traces = self.polymer.monomers().zip(&self.ribbons);
        let traces = traces.filter(|(_, drawn)| **drawn);
        let sugars = self.polymer.sugars.iter().zip(&self.symbols);
        let sugars = sugars.filter(|(_, drawn)| **drawn);
        let sugars = sugars.map(|(sugar, _)| sugar.trace() as usize);
        traces.map(|((_, trace), _)| trace as usize).chain(sugars)
    }

    /// Whether any of what is drawn has a number it is coloured by.
    fn has_values(&self) -> bool {
        let valued = |valued: &Vec<bool>| self.shown().any(|i| valued[i]);
        self.valued.as_ref().is_some_and(valued)
    }

    /// Its lines, but for the elements'.
    fn entries(&self, structure: &[Vec<Secondary>], potential: Option<Potential>) -> Vec<Entry> {
        let t = self.trajectory;
        let mut lines = Vec::new();
        match self.colouring {
            Colouring::Chain => return self.chains(),
            Colouring::Rainbow => return self.rainbow().into_iter().collect(),
            Colouring::Own(own) => {
                let seen = [&self.ribbons, &self.symbols, &self.own];
                let is_seen = self.has_surface || seen.iter().any(|s| s.contains(&true));
                let line = || Entry::Colour(own.shares(), self.said.clone());
                return is_seen.then(line).into_iter().collect();
            }
            Colouring::Pfam | Colouring::Cath => {
                let by = self.colouring.classified();
                let of = self.colouring.domains(t);
                let its: Vec<_> = t.domains.iter().filter(|d| Some(d.by) == by).collect();
                // (several of one family are told apart by where each is)
                let called = |k: usize| {
                    let alike = its
                        .iter()
                        .filter(|d| d.accession == its[k].accession)
                        .count();
                    match alike {
                        1 => format!("{} {}", its[k].accession, its[k].name),
                        _ => format!("{} {}, {}", its[k].accession, its[k].name, its[k].along()),
                    }
                };
                let mut lines = self.grouped(|i| of[i], called, ["", ""]);
                if self.grouping().any(|i| of[i].is_none()) {
                    lines.push(Entry::Colour(colour::OUTSIDE, "in no domain".into()));
                }
                return lines;
            }
            Colouring::Structure if t.structures.len() > 1 => {
                let called = |k: usize| t.structures[k].name.clone();
                return self.grouped(|i| Some(t.structure_of(i)), called, ["", ""]);
            }
            Colouring::BFactor if self.has_values() => {
                let (low, high) = colour::b_range(t, self.valued.as_deref().unwrap_or_default());
                let ends = [format!("≤ {low:.1}"), format!("≥ {high:.1}")];
                let scale = scale("B factor (Å²)", ends, |along| {
                    colour::on_scale(2.0 * along)
                });
                lines.push(scale);
            }
            Colouring::Confidence if self.has_values() => {
                let said = ["over 90", "70 to 90", "50 to 70", "under 50"];
                let steps = colour::CONFIDENCES.iter().zip(said);
                lines
                    .extend(steps.map(|((_, c), said)| Entry::Colour(*c, format!("pLDDT {said}"))));
            }
            Colouring::Charge => {
                let most = colour::most_charged(t);
                if self.atoms.contains(&true) && most > 0.0 {
                    let ends = [signed(-most), signed(most)];
                    lines.push(scale("charge (e)", ends, by_charge));
                }
            }
            Colouring::Hydrophobicity if self.has_values() => {
                let ends = ["−4.5", "+4.5"].map(String::from);
                let of = "hydrophobicity (Kyte–Doolittle)";
                lines.push(scale(of, ends, hydrophobicity::along));
            }
            Colouring::Values | Colouring::QScore | Colouring::Displacement
                if self.has_values() =>
            {
                if let Some(values) = self.colouring.given(t) {
                    let is_coloured = |i: &usize| self.own[*i];
                    let atoms = (0..self.atoms.len()).filter(|&i| self.atoms[i]);
                    let coloured = atoms.filter(is_coloured).chain(self.traces());
                    let has = |i: usize| !values.atoms[i].is_nan();
                    let (with, without): (Vec<_>, Vec<_>) = coloured.partition(|&i| has(i));
                    if !with.is_empty() {
                        lines.push(scale(&values.of, values.ends_said(), |along| {
                            colour::on_scale(2.0 * along)
                        }));
                    }
                    if !without.is_empty() {
                        lines.push(Entry::Colour(values::UNKNOWN, "no value".into()));
                    }
                }
            }
            Colouring::Potential if self.has_surface => {
                if let Some(Potential {
                    unit,
                    ends,
                    is_beyond,
                }) = potential
                {
                    let (of, ends) = (format!("potential ({})", unit.name()), three_digits(ends));
                    let ends = [format!("≤ −{ends}"), format!("≥ +{ends}")];
                    lines.push(scale(&of, ends, by_charge));
                    if is_beyond {
                        lines.push(Entry::Colour(colour::BEYOND, "beyond its map".into()));
                    }
                }
            }
            _ => {}
        }
        lines.extend(self.structures(structure));
        lines
    }

    /// Helices, strands and loops, DNA and RNA: what there are ribbons of in those colours.
    fn structures(&self, structure: &[Vec<Secondary>]) -> Vec<Entry> {
        // Charges and potentials colour no ribbon; a number does each that has one.
        let by_number = match self.colouring {
            Colouring::Charge => None,
            _ => self.valued.as_ref(),
        };
        let nucleotides = self.polymer.nucleic.iter().flat_map(|b| &b.nucleotides);
        let amino = structure.iter().flatten().map(|kind| match kind {
            Secondary::Helix => 0,
            Secondary::Sheet => 1,
            Secondary::Coil => 2,
        });
        let kinds = amino.chain(nucleotides.map(|n| match n.acid {
            NucleicAcid::Dna => 3,
            NucleicAcid::Rna => 4,
        }));
        let mut seen = [false; 5];
        let residues = self.polymer.monomers().zip(&self.ribbons).zip(kinds);
        for (((_, trace), _), kind) in residues.filter(|((_, drawn), _)| **drawn) {
            seen[kind] |= !by_number.is_some_and(|valued| valued[trace as usize]);
        }
        let lines = [
            (Secondary::Helix.colour(), "helix"),
            (Secondary::Sheet.colour(), "strand"),
            (Secondary::Coil.colour(), "loop"),
            (colour::DNA, "DNA"),
            (colour::RNA, "RNA"),
        ];
        let lines = lines.into_iter().zip(seen).filter(|(_, seen)| *seen);
        lines
            .map(|((colour, name), _)| Entry::Colour(colour, name.into()))
            .collect()
    }

    /// The chains, those of one colour in a line.
    fn chains(&self) -> Vec<Entry> {
        let t = self.trajectory;
        if t.labels.len() != t.elements.len() {
            return Vec::new();
        }
        // Each atom's chain, numbered as [`Colouring::Chain`] counts them for its colours.
        let mut numbers = HashMap::new();
        let mut chains = Vec::new();
        let mut last = None;
        let mut number = |i: usize| {
            if t.labels[i].is_blank() {
                return None;
            }
            let chain = t.chain_of(i);
            match last {
                Some((before, number)) if before == chain => Some(number),
                _ => {
                    let number = *numbers.entry(chain).or_insert_with(|| {
                        chains.push(chain);
                        chains.len() - 1
                    });
                    last = Some((chain, number));
                    Some(number)
                }
            }
        };
        let of: Vec<Option<usize>> = (0..t.labels.len()).map(&mut number).collect();
        let several = t.structures.len() > 1;
        let called = |k: usize| {
            let (structure, chain) = chains[k];
            match several {
                true => format!("{} {chain}", t.structures[structure].name),
                false => chain.to_string(),
            }
        };
        self.grouped(|i| of[i], called, ["chain ", "chains "])
    }

    /// What `of` numbers of what is drawn, as `called` names it, in the colours that chains take in
    /// turn: those of one colour in a line, after `what` one of them is or several are.
    fn grouped(
        &self,
        of: impl Fn(usize) -> Option<usize>,
        called: impl Fn(usize) -> String,
        what: [&str; 2],
    ) -> Vec<Entry> {
        let mut numbers: Vec<usize> = Vec::new();
        for number in self.grouping().filter_map(of) {
            // (a chain's atoms are mostly together)
            if !numbers.iter().rev().any(|&seen| seen == number) {
                numbers.push(number);
            }
        }
        numbers.sort_unstable();
        let lines = CHAINS.iter().enumerate().filter_map(|(k, colour)| {
            let alike = numbers.iter().filter(|&number| number % CHAINS.len() == k);
            let names = alike.map(|&number| match called(number).trim() {
                "" => "with no name".to_string(),
                name => name.to_string(),
            });
            let names: Vec<String> = names.collect();
            let [one, several] = what;
            let more = if names.len() > NAMED { "…" } else { "" };
            let text = match &names[..] {
                [] => return None,
                [name] => format!("{one}{name}"),
                names => {
                    let first = &names[..names.len().min(NAMED)];
                    format!("{several}{}{more}", first.join(", "))
                }
            };
            Some(Entry::Colour(*colour, text))
        });
        lines.collect()
    }

    /// From a chain's first residue to its last, by what the ends of what is drawn are called.
    fn rainbow(&self) -> Option<Entry> {
        let amino = self.polymer.residue_count();
        let mut kinds = [false; 2];
        for (k, (mut atoms, _)) in self.polymer.monomers().enumerate() {
            let is_drawn = self.ribbons[k] || atoms.any(|atom| self.is_carbon(atom as usize));
            kinds[usize::from(k >= amino)] |= is_drawn;
        }
        let ends = match kinds {
            [false, false] => return None,
            [true, false] => ["N-term", "C-term"],
            [false, true] => ["5′ end", "3′ end"],
            [true, true] => ["first", "last"],
        };
        let ends = ends.map(String::from);
        Some(scale("along each chain", ends, colour::along_chain))
    }

    /// The elements of the atoms that have their element's colour, and the beads that have their
    /// kind's.
    fn particles(&self) -> Vec<Particle> {
        let t = self.trajectory;
        let colours = match self.valued {
            Some(_) => Vec::new(),
            None => self.colouring.atoms(t, self.polymer),
        };
        let is_by_element = |i: usize| match &self.valued {
            _ if self.own.get(i) == Some(&true) => false,
            Some(_)
                if matches!(
                    self.colouring,
                    Colouring::Hydrophobicity
                        | Colouring::Values
                        | Colouring::QScore
                        | Colouring::Displacement
                ) =>
            {
                true
            }
            Some(valued) => !valued[i],
            None => colours[i] == t.particle(i).color(),
        };
        let mut particles: Vec<Particle> = Vec::new();
        for i in (0..self.atoms.len()).filter(|&i| self.atoms[i]) {
            // (beads of one kind and of two sizes are one line)
            let particle = match t.particle(i) {
                Particle::Bead(bead) => Particle::Bead(Bead {
                    size: Size::Regular,
                    ..bead
                }),
                atom => atom,
            };
            if !particles.contains(&particle) && is_by_element(i) {
                particles.push(particle);
            }
        }
        particles
    }
}

/// The colour `along` the scale of charges and potentials: red, the most negative, to blue.
fn by_charge(along: f32) -> [f32; 3] {
    colour::on_scale(2.0 * (1.0 - along))
}

/// A scale `of` something between `ends`, with the colours from 0 to 1 along it.
fn scale(of: &str, ends: [String; 2], colour: impl Fn(f32) -> [f32; 3]) -> Entry {
    let along = (0..STEPS).map(|k| k as f32 / (STEPS - 1) as f32);
    Entry::Scale {
        of: of.to_string(),
        colours: along.map(colour).collect(),
        ends,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats::pdb;
    use crate::scene::{Part, Scene};
    use crate::secondary;
    use crate::style::Style;

    const CRAMBIN: &str = include_str!("../tests/data/1crn.pdb");
    const DNA: &str = include_str!("../tests/data/1bna.pdb");

    /// What is drawn of a file: the key to it, and every colour there is in it.
    struct Figure {
        key: Vec<Entry>,
        drawn: Vec<[f32; 3]>,
    }

    impl Figure {
        fn of(t: &Trajectory, parts: &[&str]) -> Figure {
            let polymer = Polymer::of(t);
            let parts = parts
                .iter()
                .map(|part| Part::read(part, Colouring::Standard));
            let scene = Scene {
                parts: parts.collect::<Result<_, _>>().expect("the parts"),
                ..Scene::default()
            };
            let plan = scene.plan(t, &polymer);
            let structure = secondary::assign(t, &polymer, 0);
            let key = of(&plan, t, &polymer, &structure, None);
            let atoms = plan.atom_colours(t, &polymer).into_iter().enumerate();
            let balls = atoms.filter(|(i, _)| plan.balls[*i].is_some());
            let mut drawn: Vec<[f32; 3]> = balls.map(|(_, colour)| colour).collect();
            for skin in &plan.surfaces {
                let colours = plan.look(skin.part).1.surface(t, &polymer).into_iter();
                let colours = colours.zip(skin.covers()).filter(|(_, covered)| **covered);
                drawn.extend(colours.map(|(colour, _)| colour));
            }
            let residues = plan.residue_colours(t, &polymer, &structure).into_iter();
            let residues = residues
                .zip(&plan.ribbons)
                .filter(|(_, part)| part.is_some());
            drawn.extend(residues.map(|(colour, _)| colour));
            Figure { key, drawn }
        }

        /// What its lines say, a scale's as `of: end … end`.
        fn said(&self) -> Vec<String> {
            let said = self.key.iter().map(|entry| match entry {
                Entry::Colour(_, of) => of.clone(),
                Entry::Scale { of, ends, .. } => format!("{of}: {} … {}", ends[0], ends[1]),
            });
            said.collect()
        }

        /// Whether each colour drawn is in the key, and each swatch of that is drawn.
        fn is_explained(&self) -> bool {
            let near =
                |a: &[f32; 3], b: &[f32; 3]| a.iter().zip(b).all(|(a, b)| (a - b).abs() < 0.04);
            let explained = |colour: &[f32; 3]| {
                self.key.iter().any(|entry| match entry {
                    Entry::Colour(c, _) => c == colour,
                    Entry::Scale { colours, .. } => colours.iter().any(|c| near(c, colour)),
                })
            };
            let is_drawn = |entry: &Entry| match entry {
                Entry::Colour(c, _) => self.drawn.contains(c),
                Entry::Scale { .. } => true,
            };
            !self.drawn.is_empty()
                && self.drawn.iter().all(explained)
                && self.key.iter().all(is_drawn)
        }
    }

    #[test]
    fn every_colour_drawn_is_in_the_key_and_no_other_swatch() {
        let colourings = [
            "standard",
            "chain",
            "rainbow",
            "b-factor",
            "charge",
            "hydrophobicity",
            "structure",
            "teal",
        ];
        for file in [CRAMBIN, DNA] {
            let t = pdb::parse(file).expect("it reads");
            for style in Style::ALL {
                for colouring in colourings {
                    let part = format!("all as {}, {colouring}", style.name());
                    let figure = Figure::of(&t, &[&part]);
                    assert!(figure.is_explained(), "{part}: {:?}", figure.said());
                }
            }
        }
    }

    #[test]
    fn values_of_one_s_own_are_a_scale_and_a_grey_where_there_is_none() {
        let t = pdb::parse(CRAMBIN).expect("it reads");
        let rows: String = (1..40).map(|k| format!("{k},{}\n", k * k)).collect();
        let table = format!("number,conservation\n{rows}");
        let table = crate::values::Table::read(&table, None).expect("it is one");
        let t = t.with_values(&table, "mine", None).expect("it has them");
        for style in Style::ALL {
            let figure = Figure::of(&t, &[&format!("all as {}, values", style.name())]);
            assert!(
                figure.is_explained(),
                "{}: {:?}",
                style.name(),
                figure.said()
            );
            let said = figure.said();
            assert!(
                said.contains(&"conservation: 1 … 1521".to_string()),
                "{said:?}"
            );
            assert!(said.contains(&"no value".to_string()), "{said:?}");
        }
        // Of what has a value alone, there is none without.
        let figure = Figure::of(&t, &["1-5 as licorice, values"]);
        assert!(!figure.said().contains(&"no value".to_string()));
    }

    #[test]
    fn a_colour_of_one_s_own_is_of_what_it_was_chosen_for() {
        let t = pdb::parse(CRAMBIN).expect("crambin");
        let figure = |parts: &[&str]| {
            let figure = Figure::of(&t, parts);
            assert!(figure.is_explained(), "{:?}", figure.said());
            figure.said()
        };
        assert_eq!(figure(&["all as cartoon, orange"]), ["everything"]);
        assert_eq!(
            figure(&["all as licorice, orange"]),
            ["everything", "N", "O", "S"]
        );
        // Over what is as it was: carbons in the one, and in the other, of which none is, everything.
        let over = [
            "all as cartoon, #d0c0a0",
            "10-12 as licorice, teal",
            "element S as space-filling, gold",
        ];
        assert_eq!(figure(&over), ["the rest", "10-12", "element S", "N", "O"]);
        // One colour for two parts is one line, and a surface has no colour but its own.
        let alike = ["1-20 as surface, teal", "30 as licorice, teal"];
        assert_eq!(figure(&alike), ["1-20, 30", "N", "O"]);
        // What no part in that colour draws is not there.
        assert_eq!(
            figure(&["1-20 as cartoon, teal", "all as cartoon, gold"]),
            ["everything"]
        );
    }

    #[test]
    fn a_key_says_what_is_drawn_and_nothing_else() {
        let crambin = pdb::parse(CRAMBIN).expect("crambin");
        let said = |parts: &[&str]| Figure::of(&crambin, parts).said();
        assert_eq!(said(&["all as cartoon"]), ["helix", "strand", "loop"]);
        // A helix alone, and the sulfurs of the cysteines in it beside their chain's carbons.
        assert_eq!(said(&["7-15 as cartoon"]), ["helix"]);
        assert_eq!(said(&["16 and atom SG as licorice, chain"]), ["S"]);
        assert_eq!(
            said(&["all as licorice, chain"]),
            ["chain A", "N", "O", "S"]
        );
        assert_eq!(
            said(&["all as cartoon, rainbow"]),
            ["along each chain: N-term … C-term"]
        );
        // Two parts: each colouring's lines, and the elements of both once.
        assert_eq!(
            said(&[
                "all as cartoon, chain",
                "16 as licorice",
                "40 as ball-and-stick, chain"
            ]),
            ["chain A", "C", "N", "O", "S"]
        );
        let numbered = said(&["all as cartoon, b-factor"]);
        assert!(numbered.len() == 1 && numbered[0].starts_with("B factor (Å²): ≤ "));
        let dna = pdb::parse(DNA).expect("DNA");
        assert_eq!(Figure::of(&dna, &["nucleic as cartoon"]).said(), ["DNA"]);
        let ends = Figure::of(&dna, &["nucleic as cartoon, rainbow"]).said();
        assert_eq!(ends, ["along each chain: 5′ end … 3′ end"]);
    }

    #[test]
    fn chains_of_one_colour_share_a_line() {
        // 80 chains of an atom each, eight to each of the ten colours; one of no name.
        let name = |k: usize| match k {
            3 => ' ',
            _ => char::from(b'0' + k as u8),
        };
        let lines = (0..80).map(|k| {
            format!(
                "ATOM  {:>5}  CA  ALA {}{:>4}    {:>8.3}   0.000   0.000  1.00  0.00           C",
                k + 1,
                name(k),
                k + 1,
                8.0 * k as f64 - 300.0
            )
        });
        let lines: Vec<String> = lines.collect();
        let t = pdb::parse(&lines.join("\n")).expect("it reads");
        let figure = Figure::of(&t, &["all as space-filling, chain"]);
        assert!(figure.is_explained());
        let said = figure.said();
        assert_eq!(said.len(), 10);
        assert_eq!(said[0], "chains 0, :, D, N, X, b…");
        assert!(said[3].starts_with("chains with no name, "), "{}", said[3]);
        let one = Figure::of(&t, &["80 as space-filling, chain"]).said();
        assert_eq!(one, ["chain \u{7f}"]);
    }

    #[test]
    fn what_a_number_colours_has_a_scale_and_what_has_none_its_own_colour() {
        let mut t = pdb::parse(CRAMBIN).expect("crambin");
        t.charges = vec![0.1; t.elements.len()];
        (t.charges[0], t.charges[1]) = (-0.62, f32::NAN);
        let figure = Figure::of(&t, &["all as licorice, charge"]);
        assert_eq!(figure.said(), ["charge (e): −0.620 … +0.620", "C"]);
        assert!(figure.is_explained());
        let Entry::Scale { colours, .. } = &figure.key[0] else {
            panic!("a scale");
        };
        // Red below and blue above, as charges are drawn.
        let (first, last) = (colours[0], colours[colours.len() - 1]);
        assert!(first[0] > 2.0 * first[2] && last[2] > 2.0 * last[0]);
        let polymer = Polymer::of(&t);
        let scene = Scene::of_all(Style::Cartoon, Colouring::Potential);
        let structure = secondary::assign(&t, &polymer, 0);
        let surface = Scene::of_all(Style::Surface, Colouring::Potential);
        let key = |scene: &Scene, potential| {
            of(
                &scene.plan(&t, &polymer),
                &t,
                &polymer,
                &structure,
                potential,
            )
        };
        let by = Potential {
            unit: Unit::Thermal,
            ends: 5.0,
            is_beyond: true,
        };
        // The potential is of the surface alone, which has then no atom's colour.
        let lines = key(&surface, Some(by));
        assert!(
            matches!(&lines[..], [Entry::Scale { of, ends, .. }, Entry::Colour(c, _)]
            if of == "potential (kT/e)" && ends == &["≤ −5", "≥ +5"] && *c == colour::BEYOND)
        );
        assert!(key(&surface, None).len() > 3);
        assert_eq!(key(&scene, Some(by)).len(), 3);
    }
}
