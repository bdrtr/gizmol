//! A command written as [`Command::read`] reads it again: what a script is made of, and what the
//! script recorder writes.

use super::*;

/// `text` as [`split`](super::reading::split) reads it: in quotation marks where it needs them.
pub(super) fn written(text: &str) -> String {
    let is_plain = |c: char| !c.is_whitespace() && c != '"';
    // (a `#` alone begins a remark)
    match !text.is_empty() && text != "#" && text.chars().all(is_plain) {
        true => text.into(),
        false => quoted(text),
    }
}

/// The same in quotation marks whether it needs them or not.
fn quoted(text: &str) -> String {
    format!("\"{}\"", text.replace('\\', "\\\\").replace('"', "\\\""))
}

impl Display for Command {
    fn fmt(&self, f: &mut Formatter) -> fmt::Result {
        let on = |on: &bool| if *on { "on" } else { "off" };
        match self {
            Command::Do(action) => f.write_str(&action.command()),
            Command::Turn(Action::Conformations, every) => {
                let which = if *every { "all" } else { "first" };
                write!(f, "conformations {which}")
            }
            Command::Turn(action, is_on) => write!(f, "{} {}", action.command(), on(is_on)),
            Command::Open { names, beside } => {
                f.write_str(if *beside { "add" } else { "open" })?;
                names
                    .iter()
                    .try_for_each(|name| write!(f, " {}", written(name)))
            }
            Command::Close(name) => write!(f, "close {}", written(name)),
            Command::Call(name, new) => write!(f, "call {} {}", written(name), written(new)),
            Command::Save(path) => write!(f, "save {}", Path(path)),
            Command::Run(path) => write!(f, "run {}", Path(path)),
            Command::Assembly(which, of) => {
                match which {
                    Some(k) => write!(f, "assembly {}", k + 1)?,
                    None => f.write_str("assembly none")?,
                }
                of.iter()
                    .try_for_each(|of| write!(f, " of {}", written(of)))
            }
            Command::Neighbours(None) => f.write_str("neighbours off"),
            Command::Neighbours(Some(around)) => write!(f, "neighbours {around}"),
            Command::Superpose(None) => f.write_str("superpose off"),
            Command::Superpose(Some(By::Chains)) => f.write_str("superpose on"),
            Command::Superpose(Some(By::Selected(of))) => write!(f, "superpose by {}", of.text()),
            Command::Values(None) => f.write_str("values off"),
            Command::Values(Some(Given { file, column, ends })) => {
                // (without the marks it would take them away)
                match file.as_os_str() == "off" {
                    true => f.write_str("values \"off\"")?,
                    false => write!(f, "values {}", Path(file))?,
                }
                if let Some(column) = column {
                    write!(f, " column {}", written(column))?;
                }
                match ends {
                    Some([first, last]) => write!(f, " from {first} to {last}"),
                    None => Ok(()),
                }
            }
            Command::Fit(None) => f.write_str("fit off"),
            Command::Fit(Some(by)) => write!(f, "fit {}", by.text()),
            Command::Ensemble(None) => f.write_str("frames off"),
            Command::Ensemble(Some(which)) => write!(f, "frames {which}"),
            Command::Smooth(0) => f.write_str("smooth off"),
            Command::Smooth(beside) => write!(f, "smooth {}", 2 * beside + 1),
            Command::Pace(speed) => write!(f, "pace {speed}"),
            Command::Select(of) => write!(f, "select {}", of.text()),
            Command::Draw(of, style, colouring) => {
                write!(f, "draw {} as {}", of.text(), style.name())?;
                colouring
                    .iter()
                    .try_for_each(|c| write!(f, ", {}", c.name()))
            }
            Command::Have(of, Role::Site) => match reached_from(of) {
                Some(from) => write!(f, "around {from}"),
                None => write!(f, "site {}", of.text()),
            },
            Command::Have(_, Role::Vibration(which)) => write!(f, "vibration {}", which + 1),
            Command::Have(of, role) => write!(f, "{} {}", word_of(*role), of.text()),
            Command::HaveNone(kind) => {
                let word = match kind {
                    Kind::Hidden => "hide",
                    Kind::Around => "around",
                    Kind::Named => "label",
                    Kind::Joined => "contacts",
                    Kind::Pockets => "pockets",
                    Kind::Paired => "base-pairs",
                    Kind::Polyhedra => "polyhedra",
                    Kind::Measured => "measure",
                    Kind::Vibration => return f.write_str("vibration off"),
                };
                write!(f, "{word} nothing")
            }
            Command::Defaults => write!(f, "defaults"),
            Command::Clear => f.write_str("clear"),
            Command::Part(k, change) => write!(f, "part {} {change}", k + 1),
            Command::Measure(measured) => write!(f, "measure {}", Between(measured)),
            Command::Measurement(k, change) => write!(f, "measurement {} {change}", k + 1),
            Command::Level(map, asked) => write!(f, "level {}{asked}", OfMap(map)),
            Command::BothSides(map, both) => write!(f, "both-sides {}{}", OfMap(map), on(both)),
            Command::Near(map, Some(of)) => write!(f, "near {}{}", OfMap(map), of.text()),
            Command::Near(map, None) => write!(f, "near {}nothing", OfMap(map)),
            Command::Scale(map, Some(scale)) => write!(f, "scale {}{scale}", OfMap(map)),
            Command::Scale(map, None) => write!(f, "scale {}usual", OfMap(map)),
            Command::Map(k, change) => write!(f, "map {} {change}", k + 1),
            Command::Size(None) => f.write_str("size off"),
            Command::Size(Some(paper)) => write!(f, "size {paper}"),
            Command::Frame(k) => write!(f, "frame {}", k + 1),
            Command::Camera(orbit, [x, y, z]) => {
                let Orbit {
                    yaw,
                    pitch,
                    distance,
                } = orbit;
                write!(
                    f,
                    "camera turned {yaw:?} {pitch:?} distance {distance:?} centre {x:?} {y:?} {z:?}"
                )
            }
            Command::Orbit(about, 0.0) => write!(f, "turn {about}"),
            Command::Orbit(about, up) => write!(f, "turn {about} {up}"),
            Command::Zoom(times) => write!(f, "zoom {times}"),
            Command::Centre(of) => write!(f, "centre {}", of.text()),
            Command::Keep(name) => write!(f, "keep {}", quoted(name)),
            Command::View(name) => write!(f, "view {name}"),
            Command::Kept(name, change) => write!(f, "view {name} {change}"),
            Command::Trust(None) => f.write_str("pae off"),
            // (without the marks it would take it away)
            Command::Trust(Some(file)) if file.as_os_str() == "off" => f.write_str("pae \"off\""),
            Command::Trust(Some(file)) => write!(f, "pae {}", Path(file)),
            Command::Pca(None) => f.write_str("pca off"),
            Command::Pca(Some((by, None))) => write!(f, "pca {}", by.text()),
            Command::Pca(Some((by, Some(mode)))) => {
                write!(f, "pca {} with mode {}", by.text(), mode + 1)
            }
            Command::Mode(mode, of, out, steps) => {
                write!(f, "mode {} of {} into {}", mode + 1, of.text(), Path(out))?;
                match *steps {
                    crate::view::STEPS => Ok(()),
                    steps => write!(f, " with {steps} steps"),
                }
            }
            Command::Secondary(None) => f.write_str("secondary off"),
            Command::Secondary(Some(of)) => write!(f, "secondary {}", of.text()),
            Command::Clusters(None) => f.write_str("clusters off"),
            Command::Clusters(Some(by)) => write!(f, "clusters {by}"),
            Command::Plot(of) => write!(f, "plot {}", of.text()),
            Command::Picture {
                out,
                size,
                letters,
                transparent,
            } => {
                write!(f, "picture {}", Path(out))?;
                size.iter().try_for_each(|size| write!(f, " {size}"))?;
                letters.iter().try_for_each(|t| write!(f, " letters {t}"))?;
                f.write_str(if *transparent { " transparent" } else { "" })
            }
            Command::Film {
                out,
                of,
                seconds,
                size,
                letters,
            } => {
                write!(f, "film {}", Path(out))?;
                of.iter().try_for_each(|of| write!(f, " {}", of.name()))?;
                seconds.iter().try_for_each(|s| write!(f, " {s} s"))?;
                size.iter().try_for_each(|size| write!(f, " {size}"))?;
                letters.iter().try_for_each(|t| write!(f, " letters {t}"))
            }
            Command::Table(table, out) => {
                match table {
                    Table::Rmsd(of) => write!(f, "rmsd {}", of.text()),
                    Table::Rmsf(of) => write!(f, "rmsf {}", of.text()),
                    Table::Atoms(of) => write!(f, "atoms {}", of.text()),
                    Table::Followed(of) => write!(f, "follow {}", Between(of)),
                    Table::Contacts(of) => write!(f, "follow-contacts {}", of.text()),
                    Table::Clusters(by) => write!(f, "follow-clusters {by}"),
                    Table::Backbone(of) => write!(f, "backbone {}", of.text()),
                    Table::SideChains(of) => write!(f, "side-chains {}", of.text()),
                    Table::Touching(of) => write!(f, "touching {}", of.text()),
                    Table::Pockets(of) => write!(f, "pocket-list {}", of.text()),
                    Table::Interfaces(of) => write!(f, "interface-list {}", of.text()),
                    Table::BasePairs(of) => write!(f, "base-pair-list {}", of.text()),
                    Table::Proteins(of) => write!(f, "protein-numbers {}", of.text()),
                    Table::Features(of) => write!(f, "feature-list {}", of.text()),
                    Table::Domains(of) => write!(f, "domain-list {}", of.text()),
                    Table::Variants(of) => write!(f, "variant-list {}", of.text()),
                    Table::Validation(of) => write!(f, "validation-list {}", of.text()),
                    Table::Polyhedra => f.write_str("polyhedron-list"),
                    Table::Vibrations => f.write_str("vibration-list"),
                    Table::Crossing(first, second) => {
                        write!(
                            f,
                            "interface-contacts {} with {}",
                            first.text(),
                            second.text()
                        )
                    }
                    Table::Interface(first, second) => {
                        write!(
                            f,
                            "interface-residues {} with {}",
                            first.text(),
                            second.text()
                        )
                    }
                    Table::Gyration(of) => write!(f, "follow-gyration {}", of.text()),
                    Table::Folds(of) => write!(f, "follow-secondary {}", of.text()),
                    Table::Modes(of) => write!(f, "modes {}", of.text()),
                    Table::ModesFollowed(of) => write!(f, "follow-modes {}", of.text()),
                    Table::QScores(of) => write!(f, "q-scores {}", of.text()),
                    Table::Displacements(of) => write!(f, "displacements {}", of.text()),
                    Table::Areas(of) => write!(f, "areas {of}"),
                    Table::AreaFollowed(of) => write!(f, "follow-area {of}"),
                }?;
                out.iter()
                    .try_for_each(|out| write!(f, " into {}", Path(out)))
            }
            Command::Write(of, out) => write!(f, "write {} into {}", of.text(), Path(out)),
            Command::Model(out) => write!(f, "export {}", Path(out)),
            Command::Morph(out, steps) => {
                write!(f, "morph into {}", Path(out))?;
                match *steps {
                    morph::USUAL => Ok(()),
                    steps => write!(f, " with {steps} steps"),
                }
            }
            Command::Density(of, out, cell) | Command::PocketDensity(of, out, cell) => {
                let word = match self {
                    Command::Density(..) => "density",
                    _ => "pocket-density",
                };
                write!(f, "{word} {} into {}", of.text(), Path(out))?;
                match *cell {
                    density::USUAL => Ok(()),
                    cell => write!(f, " with cells of {cell}"),
                }
            }
            Command::Area(of) => write!(f, "area {of}"),
            Command::Interface(first, second) => {
                write!(f, "interface {} with {}", first.text(), second.text())
            }
            Command::Proteins(of) => write!(f, "proteins {}", of.text()),
            Command::Known(file) => write!(f, "features {}", Path(file)),
            Command::Domains(file) => write!(f, "domains {}", Path(file)),
            Command::Cells([a, b, c], out) => write!(f, "cells {a} {b} {c} into {}", Path(out)),
            Command::Vibrations => f.write_str("vibrations"),
            Command::Vibration(k, None) => write!(f, "vibration {k}"),
            Command::Vibration(k, Some(out)) => write!(f, "vibration {k} into {}", Path(out)),
            Command::Validation(crate::command::Report::By(column)) => {
                write!(f, "validation {column}")
            }
            Command::Validation(crate::command::Report::In(file)) => {
                write!(f, "validation {}", Path(file))
            }
            Command::List => f.write_str("list"),
            Command::Help(None) => f.write_str("help"),
            Command::Help(Some(word)) => write!(f, "help {word}"),
        }
    }
}

impl Display for Grouping {
    fn fmt(&self, f: &mut Formatter) -> fmt::Result {
        f.write_str(self.of.text())?;
        self.within
            .iter()
            .try_for_each(|n| write!(f, " within {n}"))
    }
}

impl Display for Bare {
    fn fmt(&self, f: &mut Formatter) -> fmt::Result {
        f.write_str(self.of.text())?;
        let mut beside = self.beside.iter();
        beside.try_for_each(|beside| write!(f, " beside {}", beside.text()))
    }
}

/// What `of` is the residues around, if it is that as `around` finds it.
fn reached_from(of: &Selection) -> Option<&str> {
    let (_, from) = of.text().split_once('(')?;
    let from = from.strip_suffix(')')?;
    let is_it = |from: Selection| site::around(&from) == *of;
    Selection::parse(from).is_ok_and(is_it).then_some(from)
}

/// The word that has a part for `role`.
fn word_of(role: Role) -> &'static str {
    match role {
        Role::Drawn(..) => "draw",
        Role::Hidden => "hide",
        Role::Site => "site",
        Role::Named(Naming::Residues) => "label",
        Role::Named(Naming::Atoms) => "label-atoms",
        Role::Joined(Which::All, false) => "contacts",
        Role::Joined(Which::All, true) => "contacts-percent",
        Role::Joined(Which::Polar, false) => "polar-contacts",
        Role::Joined(Which::Polar, true) => "polar-contacts-percent",
        Role::Pockets => "pockets",
        Role::Paired => "base-pairs",
        Role::Polyhedra => "polyhedra",
        Role::Vibration(_) => "vibration",
    }
}

/// A path as [`split`](super::reading::split) reads it.
struct Path<'a>(&'a std::path::Path);

impl Display for Path<'_> {
    fn fmt(&self, f: &mut Formatter) -> fmt::Result {
        f.write_str(&written(&self.0.to_string_lossy()))
    }
}

/// The atoms of a measurement, as [`Measured::read`] reads them.
struct Between<'a>(&'a Measured);

impl Display for Between<'_> {
    fn fmt(&self, f: &mut Formatter) -> fmt::Result {
        let between = self.0.between.iter().map(Selection::text);
        f.write_str(&between.collect::<Vec<_>>().join(" to "))
    }
}

/// Which map, as [`of_map`](super::reading::of_map) reads it.
struct OfMap<'a>(&'a Option<usize>);

impl Display for OfMap<'_> {
    fn fmt(&self, f: &mut Formatter) -> fmt::Result {
        self.0.iter().try_for_each(|k| write!(f, "of {}: ", k + 1))
    }
}

impl Display for Change {
    fn fmt(&self, f: &mut Formatter) -> fmt::Result {
        match self {
            Change::On(true) => f.write_str("on"),
            Change::On(false) => f.write_str("off"),
            Change::Up => f.write_str("up"),
            Change::Down => f.write_str("down"),
            Change::Remove => f.write_str("remove"),
            Change::As(role) => write!(f, "as {}", role.text()),
            Change::Way(seconds) => write!(f, "way {seconds}"),
            Change::Stay(seconds) => write!(f, "stay {seconds}"),
            Change::Called(name) => write!(f, "called {}", written(name)),
        }
    }
}

impl Display for Name {
    fn fmt(&self, f: &mut Formatter) -> fmt::Result {
        match self {
            Name::Number(k) => write!(f, "{}", k + 1),
            Name::Called(name) => f.write_str(&quoted(name)),
        }
    }
}

impl Display for Size {
    fn fmt(&self, f: &mut Formatter) -> fmt::Result {
        match self {
            Size::Pixels(wide, high) => write!(f, "{wide}x{high}"),
            Size::Print(paper) => write!(f, "{paper}"),
        }
    }
}
