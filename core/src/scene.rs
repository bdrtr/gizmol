//! What is drawn of a system, as a list: each [`Part`] a [`Selection`] and what is done with it —
//! drawn in a style and a colouring, hidden, or made the site the view is narrowed to. The protein
//! as a cartoon, its ligand in licorice, a surface round the pocket.
//!
//! The parts lie over one another in their order. Whether an atom is a ball, and what kind, the
//! last part that has it says: a chain made a cartoon over balls and sticks is no longer those. But
//! balls and sticks take no ribbon or surface away: a residue in licorice over the cartoon is both.
//! A residue is one stretch of ribbon, and an atom one patch of surface, the last part's that draws
//! it as that. A hidden part's atoms are drawn by none, wherever in the list it is.
//!
//! [`Scene::plan`] works out which part draws what of a trajectory. A selection by distance is
//! found in the frame its part was made in, so that a part is the same atoms as the trajectory
//! plays.

use crate::cartoon::{self, Resolution};
use crate::colour::Colouring;
use crate::contacts::{Joining, Which};
use crate::mesh::TriMesh;
use crate::model::ChainOf;
use crate::notes::{self, Label, Measured, Naming};
use crate::polymer::Polymer;
use crate::secondary::Secondary;
use crate::select::{SelectError, Selection};
use crate::site::Site;
use crate::style::{shapes, Ball, Drawn, Shapes, Style};
use crate::sugars::{self, Sugar};
use crate::Trajectory;

mod plan;

pub use plan::{Plan, Skin};

/// Some atoms, and what is done with them.
#[derive(Clone, Debug, PartialEq)]
pub struct Part {
    /// Which atoms.
    pub of: Selection,
    /// What is done with them.
    pub role: Role,
    /// The frame its distances are measured in; past the trajectory's last, in that.
    pub frame: usize,
    /// Whether it is. One that is not stays in the list, to be turned on again.
    pub on: bool,
}

/// What a part's atoms are for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Role {
    /// They are drawn.
    Drawn(Style, Colouring),
    /// They are not, whatever other parts say.
    Hidden,
    /// Nothing else is, but a cartoon's ribbons and ligands about them.
    Site,
    /// The names of their residues, or their own, are written beside them.
    Named(Naming),
    /// What holds them to the others is drawn: hydrogen bonds, salt bridges and, if all are asked for, the
    /// other kinds; and if so said, written beside each how much of the run it is there.
    Joined(Which, bool),
    /// The pockets between them are drawn ([`crate::pockets`]).
    Pockets,
    /// The hydrogen bonds between those of their bases that pair are drawn ([`crate::base_pairs`]).
    Paired,
    /// Their neighbours are the corners of solids ([`crate::polyhedra`]).
    Polyhedra,
    /// One of the file's vibrations is drawn on them as arrows, by its place among those, from 0
    /// ([`crate::vibrations`]).
    Vibration(usize),
}

impl Part {
    /// `of`, found in frame `frame`, for `role`.
    pub fn new(of: Selection, role: Role, frame: usize) -> Part {
        Part {
            of,
            role,
            frame,
            on: true,
        }
    }

    /// What `text` says to draw and how: `ligand as licorice`, `chain B as surface, rainbow`. With
    /// no colouring said, `colouring`.
    pub fn read(text: &str, colouring: Colouring) -> Result<Part, String> {
        let Some((of, look)) = text.rsplit_once(" as ") else {
            return Err(format!(
                "{text}: say how it is drawn, as in `ligand as licorice`"
            ));
        };
        let (style, colouring) = read_look(look, colouring).map_err(|e| format!("{text}: {e}"))?;
        let of = Selection::parse(of).map_err(|e| format!("{of}: {e}"))?;
        Ok(Part::new(of, Role::Drawn(style, colouring), 0))
    }

    /// Its style and colouring, if it is drawn.
    pub fn look(&self) -> Option<(Style, Colouring)> {
        match self.role {
            Role::Drawn(style, colouring) => Some((style, colouring)),
            Role::Hidden
            | Role::Site
            | Role::Named(_)
            | Role::Joined(..)
            | Role::Pockets
            | Role::Polyhedra
            | Role::Vibration(_)
            | Role::Paired => None,
        }
    }
}

impl Role {
    /// It in words, for a file: `cartoon, chain`, `hidden`, `alone`, `residue names`, `contacts`.
    pub fn text(self) -> String {
        match self {
            Role::Drawn(style, colouring) => format!("{}, {}", style.name(), colouring.name()),
            Role::Hidden => "hidden".into(),
            Role::Site => "alone".into(),
            Role::Named(naming) => naming.name().into(),
            Role::Joined(which, false) => which.name().into(),
            Role::Joined(which, true) => format!("{}, percent", which.name()),
            Role::Pockets => "pockets".into(),
            Role::Paired => "base pairs".into(),
            Role::Polyhedra => "polyhedra".into(),
            Role::Vibration(which) => format!("vibration {}", which + 1),
        }
    }

    /// What [`text`](Self::text) says, or why it is nothing that can be done with a part.
    pub fn read(text: &str) -> Result<Role, String> {
        let others = [
            Role::Hidden,
            Role::Site,
            Role::Named(Naming::Residues),
            Role::Named(Naming::Atoms),
            Role::Joined(Which::Polar, false),
            Role::Joined(Which::Polar, true),
            Role::Joined(Which::All, false),
            Role::Joined(Which::All, true),
            Role::Pockets,
            Role::Paired,
            Role::Polyhedra,
        ];
        let vibration = text
            .strip_prefix("vibration ")
            .and_then(|which| which.trim().parse::<usize>().ok());
        if let Some(which) = vibration.and_then(|which| which.checked_sub(1)) {
            return Ok(Role::Vibration(which));
        }
        match others.into_iter().find(|role| role.text() == text) {
            Some(role) => Ok(role),
            None => read_look(text, Colouring::default()).map(|(style, c)| Role::Drawn(style, c)),
        }
    }
}

/// A style and after a comma a colouring; without one, `colouring`.
fn read_look(text: &str, colouring: Colouring) -> Result<Look, String> {
    let (style, coloured) = match text.split_once(',') {
        Some((style, colouring)) => (style, Some(colouring)),
        None => (text, None),
    };
    let no = |what: &str, name: &str, all: Vec<&str>| {
        format!("no {what} `{}`: {}", name.trim(), all.join(", "))
    };
    let styles = || Style::ALL.map(Style::name).to_vec();
    let style = Style::named(style).ok_or_else(|| no("style", style, styles()))?;
    let colouring = match coloured {
        Some(name) => Colouring::read(name)?,
        None => colouring,
    };
    Ok((style, colouring))
}

/// What is drawn of a system.
#[doc(alias("representations"))]
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Scene {
    /// Its parts, each over the ones before it.
    pub parts: Vec<Part>,
    /// The measurements drawn on it.
    pub measures: Vec<Measured>,
}

/// How a part is drawn.
pub type Look = (Style, Colouring);

impl Scene {
    /// Everything, in `style` and `colouring`.
    pub fn of_all(style: Style, colouring: Colouring) -> Scene {
        Scene {
            parts: vec![Part::new(
                Selection::all(),
                Role::Drawn(style, colouring),
                0,
            )],
            measures: Vec::new(),
        }
    }

    /// The place of the part of everything that the others are drawn over, if there is one.
    fn ground(&self) -> Option<usize> {
        let mut parts = self.parts.iter();
        parts.position(|p| p.look().is_some() && p.of.is_all())
    }

    /// How everything is drawn where no part says otherwise; with no such part, as the first drawn.
    pub fn look(&self) -> Look {
        let first = || self.parts.iter().find_map(Part::look);
        let ground = self.ground().and_then(|k| self.parts[k].look());
        let look = ground.or_else(first);
        look.unwrap_or((Style::BallAndStick, Colouring::default()))
    }

    /// Draws everything as `look`, under the parts that say otherwise.
    pub fn draw_all(&mut self, look: Look) {
        let part = Part::new(Selection::all(), Role::Drawn(look.0, look.1), 0);
        match self.ground() {
            Some(k) => self.parts[k] = part,
            None => self.parts.insert(0, part),
        }
    }

    /// Draws `of`, found in frame `frame`, as `look`, over every other part. The same selection
    /// drawn before is let go.
    pub fn draw(&mut self, of: Selection, look: Look, frame: usize) {
        if of.is_all() {
            return self.draw_all(look);
        }
        self.parts.retain(|p| p.look().is_none() || p.of != of);
        let part = Part::new(of, Role::Drawn(look.0, look.1), frame);
        self.parts.push(part);
    }

    /// Hides `of`, found in frame `frame`.
    pub fn hide(&mut self, of: Selection, frame: usize) {
        self.parts.retain(|p| p.role != Role::Hidden || p.of != of);
        self.parts.push(Part::new(of, Role::Hidden, frame));
    }

    /// Narrows the drawing to `of`, found in frame `frame`, and to nothing else.
    pub fn narrow(&mut self, of: Selection, frame: usize) {
        self.let_go(Role::Site);
        self.parts.push(Part::new(of, Role::Site, frame));
    }

    /// What is written beside `of`, if it is that very selection that was named.
    pub fn naming(&self, of: &Selection) -> Option<Naming> {
        self.parts.iter().rev().find_map(|part| match part.role {
            Role::Named(naming) if part.of == *of => Some(naming),
            _ => None,
        })
    }

    /// Writes names beside `of`, found in frame `frame`, over what others have there; or none.
    pub fn write(&mut self, of: Selection, naming: Option<Naming>, frame: usize) {
        self.parts
            .retain(|p| !matches!(p.role, Role::Named(_)) || p.of != of);
        let part = naming.map(|naming| Part::new(of, Role::Named(naming), frame));
        self.parts.extend(part);
    }

    /// Writes no names; whether there were any.
    pub fn write_nothing(&mut self) -> bool {
        let before = self.parts.len();
        self.parts.retain(|p| !matches!(p.role, Role::Named(_)));
        self.parts.len() < before
    }

    /// Which contacts of `of` are drawn, if those of that very selection are, and whether with how much
    /// of the run each is there.
    pub fn contacts(&self, of: &Selection) -> Option<(Which, bool)> {
        self.parts.iter().rev().find_map(|part| match part.role {
            Role::Joined(which, percent) if part.of == *of => Some((which, percent)),
            _ => None,
        })
    }

    /// Draws the contacts of `of`, found in frame `frame`, with all that is not of it; or none.
    pub fn join(&mut self, of: Selection, which: Option<(Which, bool)>, frame: usize) {
        self.parts
            .retain(|p| !matches!(p.role, Role::Joined(..)) || p.of != of);
        let part = which.map(|(which, percent)| Part::new(of, Role::Joined(which, percent), frame));
        self.parts.extend(part);
    }

    /// Draws no contacts; whether there were any.
    pub fn join_nothing(&mut self) -> bool {
        let before = self.parts.len();
        self.parts.retain(|p| !matches!(p.role, Role::Joined(..)));
        self.parts.len() < before
    }

    /// Draws the pockets between the atoms of `of`, found in frame `frame`: those of the last that is asked
    /// for so.
    pub fn hollow(&mut self, of: Selection, frame: usize) {
        self.parts.retain(|p| p.role != Role::Pockets || p.of != of);
        self.parts.push(Part::new(of, Role::Pockets, frame));
    }

    /// Draws no pockets; whether there were any.
    pub fn hollow_nothing(&mut self) -> bool {
        let before = self.parts.len();
        self.parts.retain(|p| p.role != Role::Pockets);
        self.parts.len() < before
    }

    /// Draws vibration `which` as arrows, from 0, in place of any other; or none.
    pub fn vibrate(&mut self, which: Option<usize>, frame: usize) {
        self.parts.retain(|p| !matches!(p.role, Role::Vibration(_)));
        if let Some(which) = which {
            self.parts
                .push(Part::new(Selection::all(), Role::Vibration(which), frame));
        }
    }

    /// The vibration that is drawn as arrows, from 0, if one is.
    pub fn vibrating(&self) -> Option<usize> {
        let mut parts = self.parts.iter().rev().filter(|part| part.on);
        parts.find_map(|part| match part.role {
            Role::Vibration(which) => Some(which),
            _ => None,
        })
    }

    /// Draws the polyhedra about `of`.
    pub fn enclose(&mut self, of: Selection, frame: usize) {
        self.parts
            .retain(|p| p.role != Role::Polyhedra || p.of != of);
        self.parts.push(Part::new(of, Role::Polyhedra, frame));
    }

    /// Draws no polyhedra; whether there were any.
    pub fn enclose_nothing(&mut self) -> bool {
        let before = self.parts.len();
        self.parts.retain(|p| p.role != Role::Polyhedra);
        self.parts.len() < before
    }

    /// What the polyhedra drawn are about, if some are.
    pub fn enclosed(&self) -> Option<&Selection> {
        let mut parts = self.parts.iter().rev();
        let part = parts.find(|part| part.on && part.role == Role::Polyhedra);
        part.map(|part| &part.of)
    }

    /// Draws the base pairs of `of`, found in frame `frame`.
    pub fn pair(&mut self, of: Selection, frame: usize) {
        self.parts.retain(|p| p.role != Role::Paired || p.of != of);
        self.parts.push(Part::new(of, Role::Paired, frame));
    }

    /// Draws no base pairs; whether there were any.
    pub fn pair_nothing(&mut self) -> bool {
        let before = self.parts.len();
        self.parts.retain(|p| p.role != Role::Paired);
        self.parts.len() < before
    }

    /// What the base pairs drawn are of, if some are.
    pub fn paired(&self) -> Option<&Selection> {
        let mut parts = self.parts.iter().rev();
        let part = parts.find(|part| part.on && part.role == Role::Paired);
        part.map(|part| &part.of)
    }

    /// What the pockets drawn are between, if some are.
    pub fn hollowed(&self) -> Option<&Selection> {
        let mut parts = self.parts.iter().rev();
        let part = parts.find(|part| part.on && part.role == Role::Pockets);
        part.map(|part| &part.of)
    }

    /// Writes beside every contact drawn how much of the run it is there, or no more where each has it;
    /// whether there are any contacts.
    pub fn share(&mut self) -> bool {
        let joined = self.parts.iter_mut().filter(|part| part.on);
        let flags = joined.filter_map(|part| match &mut part.role {
            Role::Joined(_, percent) => Some(percent),
            _ => None,
        });
        let mut flags: Vec<&mut bool> = flags.collect();
        let next = flags.iter().any(|percent| !**percent);
        flags.iter_mut().for_each(|percent| **percent = next);
        !flags.is_empty()
    }

    /// Whether how much of the run they are there is written beside any contacts drawn.
    pub fn is_shared(&self) -> bool {
        let mut parts = self.parts.iter();
        parts.any(|part| part.on && matches!(part.role, Role::Joined(_, true)))
    }

    /// Lets every part for `role` go: hides nothing more, or narrows to no site.
    pub fn let_go(&mut self, role: Role) {
        self.parts.retain(|p| p.role != role);
    }

    /// The selections of the parts for `role`, of those that are on.
    pub fn of_role(&self, role: Role) -> impl Iterator<Item = &Selection> {
        let parts = self.parts.iter().filter(move |p| p.on && p.role == role);
        parts.map(|p| &p.of)
    }

    /// Which of its parts draws what of `trajectory`, whose proteins, DNA and RNA are `polymer`. A
    /// part whose selection is not one of this trajectory draws nothing; [`Plan::found`] says why.
    pub fn plan(&self, trajectory: &Trajectory, polymer: &Polymer) -> Plan {
        let count = trajectory.elements.len();
        let frame = |part: &Part| part.frame.min(trajectory.frames.count() - 1);
        let found: Vec<Result<Vec<bool>, SelectError>> = self
            .parts
            .iter()
            .map(|part| part.of.atoms(trajectory, polymer, frame(part)))
            .collect();
        let of_role = |role: Role| {
            let parts = self.parts.iter().zip(&found);
            let parts = parts.filter(move |(part, _)| part.on && part.role == role);
            parts.filter_map(|(_, atoms)| atoms.as_ref().ok())
        };
        let union = |mut all: Vec<bool>, atoms: &Vec<bool>| {
            all.iter_mut().zip(atoms).for_each(|(a, b)| *a |= b);
            all
        };
        let nothing = (0..count).map(|i| trajectory.is_massless(i)).collect();
        let hidden = of_role(Role::Hidden).fold(nothing, union);
        let site = of_role(Role::Site).fold(None, |all: Option<Vec<bool>>, atoms| {
            Some(union(all.unwrap_or_else(|| vec![false; count]), atoms))
        });
        let last = |part: &&Part| part.on && part.role == Role::Site;
        let measured = self.parts.iter().rfind(last).map_or(0, frame);
        let site = site.and_then(|atoms| Site::of(trajectory, atoms, measured));
        let mut plan = Plan {
            balls: vec![None; count],
            ribbons: vec![None; polymer.monomers().count()],
            symbols: vec![None; polymer.sugars.len()],
            surfaces: Vec::new(),
            looks: self.parts.iter().map(Part::look).collect(),
            said: self.parts.iter().map(|part| part.of.clone()).collect(),
            found,
            hidden,
            site,
            labels: Vec::new(),
            label_count: 0,
            measures: Vec::new(),
            joined: Vec::new(),
            pockets: None,
            paired: None,
            polyhedra: None,
        };
        for (k, part) in self.parts.iter().enumerate().filter(|(_, part)| part.on) {
            if let Some((style, _)) = part.look() {
                plan.draw(k, style, trajectory, polymer);
            }
        }
        let parts = self.parts.iter().zip(&plan.found);
        let named: Vec<(Naming, &[bool])> = parts
            .filter_map(|(part, atoms)| match part.role {
                Role::Named(naming) if part.on => Some((naming, atoms.as_deref().ok()?)),
                _ => None,
            })
            .collect();
        let drawn = match named.is_empty() {
            true => Vec::new(),
            false => plan.drawn(polymer),
        };
        let (labels, count) = notes::labels(trajectory, polymer, &named, &drawn, &plan.balls);
        let measures = self.measures.iter();
        let measures = measures.map(|m| m.atoms(trajectory, polymer)).collect();
        (plan.labels, plan.label_count, plan.measures) = (labels, count, measures);
        let joined = self.parts.iter().enumerate().filter(|(_, part)| part.on);
        plan.joined = joined
            .filter_map(|(k, part)| match part.role {
                Role::Joined(which, percent) if plan.found[k].is_ok() => Some((k, which, percent)),
                _ => None,
            })
            .collect();
        let hollowed = self.parts.iter().enumerate().rev();
        let mut hollowed = hollowed.filter(|(_, part)| part.on && part.role == Role::Pockets);
        plan.pockets = hollowed.find_map(|(k, _)| plan.found[k].is_ok().then_some(k));
        let paired = self.parts.iter().enumerate().rev();
        let mut paired = paired.filter(|(_, part)| part.on && part.role == Role::Paired);
        plan.paired = paired.find_map(|(k, _)| plan.found[k].is_ok().then_some(k));
        let enclosed = self.parts.iter().enumerate().rev();
        let mut enclosed = enclosed.filter(|(_, part)| part.on && part.role == Role::Polyhedra);
        plan.polyhedra = enclosed.find_map(|(k, _)| plan.found[k].is_ok().then_some(k));
        plan
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bonds;
    use crate::formats::pdb;

    /// Chains A and B of six amino acids each, side by side and bound, with a ligand of three
    /// atoms in A, an ion and two waters.
    fn system() -> (Trajectory, Polymer) {
        let mut lines = Vec::new();
        let mut add = |name: &str, residue: &str, chain, number, at: [f64; 3], element: &str| {
            let serial = lines.len() + 1;
            lines.push(format!(
                "ATOM  {serial:>5} {name:<4} {residue:<3} {chain}{number:>4}    {:>8.3}{:>8.3}{:>8.3}  1.00  0.00          {element:>2}",
                at[0], at[1], at[2]
            ));
        };
        for (chain, y) in [('A', 0.0), ('B', 5.0)] {
            for k in 0..6 {
                let x = 3.8 * f64::from(k);
                add(" N  ", "ALA", chain, k + 1, [x, y, 0.0], "N");
                add(" CA ", "ALA", chain, k + 1, [x + 1.2, y + 0.7, 0.0], "C");
                add(" C  ", "ALA", chain, k + 1, [x + 2.5, y, 0.0], "C");
                add(" O  ", "ALA", chain, k + 1, [x + 2.6, y - 1.1, 0.4], "O");
            }
        }
        add(" C1 ", "LIG", 'A', 101, [4.0, -4.5, 0.0], "C");
        add(" C2 ", "LIG", 'A', 101, [5.5, -4.5, 0.0], "C");
        add(" O1 ", "LIG", 'A', 101, [6.7, -4.5, 0.0], "O");
        add("ZN  ", " ZN", 'A', 102, [20.0, -8.0, 0.0], "ZN");
        add(" O  ", "HOH", 'A', 103, [5.0, -8.0, 0.0], "O");
        add(" O  ", "HOH", 'B', 104, [5.0, 12.0, 0.0], "O");
        let t = pdb::parse(&lines.join("\n")).expect("it reads");
        let polymer = Polymer::of(&t);
        (t, polymer)
    }

    fn of_parts(parts: Vec<Part>) -> Scene {
        Scene {
            parts,
            ..Scene::default()
        }
    }

    const PROTEIN: std::ops::Range<usize> = 0..48;
    const LIGAND: std::ops::Range<usize> = 48..51;
    const WATERS: std::ops::Range<usize> = 52..54;

    fn part(of: &str, style: Style, colouring: Colouring) -> Part {
        other(of, Role::Drawn(style, colouring))
    }

    fn other(of: &str, role: Role) -> Part {
        Part::new(Selection::parse(of).expect(of), role, 0)
    }

    fn plan(parts: Vec<Part>) -> Plan {
        let (t, polymer) = system();
        of_parts(parts).plan(&t, &polymer)
    }

    fn marked(marks: &[bool]) -> Vec<usize> {
        (0..marks.len()).filter(|&i| marks[i]).collect()
    }

    #[test]
    fn one_part_of_everything_is_drawn_as_its_style_draws_it() {
        let (t, polymer) = system();
        let bonds = bonds::of(&t);
        for style in Style::ALL {
            let plan = Scene::of_all(style, Colouring::Chain).plan(&t, &polymer);
            let shapes = plan.shapes(&t, &bonds, &polymer, 0, [0.0; 3]);
            // The ligand and the ion are a cartoon's own, and a surface's; its water is left out.
            let expected: Vec<u32> = match style {
                Style::BallAndStick | Style::SpaceFilling | Style::Licorice => (0..54).collect(),
                _ => (48..52).collect(),
            };
            let balls: Vec<u32> = shapes.balls.iter().map(|b| b.atom).collect();
            assert_eq!(balls, expected, "{}", style.name());
            let ribbons = if style.has_ribbons(false) { 12 } else { 0 };
            assert_eq!(shapes.handles.len(), ribbons, "{}", style.name());
            assert_eq!(plan.surfaces.len(), usize::from(style.has_surface()));
            if let Some(skin) = plan.surfaces.first() {
                assert_eq!(marked(&skin.round), PROTEIN.collect::<Vec<_>>());
                assert_eq!(skin.shown, None);
            }
            let colours = plan.atom_colours(&t, &polymer);
            let chains = Colouring::Chain.atoms(&t, &polymer);
            for (i, _) in plan.balls.iter().enumerate().filter(|(_, b)| b.is_some()) {
                assert_eq!(colours[i], chains[i]);
            }
            assert_eq!(plan.drawing(), [0]);
        }
    }

    #[test]
    fn a_later_part_is_drawn_over_an_earlier_one() {
        let (t, polymer) = system();
        let plan = plan(vec![
            part("all", Style::Cartoon, Colouring::Chain),
            part("ligand", Style::Licorice, Colouring::Standard),
            part("chain A and 2-3", Style::BallAndStick, Colouring::Standard),
            part("chain B and 5-6", Style::Cartoon, Colouring::Rainbow),
        ]);
        for i in LIGAND {
            assert_eq!(plan.balls[i], Some(1));
        }
        // A residue is ball and stick and, under it, the cartoon's ribbon.
        let balls: Vec<usize> = (0..48).filter(|&i| plan.balls[i].is_some()).collect();
        assert_eq!(balls, (4..12).collect::<Vec<_>>());
        assert_eq!(plan.ribbons[..10], [Some(0); 10]);
        assert_eq!(plan.ribbons[10..], [Some(3); 2]);
        for i in WATERS {
            assert_eq!(plan.balls[i], None, "a cartoon leaves water out");
        }
        // Colours are each part's own.
        let structure = vec![vec![Secondary::Coil; 6]; 2];
        let ribbons = plan.residue_colours(&t, &polymer, &structure);
        let of = |c: Colouring| c.residues(&t, &polymer, &structure);
        assert_eq!(ribbons[..10], of(Colouring::Chain)[..10]);
        assert_eq!(ribbons[10..], of(Colouring::Rainbow)[10..]);
        // Sticks are as thick as the part of the atom they begin at.
        let shapes = plan.shapes(&t, &bonds::of(&t), &polymer, 0, [0.0; 3]);
        for stick in &shapes.sticks {
            let k = plan.balls[stick.atom as usize].expect("a drawn atom");
            let radius = plan.look(k).0.stick_radius().expect("a style with sticks");
            // A double bond's two are thinner.
            assert!((radius / 2.0..=radius).contains(&stick.radius));
        }
        assert_eq!(plan.drawing(), [0, 1, 2, 3]);
    }

    #[test]
    fn what_is_drawn_is_the_balls_the_ribbons_and_the_surfaces() {
        let (t, polymer) = system();
        let drawn = |parts: Vec<Part>| {
            let drawn = of_parts(parts).plan(&t, &polymer).drawn(&polymer);
            (0..54).filter(|&i| drawn[i]).collect::<Vec<usize>>()
        };
        let all = |style| part("all", style, Colouring::Standard);
        assert_eq!(
            drawn(vec![all(Style::Licorice)]),
            (0..54).collect::<Vec<_>>()
        );
        // The cartoon and the surface leave the waters out, and nothing is drawn of what is hidden.
        for style in [Style::Cartoon, Style::Surface] {
            assert_eq!(drawn(vec![all(style)]), (0..52).collect::<Vec<_>>());
        }
        let hidden = Part::new(Selection::parse("chain A").expect("said"), Role::Hidden, 0);
        assert_eq!(
            drawn(vec![all(Style::Cartoon), hidden]),
            (24..48).collect::<Vec<_>>()
        );
    }

    #[test]
    fn two_bonded_atoms_of_two_styles_share_their_bond() {
        let (t, polymer) = system();
        let plan = plan(vec![
            part("LIG", Style::BallAndStick, Colouring::Standard),
            part("LIG and atom C2", Style::Licorice, Colouring::Standard),
            part(
                "LIG and element O",
                Style::SpaceFilling,
                Colouring::Standard,
            ),
        ]);
        let shapes = plan.shapes(&t, &bonds::of(&t), &polymer, 0, [0.0; 3]);
        let radius = |style: Style| style.stick_radius().expect("sticks");
        let sticks: Vec<(u32, f32)> = shapes.sticks.iter().map(|s| (s.atom, s.radius)).collect();
        let (thin, thick) = (radius(Style::BallAndStick), radius(Style::Licorice));
        assert_eq!(sticks, [(48, thin), (49, thick), (49, thick)]);
    }

    #[test]
    fn a_cartoon_over_balls_takes_their_place_and_balls_over_a_cartoon_do_not() {
        let balls = part("all", Style::BallAndStick, Colouring::Standard);
        let cartoon = part("chain A", Style::Cartoon, Colouring::Standard);
        let plan = plan(vec![balls, cartoon]);
        let drawn: Vec<usize> = (0..54).filter(|&i| plan.balls[i].is_some()).collect();
        // Chain A's ligand and ion are the cartoon's own; its water goes, B's stays.
        let expected: Vec<usize> = (24..52).chain(53..54).collect();
        assert_eq!(drawn, expected);
        assert_eq!(plan.ribbons[..6], [Some(1); 6]);
        assert_eq!(plan.ribbons[6..], [None; 6]);
        assert_eq!((plan.balls[24], plan.balls[48]), (Some(0), Some(1)));
    }

    #[test]
    fn what_is_said_of_a_selection_takes_the_place_of_what_was() {
        let of = |text: &str| Selection::parse(text).expect(text);
        let said = |scene: &Scene| -> Vec<(String, Role)> {
            let parts = scene.parts.iter();
            parts.map(|p| (p.of.text().to_string(), p.role)).collect()
        };
        let drawn = |style| Role::Drawn(style, Colouring::Standard);
        let mut scene = Scene::of_all(Style::Cartoon, Colouring::Standard);
        scene.draw(of("ligand"), (Style::Licorice, Colouring::Standard), 0);
        scene.draw(of("chain B"), (Style::Surface, Colouring::Standard), 0);
        scene.draw(of("ligand"), (Style::SpaceFilling, Colouring::Standard), 0);
        scene.draw_all((Style::BallAndStick, Colouring::Standard));
        scene.hide(of("water"), 0);
        scene.hide(of("water"), 0);
        scene.narrow(of("chain A"), 0);
        scene.narrow(of("residues within 5 of ligand"), 0);
        let expected = [
            ("all", drawn(Style::BallAndStick)),
            ("chain B", drawn(Style::Surface)),
            ("ligand", drawn(Style::SpaceFilling)),
            ("water", Role::Hidden),
            ("residues within 5 of ligand", Role::Site),
        ];
        assert_eq!(said(&scene), expected.map(|(t, r)| (t.to_string(), r)));
        assert_eq!(scene.look(), (Style::BallAndStick, Colouring::Standard));
        scene.let_go(Role::Site);
        // How a ligand or a chain is seen is its own part's look.
        let (t, polymer) = system();
        let plan = scene.plan(&t, &polymer);
        let look = |text: &str| {
            let atoms = of(text).atoms(&t, &polymer, 0).expect(text);
            plan.look_of(&polymer, &atoms).map(|l| l.0)
        };
        assert_eq!(look("ligand"), Some(Style::SpaceFilling));
        assert_eq!(look("chain B"), Some(Style::Surface));
        assert_eq!(look("water"), None);
        scene.let_go(Role::Hidden);
        assert_eq!(scene.parts.len(), 3);
        // Said of everything, in so many words, it is what the rest is drawn over.
        scene.draw(of("all"), (Style::Licorice, Colouring::Chain), 0);
        assert_eq!(scene.look(), (Style::Licorice, Colouring::Chain));
        assert_eq!(scene.parts.len(), 3);
    }

    #[test]
    fn a_part_is_the_atoms_near_in_the_frame_it_was_made_in() {
        let (mut t, polymer) = system();
        let mut later = (*t.frames.at(0)).clone();
        // The far water comes to the ligand.
        later.positions[53] = [5.0, -6.5, 0.0];
        t.frames.push(later);
        let atoms = |frame| {
            let of = Selection::parse("water and within 5 of ligand").expect("it reads");
            let mut scene = Scene::default();
            scene.draw(of, (Style::BallAndStick, Colouring::Standard), frame);
            let plan = scene.plan(&t, &polymer);
            marked(plan.found[0].as_ref().expect("it is found"))
        };
        assert_eq!(atoms(0), [52]);
        assert_eq!(atoms(1), [52, 53]);
        assert_eq!(atoms(9), [52, 53], "past the last, the last");
    }

    #[test]
    fn a_hidden_part_is_drawn_by_none_and_one_turned_off_does_nothing() {
        let mut hide = other("chain A", Role::Hidden);
        let parts = |hide: &Part| {
            vec![
                hide.clone(),
                part("all", Style::Surface, Colouring::Standard),
                part("all", Style::BallAndStick, Colouring::Standard),
            ]
        };
        let hidden = plan(parts(&hide));
        assert!((0..24).all(|i| hidden.hidden[i] && hidden.balls[i].is_none()));
        assert_eq!(
            marked(&hidden.surfaces[0].round),
            (24..48).collect::<Vec<_>>()
        );
        hide.on = false;
        let shown = plan(parts(&hide));
        assert!(shown.hidden.iter().all(|h| !h));
        assert_eq!(
            marked(&shown.surfaces[0].round),
            PROTEIN.collect::<Vec<_>>()
        );
        assert_eq!(shown.found[0].as_ref().map(|a| marked(a).len()), Ok(29));
    }

    #[test]
    fn a_site_narrows_every_part_to_it() {
        let site = other("residues within 5 of LIG", Role::Site);
        let plan = plan(vec![
            part("all", Style::Surface, Colouring::Standard),
            part("all", Style::Cartoon, Colouring::Standard),
            site,
        ]);
        let site = plan.site.as_ref().expect("a site");
        // Chain A's first three amino acids, the ligand and the water by it.
        let near: Vec<usize> = (0..12).chain(LIGAND).chain(52..53).collect();
        assert_eq!((marked(&site.atoms), site.residues), (near, 5));
        let skin = &plan.surfaces[0];
        // The site's part of the surface there is without it.
        assert_eq!(marked(&skin.round), PROTEIN.collect::<Vec<_>>());
        let shown = marked(skin.shown.as_ref().expect("a part of it"));
        assert!(!shown.is_empty() && shown.iter().all(|&i| i < 24 && site.atoms[i]));
        // Its atoms as balls; and the ion, which is the cartoon's own.
        let balls: Vec<usize> = (0..54).filter(|&i| plan.balls[i].is_some()).collect();
        let near: Vec<usize> = (0..12).chain(LIGAND).chain(51..53).collect();
        assert_eq!(balls, near);
        assert_eq!(plan.ribbons, [Some(1); 12], "the ribbons about it stay");
    }

    #[test]
    fn a_surface_is_of_the_chains_its_part_is_in() {
        let round = |of: &str| {
            let plan = plan(vec![part(of, Style::Surface, Colouring::Standard)]);
            let skin = &plan.surfaces[0];
            let shown = skin.shown.as_ref().unwrap_or(&skin.round);
            (marked(&skin.round), marked(shown))
        };
        let a: Vec<usize> = (0..24).collect();
        assert_eq!(round("chain A"), (a.clone(), a.clone()));
        assert_eq!(round("chain A and 1-2"), (a, (0..8).collect()));
        // With no protein, DNA or RNA, everything but water.
        assert_eq!(
            round("not polymer"),
            ((48..52).collect(), (48..52).collect())
        );
        // A ligand's own surface, and a water's.
        assert_eq!(round("LIG"), (LIGAND.collect(), LIGAND.collect()));
        assert_eq!(round("water"), (WATERS.collect(), WATERS.collect()));
    }

    #[test]
    fn a_patch_of_a_surface_is_cut_from_it() {
        let plan = plan(vec![
            part("all", Style::Surface, Colouring::Standard),
            part("chain A and 1-2", Style::Surface, Colouring::Chain),
            part("chain B", Style::SeeThrough, Colouring::Chain),
        ]);
        let covered: Vec<(usize, Vec<usize>)> = plan
            .surfaces
            .iter()
            .map(|s| (s.part, marked(s.covers())))
            .collect();
        let expected = [
            (0, (8..24).collect()),
            (1, (0..8).collect()),
            (2, (24..48).collect::<Vec<_>>()),
        ];
        assert_eq!(covered, expected, "no atom in two");
        let all: Vec<usize> = PROTEIN.collect();
        assert!(plan.surfaces.iter().all(|s| marked(&s.round) == all));
        // A surface wholly under others is none.
        let parts = ["all", "chain B", "chain A"];
        let parts = parts.map(|of| part(of, Style::Surface, Colouring::Chain));
        let plan = self::plan(parts.to_vec());
        let parts: Vec<usize> = plan.surfaces.iter().map(|s| s.part).collect();
        assert_eq!(parts, [1, 2]);
    }

    #[test]
    fn a_part_is_read_from_a_line() {
        let read = |text: &str| Part::read(text, Colouring::Chain);
        assert_eq!(
            read("ligand as licorice"),
            Ok(part("ligand", Style::Licorice, Colouring::Chain))
        );
        assert_eq!(
            read("chain A and 40-60 as See-through surface, b-factor"),
            Ok(part(
                "chain A and 40-60",
                Style::SeeThrough,
                Colouring::BFactor
            ))
        );
        // One's own colour, written as it is read again, by its name or its numbers.
        for (own, written) in [("#FFA500", "orange"), ("#1a2B3c", "#1a2b3c")] {
            let role = read(&format!("ligand as licorice, {own}")).map(|part| part.role);
            let role = role.expect("a colour");
            assert_eq!(role.text(), format!("licorice, {written}"));
            assert_eq!(Role::read(&role.text()), Ok(role));
        }
        for (text, says) in [
            ("ligand", "as in `ligand as licorice`"),
            (
                "ligand as sticks",
                "no style `sticks`: ball and stick, space filling",
            ),
            (
                "ligand as licorice, reddish",
                "no colouring `reddish`: standard, chain",
            ),
            ("chain as licorice", "chain: "),
        ] {
            let error = read(text).expect_err(text);
            assert!(error.contains(says), "{text}: {error}");
        }
    }

    #[test]
    fn a_part_the_file_does_not_have_is_said_and_the_rest_drawn() {
        let plan = plan(vec![
            part("all", Style::Cartoon, Colouring::Standard),
            part("HEM", Style::Licorice, Colouring::Standard),
        ]);
        let error = plan.found[1].as_ref().expect_err("there is no heme");
        assert!(error.message.contains("`HEM`"), "{error}");
        assert_eq!(plan.drawing(), [0]);
    }
}
