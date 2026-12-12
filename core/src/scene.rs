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

use crate::colour::Colouring;
use crate::contacts::{self, Chemistry, Contact, Which};
use crate::model::ChainOf;
use crate::notes::{self, Label, Measured, Naming};
use crate::polymer::{is_water, Polymer};
use crate::secondary::Secondary;
use crate::select::{SelectError, Selection};
use crate::site::Site;
use crate::style::{shapes, Ball, Shapes, Style};
use crate::Trajectory;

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
    /// What holds them to the others is drawn: hydrogen bonds, salt bridges, hydrophobic contacts.
    Joined(Which),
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
            Role::Hidden | Role::Site | Role::Named(_) | Role::Joined(_) => None,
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
            Role::Joined(which) => which.name().into(),
        }
    }

    /// What [`text`](Self::text) says, or why it is nothing that can be done with a part.
    pub fn read(text: &str) -> Result<Role, String> {
        let others = [
            Role::Hidden,
            Role::Site,
            Role::Named(Naming::Residues),
            Role::Named(Naming::Atoms),
            Role::Joined(Which::Polar),
            Role::Joined(Which::All),
        ];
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
    let colourings = || Colouring::ALL.map(Colouring::name).to_vec();
    let style = Style::named(style).ok_or_else(|| no("style", style, styles()))?;
    let colouring = match coloured {
        Some(name) => Colouring::named(name).ok_or_else(|| no("colouring", name, colourings()))?,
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

    /// Which contacts of `of` are drawn, if those of that very selection are.
    pub fn contacts(&self, of: &Selection) -> Option<Which> {
        self.parts.iter().rev().find_map(|part| match part.role {
            Role::Joined(which) if part.of == *of => Some(which),
            _ => None,
        })
    }

    /// Draws the contacts of `of`, found in frame `frame`, with all that is not of it; or none.
    pub fn join(&mut self, of: Selection, which: Option<Which>, frame: usize) {
        self.parts
            .retain(|p| !matches!(p.role, Role::Joined(_)) || p.of != of);
        let part = which.map(|which| Part::new(of, Role::Joined(which), frame));
        self.parts.extend(part);
    }

    /// Draws no contacts; whether there were any.
    pub fn join_nothing(&mut self) -> bool {
        let before = self.parts.len();
        self.parts.retain(|p| !matches!(p.role, Role::Joined(_)));
        self.parts.len() < before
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
            surfaces: Vec::new(),
            looks: self.parts.iter().map(Part::look).collect(),
            found,
            hidden,
            site,
            labels: Vec::new(),
            label_count: 0,
            measures: Vec::new(),
            joined: Vec::new(),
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
                Role::Joined(which) if plan.found[k].is_ok() => Some((k, which)),
                _ => None,
            })
            .collect();
        plan
    }
}

/// Which part of a scene draws what of a trajectory. Parts are named by their place in the list.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Plan {
    /// The atoms of each part, on or not, or why it has none.
    pub found: Vec<Result<Vec<bool>, SelectError>>,
    /// Whether each atom is hidden, or there is nothing to draw of it.
    pub hidden: Vec<bool>,
    /// The site the drawing is narrowed to, if it is.
    pub site: Option<Site>,
    /// The part that draws each atom as a ball, if one does.
    pub balls: Vec<Option<usize>>,
    /// The part that draws each amino acid and nucleotide ([`Polymer::monomers`]) as ribbon, if one
    /// does.
    pub ribbons: Vec<Option<usize>>,
    /// The surfaces drawn.
    pub surfaces: Vec<Skin>,
    /// The names written, the first [`notes::MOST`] of them.
    pub labels: Vec<Label>,
    /// How many there would be.
    pub label_count: usize,
    /// The atoms of each measurement, on or not, or why it has none.
    pub measures: Vec<Result<Vec<u32>, String>>,
    /// The parts whose contacts are drawn, and which of them.
    joined: Vec<(usize, Which)>,
    /// Each part's style and colouring.
    looks: Vec<Option<(Style, Colouring)>>,
}

/// A surface a part draws.
#[derive(Clone, Debug, PartialEq)]
pub struct Skin {
    /// The part.
    pub part: usize,
    /// Whether each atom is one the surface is made round.
    pub round: Vec<bool>,
    /// Whether each atom's part of it is drawn; none where all of it is.
    pub shown: Option<Vec<bool>>,
}

impl Skin {
    /// Whether each atom's part of it is drawn.
    pub fn covers(&self) -> &[bool] {
        self.shown.as_ref().unwrap_or(&self.round)
    }
}

impl Plan {
    /// Whether any contacts are drawn.
    pub fn has_contacts(&self) -> bool {
        !self.joined.is_empty()
    }

    /// The contacts drawn, each once, with the atoms at `positions`.
    pub fn contacts(&self, chemistry: &Chemistry, positions: &[[f64; 3]]) -> Vec<Contact> {
        let parts = self.joined.iter().flat_map(|&(k, which)| {
            let of = self.found[k].as_deref().unwrap_or_default();
            contacts::between(chemistry, positions, of, &self.hidden, which)
        });
        let mut all: Vec<Contact> = parts.collect();
        if self.joined.len() > 1 {
            // (the same two the other way round, where each is of one of the parts)
            let who = |c: &Contact| {
                (
                    c.kind,
                    c.atoms[0].min(c.atoms[1]),
                    c.atoms[0].max(c.atoms[1]),
                )
            };
            all.sort_by_key(who);
            all.dedup_by_key(|c| who(c));
        }
        all
    }

    /// Has part `k` draw its atoms in `style`.
    fn draw(&mut self, k: usize, style: Style, trajectory: &Trajectory, polymer: &Polymer) {
        let Ok(atoms) = &self.found[k] else {
            return;
        };
        let shown: Vec<bool> = atoms
            .iter()
            .zip(&self.hidden)
            .map(|(a, h)| *a && !h)
            .collect();
        let enclosed = match style.has_surface() {
            true => enclosed(trajectory, polymer, &shown),
            false => Vec::new(),
        };
        for (i, ball) in self.balls.iter_mut().enumerate().filter(|(i, _)| shown[*i]) {
            let under = enclosed.get(i) == Some(&true) && style == Style::Surface;
            let in_site = self.site.as_ref().map(|s| s.atoms[i]);
            let drawn = !under && style.draws_atom(trajectory, polymer, in_site, i as u32);
            *ball = drawn.then_some(k);
        }
        if style.has_ribbons(self.site.is_some()) {
            // (a residue's whose first conformation is hidden, and not all, is drawn still)
            let has_letters = trajectory.has_letters();
            let name = |i: u32| trajectory.labels.get(i as usize).map(|l| l.name.as_str());
            for (ribbon, (atoms, trace)) in self.ribbons.iter_mut().zip(polymer.monomers()) {
                let is_there = |i: u32| shown[i as usize] && name(i) == name(trace);
                let is_shown =
                    shown[trace as usize] || (has_letters && atoms.clone().any(is_there));
                if is_shown {
                    *ribbon = Some(k);
                }
            }
        }
        if style.has_surface() {
            // Each structure's is its own, where one is laid over another.
            for whole in trajectory.wholes() {
                let mut own = vec![false; enclosed.len()];
                let range = whole.start as usize..whole.end as usize;
                own[range.clone()].copy_from_slice(&enclosed[range]);
                if own.contains(&true) {
                    self.cover(k, own, trajectory, polymer);
                }
            }
        }
    }

    /// Has part `k` draw the surface of `enclosed`, atoms of one structure: of a residue in several
    /// conformations, one, the first that is enclosed.
    fn cover(&mut self, k: usize, enclosed: Vec<bool>, trajectory: &Trajectory, polymer: &Polymer) {
        let enclosed = trajectory.one_of_each(enclosed, &[]);
        // A patch of a surface there already is cut from that one, and fits it.
        let holds = |skin: &&Skin| enclosed.iter().zip(&skin.round).all(|(e, r)| !e || *r);
        let round = match self.surfaces.iter().find(holds) {
            Some(skin) => skin.round.clone(),
            None => {
                let round = around(trajectory, polymer, &enclosed, &self.hidden);
                trajectory.one_of_each(round, &enclosed)
            }
        };
        let in_site = |i: usize| self.site.as_ref().is_none_or(|s| s.atoms[i]);
        let shown = enclosed.iter().enumerate().map(|(i, &e)| e && in_site(i));
        let shown: Vec<bool> = shown.collect();
        for skin in &mut self.surfaces {
            let theirs = skin.shown.get_or_insert_with(|| skin.round.clone());
            theirs.iter_mut().zip(&shown).for_each(|(t, s)| *t &= !s);
        }
        self.surfaces.retain(|skin| skin.covers().contains(&true));
        if shown.contains(&true) {
            self.surfaces.push(Skin {
                part: k,
                shown: (shown != round).then_some(shown),
                round,
            });
        }
    }

    /// The style and colouring of part `k`, which draws something.
    pub fn look(&self, k: usize) -> (Style, Colouring) {
        self.looks[k].expect("a part that draws has a style")
    }

    /// How most of what `atoms` marks is seen: the look of the part that draws its first drawn
    /// atom, as a ball or under a ribbon or a surface. None where none of it is drawn.
    pub fn look_of(&self, polymer: &Polymer, atoms: &[bool]) -> Option<Look> {
        let ball = self
            .balls
            .iter()
            .zip(atoms)
            .find_map(|(k, &a)| k.filter(|_| a));
        let mut traced = polymer.monomers().zip(&self.ribbons);
        let ribbon = || traced.find_map(|((_, trace), k)| k.filter(|_| atoms[trace as usize]));
        let covers = |skin: &&Skin| skin.covers().iter().zip(atoms).any(|(s, a)| *s && *a);
        let surface = || self.surfaces.iter().find(covers).map(|skin| skin.part);
        let part = ball.or_else(ribbon).or_else(surface);
        part.map(|k| self.look(k))
    }

    /// Whether each atom is seen: as a ball, or as its residue's ribbon or its patch of a surface.
    pub fn drawn(&self, polymer: &Polymer) -> Vec<bool> {
        let mut drawn: Vec<bool> = self.balls.iter().map(Option::is_some).collect();
        for ((atoms, _), ribbon) in polymer.monomers().zip(&self.ribbons) {
            if ribbon.is_some() {
                drawn[atoms.start as usize..atoms.end as usize].fill(true);
            }
        }
        for skin in &self.surfaces {
            let covers = skin.covers().iter();
            drawn.iter_mut().zip(covers).for_each(|(d, c)| *d |= c);
        }
        drawn
    }

    /// The parts that draw something, each once, in the list's order.
    pub fn drawing(&self) -> Vec<usize> {
        let drawn = self.balls.iter().chain(&self.ribbons).flatten().copied();
        let mut draws = vec![false; self.looks.len()];
        drawn.for_each(|k| draws[k] = true);
        self.surfaces.iter().for_each(|s| draws[s.part] = true);
        (0..draws.len()).filter(|&k| draws[k]).collect()
    }

    /// The balls and sticks of frame `frame`, positions relative to `origin` (Å), and what of the
    /// ribbons can be picked. Which atoms and bonds they are does not depend on the frame.
    pub fn shapes(
        &self,
        trajectory: &Trajectory,
        bonds: &[(u32, u32)],
        polymer: &Polymer,
        frame: usize,
        origin: [f64; 3],
    ) -> Shapes {
        let style = |atom: u32| self.balls[atom as usize].map(|k| self.look(k).0);
        let traces = polymer.monomers().zip(&self.ribbons);
        let traces = traces.filter_map(|((_, trace), part)| part.map(|_| trace));
        shapes(style, traces, trajectory, bonds, frame, origin)
    }

    /// Each atom's colour as a ball, sRGB, in its part's colouring.
    pub fn atom_colours(&self, trajectory: &Trajectory, polymer: &Polymer) -> Vec<[f32; 3]> {
        self.coloured(&self.balls, |c| c.atoms(trajectory, polymer))
    }

    /// Each amino acid's and nucleotide's colour, sRGB, as `structure` has it: its ribbon's; with
    /// none, that of the ball or the surface at its alpha carbon or C4′; not drawn, that of the
    /// first part drawn.
    pub fn residue_colours(
        &self,
        trajectory: &Trajectory,
        polymer: &Polymer,
        structure: &[Vec<Secondary>],
    ) -> Vec<[f32; 3]> {
        let first = self.drawing().first().copied();
        let parts = polymer.monomers().zip(&self.ribbons);
        let parts = parts.map(|((_, trace), ribbon)| {
            let i = trace as usize;
            let surface = || self.surfaces.iter().find(|s| s.covers()[i]).map(|s| s.part);
            ribbon.or(self.balls[i]).or_else(surface).or(first)
        });
        let parts: Vec<Option<usize>> = parts.collect();
        self.coloured(&parts, |c| c.residues(trajectory, polymer, structure))
    }

    /// Atom `atom`'s ball in frame `frame`, relative to `origin` (Å), as large as the part that
    /// draws it has it; of one that no part draws as a ball, as large as under a cartoon.
    pub fn ball(&self, trajectory: &Trajectory, frame: usize, origin: [f64; 3], atom: u32) -> Ball {
        let part = self.balls[atom as usize];
        let style = part.map_or(Style::Cartoon, |k| self.look(k).0);
        let position = trajectory.frames.at(frame).positions[atom as usize];
        style.ball(trajectory.elements[atom as usize], position, origin, atom)
    }

    /// The colour of each of what `parts` draw, from the whole of each colouring in use.
    fn coloured(
        &self,
        parts: &[Option<usize>],
        of: impl Fn(Colouring) -> Vec<[f32; 3]>,
    ) -> Vec<[f32; 3]> {
        let mut made: Vec<(Colouring, Vec<[f32; 3]>)> = Vec::new();
        for k in self.drawing() {
            let colouring = self.look(k).1;
            if !made.iter().any(|(c, _)| *c == colouring) {
                made.push((colouring, of(colouring)));
            }
        }
        let place = |k: usize| made.iter().position(|(c, _)| *c == self.look(k).1);
        let places: Vec<Option<usize>> = (0..self.looks.len())
            .map(|k| self.looks[k].and_then(|_| place(k)))
            .collect();
        let colour = |(i, part): (usize, &Option<usize>)| {
            let place = part.and_then(|k| places[k]);
            place.map_or([0.0; 3], |p| made[p].1[i])
        };
        parts.iter().enumerate().map(colour).collect()
    }
}

/// Which of a part's `atoms` a surface of it is drawn round: its proteins', DNA's and RNA's, so a
/// ligand is seen in its pocket; with none of these, everything but water; water, if it is that.
fn enclosed(trajectory: &Trajectory, polymer: &Polymer, atoms: &[bool]) -> Vec<bool> {
    let water = |i: usize| {
        trajectory
            .labels
            .get(i)
            .is_some_and(|l| is_water(&l.residue))
    };
    let only = |wanted: &dyn Fn(usize) -> bool| -> Option<Vec<bool>> {
        let kept = atoms.iter().enumerate().map(|(i, &a)| a && wanted(i));
        Some(kept.collect()).filter(|k: &Vec<bool>| k.contains(&true))
    };
    only(&|i| polymer.members[i])
        .or_else(|| only(&|i| !water(i)))
        .unwrap_or_else(|| atoms.to_vec())
}

/// The atoms the surface of `enclosed` is made round: all that is not hidden of the chains it has
/// something of, so that a pocket's surface is open where the rest of the protein goes on, and one
/// chain's is closed where another was bound to it. Of what is no protein, DNA or RNA, itself.
fn around(
    trajectory: &Trajectory,
    polymer: &Polymer,
    enclosed: &[bool],
    hidden: &[bool],
) -> Vec<bool> {
    let in_polymer = |i: usize| polymer.members[i];
    if !enclosed
        .iter()
        .enumerate()
        .any(|(i, &e)| e && in_polymer(i))
    {
        return enclosed.to_vec();
    }
    let chains: std::collections::HashSet<ChainOf> = enclosed
        .iter()
        .enumerate()
        .filter(|(_, &e)| e)
        .map(|(i, _)| trajectory.chain_of(i))
        .collect();
    (0..enclosed.len())
        .map(|i| in_polymer(i) && !hidden[i] && chains.contains(&trajectory.chain_of(i)))
        .collect()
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
                Style::Cartoon | Style::Surface | Style::SeeThrough => (48..52).collect(),
                _ => (0..54).collect(),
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
        for (text, says) in [
            ("ligand", "as in `ligand as licorice`"),
            (
                "ligand as sticks",
                "no style `sticks`: ball and stick, space filling",
            ),
            (
                "ligand as licorice, red",
                "no colouring `red`: standard, chain",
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
