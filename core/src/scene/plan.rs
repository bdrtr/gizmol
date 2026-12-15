//! What a scene comes to of a trajectory ([`Plan`]): which part draws each atom as a ball, each residue
//! as ribbon and each surface, what is hidden, the site, the names and measurements, and the
//! colours.

use super::*;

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
    pub(super) joined: Vec<(usize, Which)>,
    /// Each part's style and colouring.
    pub(super) looks: Vec<Option<(Style, Colouring)>>,
    /// What each part is of.
    pub(super) said: Vec<Selection>,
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
    pub(super) fn draw(
        &mut self,
        k: usize,
        style: Style,
        trajectory: &Trajectory,
        polymer: &Polymer,
    ) {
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

    /// What part `k` is of, for a key: `chain A`; of everything, what the other parts leave of it.
    pub(crate) fn said(&self, k: usize) -> &str {
        match (self.said[k].is_all(), self.drawing().len()) {
            (true, 1) => "everything",
            (true, _) => "the rest",
            (false, _) => self.said[k].text(),
        }
    }

    /// Whether the balls of each part are all in its colour, where it has [one of its
    /// own](Colouring::Own): those of water, of ions and of sulphurs alone, with no carbon among them
    /// that could have it.
    pub(crate) fn painted_whole(&self, trajectory: &Trajectory) -> Vec<bool> {
        let is_whole = |(look, found): (&Option<Look>, &Result<Vec<bool>, _>)| {
            let is_own = matches!(look, Some((_, Colouring::Own(_))));
            let atoms = found.as_deref().unwrap_or_default().iter().enumerate();
            let mut atoms = atoms.filter(|(_, is_in)| **is_in);
            is_own && !atoms.any(|(i, _)| trajectory.particle(i).is_painted())
        };
        self.looks.iter().zip(&self.found).map(is_whole).collect()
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
        let mut colours = self.coloured(&self.balls, |c| c.atoms(trajectory, polymer));
        let whole = self.painted_whole(trajectory);
        for (colour, part) in colours.iter_mut().zip(&self.balls) {
            let look = part.filter(|&k| whole[k]).map(|k| self.look(k));
            if let Some((_, Colouring::Own(own))) = look {
                *colour = own.shares();
            }
        }
        colours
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
        style.ball(trajectory.particle(atom as usize), position, origin, atom)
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
    let water = |i: usize| trajectory.is_water(i);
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
