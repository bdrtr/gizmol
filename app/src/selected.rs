//! What is selected: what the keys and menus of styles and colours, N and H act on, where they do
//! not act on everything.
//!
//! The residues of the atoms picked; or what was said in words in the bar's field, gathered a
//! residue at a time with Ctrl and a click, or taken from the sequence with a drag. It is a
//! [`Selection`] either way, so the field shows what a click selected, for someone to go on from.

use std::sync::Arc;

use gizmol_core::pick::Picks;
use gizmol_core::polymer::Polymer;
use gizmol_core::scene::{Look, Plan, Scene};
use gizmol_core::select::{self, Selection};
use gizmol_core::site::Site;
use gizmol_core::style::Ball;
use gizmol_core::Trajectory;

/// A dot's size on an atom drawn as a ball: this much of the ball, but no less than the second and
/// no more than the third, Å.
const DOT: (f32, f32, f32) = (0.5, 0.2, 0.35);
/// And on a residue drawn as a ribbon or under a surface, Å.
const TRACE_DOT: f32 = 0.6;

/// How long after a click on an atom another on it makes the two a double click, seconds.
const DOUBLE_CLICK: f32 = 0.4;

/// A selection, and what it is of the trajectory.
#[derive(Clone, Debug)]
pub struct Found {
    /// The selection.
    pub of: Selection,
    /// The frame its distances are measured in.
    pub frame: usize,
    /// Its atoms, how many residues they are of, and where they are.
    pub set: Site,
}

impl Found {
    /// What `of` is of `trajectory`, or why it is nothing.
    pub fn new(
        of: Selection,
        trajectory: &Trajectory,
        polymer: &Polymer,
        frame: usize,
    ) -> Result<Found, String> {
        let frame = frame.min(trajectory.frames.count() - 1);
        let atoms = of.atoms(trajectory, polymer, frame);
        let atoms = atoms.map_err(|e| format!("{}: {e}", of.text()))?;
        let set = Site::of(trajectory, atoms, frame);
        let set = set.ok_or_else(|| format!("{}: there is none of it here", of.text()))?;
        Ok(Found { of, frame, set })
    }
}

/// What was chosen to be selected, as it can be chosen again.
#[derive(Clone, Default)]
pub struct Chosen {
    /// The atoms picked.
    pub picks: Picks,
    /// What was said or gathered, and the frame its distances are measured in.
    pub said: Option<(Selection, usize)>,
    /// The part of the scene it is, if its row of the list was clicked.
    pub part: Option<usize>,
}

/// What is selected, worked out again when that, or how it is drawn, may have changed.
pub struct Selected {
    /// The atoms picked, to be described and measured.
    picks: Picks,
    /// The last click, while another can make it a double click.
    last_click: Option<LastClick>,
    /// What was said or gathered, and the frame its distances are measured in; without, the atoms
    /// picked say it.
    said: Option<(Selection, usize)>,
    /// What the rest was worked out for; none where `said` is new.
    of: Option<(Picks, Arc<Plan>)>,
    found: Option<Found>,
    /// The part of the scene it is, if its row of the list was clicked: styles are for it there.
    part: Option<usize>,
    look: Look,
    version: u64,
}

/// A click on an atom, while another can make it a double click.
struct LastClick {
    atom: u32,
    /// Seconds since.
    ago: f32,
    /// What was picked before it, and what was said to be selected.
    picks: Picks,
    said: Option<(Selection, usize)>,
}

impl Default for Selected {
    /// Nothing.
    fn default() -> Self {
        Self {
            picks: Picks::default(),
            last_click: None,
            said: None,
            of: None,
            found: None,
            part: None,
            look: Scene::default().look(),
            version: 0,
        }
    }
}

impl Selected {
    /// Selects `said`, its distances measured in a frame, in place of what the atoms picked say;
    /// or, with none, what they say. They stay picked.
    pub fn say(&mut self, said: Option<(Selection, usize)>) {
        (self.said, self.of, self.part) = (said, None, None);
    }

    /// Selects `said` and lets go of the atoms picked; with none, nothing is selected.
    pub fn say_only(&mut self, said: Option<(Selection, usize)>) {
        self.picks.clear();
        self.say(said);
    }

    /// Selects part `k` of the scene: `said`, or with none everything, as that part draws it. The
    /// atoms picked are let go.
    pub fn say_part(&mut self, k: usize, said: Option<(Selection, usize)>) {
        self.say_only(said);
        self.part = Some(k);
    }

    /// The atoms picked.
    pub fn picks(&self) -> &Picks {
        &self.picks
    }

    /// Picks `atom` or lets it go, or with none lets them all go ([`Picks::click`]): a click, but
    /// never a double one.
    pub fn pick(&mut self, atom: Option<u32>) {
        self.picks.click(atom);
    }

    /// A click on `atom`, or on nothing: picks the atom or lets it go, or lets them all go
    /// ([`Picks::click`]), and what was said is no longer selected. The second of a double click on
    /// an atom leaves picked and selected what was before the first, and gives the atom, for the
    /// camera to turn about.
    pub fn click(&mut self, atom: Option<u32>) -> Option<u32> {
        let first = self.last_click.take();
        if let Some(first) = first.filter(|c| Some(c.atom) == atom && c.ago < DOUBLE_CLICK) {
            self.picks = first.picks;
            self.say(first.said);
            return Some(first.atom);
        }
        self.last_click = atom.map(|atom| LastClick {
            atom,
            ago: 0.0,
            picks: self.picks.clone(),
            said: self.said.clone(),
        });
        self.say(None);
        self.picks.click(atom);
        None
    }

    /// Lets `seconds` pass since the last click.
    pub fn wait(&mut self, seconds: f32) {
        if let Some(last) = &mut self.last_click {
            last.ago += seconds;
        }
    }

    /// Forgets the last click: the atoms it was on are about to be others.
    pub fn forget_click(&mut self) {
        self.last_click = None;
    }

    /// Lets go of the atoms picked, and forgets the last click: they are about to be others.
    pub fn forget_picks(&mut self) {
        self.picks.clear();
        self.last_click = None;
    }

    /// What is chosen, as it can be chosen again.
    pub fn chosen(&self) -> Chosen {
        Chosen {
            picks: self.picks.clone(),
            said: self.said.clone(),
            part: self.part,
        }
    }

    /// Chooses what `chosen` is again, in a system of `atoms` atoms.
    pub fn choose(&mut self, chosen: &Chosen, atoms: usize) {
        self.picks = chosen.picks.clone().within(atoms);
        self.say(chosen.said.clone());
        self.part = chosen.part;
    }

    /// The part of the scene selected, if its row was.
    pub fn part(&self) -> Option<usize> {
        self.part
    }

    /// Takes in that the parts are in other places now: each where `to` says, if it is still there.
    pub fn move_part(&mut self, to: impl Fn(usize) -> Option<usize>) {
        self.part = self.part.and_then(to);
    }

    /// What was said or gathered, if that is what is selected.
    pub fn said(&self) -> Option<&(Selection, usize)> {
        self.said.as_ref()
    }

    /// What is selected; none where that is everything, and nothing is.
    pub fn found(&self) -> Option<&Found> {
        self.found.as_ref()
    }

    /// How it is drawn, or most of everything.
    pub fn look(&self) -> Look {
        self.look
    }

    /// A number that changes when what is selected may have.
    pub fn version(&self) -> u64 {
        self.version
    }

    /// Works it out in frame `frame` and for how `plan` draws it; `scene`, what that is of.
    pub fn update(
        &mut self,
        (trajectory, polymer): (&Trajectory, &Polymer),
        plan: &Arc<Plan>,
        frame: usize,
        scene: &Scene,
    ) {
        let picks = &self.picks;
        let same = |(p, k): &(Picks, Arc<Plan>)| p == picks && Arc::ptr_eq(k, plan);
        if self.of.as_ref().is_some_and(same) {
            return;
        }
        let picked = || {
            let text = select::of_residues(trajectory, picks.atoms())?;
            Some((Selection::parse(&text).ok()?, frame))
        };
        let found = self.said.clone().or_else(picked).and_then(|(of, frame)| {
            let found = Found::new(of, trajectory, polymer, frame);
            found.ok()
        });
        let look = found.as_ref();
        let look = look.and_then(|found| plan.look_of(polymer, &found.set.atoms));
        let part = self.part.and_then(|k| scene.parts.get(k)?.look());
        self.look = part.or(look).unwrap_or(scene.look());
        self.of = Some((picks.clone(), plan.clone()));
        self.found = found;
        self.version += 1;
    }
}

/// Where what is selected is marked: a dot on each of its atoms drawn as a ball, and one on the
/// trace of each of its residues seen as ribbon or surface alone, and in each of its symbols. `ball` is an atom's, as drawn, or
/// none where the frame does not have it.
pub fn dots(
    found: &Found,
    plan: &Plan,
    polymer: &Polymer,
    ball: impl Fn(u32) -> Option<Ball>,
) -> Vec<Ball> {
    let atoms = &found.set.atoms;
    let covered = |atom: usize| plan.surfaces.iter().any(|skin| skin.covers()[atom]);
    let mut dots = Vec::new();
    let mut dot = |atom: u32, size: &dyn Fn(f32) -> f32| {
        dots.extend(ball(atom).map(|ball| Ball {
            radius: size(ball.radius),
            ..ball
        }));
    };
    let member = |atom: usize| polymer.members.get(atom) == Some(&true);
    for atom in (0..atoms.len()).filter(|&i| atoms[i]) {
        if plan.balls[atom].is_some() {
            dot(atom as u32, &|radius| (radius * DOT.0).clamp(DOT.1, DOT.2));
        } else if covered(atom) && !member(atom) {
            dot(atom as u32, &|_| DOT.2);
        }
    }
    for ((range, trace), ribbon) in polymer.monomers().zip(&plan.ribbons) {
        let mut own = range.start as usize..range.end as usize;
        let selected = own.clone().any(|i| atoms[i]);
        let balls = own.any(|i| atoms[i] && plan.balls[i].is_some());
        if selected && !balls && (ribbon.is_some() || covered(trace as usize)) {
            dot(trace, &|_| TRACE_DOT);
        }
    }
    for sugar in plan.symbols_drawn(polymer) {
        if sugar.under.iter().any(|&i| atoms[i as usize]) {
            dot(sugar.trace(), &|_| TRACE_DOT);
        }
    }
    dots
}
