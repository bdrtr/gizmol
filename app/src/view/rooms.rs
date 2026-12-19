//! The pockets drawn ([`gizmol_core::pockets`]): found between the atoms that a part of the scene says, in
//! the frame on the screen, and each filled with balls in a colour of its own, the largest first.

use gizmol_core::pockets::{self, Pocket};

use super::*;

/// The pockets drawn.
#[derive(Default)]
pub(super) struct Rooms {
    /// What they were found of: the atoms, by how many times some were loaded before, the frame, and
    /// which of them.
    of: Option<(u64, usize, Vec<u32>)>,
    found: Arc<Vec<Pocket>>,
    /// Why there are none, if they could not be looked for.
    amiss: Option<String>,
    /// The balls that fill them, as they are on the screen, each with its pocket for its atom.
    balls: Vec<Ball>,
}

impl View {
    /// The pockets drawn, the largest first.
    pub fn pockets(&self) -> &[Pocket] {
        &self.rooms.found
    }

    /// The balls that fill the pockets `placed` asks for, about what is drawn at the origin, each with its
    /// colour; the pockets are found first, where they are not those of the last time.
    pub(super) fn rooms_drawn(&mut self, placed: &Placed) -> Vec<(Ball, [f32; 3])> {
        let Some(marked) = placed.plan.hollowed() else {
            self.rooms = Rooms::default();
            return Vec::new();
        };
        let of = (
            self.loaded,
            placed.frame,
            pockets::atoms_of(&self.trajectory, marked),
        );
        if self.rooms.of.as_ref() != Some(&of) {
            let now = self.trajectory.frames.at(placed.frame);
            let (found, amiss) = match pockets::of(&self.trajectory, now.exact(), &of.2) {
                Ok(found) => (found, None),
                Err(why) => (Vec::new(), Some(why)),
            };
            self.rooms = Rooms {
                of: Some(of),
                found: Arc::new(found),
                amiss,
                balls: Vec::new(),
            };
        }
        let about = placed.centre;
        let pockets = self.rooms.found.iter().enumerate();
        let balls = pockets.flat_map(|(k, pocket)| {
            let ball = move |sphere: &pockets::Sphere| Ball {
                atom: k as u32,
                centre: std::array::from_fn(|axis| (sphere.middle[axis] - about[axis]) as f32),
                radius: (sphere.radius - pockets::SHELL) as f32,
            };
            pocket.spheres.iter().map(ball)
        });
        self.rooms.balls = balls.collect();
        let coloured = |ball: &Ball| (*ball, pockets::colour(ball.atom as usize));
        self.rooms.balls.iter().map(coloured).collect()
    }

    /// The balls that fill them, as they are on the screen, each with its pocket for its atom.
    pub fn room_balls(&self) -> &[Ball] {
        &self.rooms.balls
    }

    /// The pocket that a ray meets first, from `origin` along `direction` as what is on the screen has
    /// them, and how far along.
    pub(super) fn room_met(&self, origin: [f32; 3], direction: [f32; 3]) -> Option<pick::Hit> {
        pick::first_hit(self.rooms.balls.iter().copied(), origin, direction)
    }

    /// Selects the residues that pocket `k` is between, from 0: a click on it.
    pub fn visit_pocket(&mut self, k: usize) {
        if let Some(atoms) = self.rooms.found.get(k).map(|pocket| pocket.atoms.clone()) {
            self.select_with(None, &atoms);
        }
    }

    /// Draws the pockets between what is selected or, with nothing, between the proteins, DNA and RNA, or
    /// all there is; or no more, where those are drawn.
    pub(super) fn toggle_pockets(&mut self) {
        let (of, frame) = match self.selected.found() {
            Some(found) => (found.of.clone(), found.frame),
            None => {
                if self.scene.hollow_nothing() {
                    return;
                }
                let chains = Selection::parse("protein or nucleic").ok();
                let chains = chains.filter(|of| self.find(of).is_ok());
                (chains.unwrap_or_else(Selection::all), self.frame())
            }
        };
        match self.scene.hollowed() == Some(&of) {
            true => _ = self.scene.hollow_nothing(),
            false => self.scene.hollow(of, frame),
        }
        self.selected.move_part(|_| None);
    }

    /// What the HUD says of the pockets drawn.
    pub fn pockets_said(&self) -> Option<String> {
        let of = self.scene.hollowed()?;
        let of = match of.is_all() {
            true => "all".into(),
            false => crate::hud::for_a_line(of.text()),
        };
        Some(match &self.rooms.amiss {
            Some(why) => format!("pockets: {why}"),
            None if self.rooms.found.is_empty() => format!("pockets between {of}: none"),
            None => format!(
                "pockets between {of}: {} · a click on one selects what it is between",
                pockets::said(&self.trajectory, &self.rooms.found)
            ),
        })
    }
}
