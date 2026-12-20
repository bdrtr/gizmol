//! The motions a run mostly makes, as the view has them ([`crate::motions`] shows them): what they are
//! of, the one that is drawn on the molecule as arrows, and a run of the frames that lie along one.

use gizmol_core::modes;

use super::*;

/// How long the longest arrow of a motion is, Å, and how thick each is.
const LONGEST: f64 = 7.0;
const THICK: f64 = 0.35;

/// The arrows' colour, sRGB: an orange that no element and no helix has.
pub const ARROWS: [f32; 3] = [0.98, 0.55, 0.10];

/// How many steps a run along a motion has from one end to the other, unless it is said.
pub const STEPS: usize = 20;

/// Which of a run's motions are shown.
#[derive(Clone, Debug, PartialEq)]
pub struct Swayed {
    /// By what of it, its distances measured in a frame.
    pub what: (Selection, usize),
    /// The one that is drawn on the molecule as arrows, from 0, if one is.
    pub mode: Option<usize>,
}

/// A motion as arrows: the atoms, as the system has them, and which way each goes, Å.
#[derive(Clone, Debug, PartialEq)]
pub struct Arrows {
    pub atoms: Vec<u32>,
    pub ways: Vec<[f64; 3]>,
    /// How thick each is, Å.
    pub thick: f64,
}

impl Arrows {
    /// Mode `k` of `modes`, whose atoms are of the structure that begins at atom `start` of the system.
    pub fn of(modes: &modes::Modes, k: usize, start: u32) -> Arrows {
        Arrows {
            atoms: modes.atoms.iter().map(|atom| atom + start).collect(),
            ways: modes.arrows(k, LONGEST),
            thick: THICK,
        }
    }
}

/// How long the longest arrow of a vibration is, Å, how thick each is, how far the atom that goes furthest
/// swings when one is played, and in how many frames a turn.
const VIBRATING: f64 = 1.2;
const THIN: f64 = 0.12;
const SWUNG: f64 = 0.4;
const TURN: usize = 24;

impl View {
    /// What the file says of how the molecule vibrates, in a line.
    pub(super) fn vibrations_said(&self) -> Result<String, String> {
        match self.trajectory.vibrations.is_empty() {
            true => {
                Err("its file has no vibrations: a Molden file has them, or an XYZ of modes".into())
            }
            false => Ok(gizmol_core::vibrations::said(&self.trajectory.vibrations)),
        }
    }

    /// Draws vibration `k` of the file's, from 1, as arrows on the atoms; or none of them.
    pub(super) fn show_vibration(&mut self, k: Option<usize>) -> Result<(), String> {
        let frame = self.frame();
        let Some(k) = k else {
            self.scene.vibrate(None, frame);
            self.replan();
            return Ok(());
        };
        self.vibration_asked(k)?;
        self.scene.vibrate(Some(k - 1), frame);
        self.replan();
        Ok(())
    }

    /// Vibration `k` of the file's, from 1; or why it is none to show.
    fn vibration_asked(&self, k: usize) -> Result<&gizmol_core::vibrations::Vibration, String> {
        self.vibrations_said()?;
        let all = &self.trajectory.vibrations;
        let vibration = k.checked_sub(1).and_then(|k| all.get(k));
        let vibration = vibration
            .ok_or_else(|| format!("it has {} vibrations: 1 to {}", all.len(), all.len()))?;
        if vibration.is_still() || vibration.ways.len() != self.trajectory.elements.len() {
            return Err("no atom moves in that one".into());
        }
        Ok(vibration)
    }

    /// Writes vibration `k`, from 1, as a run that swings along it into `out`, an XYZ file, and shows that.
    pub(super) fn swing_vibration(&mut self, k: usize, out: &Path) -> Result<(), String> {
        self.vibration_asked(k)?;
        let is_xyz = out
            .extension()
            .is_some_and(|e| e.eq_ignore_ascii_case("xyz"));
        if !is_xyz {
            return Err(format!(
                "{}: give an .xyz, which the run is written as",
                out.display()
            ));
        }
        let run = self.trajectory.swung(k - 1, TURN, SWUNG, self.frame())?;
        let text = gizmol_core::formats::xyz::write(&run);
        crate::host::write(out, text.as_bytes())?;
        #[cfg(target_arch = "wasm32")]
        gizmol_core::files::give(out.to_path_buf(), text.into_bytes());
        self.open(std::slice::from_ref(&out.to_path_buf()), false)
    }

    /// `ways`, or all of them the other way round, which is the same vibration: so that the atom that goes
    /// furthest goes away from what it is bonded to, and its arrow is not inside its bond.
    fn seen_from_outside(&self, ways: Vec<[f64; 3]>, frame: usize) -> Vec<[f64; 3]> {
        let now = self.trajectory.frames.at(frame);
        let long = |way: &[f64; 3]| way.iter().map(|v| v * v).sum::<f64>();
        let most = (0..ways.len()).max_by(|&a, &b| long(&ways[a]).total_cmp(&long(&ways[b])));
        let Some(most) = most else {
            return ways;
        };
        let mut inward = 0.0;
        for &(i, j) in &self.bonds {
            for (atom, other) in [(i as usize, j as usize), (j as usize, i as usize)] {
                if atom == most {
                    let to = [0, 1, 2].map(|k| now.positions[other][k] - now.positions[atom][k]);
                    inward += (0..3).map(|k| to[k] * ways[most][k]).sum::<f64>();
                }
            }
        }
        match inward > 0.0 {
            true => ways.into_iter().map(|way| way.map(|v| -v)).collect(),
            false => ways,
        }
    }

    /// What the HUD says of the vibration drawn.
    pub fn vibration_said(&self) -> Option<String> {
        let k = self.scene.vibrating()?;
        let vibration = self.trajectory.vibrations.get(k)?;
        Some(format!(
            "vibration {} of {}: {}",
            k + 1,
            self.trajectory.vibrations.len(),
            vibration.said()
        ))
    }

    /// Shows the motions the run mostly makes, `by` something, with one of them as arrows if it is said;
    /// or no more.
    pub(super) fn show_motions(
        &mut self,
        by: Option<(&Selection, Option<usize>)>,
    ) -> Result<(), String> {
        let Some((by, mode)) = by else {
            self.moved = None;
            self.set_arrows(None);
            return Ok(());
        };
        if self.trajectory.frames.count() < 2 {
            return Err(self.no_run().into());
        }
        let what = (self.find(by)?.of, self.frame());
        self.clear_corner();
        self.moved = Some(Swayed { what, mode });
        Ok(())
    }

    /// Shows them by what is selected, or by everything; or no more.
    pub(super) fn toggle_motions(&mut self) -> Result<(), String> {
        let by = self.said_or_all().0;
        self.show_motions(self.moved.is_none().then_some((&by, None)))
    }

    /// Draws `arrows` on the molecule, or none.
    pub fn set_arrows(&mut self, arrows: Option<Arrows>) {
        if self.arrows != arrows {
            self.arrows = arrows;
            self.stale = true;
        }
    }

    /// The motion that is drawn on the molecule as arrows, if one is.
    pub fn arrows(&self) -> Option<&Arrows> {
        self.arrows.as_ref()
    }

    /// The arrows drawn, as a mesh about what `placed` has at the origin, each from where its atom is in
    /// that frame.
    pub(super) fn arrows_drawn(&self, placed: &Placed) -> TriMesh {
        // A vibration of the file's, where one is asked for: where each atom goes in it.
        let vibration = self
            .scene
            .vibrating()
            .and_then(|k| self.trajectory.vibrations.get(k));
        let count = self.trajectory.elements.len();
        let of_vibration = vibration
            .filter(|v| v.ways.len() == count && !v.is_still())
            .map(|v| Arrows {
                atoms: (0..count as u32).collect(),
                ways: self.seen_from_outside(v.arrows(VIBRATING), placed.frame),
                thick: THIN,
            });
        let Some(arrows) = of_vibration.as_ref().or(self.arrows.as_ref()) else {
            return TriMesh::default();
        };
        let now = self.trajectory.frames.at(placed.frame);
        let count = now.positions.len() as u32;
        if arrows.atoms.iter().any(|&atom| atom >= count) {
            return TriMesh::default();
        }
        let from: Vec<[f64; 3]> = arrows
            .atoms
            .iter()
            .map(|&atom| now.positions[atom as usize])
            .collect();
        modes::arrows(&from, &arrows.ways, placed.centre, arrows.thick)
    }

    /// Starts writing the frames of the run that lie along its motion `mode`, from 0, by `of`, one after
    /// another and back, into `out`, whose name says as what: each laid over the one the motions are found
    /// over.
    pub(super) fn swing(
        &mut self,
        mode: usize,
        of: &Selection,
        out: PathBuf,
        steps: usize,
    ) -> Result<(), String> {
        let format = Format::of(&out).ok_or("give a .pdb or a .cif to write")?;
        if self.errands.is_writing() {
            return Err("a file is being written: one at a time".into());
        }
        if self.models.each().iter().any(|model| model.is_of(&out)) {
            let out = out.display();
            return Err(format!("{out}: it is shown here, and is not written over"));
        }
        let what = (self.find(of)?.of, self.frame());
        let k = self.run_with_some_of(&what).ok_or(self.no_run())?;
        let moved =
            crate::measuring::Moved(crate::measuring::Of::new(&self.models.each()[k], what));
        let swung = crate::writing::Swung { moved, mode, steps };
        self.errands
            .write(Writing::start_swing(swung, out.clone(), format));
        self.note_done(Command::Mode(mode, of.clone(), out, steps));
        Ok(())
    }

    /// The same of the motion whose arrows are drawn, or the first, beside where pictures go; and shows it
    /// once it is written, in place of what is.
    pub fn show_swing(&mut self) -> Result<(), String> {
        let swayed = self
            .moved
            .clone()
            .ok_or("the motions of the run are not shown")?;
        let mode = swayed.mode.unwrap_or(0);
        let name = format!("{}-mode-{}", self.models.each()[0].called, mode + 1);
        let out = still::free_path(&self.folder, &name, Format::Mmcif.extensions()[0]);
        self.swing(mode, &swayed.what.0, out.clone(), STEPS)?;
        self.errands.open_written(out, false);
        Ok(())
    }
}
