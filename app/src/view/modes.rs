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
}

impl Arrows {
    /// Mode `k` of `modes`, whose atoms are of the structure that begins at atom `start` of the system.
    pub fn of(modes: &modes::Modes, k: usize, start: u32) -> Arrows {
        Arrows {
            atoms: modes.atoms.iter().map(|atom| atom + start).collect(),
            ways: modes.arrows(k, LONGEST),
        }
    }
}

impl View {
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
        let Some(arrows) = &self.arrows else {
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
        modes::arrows(&from, &arrows.ways, placed.centre, THICK)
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
