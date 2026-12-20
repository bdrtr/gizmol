//! The clusters of a run, as the view has them ([`crate::clusters`] shows them).

use super::*;

/// Which frames are compared.
#[derive(Clone, Debug, PartialEq)]
pub struct Clustered {
    /// By what of them, its distances measured in a frame.
    pub what: (Selection, usize),
    /// How near those of a cluster are to one, Å; with none, what is found.
    pub within: Option<f64>,
}

impl View {
    /// Shows none of what the corner has a place for one of.
    pub(super) fn clear_corner(&mut self) {
        (self.trust, self.bends) = (None, None);
        (self.clustered, self.touching) = (None, None);
        self.folded = None;
        self.moved = None;
        self.interfaces = false;
        self.set_arrows(None);
    }

    /// Shows the interfaces between the chains, or no more.
    pub(super) fn show_interfaces(&mut self, on: bool) -> Result<(), String> {
        if on && self.polymer.monomers().next().is_none() {
            return Err("there is no chain of a protein, of DNA or of RNA here".into());
        }
        if on {
            self.clear_corner();
        }
        self.interfaces = on;
        Ok(())
    }

    /// What contacts are found by, of what is shown.
    pub fn chemistry_of_shown(&mut self) -> Arc<Chemistry> {
        self.chemistry()
    }

    /// Shows the helices and strands of the run, of the amino acids `of` something, or no more.
    pub(super) fn show_folds(&mut self, of: Option<&Selection>) -> Result<(), String> {
        let Some(of) = of else {
            self.folded = None;
            return Ok(());
        };
        if self.trajectory.frames.count() < 2 {
            return Err(self.no_run().into());
        }
        let what = (self.find(of)?.of, self.frame());
        self.folded_of(&what)?;
        self.clear_corner();
        self.folded = Some(what);
        Ok(())
    }

    /// Shows them of what is selected, or of everything; or no more.
    pub(super) fn toggle_folds(&mut self) -> Result<(), String> {
        let of = self.said_or_all().0;
        self.show_folds(self.folded.is_none().then_some(&of))
    }

    /// The amino acids of `what` in the run that is shown, to be gone through for their helices and strands;
    /// or why there are none.
    pub fn folded_of(
        &self,
        (of, frame): &(Selection, usize),
    ) -> Result<crate::measuring::Folded, String> {
        let last = self.trajectory.frames.count() - 1;
        let atoms = of.atoms(&self.trajectory, &self.polymer, (*frame).min(last));
        let atoms = atoms.map_err(|e| format!("{}: {e}", of.text()))?;
        let amino = self.polymer.backbones.iter().flat_map(|b| &b.residues);
        let wanted: Vec<bool> = amino.map(|residue| atoms[residue.ca as usize]).collect();
        if !wanted.contains(&true) {
            return Err(format!("{}: there is no amino acid in it", of.text()));
        }
        Ok(crate::measuring::Folded {
            run: self.trajectory.clone(),
            polymer: Arc::new(self.polymer.clone()),
            wanted: Arc::new(wanted),
        })
    }

    /// Shows the clusters of the run `by` something, or no more.
    pub(super) fn show_clusters(&mut self, by: Option<&Grouping>) -> Result<(), String> {
        let Some(by) = by else {
            self.clustered = None;
            return Ok(());
        };
        if self.trajectory.frames.count() < 2 {
            return Err(self.no_run().into());
        }
        let what = (self.find(&by.of)?.of, self.frame());
        self.clear_corner();
        self.clustered = Some(Clustered {
            what,
            within: by.within,
        });
        Ok(())
    }

    /// Shows them by what is selected, or by everything; or no more.
    pub(super) fn toggle_clusters(&mut self) -> Result<(), String> {
        let by = Grouping {
            of: self.said_or_all().0,
            within: None,
        };
        self.show_clusters(self.clustered.is_none().then_some(&by))
    }

    /// Has the run's frames drawn one at a time, if some are drawn at once.
    pub fn one_at_a_time(&mut self) -> Result<(), String> {
        self.show_ensemble(None)
    }

    /// Draws `frames` at once, laid over one another by what the clusters are of where they are not laid yet;
    /// or the run one frame at a time again.
    pub fn toggle_at_once(&mut self, frames: &[usize]) -> Result<(), String> {
        if self.models.has_ensemble() {
            return self.one_at_a_time();
        }
        let is_laid = self
            .models
            .each()
            .iter()
            .any(|model| model.laid_over().is_some());
        let by = self.clustered.as_ref().map(|c| c.what.0.clone());
        if !is_laid {
            self.fit(by)?;
        }
        self.show_ensemble(Some(Ensemble::these(frames)))
    }
}
