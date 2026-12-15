//! In how much of a run each of the contacts drawn is there ([`Shares`]): counted on a thread of its own
//! while the window goes on, with what there is so far written beside them.

use super::*;

/// The counting, and what came of it.
#[derive(Default)]
pub(super) struct Sharing {
    course: Option<Course<Counted>>,
    found: Option<Arc<Shares>>,
    /// Whether the counting was over when that was asked for.
    is_whole: bool,
    /// The run to count in, if this is a picture's view: it has a few of the frames alone.
    given: Option<Given>,
    /// The drawing it was last looked at for.
    drawn: Option<u64>,
}

/// What a picture's view is given.
#[derive(Clone)]
pub struct Given {
    /// The run, and what contacts are found by.
    run: Counted,
    /// What was counted of it, and of which contacts, if that is done.
    found: Option<(Arc<Joining>, Arc<Shares>)>,
}

impl Sharing {
    /// What was counted so far.
    pub(super) fn found(&self) -> Option<&Shares> {
        self.found.as_deref()
    }

    /// Whether there is more to count.
    pub(super) fn is_counting(&self) -> bool {
        self.course.is_some() && !self.is_whole
    }
}

impl View {
    /// What contacts are found by.
    pub(super) fn chemistry(&mut self) -> Arc<Chemistry> {
        let (trajectory, polymer, bonds) = (&self.trajectory, &self.polymer, &self.bonds);
        let chemistry = self
            .chemistry
            .get_or_insert_with(|| Arc::new(Chemistry::of(trajectory, polymer, bonds)));
        chemistry.clone()
    }

    /// The contacts `joining` of every frame there is, to be counted.
    pub(super) fn counted(&mut self, joining: Joining) -> Counted {
        Counted {
            run: self.trajectory.clone(),
            chemistry: self.chemistry(),
            joining: Arc::new(joining),
        }
    }

    /// Counts the contacts on the screen that are to have it beside them, where those are not the ones
    /// counted already.
    pub(super) fn follow_shares(&mut self) {
        if self.shares.drawn != Some(self.drawn) {
            self.shares.drawn = Some(self.drawn);
            let of = self.wanted_shares();
            let given = self.shares.given.as_ref();
            let given = given.and_then(|given| given.found.as_ref());
            let given =
                given.filter(|(joining, _)| of.as_ref().is_some_and(|of| of.joining == *joining));
            let before = self.shares.course.as_ref().map(|course| &course.of);
            if let Some((_, found)) = given {
                (self.shares.course, self.shares.found) = (None, Some(found.clone()));
            } else if before != of.as_ref() {
                (self.shares.is_whole, self.shares.found) = (false, None);
                self.shares.course = of.map(Course::start);
            }
        }
        if let Some(course) = &self.shares.course {
            course.make_room(self.playback.is_playing());
            // (asked first: what it ends with is then the last there is)
            self.shares.is_whole = course.is_over();
            if let Some(Ok(found)) = course.latest() {
                self.shares.found = Some(found);
            }
        }
    }

    /// The contacts drawn that are to have it beside them, in the run they are to be counted in.
    fn wanted_shares(&mut self) -> Option<Counted> {
        let joining = self.on_screen().plan.shared()?;
        if let Some(given) = &self.shares.given {
            let joining = Arc::new(joining);
            return Some(Counted {
                joining,
                ..given.run.clone()
            });
        }
        (self.trajectory.frames.count() > 1).then(|| self.counted(joining))
    }

    /// The run to count them in for a picture of this view, if any are to be.
    pub fn shares(&mut self) -> Option<Given> {
        if self.trajectory.frames.count() < 2 || !self.scene.is_shared() {
            return None;
        }
        let course = self.shares.course.as_ref();
        let course = course.filter(|_| self.shares.is_whole);
        let found = course.map(|course| course.of.joining.clone());
        let found = found.zip(self.shares.found.clone());
        let run = self.counted(Joining::default());
        Some(Given { run, found })
    }

    /// Counts in the run of `given`, which a picture's view has not.
    pub fn take_shares(&mut self, given: Option<Given>) {
        self.shares.given = given;
    }

    /// What was counted, for the corner.
    pub fn shares_said(&self) -> Option<String> {
        if !self.scene.is_shared() {
            return None;
        }
        let Some(shares) = self.shares.found() else {
            return (self.shares.is_counting()).then(|| "percent: counting…".into());
        };
        let through = shares.frames();
        Some(match &self.shares.course {
            Some(course) if self.shares.is_counting() => {
                let count = course.of.run.frames.count();
                format!("percent: counted in {through} of {count} frames so far…")
            }
            _ => format!("percent: in how many of the {through} frames each is there, by residue"),
        })
    }
}
