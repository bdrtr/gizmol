//! The keys, in one table: what [`crate::view::update`] acts on and what the help line says come
//! from the same place, so they cannot drift apart.

use gizmo::prelude::KeyCode;
use gizmol_core::style::Style;

/// Something the viewer does on a key.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Action {
    /// Plays or pauses the frames.
    TogglePlay,
    /// One frame on.
    Next,
    /// One frame back.
    Previous,
    /// To the first frame.
    First,
    /// To the last frame.
    Last,
    /// The camera back to where it framed the system.
    ResetView,
    /// Draws with a style.
    Style(Style),
    /// Lets the picked atoms go.
    ClearPicks,
    /// Colours by the next colouring.
    NextColouring,
    /// Draws what is shown into a picture file.
    Picture,
    /// The same with nothing behind the molecule: the picture is transparent there.
    CutOut,
    /// Draws on the next background.
    NextBackground,
    /// Narrows the drawing to the residues around the picked ones, or widens it again.
    Site,
    /// Opens another file, chosen in the platform's dialog.
    Open,
    /// Hides the picked atoms' chains; with none picked, shows every chain again.
    Hide,
    /// Shows the sequence panel, or hides it.
    Sequence,
}

impl Action {
    /// Whether the action only means something for a trajectory of several frames.
    pub fn needs_frames(self) -> bool {
        matches!(
            self,
            Action::TogglePlay | Action::Next | Action::Previous | Action::First | Action::Last
        )
    }
}

/// A key, the action it does, and how the help line names it.
pub struct Binding {
    /// The key.
    pub key: KeyCode,
    /// What it does.
    pub action: Action,
    /// The key as the help line writes it; `None` when an earlier binding's label covers it.
    pub label: Option<&'static str>,
}

const fn bind(key: KeyCode, action: Action, label: Option<&'static str>) -> Binding {
    Binding { key, action, label }
}

/// Every key the viewer answers.
pub const BINDINGS: &[Binding] = &[
    bind(
        KeyCode::Digit1,
        Action::Style(Style::ALL[0]),
        Some("1–6: style"),
    ),
    bind(KeyCode::Digit2, Action::Style(Style::ALL[1]), None),
    bind(KeyCode::Digit3, Action::Style(Style::ALL[2]), None),
    bind(KeyCode::Digit4, Action::Style(Style::ALL[3]), None),
    bind(KeyCode::Digit5, Action::Style(Style::ALL[4]), None),
    bind(KeyCode::Digit6, Action::Style(Style::ALL[5]), None),
    bind(KeyCode::KeyC, Action::NextColouring, Some("C: colour")),
    bind(KeyCode::KeyR, Action::ResetView, Some("R: reset view")),
    bind(KeyCode::KeyN, Action::Site, Some("N: site")),
    bind(KeyCode::KeyH, Action::Hide, Some("H: hide chain")),
    bind(KeyCode::KeyS, Action::Sequence, Some("S: sequence")),
    bind(KeyCode::KeyB, Action::NextBackground, Some("B: background")),
    bind(KeyCode::KeyP, Action::Picture, Some("P: picture")),
    bind(
        KeyCode::KeyT,
        Action::CutOut,
        Some("T: picture, transparent"),
    ),
    bind(KeyCode::KeyO, Action::Open, Some("O: open")),
    bind(KeyCode::Escape, Action::ClearPicks, Some("Esc: unpick")),
    bind(KeyCode::Space, Action::TogglePlay, Some("space: play")),
    bind(KeyCode::ArrowRight, Action::Next, Some("←/→: step")),
    bind(KeyCode::ArrowLeft, Action::Previous, None),
    bind(KeyCode::Home, Action::First, Some("Home/End")),
    bind(KeyCode::End, Action::Last, None),
];

/// The help line: the mouse, then the keys that mean something for this many frames.
pub fn help(frames: usize) -> String {
    let mut parts = vec![
        "drag: turn",
        "right drag: move",
        "wheel: zoom",
        "click: pick (up to 4)",
        "double click: centre",
    ];
    parts.extend(
        BINDINGS
            .iter()
            .filter(|b| frames > 1 || !b.action.needs_frames())
            .filter_map(|b| b.label),
    );
    parts.join(" · ")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_style_has_a_key_and_no_key_is_bound_twice() {
        for style in Style::ALL {
            assert!(
                BINDINGS.iter().any(|b| b.action == Action::Style(style)),
                "{}",
                style.name()
            );
        }
        for (i, a) in BINDINGS.iter().enumerate() {
            assert!(BINDINGS[..i].iter().all(|b| b.key != a.key), "{:?}", a.key);
        }
    }

    #[test]
    fn a_single_structure_is_not_offered_playback() {
        assert_eq!(
            help(1),
            "drag: turn · right drag: move · wheel: zoom · click: pick (up to 4) · double click: centre · 1–6: style · C: colour · R: reset view · N: site · H: hide chain · S: sequence · B: background · P: picture · T: picture, transparent · O: open · Esc: unpick"
        );
        assert!(help(2).ends_with("space: play · ←/→: step · Home/End"));
    }
}
