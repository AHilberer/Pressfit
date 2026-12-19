//! Undo, redo and the "unsaved changes" state.
//!
//! The application does not instrument each of its edits: at the end of every frame it compares
//! its session with the last recorded state, and a difference is a change. The heavy parts
//! (profile data, fits, series) are shared through `Arc` and compared by identity, so the
//! comparison is cheap and each recorded state costs little memory.
//!
//! What is recorded: the profiles of the session (and whether each is shown), the crystals
//! (structure, cell, reference and last refined cells, unticked lines, colour, shown), the fit
//! settings, the last fits and the series, the Le Bail settings (range, excluded regions…) and
//! result. What is not: the view (axis, zoom, offset), the
//! selected profile and the active crystal, which are navigation.
//!
//! Changes close together form one undo step: while the mouse button is held (dragging a line),
//! while a text field has the focus, while a series runs, and for changes less than
//! [`GROUP_SECONDS`] apart (arrow keys held down).

use std::collections::{HashSet, VecDeque};
use std::sync::Arc;

use eframe::egui::Color32;
use ringo_cryst::{CellParameter, CrystError, Crystal, IntensityOptions, UnitCell};

use crate::app::LoadedProfile;
use crate::batch::BatchRun;
use crate::crystals::SessionCrystal;
use crate::fitting::{FitSession, FitSettings};
use crate::lebail::{LeBailSession, LeBailUiSettings};

/// Changes closer than this (seconds) form one undo step.
pub const GROUP_SECONDS: f64 = 0.4;
/// Undo steps kept; the oldest are forgotten.
pub const MAX_STEPS: usize = 200;

/// A state and its identity: two entries with the same id hold the same state.
struct Entry<S> {
    state: S,
    id: u64,
}

/// Undo and redo stacks around the current state.
pub struct History<S> {
    current: Entry<S>,
    undo: VecDeque<Entry<S>>,
    redo: Vec<Entry<S>>,
    next_id: u64,
    /// Id of the state last saved (or opened), if still known.
    saved: Option<u64>,
    /// Time of the last recorded change.
    last_change: Option<f64>,
    /// The last change was made during a gesture that has not ended yet.
    group_open: bool,
}

impl<S> History<S> {
    /// History starting at `state`, considered saved.
    pub fn new(state: S) -> Self {
        Self {
            current: Entry { state, id: 0 },
            undo: VecDeque::new(),
            redo: Vec::new(),
            next_id: 1,
            saved: Some(0),
            last_change: None,
            group_open: false,
        }
    }

    /// The state after the last change.
    pub fn current(&self) -> &S {
        &self.current.state
    }

    /// Records a change of the session. `continuing` is true while the gesture that made it
    /// goes on (mouse button held, text field focused, series running); the changes it makes
    /// are then one undo step.
    pub fn record(&mut self, state: S, now: f64, continuing: bool) {
        let grouped = self.group_open || self.last_change.is_some_and(|t| now - t < GROUP_SECONDS);
        let id = self.next_id;
        self.next_id += 1;
        let previous = std::mem::replace(&mut self.current, Entry { state, id });
        if !grouped {
            self.undo.push_back(previous);
            if self.undo.len() > MAX_STEPS {
                self.undo.pop_front();
            }
        }
        self.redo.clear();
        self.last_change = Some(now);
        self.group_open = continuing;
    }

    /// Replaces the current state without making an undo step nor an unsaved change (a
    /// change that only follows navigation).
    pub fn absorb(&mut self, state: S) {
        self.current.state = state;
    }

    /// A frame without change: a gesture that has ended closes its undo step.
    pub fn idle(&mut self, continuing: bool) {
        if !continuing {
            self.group_open = false;
        }
    }

    pub fn can_undo(&self) -> bool {
        !self.undo.is_empty()
    }

    pub fn can_redo(&self) -> bool {
        !self.redo.is_empty()
    }

    /// Number of steps that can be undone.
    #[cfg(test)]
    pub fn undo_steps(&self) -> usize {
        self.undo.len()
    }

    /// Goes back one step; returns the state to restore.
    pub fn undo(&mut self) -> Option<&S> {
        let previous = self.undo.pop_back()?;
        self.redo
            .push(std::mem::replace(&mut self.current, previous));
        self.end_group();
        Some(&self.current.state)
    }

    /// Goes forward one step; returns the state to restore.
    pub fn redo(&mut self) -> Option<&S> {
        let next = self.redo.pop()?;
        let previous = std::mem::replace(&mut self.current, next);
        self.undo.push_back(previous);
        self.end_group();
        Some(&self.current.state)
    }

    fn end_group(&mut self) {
        self.last_change = None;
        self.group_open = false;
    }

    /// Identity of the current state, to mark it saved once written.
    pub fn current_id(&self) -> u64 {
        self.current.id
    }

    /// The state `id` has been saved.
    pub fn mark_saved(&mut self, id: u64) {
        self.saved = Some(id);
    }

    /// The current state differs from the one last saved or opened.
    pub fn is_modified(&self) -> bool {
        self.saved != Some(self.current.id)
    }
}

/// The part of the session that undo restores.
#[derive(Clone, PartialEq)]
pub struct Snapshot {
    pub profiles: Vec<LoadedProfile>,
    pub crystals: Vec<CrystalState>,
    pub fit_settings: FitSettings,
    pub intensity_options: IntensityOptions,
    pub fit_session: Option<Shared<FitSession>>,
    pub batch: Option<Shared<BatchRun>>,
    pub le_bail_settings: LeBailUiSettings,
    pub le_bail_session: Option<Shared<LeBailSession>>,
}

/// An `Arc` compared by identity.
#[derive(Clone)]
pub struct Shared<T>(pub Arc<T>);

impl<T> PartialEq for Shared<T> {
    fn eq(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.0, &other.0)
    }
}

/// Whether `value` is the very `Arc` held by `shared`.
pub fn same<T>(value: Option<&Arc<T>>, shared: Option<&Shared<T>>) -> bool {
    match (value, shared) {
        (Some(a), Some(b)) => Arc::ptr_eq(a, &b.0),
        (None, None) => true,
        _ => false,
    }
}

/// What a crystal of the session is, without its caches.
#[derive(Clone, PartialEq)]
pub struct CrystalState {
    pub crystal: Crystal,
    pub reference: UnitCell,
    pub last_refined: Option<UnitCell>,
    pub color: Color32,
    pub visible: bool,
    pub drag_parameter: Option<CellParameter>,
    pub excluded: HashSet<String>,
}

impl CrystalState {
    pub fn new(session: &SessionCrystal) -> Self {
        Self {
            crystal: session.crystal.clone(),
            reference: session.reference,
            last_refined: session.last_refined,
            color: session.color,
            visible: session.visible,
            drag_parameter: session.drag_parameter,
            excluded: session.excluded.clone(),
        }
    }

    /// Whether `session` is in this state (compared field by field, without copying).
    pub fn matches(&self, session: &SessionCrystal) -> bool {
        self.crystal == session.crystal
            && self.reference == session.reference
            && self.last_refined == session.last_refined
            && self.color == session.color
            && self.visible == session.visible
            && self.drag_parameter == session.drag_parameter
            && self.excluded == session.excluded
    }

    /// The crystal of the session again, caches rebuilt.
    pub fn restore(&self) -> Result<SessionCrystal, CrystError> {
        let mut session = SessionCrystal::new(self.crystal.clone(), self.color)?;
        session.reference = self.reference;
        session.last_refined = self.last_refined;
        session.visible = self.visible;
        session.drag_parameter = self.drag_parameter;
        session.excluded = self.excluded.clone();
        Ok(session)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn undo_and_redo_walk_the_steps() {
        let mut history = History::new(0);
        history.record(1, 0.0, false);
        history.record(2, 1.0, false);
        assert_eq!(history.undo(), Some(&1));
        assert_eq!(history.undo(), Some(&0));
        assert_eq!(history.undo(), None);
        assert_eq!(history.redo(), Some(&1));
        // A new change forgets what could be redone.
        history.record(5, 10.0, false);
        assert!(!history.can_redo());
        assert_eq!(history.undo(), Some(&1));
    }

    #[test]
    fn close_or_continuing_changes_are_one_step() {
        let mut history = History::new(0);
        // Arrow key held: changes 30 ms apart.
        for i in 1..=10 {
            history.record(i, 1.0 + 0.03 * f64::from(i), false);
        }
        // A drag: the button stays down between frames far apart, then is released.
        history.record(20, 5.0, true);
        history.idle(true);
        history.record(21, 6.0, true);
        history.idle(false);
        history.record(30, 9.0, false);
        assert_eq!(history.undo(), Some(&21));
        assert_eq!(history.undo(), Some(&10));
        assert_eq!(history.undo(), Some(&0));
        assert!(!history.can_undo());
    }

    #[test]
    fn the_saved_state_is_tracked_through_undo() {
        let mut history = History::new(0);
        assert!(!history.is_modified());
        history.record(1, 0.0, false);
        assert!(history.is_modified());
        history.mark_saved(history.current_id());
        assert!(!history.is_modified());
        history.record(2, 5.0, false);
        assert!(history.is_modified());
        history.undo();
        assert!(!history.is_modified());
        history.undo();
        assert!(history.is_modified());
        // Following navigation is neither a step nor a change.
        history.redo();
        history.absorb(7);
        assert!(!history.is_modified());
        assert_eq!(history.current(), &7);
    }

    #[test]
    fn old_steps_are_forgotten() {
        let mut history = History::new(0);
        for i in 1..=(MAX_STEPS + 50) {
            history.record(i, i as f64, false);
        }
        let mut steps = 0;
        while history.undo().is_some() {
            steps += 1;
        }
        assert_eq!(steps, MAX_STEPS);
    }
}
