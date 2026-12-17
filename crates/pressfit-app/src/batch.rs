//! Sequential analysis: the fits and the cell refinement of one crystal on a series of
//! profiles, on background threads, with progress and cancellation.
//!
//! Chained (the default): profile n + 1 starts from the cell refined on profile n, so lines are
//! followed as the cell changes along the series; the profiles are fitted one after the other.
//! Independent: every profile starts from the same cell and the profiles are fitted in
//! parallel.

use std::collections::HashSet;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, mpsc};

use eframe::egui;
use pressfit_core::Axis;
use pressfit_core::axis::convert;
use pressfit_cryst::{
    CellConstraints, Hkl, RefinementWeighting, ReflectionGenerator, ReflectionRange, UnitCell,
};

use crate::fitting::{FitInput, FitSession, FitSettings, rows_for_lines, run_fit};

/// Where each profile of the series starts from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Chaining {
    /// From the cell refined on the previous profile (one profile after the other).
    #[default]
    Chained,
    /// From the starting cell (profiles fitted in parallel).
    Independent,
}

impl Chaining {
    pub const ALL: [Self; 2] = [Self::Chained, Self::Independent];

    pub fn label(self) -> &'static str {
        match self {
            Self::Chained => "chained",
            Self::Independent => "independent",
        }
    }

    pub fn description(self) -> &'static str {
        match self {
            Self::Chained => "Each profile starts from the cell refined on the previous one",
            Self::Independent => "Every profile starts from the crystal's cell (in parallel)",
        }
    }
}

/// One profile of the series, owned.
#[derive(Debug, Clone)]
pub struct BatchProfile {
    /// Index of the profile in the session.
    pub profile: usize,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    pub axis: Axis,
    pub wavelength: Option<f64>,
}

/// Everything the batch needs, owned.
pub struct BatchInput {
    pub crystal: usize,
    pub generator: ReflectionGenerator,
    pub excluded: HashSet<String>,
    pub constraints: CellConstraints,
    pub start_cell: UnitCell,
    pub settings: FitSettings,
    pub weighting: RefinementWeighting,
    pub chaining: Chaining,
    pub profiles: Vec<BatchProfile>,
}

/// Result of one profile of the series.
#[derive(Debug, Clone)]
pub struct BatchEntry {
    /// Rank in the series.
    pub position: usize,
    /// Index of the profile in the session.
    pub profile: usize,
    /// Cell the profile started from (before the windows were re-centred).
    pub start_cell: UnitCell,
    /// Fits made (1 if the windows did not need re-centring).
    pub passes: usize,
    pub result: Result<FitSession, String>,
}

impl BatchEntry {
    pub fn session(&self) -> Option<&FitSession> {
        self.result.as_ref().ok()
    }

    pub fn refined_cell(&self) -> Option<&UnitCell> {
        self.session()?.refined_cell().map(|r| &r.cell)
    }
}

/// Passes at most per profile: fit, refine, fit again around the refined cell…
pub const MAX_PASSES: usize = 4;

/// The windows are re-centred until the lines move by less than this fraction of the search
/// range.
const CONVERGED_SHIFT: f64 = 0.02;

/// Fits one profile of the series from `start_cell`. A window centred on a position far from
/// the line cuts the peak and pulls its fit toward the window centre; so after the refinement,
/// the lines are fitted again in windows centred on the refined cell, until they no longer move
/// (at most [`MAX_PASSES`] fits).
fn fit_profile(
    input: &BatchInput,
    position: usize,
    profile: &BatchProfile,
    start_cell: UnitCell,
) -> BatchEntry {
    let mut cell = start_cell;
    let mut passes = 0;
    let result = loop {
        passes += 1;
        let session = match fit_once(input, profile, cell) {
            Ok(session) => session,
            Err(e) => break Err(e),
        };
        let Some(refined) = session.refined_cell().map(|r| r.cell) else {
            break Ok(session);
        };
        let range = input.settings.peak_settings(profile.axis).search_range;
        let shift = session
            .rows
            .iter()
            .filter(|r| r.checked)
            .filter_map(|r| Some((session.calculated_on(r, &refined)? - r.calculated).abs()))
            .fold(0.0, f64::max);
        if passes >= MAX_PASSES || shift <= CONVERGED_SHIFT * range {
            break Ok(session);
        }
        cell = refined;
    };
    BatchEntry {
        position,
        profile: profile.profile,
        start_cell,
        passes,
        result,
    }
}

/// One fit of the profile with windows centred on the lines of `cell`, and the refinement.
fn fit_once(
    input: &BatchInput,
    profile: &BatchProfile,
    cell: UnitCell,
) -> Result<FitSession, String> {
    let first = profile.x.first().copied().ok_or("empty profile")?;
    let last = profile.x.last().copied().ok_or("empty profile")?;
    let to_d = |x| convert(x, profile.axis, Axis::DSpacing, profile.wavelength).ok();
    let (Some(a), Some(b)) = (to_d(first), to_d(last)) else {
        return Err("the profile range cannot be converted to d-spacings".to_owned());
    };
    let lines: Vec<(String, Hkl, f64)> = input
        .generator
        .generate(
            &cell,
            ReflectionRange::DSpacing {
                min: a.min(b),
                max: a.max(b).min(50.0),
            },
        )
        .map_err(|e| e.to_string())?
        .iter()
        .map(|l| (l.label(), l.reflections[0].hkl, l.d_spacing))
        .collect();
    let rows = rows_for_lines(
        &lines,
        &input.excluded,
        (first, last),
        profile.axis,
        profile.wavelength,
    );
    if rows.is_empty() {
        return Err("no line on this profile".to_owned());
    }
    Ok(run_fit(FitInput {
        profile: profile.profile,
        crystal: input.crystal,
        x: profile.x.clone(),
        y: profile.y.clone(),
        axis: profile.axis,
        wavelength: profile.wavelength,
        rows,
        settings: input.settings.peak_settings(profile.axis),
        start_cell: cell,
        constraints: input.constraints,
        weighting: input.weighting,
    }))
}

/// Runs the series, sending each entry as soon as it is done. Stops early when `cancel` is set.
pub fn run_batch(input: &BatchInput, cancel: &AtomicBool, send: &(dyn Fn(BatchEntry) + Sync)) {
    match input.chaining {
        Chaining::Chained => {
            let mut cell = input.start_cell;
            for (position, profile) in input.profiles.iter().enumerate() {
                if cancel.load(Ordering::Relaxed) {
                    return;
                }
                let entry = fit_profile(input, position, profile, cell);
                // A failed profile does not break the chain: the next one starts from the last
                // refined cell.
                if let Some(refined) = entry.refined_cell() {
                    cell = *refined;
                }
                send(entry);
            }
        }
        Chaining::Independent => {
            let next = AtomicUsize::new(0);
            let threads = std::thread::available_parallelism()
                .map_or(1, |n| n.get())
                .min(input.profiles.len());
            std::thread::scope(|scope| {
                for _ in 0..threads {
                    scope.spawn(|| {
                        loop {
                            if cancel.load(Ordering::Relaxed) {
                                return;
                            }
                            let position = next.fetch_add(1, Ordering::Relaxed);
                            let Some(profile) = input.profiles.get(position) else {
                                return;
                            };
                            send(fit_profile(input, position, profile, input.start_cell));
                        }
                    });
                }
            });
        }
    }
}

/// Results of a series, filled as the job runs.
#[derive(Debug, Clone)]
pub struct BatchRun {
    pub crystal: usize,
    pub chaining: Chaining,
    pub total: usize,
    /// Indices in the session of the profiles of the series, in series order.
    pub profiles: Vec<usize>,
    /// Entries in series order (gaps while running in parallel, or after a cancellation).
    pub entries: Vec<Option<BatchEntry>>,
    pub cancelled: bool,
}

impl BatchRun {
    pub fn new(crystal: usize, chaining: Chaining, profiles: Vec<usize>) -> Self {
        Self {
            crystal,
            chaining,
            total: profiles.len(),
            entries: vec![None; profiles.len()],
            profiles,
            cancelled: false,
        }
    }

    pub fn done(&self) -> usize {
        self.entries.iter().filter(|e| e.is_some()).count()
    }

    pub fn insert(&mut self, entry: BatchEntry) {
        if let Some(slot) = self.entries.get_mut(entry.position) {
            *slot = Some(entry);
        }
    }

    pub fn entry_for_profile(&self, profile: usize) -> Option<&BatchEntry> {
        self.entries.iter().flatten().find(|e| e.profile == profile)
    }

    /// Follows the removal of a crystal listed before this run's.
    pub fn crystal_removed(&mut self) {
        self.crystal -= 1;
        for entry in self.entries.iter_mut().flatten() {
            if let Ok(session) = &mut entry.result {
                session.crystal = self.crystal;
            }
        }
    }

    /// Follows the removal of profile `index` from the session.
    pub fn profile_removed(&mut self, index: usize) {
        if let Some(position) = self.profiles.iter().position(|&p| p == index) {
            self.profiles.remove(position);
            self.entries.remove(position);
        }
        for profile in &mut self.profiles {
            if *profile > index {
                *profile -= 1;
            }
        }
        for entry in self.entries.iter_mut().flatten() {
            if entry.profile > index {
                entry.profile -= 1;
                if let Ok(session) = &mut entry.result {
                    session.profile = entry.profile;
                }
            }
        }
        for (position, entry) in self.entries.iter_mut().enumerate() {
            if let Some(entry) = entry {
                entry.position = position;
            }
        }
        self.total = self.entries.len();
    }
}

/// A series running on background threads.
#[derive(Default)]
pub struct BatchJob {
    receiver: Option<mpsc::Receiver<BatchEntry>>,
    cancel: Arc<AtomicBool>,
}

impl BatchJob {
    pub fn is_running(&self) -> bool {
        self.receiver.is_some()
    }

    pub fn start(&mut self, ctx: &egui::Context, input: BatchInput) {
        let (sender, receiver) = mpsc::channel();
        let cancel = Arc::new(AtomicBool::new(false));
        self.cancel = cancel.clone();
        let ctx = ctx.clone();
        std::thread::spawn(move || {
            let sender = std::sync::Mutex::new(sender);
            run_batch(&input, &cancel, &|entry| {
                if let Ok(sender) = sender.lock() {
                    let _ = sender.send(entry);
                }
                ctx.request_repaint();
            });
            // Dropping the sender tells the interface that the series is over.
        });
        self.receiver = Some(receiver);
    }

    pub fn cancel(&self) {
        self.cancel.store(true, Ordering::Relaxed);
    }

    /// Entries finished since the last call, and whether the job is over.
    pub fn poll(&mut self) -> (Vec<BatchEntry>, bool) {
        let Some(receiver) = &self.receiver else {
            return (Vec::new(), false);
        };
        let mut entries = Vec::new();
        loop {
            match receiver.try_recv() {
                Ok(entry) => entries.push(entry),
                Err(mpsc::TryRecvError::Empty) => return (entries, false),
                Err(mpsc::TryRecvError::Disconnected) => {
                    self.receiver = None;
                    return (entries, true);
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use pressfit_core::{Peak, PeakShape};
    use pressfit_cryst::SpaceGroup;

    const WAVELENGTH: f64 = 0.4;

    /// Synthetic gold-like profile (Fm-3m) for the cell parameter `a`, on 2θ.
    fn profile(a: f64, index: usize) -> BatchProfile {
        let group = SpaceGroup::from_symbol("Fm-3m").unwrap();
        let generator = ReflectionGenerator::new(&group).unwrap();
        let cell = UnitCell::cubic(a).unwrap();
        let peaks: Vec<Peak> = generator
            .generate(&cell, ReflectionRange::DSpacing { min: 0.9, max: 5.0 })
            .unwrap()
            .iter()
            .filter_map(|l| {
                let x = convert(
                    l.d_spacing,
                    Axis::DSpacing,
                    Axis::TwoTheta,
                    Some(WAVELENGTH),
                );
                x.ok()
                    .map(|x| Peak::new(PeakShape::PseudoVoigt, x, 50.0, 0.04))
            })
            .collect();
        let x: Vec<f64> = (0..6000).map(|i| 4.0 + i as f64 * 0.003).collect();
        let y = x
            .iter()
            .map(|&x| 10.0 + peaks.iter().map(|p| p.value(x)).sum::<f64>())
            .collect();
        BatchProfile {
            profile: index,
            x,
            y,
            axis: Axis::TwoTheta,
            wavelength: Some(WAVELENGTH),
        }
    }

    fn input(chaining: Chaining, cells: &[f64]) -> BatchInput {
        let group = SpaceGroup::from_symbol("Fm-3m").unwrap();
        BatchInput {
            crystal: 0,
            generator: ReflectionGenerator::new(&group).unwrap(),
            excluded: HashSet::new(),
            constraints: *group.constraints(),
            start_cell: UnitCell::cubic(cells[0]).unwrap(),
            settings: FitSettings::default(),
            weighting: RefinementWeighting::PdIndexer,
            chaining,
            profiles: cells
                .iter()
                .enumerate()
                .map(|(i, &a)| profile(a, i))
                .collect(),
        }
    }

    fn run(input: &BatchInput) -> BatchRun {
        let profiles = input.profiles.iter().map(|p| p.profile).collect();
        let entries = std::sync::Mutex::new(BatchRun::new(0, input.chaining, profiles));
        run_batch(input, &AtomicBool::new(false), &|entry| {
            entries.lock().unwrap().insert(entry);
        });
        entries.into_inner().unwrap()
    }

    /// A compression of 0.3 % per step: each step moves the lines by less than the search
    /// range (0.1°), but the whole series by much more.
    const SERIES: [f64; 8] = [4.08, 4.068, 4.056, 4.044, 4.032, 4.02, 4.008, 3.996];

    #[test]
    fn chained_series_follows_the_cell() {
        let run = run(&input(Chaining::Chained, &SERIES));
        assert_eq!(run.done(), SERIES.len());
        for (entry, &a) in run.entries.iter().zip(&SERIES) {
            let entry = entry.as_ref().unwrap();
            // Noise-free synthetic data: the refined cell is the true one to well below the
            // statistical error of real data.
            approx::assert_relative_eq!(entry.refined_cell().unwrap().a(), a, epsilon = 1e-6);
        }
        // Profile 2 started from the cell refined on profile 1.
        let second = run.entries[1].as_ref().unwrap();
        approx::assert_relative_eq!(second.start_cell.a(), SERIES[0], epsilon = 1e-6);
        let third = run.entries[2].as_ref().unwrap();
        approx::assert_relative_eq!(third.start_cell.a(), SERIES[1], epsilon = 1e-6);
    }

    #[test]
    fn independent_series_loses_the_lines_far_from_the_start() {
        let run = run(&input(Chaining::Independent, &SERIES));
        assert_eq!(run.done(), SERIES.len());
        let first = run.entries[0].as_ref().unwrap();
        approx::assert_relative_eq!(first.refined_cell().unwrap().a(), SERIES[0], epsilon = 1e-6);
        // Last profile: 2 % smaller cell, lines far outside the windows around the start.
        let last = run.entries[SERIES.len() - 1].as_ref().unwrap();
        let wrong = last
            .refined_cell()
            .is_none_or(|cell| (cell.a() - SERIES[SERIES.len() - 1]).abs() > 1e-3);
        assert!(wrong);
        assert!(
            run.entries
                .iter()
                .all(|e| e.as_ref().unwrap().start_cell.a() == SERIES[0])
        );
    }

    #[test]
    fn cancelled_series_stops() {
        let input = input(Chaining::Chained, &SERIES);
        let cancel = AtomicBool::new(false);
        let count = AtomicUsize::new(0);
        run_batch(&input, &cancel, &|_| {
            if count.fetch_add(1, Ordering::Relaxed) == 1 {
                cancel.store(true, Ordering::Relaxed);
            }
        });
        assert_eq!(count.load(Ordering::Relaxed), 2);
    }

    #[test]
    fn removing_a_profile_reindexes_the_run() {
        let mut run = run(&input(Chaining::Chained, &SERIES[..3]));
        run.profile_removed(1);
        assert_eq!(run.total, 2);
        let last = run.entries[1].as_ref().unwrap();
        assert_eq!((last.position, last.profile), (1, 1));
        assert_eq!(last.session().unwrap().profile, 1);
        assert_eq!(run.profiles, [0, 1]);
    }
}
