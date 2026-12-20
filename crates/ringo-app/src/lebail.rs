//! Le Bail mode: settings, the background refinement job, the panel and the curves drawn on the
//! plot.
//!
//! The phases are the visible crystals (ticked in the list); the profile is the selected one.
//! The refinement runs on a background thread and reports its progress after each cycle; it can
//! be stopped. Its result keeps the indices of the profile and of the crystals it used.

use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, mpsc};

use eframe::egui::{self, RichText};
use ringo_core::axis::convert;
use ringo_core::{Axis, ChebyshevBackground};
use ringo_cryst::{
    CellParameter, Crystal, LeBailData, LeBailModel, LeBailOutcome, LeBailParameter, LeBailPhase,
    LeBailProgress, LeBailSettings, LeBailWeighting, PeakWidth, ReflectionRange, UnitCell,
    WidthParameter, estimate_background, refine_le_bail,
};

use crate::fitting::FitCurve;

/// Reflections are listed this far beyond the ends of the profile (degrees 2θ), so that a peak
/// whose tail reaches into the data is in the model.
const REFLECTION_MARGIN: f64 = 1.0;

/// Settings of the Le Bail panel.
#[derive(Debug, Clone, PartialEq)]
pub struct LeBailUiSettings {
    /// Terms of the Chebyshev background.
    pub background_terms: usize,
    pub weighting: LeBailWeighting,
    /// FWHM of every peak at the start (degrees 2θ).
    pub initial_fwhm: f64,
    pub refine_cells: bool,
    pub refine_widths: bool,
    /// One set of widths for every phase (instrumental widths).
    pub shared_widths: bool,
    /// 2θ range of the fit (degrees); the whole profile when `None`.
    pub range: Option<(f64, f64)>,
    /// Excluded 2θ regions (degrees, low < high), sorted and disjoint.
    pub excluded: Vec<(f64, f64)>,
}

impl LeBailUiSettings {
    /// True if 2θ (degrees) is in an excluded region.
    pub fn is_excluded(&self, two_theta: f64) -> bool {
        is_in(&self.excluded, two_theta)
    }

    /// Adds an excluded region, merged with those it overlaps.
    pub fn exclude(&mut self, (a, b): (f64, f64)) {
        let (mut low, mut high) = (a.min(b), a.max(b));
        if !matches!(high.partial_cmp(&low), Some(std::cmp::Ordering::Greater)) {
            return;
        }
        self.excluded.retain(|&(l, h)| {
            let overlaps = l <= high && h >= low;
            if overlaps {
                low = low.min(l);
                high = high.max(h);
            }
            !overlaps
        });
        self.excluded.push((low, high));
        self.excluded.sort_by(|x, y| x.0.total_cmp(&y.0));
    }
}

impl Default for LeBailUiSettings {
    fn default() -> Self {
        Self {
            background_terms: 6,
            weighting: LeBailWeighting::Statistical,
            initial_fwhm: 0.05,
            refine_cells: true,
            refine_widths: true,
            shared_widths: false,
            range: None,
            excluded: Vec::new(),
        }
    }
}

fn weighting_label(weighting: LeBailWeighting) -> &'static str {
    match weighting {
        LeBailWeighting::Statistical => "1/y (or 1/σ²)",
        LeBailWeighting::Uniform => "uniform",
    }
}

/// One phase given to the job.
pub struct PhaseInput {
    pub crystal: usize,
    pub name: String,
    pub crystal_data: Crystal,
}

/// Everything the background refinement needs, owned.
pub struct LeBailInput {
    pub profile: usize,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    pub sigma: Option<Vec<f64>>,
    pub axis: Axis,
    pub wavelength: f64,
    pub phases: Vec<PhaseInput>,
    pub settings: LeBailUiSettings,
}

/// Result of a refinement of the selected profile.
#[derive(Debug, Clone)]
pub struct LeBailSession {
    pub profile: usize,
    /// Crystal of each phase, in the order of the model.
    pub crystals: Vec<usize>,
    pub names: Vec<String>,
    pub result: Result<LeBailOutcome, String>,
    /// Calculated profile and difference, on the profile axis.
    pub curves: Vec<FitCurve>,
    /// Hall symbol of each phase's space group (its cell constraints).
    pub groups: Vec<String>,
    /// 2θ range and excluded regions (degrees) the refinement used.
    pub range: Option<(f64, f64)>,
    pub excluded: Vec<(f64, f64)>,
    /// Weights of the refinement; unknown for results saved before it was recorded.
    pub weighting: Option<LeBailWeighting>,
    /// Points of the range left out by the excluded regions.
    pub excluded_points: usize,
    /// Lines whose core is in an excluded region ("Au 111"): not fitted, intensity zero.
    pub unobserved: Vec<String>,
}

impl LeBailSession {
    /// Refined cell of a phase, if the refinement succeeded.
    pub fn cell(&self, phase: usize) -> Option<UnitCell> {
        let outcome = self.result.as_ref().ok()?;
        Some(*outcome.model.phases.get(phase)?.cell())
    }

    /// Results as tab-separated text: indices, then each phase's cell, volume and widths.
    pub fn text(&self) -> Option<String> {
        let outcome = self.result.as_ref().ok()?;
        let s = &outcome.statistics;
        let mut text = format!(
            "Rwp\t{:.4}\nRp\t{:.4}\nRexp\t{:.4}\nreduced chi2\t{:.4}\npoints\t{}\nparameters\t{}\n\
             correlation factor\t{:.3}\n\nparameter\tvalue\terror\terror x correlation factor\n",
            s.rwp, s.rp, s.rexp, s.reduced_chi2, s.points, s.parameters, s.correlation_factor
        );
        for (index, phase) in outcome.model.phases.iter().enumerate() {
            text.push_str(&format!("\n{}\n", self.names[index]));
            for parameter in phase.constraints().free_parameters() {
                let key = LeBailParameter::Cell {
                    phase: index,
                    parameter,
                };
                let error = outcome.error(key).unwrap_or(f64::NAN);
                text.push_str(&format!(
                    "{}\t{}\t{}\t{}\n",
                    parameter.label(),
                    phase.cell().get(parameter),
                    error,
                    error * s.correlation_factor
                ));
            }
            text.push_str(&format!("volume\t{}\n", phase.cell().volume()));
            let width = outcome.model.width(index).unwrap_or(&phase.width);
            for parameter in WidthParameter::ALL {
                text.push_str(&format!(
                    "{}\t{}\n",
                    parameter.label(),
                    width.get(parameter)
                ));
            }
        }
        Some(text)
    }
}

/// Runs the refinement; `progress` is called after each cycle and stops it by returning false.
pub fn run(input: LeBailInput, progress: impl FnMut(LeBailProgress) -> bool) -> LeBailSession {
    let names: Vec<String> = input.phases.iter().map(|p| p.name.clone()).collect();
    let mut session = LeBailSession {
        profile: input.profile,
        crystals: input.phases.iter().map(|p| p.crystal).collect(),
        groups: input
            .phases
            .iter()
            .map(|p| p.crystal_data.group().hall_symbol().to_owned())
            .collect(),
        range: input.settings.range,
        excluded: input.settings.excluded.clone(),
        weighting: Some(input.settings.weighting),
        names,
        result: Err(String::new()),
        curves: Vec::new(),
        excluded_points: 0,
        unobserved: Vec::new(),
    };
    session.result = refine(&input, progress);
    if let Ok(outcome) = &session.result {
        match derive(outcome, &input.x, &input.y, input.axis, &session) {
            Ok(derived) => session.set_derived(derived),
            Err(error) => session.result = Err(error),
        }
    }
    session
}

/// What a result shows besides the model: recomputed from it and the profile, on opening a
/// project as after a refinement.
pub struct Derived {
    curves: Vec<FitCurve>,
    excluded_points: usize,
    unobserved: Vec<String>,
}

impl LeBailSession {
    fn set_derived(&mut self, derived: Derived) {
        self.curves = derived.curves;
        self.excluded_points = derived.excluded_points;
        self.unobserved = derived.unobserved;
    }

    /// Fills the curves, excluded points and unobserved lines from the result and the profile.
    ///
    /// # Errors
    /// The profile no longer gives points in the range.
    pub fn rebuild(&mut self, x: &[f64], y: &[f64], axis: Axis) -> Result<(), String> {
        if let Ok(outcome) = &self.result {
            let derived = derive(outcome, x, y, axis, self)?;
            self.set_derived(derived);
        }
        Ok(())
    }
}

/// The profile's points inside `range` (2θ, degrees), sorted on 2θ: indices in the profile (a d
/// axis runs the other way) and their 2θ.
pub(crate) fn points(
    x: &[f64],
    axis: Axis,
    wavelength: f64,
    range: Option<(f64, f64)>,
) -> Result<(Vec<usize>, Vec<f64>), String> {
    let two_theta: Vec<Option<f64>> = x
        .iter()
        .map(|&x| convert(x, axis, Axis::TwoTheta, Some(wavelength)).ok())
        .collect();
    let mut order: Vec<usize> = (0..x.len())
        .filter(|&i| two_theta[i].is_some_and(f64::is_finite))
        .collect();
    order.sort_by(|&i, &j| {
        two_theta[i]
            .unwrap_or(0.0)
            .total_cmp(&two_theta[j].unwrap_or(0.0))
    });
    order.dedup_by(|j, i| two_theta[*i] == two_theta[*j]);
    if let Some((low, high)) = range {
        order.retain(|&i| two_theta[i].is_some_and(|t| (low..=high).contains(&t)));
    }
    if order.len() < 10 {
        return Err(if range.is_some() {
            "Too few points in the 2θ range".to_owned()
        } else {
            "Too few points on the 2θ axis".to_owned()
        });
    }
    let values = order.iter().map(|&i| two_theta[i].unwrap_or(0.0)).collect();
    Ok((order, values))
}

pub(crate) fn is_in(regions: &[(f64, f64)], two_theta: f64) -> bool {
    regions
        .iter()
        .any(|&(low, high)| (low..=high).contains(&two_theta))
}

/// Calculated curve and difference (broken over the excluded regions) on the profile axis,
/// with the excluded points and the lines whose core is excluded.
fn derive(
    outcome: &LeBailOutcome,
    profile_x: &[f64],
    profile_y: &[f64],
    axis: Axis,
    session: &LeBailSession,
) -> Result<Derived, String> {
    let (order, x) = points(profile_x, axis, outcome.model.wavelength, session.range)?;
    let kept = |t: f64| !is_in(&session.excluded, t);
    let mut calculated = vec![0.0; x.len()];
    outcome.model.calculate(&x, &mut calculated);
    let residual = order
        .iter()
        .zip(&x)
        .zip(&calculated)
        .map(|((&i, &t), c)| if kept(t) { profile_y[i] - c } else { f64::NAN })
        .collect();
    let kept_two_theta: Vec<f64> = x.iter().copied().filter(|&t| kept(t)).collect();
    let unobserved = outcome
        .model
        .unobserved_reflections(&kept_two_theta)
        .into_iter()
        .map(|(phase, family)| {
            let hkl = outcome.model.phases[phase].reflections[family].hkl;
            let name = session.names.get(phase).map_or("?", String::as_str);
            format!("{name} {}", ringo_cryst::format_hkl(hkl))
        })
        .collect();
    Ok(Derived {
        curves: vec![FitCurve {
            x: order.iter().map(|&i| profile_x[i]).collect(),
            residual,
            model: calculated,
        }],
        excluded_points: x.len() - kept_two_theta.len(),
        unobserved,
    })
}

fn refine(
    input: &LeBailInput,
    progress: impl FnMut(LeBailProgress) -> bool,
) -> Result<LeBailOutcome, String> {
    let wavelength = input.wavelength;
    let settings = &input.settings;
    let (order, x) = points(&input.x, input.axis, wavelength, settings.range)?;
    let y: Vec<f64> = order.iter().map(|&i| input.y[i]).collect();
    let sigma: Option<Vec<f64>> = input
        .sigma
        .as_ref()
        .map(|s| order.iter().map(|&i| s[i]).collect());
    let (low, high) = (x[0], x[x.len() - 1]);
    let background = ChebyshevBackground::flat(low, high, settings.background_terms, 0.0)
        .ok_or("The profile covers no 2θ range")?;
    let mut model = LeBailModel::new(wavelength, background);
    model.shared_widths = settings.shared_widths;
    for phase in &input.phases {
        let crystal = &phase.crystal_data;
        let mut model_phase =
            LeBailPhase::from_crystal(crystal, PeakWidth::constant(settings.initial_fwhm, 0.5))
                .map_err(|e| format!("{}: {e}", phase.name))?;
        let generator = crystal
            .reflection_generator()
            .map_err(|e| format!("{}: {e}", phase.name))?;
        model_phase
            .generate_reflections(
                &generator,
                ReflectionRange::TwoTheta {
                    min: (low - REFLECTION_MARGIN).max(0.01),
                    max: (high + REFLECTION_MARGIN).min(179.0),
                    wavelength,
                },
            )
            .map_err(|e| format!("{}: {e}", phase.name))?;
        if model_phase.reflections.is_empty() {
            return Err(format!("{} has no line on this profile", phase.name));
        }
        model.phases.push(model_phase);
    }
    let kept = |t: f64| !settings.is_excluded(t);
    if x.iter().filter(|&&t| kept(t)).count() < 10 {
        return Err("Too few points outside the excluded regions".to_owned());
    }
    let data = LeBailData::new(&x, &y, sigma.as_deref(), settings.weighting, kept)
        .map_err(|e| e.to_string())?;
    estimate_background(&mut model, &data);
    let fixed = model
        .parameters()
        .into_iter()
        .filter(|p| match p {
            LeBailParameter::Cell { .. } => !settings.refine_cells,
            LeBailParameter::Width { .. } => !settings.refine_widths,
            LeBailParameter::Background(_) => false,
        })
        .collect();
    let refinement = LeBailSettings {
        fixed,
        ..LeBailSettings::default()
    };
    refine_le_bail(&model, &data, &refinement, progress).map_err(|e| e.to_string())
}

enum Message {
    Progress(LeBailProgress),
    Done(Box<LeBailSession>),
}

/// A refinement running on a background thread.
#[derive(Default)]
pub struct LeBailJob {
    receiver: Option<mpsc::Receiver<Message>>,
    stop: Arc<AtomicBool>,
    progress: Option<LeBailProgress>,
}

impl LeBailJob {
    pub fn is_running(&self) -> bool {
        self.receiver.is_some()
    }

    /// Last progress report of the running refinement.
    pub const fn progress(&self) -> Option<LeBailProgress> {
        self.progress
    }

    pub fn start(&mut self, ctx: &egui::Context, input: LeBailInput) {
        let (sender, receiver) = mpsc::channel();
        let stop = Arc::new(AtomicBool::new(false));
        let ctx = ctx.clone();
        let thread_stop = Arc::clone(&stop);
        std::thread::spawn(move || {
            let progress_sender = sender.clone();
            let progress_ctx = ctx.clone();
            let session = run(input, |report| {
                let _ = progress_sender.send(Message::Progress(report));
                progress_ctx.request_repaint();
                !thread_stop.load(Ordering::Relaxed)
            });
            let _ = sender.send(Message::Done(Box::new(session)));
            ctx.request_repaint();
        });
        self.receiver = Some(receiver);
        self.stop = stop;
        self.progress = None;
    }

    /// Asks the running refinement to stop after its current cycle (it then returns its state).
    pub fn stop(&self) {
        self.stop.store(true, Ordering::Relaxed);
    }

    pub fn poll(&mut self) -> Option<LeBailSession> {
        loop {
            let message = self.receiver.as_ref()?.try_recv();
            match message {
                Ok(Message::Progress(report)) => self.progress = Some(report),
                Ok(Message::Done(session)) => {
                    self.receiver = None;
                    self.progress = None;
                    return Some(*session);
                }
                Err(mpsc::TryRecvError::Empty) => return None,
                Err(mpsc::TryRecvError::Disconnected) => {
                    self.receiver = None;
                    self.progress = None;
                    return None;
                }
            }
        }
    }
}

/// What the user asked for in the Le Bail panel.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LeBailAction {
    Refine,
    Stop,
    /// Set the refined cell of this phase (index in the session) as the crystal's cell.
    ApplyCell(usize),
    Copy,
    /// Save the whole result (model, indices, curves) as JSON.
    Export,
    /// Start or end drawing excluded regions on the plot.
    ToggleExclude,
}

/// State of the job and of the selection, for the panel.
pub struct LeBailPanelState<'a> {
    /// Why the refinement cannot be started.
    pub can_refine: Option<&'a str>,
    pub running: bool,
    pub progress: Option<LeBailProgress>,
    /// Names of the visible crystals: the phases of the next refinement.
    pub phases: Vec<&'a str>,
    /// 2θ range (degrees) of the plot view and of the selected profile.
    pub view: Option<(f64, f64)>,
    pub profile: Option<(f64, f64)>,
    /// Excluded regions are being drawn on the plot.
    pub exclude_mode: bool,
}

/// "Range" group: the whole profile, or a 2θ window set by hand or from the plot view.
fn range_controls(ui: &mut egui::Ui, range: &mut Option<(f64, f64)>, state: &LeBailPanelState<'_>) {
    // Kept together when the row wraps.
    ui.horizontal(|ui| {
        let mut restricted = range.is_some();
        if ui
            .checkbox(&mut restricted, "2θ range")
            .on_hover_text(
                "Fit only this 2θ window (the background is a polynomial over the window). \
                 Otherwise the whole profile",
            )
            .changed()
        {
            *range = if restricted {
                state.view.or(state.profile)
            } else {
                None
            };
        }
        let Some((low, high)) = range.as_mut() else {
            ui.weak("whole profile");
            return;
        };
        let speed = ((*high - *low).abs() * 0.002).max(1e-3);
        ui.add(
            egui::DragValue::new(low)
                .speed(speed)
                .range(0.0..=180.0)
                .max_decimals(3)
                .suffix("°"),
        )
        .on_hover_text("Start of the window (2θ)");
        ui.label("–");
        ui.add(
            egui::DragValue::new(high)
                .speed(speed)
                .range(0.0..=180.0)
                .max_decimals(3)
                .suffix("°"),
        )
        .on_hover_text("End of the window (2θ)");
        if *low > *high {
            std::mem::swap(low, high);
        }
        if ui
            .add_enabled(state.view.is_some(), egui::Button::new("From view"))
            .on_hover_text("Take the 2θ range shown on the plot")
            .clicked()
            && let Some(view) = state.view
        {
            *range = Some(view);
        }
    });
}

/// "Exclude" toggle and the list of excluded regions, each with its remove button.
fn excluded_regions(
    ui: &mut egui::Ui,
    excluded: &mut Vec<(f64, f64)>,
    exclude_mode: bool,
) -> Option<LeBailAction> {
    let mut action = None;
    if ui
        .selectable_label(exclude_mode, "Exclude regions")
        .on_hover_text(
            "On the plot, drag to exclude a 2θ region from the fit (diamond, gasket, unknown \
             phase…), click a region to remove it. Esc or this button to finish",
        )
        .clicked()
    {
        action = Some(LeBailAction::ToggleExclude);
    }
    if excluded.is_empty() {
        ui.weak(if exclude_mode {
            "drag on the plot"
        } else {
            "none"
        });
        return action;
    }
    let mut removed = None;
    for (index, &(low, high)) in excluded.iter().enumerate() {
        // Kept together when the row wraps.
        ui.horizontal(|ui| {
            ui.spacing_mut().item_spacing.x = 2.0;
            ui.label(format!("{low:.3}–{high:.3}°"));
            if ui
                .small_button("×")
                .on_hover_text("Include this region again")
                .clicked()
            {
                removed = Some(index);
            }
        });
    }
    if let Some(index) = removed {
        excluded.remove(index);
    }
    if ui
        .button("Clear")
        .on_hover_text("Include every region again")
        .clicked()
    {
        excluded.clear();
    }
    action
}

/// "Model" row: background terms, initial FWHM and weights.
fn model_controls(ui: &mut egui::Ui, settings: &mut LeBailUiSettings) {
    let label = ui.label("Background").id;
    ui.add(
        egui::DragValue::new(&mut settings.background_terms)
            .range(1..=20)
            .suffix(" terms"),
    )
    .labelled_by(label)
    .on_hover_text("Terms of the Chebyshev polynomial of the background");
    ui.add_space(8.0);
    let label = ui.label("Initial FWHM").id;
    ui.add(
        egui::DragValue::new(&mut settings.initial_fwhm)
            .speed(0.001)
            .range(1e-4..=ringo_cryst::DEFAULT_MAX_FWHM)
            .suffix("°"),
    )
    .labelled_by(label)
    .on_hover_text(format!(
        "Width of every peak at the start, in 2θ (at most {}°, the largest width a peak may take)",
        ringo_cryst::DEFAULT_MAX_FWHM
    ));
    ui.add_space(8.0);
    let label = ui.label("Weights").id;
    egui::ComboBox::from_id_salt("le_bail_weights")
        .selected_text(weighting_label(settings.weighting))
        .show_ui(ui, |ui| {
            for weighting in [LeBailWeighting::Statistical, LeBailWeighting::Uniform] {
                ui.selectable_value(
                    &mut settings.weighting,
                    weighting,
                    weighting_label(weighting),
                );
            }
        })
        .response
        .labelled_by(label)
        .on_hover_text("1/σ² if the file gives uncertainties, otherwise 1/y (counting statistics)");
}

/// Settings rows and results.
pub fn le_bail_panel(
    ui: &mut egui::Ui,
    settings: &mut LeBailUiSettings,
    session: Option<&LeBailSession>,
    state: &LeBailPanelState<'_>,
) -> Option<LeBailAction> {
    let mut action = None;
    ui.horizontal_wrapped(|ui| {
        if state.running {
            if ui
                .button("Stop")
                .on_hover_text("Stop after the current cycle and keep its result")
                .clicked()
            {
                action = Some(LeBailAction::Stop);
            }
            let text = state.progress.map_or_else(
                || "Refining…".to_owned(),
                |p| {
                    format!(
                        "Stage {}/{} ({}), cycle {}: Rwp {:.2} %",
                        p.stage_index + 1,
                        p.stage_count,
                        p.stage.name(),
                        p.cycle,
                        p.rwp * 100.0
                    )
                },
            );
            ui.spinner();
            ui.label(text);
        } else {
            let refine = ui
                .add_enabled(
                    state.can_refine.is_none(),
                    egui::Button::new("Refine")
                        .shortcut_text(ui.ctx().format_shortcut(&crate::fitting::FIT)),
                )
                .on_hover_text(
                    "Le Bail fit of the selected profile with the visible crystals: background, \
                     then cells, then peak widths and shapes",
                );
            if let Some(reason) = state.can_refine {
                refine.on_disabled_hover_text(reason);
            } else if refine.clicked() {
                action = Some(LeBailAction::Refine);
            }
            if state.phases.is_empty() {
                ui.weak("Phases: none. Tick the crystals to include in the list.");
            } else {
                ui.weak(format!(
                    "Phases (the visible crystals): {}",
                    state.phases.join(", ")
                ));
            }
        }
    });
    // Settings below the button and the status, one labelled row per group.
    ui.add_enabled_ui(!state.running, |ui| {
        egui::Grid::new("le_bail_settings")
            .num_columns(2)
            .spacing([12.0, 4.0])
            .show(ui, |ui| {
                ui.weak("Range");
                ui.horizontal_wrapped(|ui| {
                    range_controls(ui, &mut settings.range, state);
                    ui.separator();
                    if let Some(clicked) =
                        excluded_regions(ui, &mut settings.excluded, state.exclude_mode)
                    {
                        action = Some(clicked);
                    }
                });
                ui.end_row();

                ui.weak("Model");
                ui.horizontal_wrapped(|ui| {
                    model_controls(ui, settings);
                });
                ui.end_row();

                ui.weak("Free");
                ui.horizontal_wrapped(|ui| {
                    ui.checkbox(&mut settings.refine_cells, "cells")
                        .on_hover_text("Refine the cells (otherwise they stay as set by hand)");
                    ui.checkbox(&mut settings.refine_widths, "widths")
                        .on_hover_text(
                            "Refine U, V, W and η (otherwise every peak keeps the initial FWHM)",
                        );
                    ui.add_enabled(
                        settings.refine_widths,
                        egui::Checkbox::new(&mut settings.shared_widths, "shared by all phases"),
                    )
                    .on_hover_text(
                        "One set of U, V, W, η for every phase (instrumental widths). Steadier \
                         with several strong phases; a weak phase may need its own widths",
                    );
                });
                ui.end_row();
            });
    });
    ui.separator();
    let Some(session) = session else {
        ui.weak("Select a profile, tick the crystals to include, then Refine.");
        return action;
    };
    let outcome = match &session.result {
        Ok(outcome) => outcome,
        Err(error) => {
            ui.colored_label(ui.visuals().error_fg_color, error);
            return action;
        }
    };
    let s = &outcome.statistics;
    // σ multiplied by k; σ alone where k is unknown (results saved before it existed).
    let factor = if s.correlation_factor.is_finite() {
        s.correlation_factor
    } else {
        1.0
    };
    // Agreement indices on one line.
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing.x = 14.0;
        let k = if s.correlation_factor.is_finite() {
            format!("{:.2}", s.correlation_factor)
        } else {
            "n/a".to_owned()
        };
        for (name, value, help) in [
            ("Rwp", format!("{:.2} %", s.rwp * 100.0), RWP_HELP),
            ("Rp", format!("{:.2} %", s.rp * 100.0), RP_HELP),
            ("Rexp", format!("{:.2} %", s.rexp * 100.0), REXP_HELP),
            ("χ²ᵣ", format!("{:.3}", s.reduced_chi2), CHI2_HELP),
            ("k", k, CORRELATION_HELP),
        ] {
            ui.label(format!("{name} {value}")).on_hover_text(help);
        }
        ui.weak(if session.excluded_points > 0 {
            format!(
                "{} points ({} excluded), {} parameters",
                s.points, session.excluded_points, s.parameters
            )
        } else {
            format!("{} points, {} parameters", s.points, s.parameters)
        });
        if outcome.stopped {
            ui.colored_label(ui.visuals().warn_fg_color, "Stopped before the end");
        }
        if ui
            .small_button("Copy")
            .on_hover_text("Copy the results (tab-separated), with σ and k·σ")
            .clicked()
        {
            action = Some(LeBailAction::Copy);
        }
        if ui
            .small_button("Export…")
            .on_hover_text(
                "Save the whole result as JSON: refined model with errors, agreement indices, \
                 reflections, and the observed, calculated, background and difference curves",
            )
            .clicked()
        {
            action = Some(LeBailAction::Export);
        }
    });
    if !session.unobserved.is_empty() {
        ui.weak(format!(
            "Not fitted (excluded): {}",
            session.unobserved.join(", ")
        ))
        .on_hover_text(
            "Lines whose core is in an excluded region: their intensity is not determined and \
             is left at zero",
        );
    }
    ui.add_space(2.0);
    egui::ScrollArea::vertical().show(ui, |ui| {
        if let Some(index) = phase_table(ui, session, outcome, factor) {
            action = Some(LeBailAction::ApplyCell(index));
        }
    });
    action
}

/// One row per phase: name, free cell parameters with k·σ in compact notation, volume, FWHM
/// range and η over the fit range, and an Apply button. Returns the phase whose Apply was
/// clicked.
fn phase_table(
    ui: &mut egui::Ui,
    session: &LeBailSession,
    outcome: &LeBailOutcome,
    factor: f64,
) -> Option<usize> {
    let phases = &outcome.model.phases;
    // Columns: the cell parameters free in at least one phase.
    let columns: Vec<CellParameter> = CellParameter::ALL
        .into_iter()
        .filter(|&p| phases.iter().any(|phase| phase.constraints().is_free(p)))
        .collect();
    let mut applied = None;
    egui::Grid::new("le_bail_phases")
        .striped(true)
        .spacing([14.0, 3.0])
        .show(ui, |ui| {
            ui.label("");
            for &parameter in &columns {
                let unit = if parameter.is_length() {
                    " (Å)"
                } else {
                    " (°)"
                };
                ui.strong(format!("{}{unit}", parameter.label()))
                    .on_hover_text(VALUE_HELP);
            }
            ui.strong("V (Å³)");
            ui.strong("FWHM (°)").on_hover_text(
                "FWHM of the phase's lines over the fit range, from its Caglioti widths. The \
                 width parameters are in the tooltip of each value and in Copy",
            );
            ui.strong("η").on_hover_text(
                "Shape of the peaks: 0 = Gaussian, 1 = Lorentzian (pseudo-Voigt mixing η). \
                     Mean over the phase's lines in the fit range",
            );
            ui.label("");
            ui.end_row();
            for (index, phase) in phases.iter().enumerate() {
                ui.label(RichText::new(&session.names[index]).strong());
                for &parameter in &columns {
                    if !phase.constraints().is_free(parameter) {
                        ui.label("");
                        continue;
                    }
                    let value = phase.cell().get(parameter);
                    let error = outcome.error(LeBailParameter::Cell {
                        phase: index,
                        parameter,
                    });
                    let fallback = if parameter.is_length() { 6 } else { 4 };
                    let text = match error {
                        Some(e) if e.is_finite() && e > 0.0 => compact(value, e * factor),
                        _ => format!("{value:.fallback$}"),
                    };
                    let tip = match error {
                        Some(e) if e.is_finite() && e > 0.0 => format!(
                            "{value:.8}\nσ = {e:.2e}\nk·σ = {:.2e}\n\n{VALUE_HELP}",
                            e * factor
                        ),
                        _ => format!("{value:.8} (not refined)"),
                    };
                    ui.label(RichText::new(text).monospace()).on_hover_text(tip);
                }
                ui.label(RichText::new(format!("{:.3}", phase.cell().volume())).monospace());
                let width = outcome.model.width(index).unwrap_or(&phase.width);
                let widths_tip = format!(
                    "U = {:.3e}\nV = {:.3e}\nW = {:.3e}\nη₀ = {:.3}\nη₁ = {:.2e}",
                    width.u, width.v, width.w, width.eta0, width.eta1
                );
                let (fwhm, eta) = line_widths(outcome, index);
                ui.label(RichText::new(fwhm).monospace())
                    .on_hover_text(&widths_tip);
                ui.label(RichText::new(eta).monospace())
                    .on_hover_text(&widths_tip);
                if ui
                    .small_button("Apply")
                    .on_hover_text("Set the refined cell as the cell of the crystal")
                    .clicked()
                {
                    applied = Some(index);
                }
                ui.end_row();
            }
        });
    applied
}

/// FWHM range and mean η of a phase's lines inside the fit range ("–" without lines there).
fn line_widths(outcome: &LeBailOutcome, index: usize) -> (String, String) {
    let model = &outcome.model;
    let phase = &model.phases[index];
    let width = model.width(index).unwrap_or(&phase.width);
    let (low, high) = model.background.range();
    let (mut min, mut max, mut eta_sum, mut count) = (f64::INFINITY, 0.0_f64, 0.0, 0);
    for reflection in &phase.reflections {
        let Ok(d) = phase.cell().d_spacing(reflection.hkl) else {
            continue;
        };
        let sine = model.wavelength / (2.0 * d);
        if !(sine > 0.0 && sine < 1.0) {
            continue;
        }
        let two_theta = 2.0 * sine.asin().to_degrees();
        if !(low..=high).contains(&two_theta) {
            continue;
        }
        if let Some(fwhm) = width.fwhm(two_theta) {
            min = min.min(fwhm);
            max = max.max(fwhm);
            eta_sum += width.eta(two_theta).clamp(0.0, 1.0);
            count += 1;
        }
    }
    if count == 0 {
        return ("–".to_owned(), "–".to_owned());
    }
    let fwhm = if max - min < 0.005 {
        format!("{min:.3}")
    } else {
        format!("{min:.3}–{max:.3}")
    };
    (fwhm, format!("{:.2}", eta_sum / f64::from(count)))
}

/// `value` with `error` in parentheses on its last digits, two significant digits of error:
/// 3.881477 ± 0.00026 → "3.88148(26)".
fn compact(value: f64, error: f64) -> String {
    let decimals = (1 - error.log10().floor() as i32).clamp(0, 9);
    let scaled = (error * 10f64.powi(decimals)).round();
    // Rounding up to 100 (e.g. 0.000996): one decimal less.
    let (decimals, scaled) = if scaled >= 100.0 && decimals > 0 {
        (decimals - 1, (error * 10f64.powi(decimals - 1)).round())
    } else {
        (decimals, scaled)
    };
    let decimals = decimals as usize;
    format!("{value:.decimals$}({scaled:.0})")
}

const RWP_HELP: &str = "Weighted profile R: √(Σ w (y_obs − y_calc)² / Σ w y_obs²). The main \
     index of the fit; lower is better";

const RP_HELP: &str = "Profile R: Σ |y_obs − y_calc| / Σ y_obs, without weights";

const REXP_HELP: &str = "Expected R: the Rwp a perfect model would reach, given the counting \
     noise of the data (meaningful with 1/y or 1/σ² weights)";

const CHI2_HELP: &str = "Reduced χ² = (Rwp / Rexp)²: weighted squared misfit per degree of \
     freedom. About 1 when the model fits within the noise; well above 1, the model misses \
     something. With uniform weights it has no absolute scale. The errors on the cells are \
     scaled by √χ²ᵣ";

const VALUE_HELP: &str = "Value with k·σ on its last digits: 3.88148(26) means 3.88148 ± \
     0.00026. k·σ is the statistical error σ multiplied by the correlation factor k (Bérar & \
     Lelann, J. Appl. Cryst. 24, 1–5, 1991). It is still a lower bound: distortions that the \
     widths absorb (non-hydrostatic strain) do not show in the residuals. Compare with the \
     scatter of the peak-by-peak positions";

const CORRELATION_HELP: &str = "Correlation factor k = √(1 + 2 Σ ρⱼ), from the autocorrelation \
     ρⱼ at lag j of the weighted residuals (Bérar & Lelann, J. Appl. Cryst. 24, 1–5, 1991). About 1 when \
     the residuals are pure noise; larger when the misfit is structured (peaks badly described). \
     The errors shown are multiplied by it. Unknown for results saved before it existed: \
     refine again";

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn compact_notation() {
        assert_eq!(compact(3.881477, 0.00026), "3.88148(26)");
        assert_eq!(compact(3.2195639, 0.0040114), "3.2196(40)");
        assert_eq!(compact(58.4778, 0.012), "58.478(12)");
        // 0.000996 rounds to 0.0010: one decimal less, not "(100)".
        assert_eq!(compact(1.0, 0.000996), "1.0000(10)");
        assert_eq!(compact(104.3, 2.4), "104.3(24)");
        assert_eq!(compact(104.3, 24.0), "104(24)");
    }

    #[test]
    fn gold_on_the_d_axis_matches_the_2theta_axis() {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../tests/data/xy/gold_dioptas.xy"
        );
        let profile = ringo_io::read_xy(path).unwrap();
        let wavelength = profile.wavelength().unwrap();
        let gold = || {
            let group = ringo_cryst::SpaceGroup::from_symbol("Fm-3m").unwrap();
            Crystal::new("Au", group, UnitCell::cubic(3.977).unwrap(), Vec::new()).unwrap()
        };
        let input = |axis: Axis, x: Vec<f64>| LeBailInput {
            profile: 0,
            x,
            y: profile.y().to_vec(),
            sigma: None,
            axis,
            wavelength,
            phases: vec![PhaseInput {
                crystal: 0,
                name: "Au".to_owned(),
                crystal_data: gold(),
            }],
            settings: LeBailUiSettings {
                refine_widths: true,
                ..LeBailUiSettings::default()
            },
        };
        let on_two_theta = run(input(Axis::TwoTheta, profile.x().to_vec()), |_| true);
        let d: Vec<f64> = profile
            .x()
            .iter()
            .map(|&x| convert(x, Axis::TwoTheta, Axis::DSpacing, Some(wavelength)).unwrap())
            .collect();
        let on_d = run(input(Axis::DSpacing, d.clone()), |_| true);
        let (a, b) = (on_two_theta.cell(0).unwrap(), on_d.cell(0).unwrap());
        assert!((a.a() - b.a()).abs() < 1e-6, "{} vs {}", a.a(), b.a());
        assert!((3.9742..3.9817).contains(&a.a()));
        // The curve is on the profile axis, one point per point of the profile.
        assert_eq!(on_d.curves[0].x.len(), d.len());
        assert!(on_d.curves[0].x.iter().all(|x| d.contains(x)));
        assert!(on_two_theta.text().unwrap().starts_with("Rwp\t"));
    }

    #[test]
    fn a_range_restricts_the_fit() {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../tests/data/xy/gold_dioptas.xy"
        );
        let profile = ringo_io::read_xy(path).unwrap();
        let wavelength = profile.wavelength().unwrap();
        let group = ringo_cryst::SpaceGroup::from_symbol("Fm-3m").unwrap();
        let gold = Crystal::new("Au", group, UnitCell::cubic(3.977).unwrap(), Vec::new()).unwrap();
        let input = |range| LeBailInput {
            profile: 0,
            x: profile.x().to_vec(),
            y: profile.y().to_vec(),
            sigma: None,
            axis: Axis::TwoTheta,
            wavelength,
            phases: vec![PhaseInput {
                crystal: 0,
                name: "Au".to_owned(),
                crystal_data: gold.clone(),
            }],
            settings: LeBailUiSettings {
                range,
                ..LeBailUiSettings::default()
            },
        };
        // Lines 111 to 311 only.
        let (low, high) = (8.0, 13.0);
        let session = run(input(Some((low, high))), |_| true);
        let outcome = session.result.as_ref().unwrap();
        assert_eq!(
            outcome.model.background.range(),
            (session.curves[0].x[0], *session.curves[0].x.last().unwrap())
        );
        assert!(session.curves[0].x.iter().all(|x| (low..=high).contains(x)));
        let inside = profile
            .x()
            .iter()
            .filter(|x| (low..=high).contains(*x))
            .count();
        assert_eq!(session.curves[0].x.len(), inside);
        assert_eq!(outcome.statistics.points, inside);
        assert!((3.9742..3.9817).contains(&outcome.model.phases[0].cell().a()));
        // A window with almost no point.
        let empty = run(input(Some((8.0, 8.01))), |_| true);
        assert_eq!(empty.result.unwrap_err(), "Too few points in the 2θ range");
    }

    #[test]
    fn excluded_regions_merge() {
        let mut settings = LeBailUiSettings::default();
        settings.exclude((12.0, 11.0));
        settings.exclude((20.0, 21.0));
        assert_eq!(settings.excluded, [(11.0, 12.0), (20.0, 21.0)]);
        // Overlapping both: one region.
        settings.exclude((11.5, 20.5));
        assert_eq!(settings.excluded, [(11.0, 21.0)]);
        settings.exclude((5.0, 5.0));
        settings.exclude((f64::NAN, 6.0));
        assert_eq!(settings.excluded, [(11.0, 21.0)]);
        assert!(settings.is_excluded(11.0) && settings.is_excluded(15.0));
        assert!(!settings.is_excluded(10.9) && !settings.is_excluded(21.1));
    }

    #[test]
    fn excluded_points_are_left_out() {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../tests/data/xy/gold_dioptas.xy"
        );
        let profile = ringo_io::read_xy(path).unwrap();
        let wavelength = profile.wavelength().unwrap();
        let group = ringo_cryst::SpaceGroup::from_symbol("Fm-3m").unwrap();
        let gold = Crystal::new("Au", group, UnitCell::cubic(3.977).unwrap(), Vec::new()).unwrap();
        // 200 of gold at about 10.78°: excluded.
        let region = (10.6, 11.0);
        let mut settings = LeBailUiSettings::default();
        settings.exclude(region);
        let session = run(
            LeBailInput {
                profile: 0,
                x: profile.x().to_vec(),
                y: profile.y().to_vec(),
                sigma: None,
                axis: Axis::TwoTheta,
                wavelength,
                phases: vec![PhaseInput {
                    crystal: 0,
                    name: "Au".to_owned(),
                    crystal_data: gold,
                }],
                settings,
            },
            |_| true,
        );
        let outcome = session.result.as_ref().unwrap();
        let inside = |x: &f64| (region.0..=region.1).contains(x);
        let excluded = profile.x().iter().filter(|x| inside(x)).count();
        assert!(excluded > 10);
        assert_eq!(session.excluded_points, excluded);
        assert_eq!(outcome.statistics.points, profile.x().len() - excluded);
        assert_eq!(session.unobserved, ["Au 200"]);
        // The difference breaks over the region; the calculated curve does not.
        let curve = &session.curves[0];
        for (i, x) in curve.x.iter().enumerate() {
            assert_eq!(curve.residual[i].is_nan(), inside(x));
            assert!(curve.model[i].is_finite());
        }
        assert!((3.9742..3.9817).contains(&outcome.model.phases[0].cell().a()));
    }
}
