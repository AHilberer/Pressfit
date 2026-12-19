//! Peak fits and cell refinement of the active crystal on the selected profile: settings, the
//! background job, the table of lines and the curves drawn on the plot.
//!
//! The fits run on a background thread (rule of `CLAUDE.md`); the refinement alone, redone
//! when a line is ticked or unticked, is fast enough for the interface thread.

use std::collections::HashSet;
use std::sync::mpsc;

use eframe::egui::{self, RichText};

use crate::batch::Chaining;
use ringo_core::axis::convert;
use ringo_core::{Axis, BackgroundKind, FittedPeak, PeakFitSettings, PeakShape, fit_peaks};
use ringo_cryst::{
    CellConstraints, CellParameter, CellRefinement, Hkl, ObservedLine, RefinementWeighting,
    UnitCell, refine_cell,
};

/// Fit settings of the interface (search range kept per axis).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FitSettings {
    pub shape: PeakShape,
    pub background: BackgroundKind,
    /// Search range on the 2θ (°), d (Å) and q (Å⁻¹) axes.
    pub search_ranges: [f64; 3],
    pub use_initial_fwhm: bool,
    /// Initial FWHM on each axis.
    pub initial_fwhms: [f64; 3],
    pub decomposition: bool,
    pub weighting: RefinementWeighting,
    pub chaining: Chaining,
}

impl Default for FitSettings {
    fn default() -> Self {
        Self {
            shape: PeakShape::PseudoVoigt,
            background: BackgroundKind::Linear,
            // PDIndexer's 0.1° on 2θ; about the same at 2θ ≈ 15°, λ ≈ 0.4 Å on d and q.
            search_ranges: [0.1, 0.0015, 0.0075],
            use_initial_fwhm: false,
            initial_fwhms: [0.05, 0.0008, 0.004],
            decomposition: false,
            weighting: RefinementWeighting::PdIndexer,
            chaining: Chaining::Chained,
        }
    }
}

fn axis_index(axis: Axis) -> usize {
    match axis {
        Axis::TwoTheta => 0,
        Axis::DSpacing => 1,
        Axis::Q => 2,
    }
}

impl FitSettings {
    pub fn peak_settings(&self, axis: Axis) -> PeakFitSettings {
        let i = axis_index(axis);
        PeakFitSettings {
            shape: self.shape,
            background: self.background,
            search_range: self.search_ranges[i],
            initial_fwhm: self.use_initial_fwhm.then_some(self.initial_fwhms[i]),
            decomposition: self.decomposition,
        }
    }
}

/// One line of the table.
#[derive(Debug, Clone, PartialEq)]
pub struct FitRow {
    pub label: String,
    pub hkl: Hkl,
    /// Calculated position when the fit was started (profile axis).
    pub calculated: f64,
    pub checked: bool,
    /// Fit of the line (unticked lines are not fitted).
    pub fit: Option<Result<FittedPeak, String>>,
}

impl FitRow {
    pub fn fitted(&self) -> Option<&FittedPeak> {
        self.fit.as_ref().and_then(|f| f.as_ref().ok())
    }
}

/// Fitted curve of one window, in profile axis units.
#[derive(Debug, Clone, PartialEq)]
pub struct FitCurve {
    pub x: Vec<f64>,
    pub model: Vec<f64>,
    pub residual: Vec<f64>,
}

/// Fits and refinement of one crystal on one profile.
#[derive(Debug, Clone)]
pub struct FitSession {
    pub profile: usize,
    pub crystal: usize,
    pub axis: Axis,
    pub wavelength: Option<f64>,
    pub rows: Vec<FitRow>,
    pub curves: Vec<FitCurve>,
    pub refinement: Option<Result<CellRefinement, String>>,
    /// Cell the fit started from (to refine from).
    pub start_cell: UnitCell,
    pub constraints: CellConstraints,
    pub weighting: RefinementWeighting,
}

/// Everything the background fit needs, owned.
pub struct FitInput {
    pub profile: usize,
    pub crystal: usize,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    pub axis: Axis,
    pub wavelength: Option<f64>,
    pub rows: Vec<FitRow>,
    pub settings: PeakFitSettings,
    pub start_cell: UnitCell,
    pub constraints: CellConstraints,
    pub weighting: RefinementWeighting,
}

/// Rows for the lines of a crystal (d-spacings) that fall on the profile.
pub fn rows_for_lines(
    lines: &[(String, Hkl, f64)],
    excluded: &HashSet<String>,
    x_range: (f64, f64),
    axis: Axis,
    wavelength: Option<f64>,
) -> Vec<FitRow> {
    let mut rows: Vec<FitRow> = lines
        .iter()
        .filter_map(|(label, hkl, d)| {
            let position = convert(*d, Axis::DSpacing, axis, wavelength).ok()?;
            (x_range.0..=x_range.1).contains(&position).then(|| FitRow {
                label: label.clone(),
                hkl: *hkl,
                calculated: position,
                checked: !excluded.contains(label),
                fit: None,
            })
        })
        .collect();
    rows.sort_by(|a, b| a.calculated.total_cmp(&b.calculated));
    rows
}

/// Fits the ticked lines, builds the curves and refines the cell.
pub fn run_fit(input: FitInput) -> FitSession {
    let checked: Vec<usize> = (0..input.rows.len())
        .filter(|&i| input.rows[i].checked)
        .collect();
    let targets: Vec<f64> = checked.iter().map(|&i| input.rows[i].calculated).collect();
    let results = fit_peaks(&input.x, &input.y, &targets, &input.settings);
    let mut rows = input.rows;
    for (&i, result) in checked.iter().zip(results) {
        rows[i].fit = Some(result.map_err(|e| e.to_string()));
    }
    let curves = curves(&input.x, &input.y, &rows);
    let mut session = FitSession {
        profile: input.profile,
        crystal: input.crystal,
        axis: input.axis,
        wavelength: input.wavelength,
        rows,
        curves,
        refinement: None,
        start_cell: input.start_cell,
        constraints: input.constraints,
        weighting: input.weighting,
    };
    session.refine();
    session
}

/// Model and residual over every fit window (peaks fitted together share one window).
pub fn curves(x: &[f64], y: &[f64], rows: &[FitRow]) -> Vec<FitCurve> {
    let mut windows: Vec<((f64, f64), Vec<&FittedPeak>)> = Vec::new();
    for fit in rows.iter().filter_map(FitRow::fitted) {
        match windows.iter_mut().find(|(w, _)| *w == fit.window) {
            Some((_, peaks)) => peaks.push(fit),
            None => windows.push((fit.window, vec![fit])),
        }
    }
    windows
        .into_iter()
        .map(|((low, high), peaks)| {
            let background = peaks[0].background;
            let first = x.partition_point(|&v| v < low);
            let last = x.partition_point(|&v| v <= high);
            let xs = x[first..last].to_vec();
            let model: Vec<f64> = xs
                .iter()
                .map(|&v| background.value(v) + peaks.iter().map(|p| p.peak.value(v)).sum::<f64>())
                .collect();
            let residual = y[first..last]
                .iter()
                .zip(&model)
                .map(|(o, c)| o - c)
                .collect();
            FitCurve {
                x: xs,
                model,
                residual,
            }
        })
        .collect()
}

impl FitSession {
    /// Ticks or unticks one line, or every line (`row` `None`).
    pub fn set_checked(&mut self, row: Option<usize>, checked: bool) {
        match row {
            Some(index) => {
                if let Some(row) = self.rows.get_mut(index) {
                    row.checked = checked;
                }
            }
            None => {
                for row in &mut self.rows {
                    row.checked = checked;
                }
            }
        }
    }

    /// Observed d-spacing (Å) and its error of a fitted row.
    pub fn observed_d(&self, row: &FitRow) -> Option<(f64, f64)> {
        let fit = row.fitted()?;
        let to_d = |x: f64| convert(x, self.axis, Axis::DSpacing, self.wavelength).ok();
        let position = fit.peak.position();
        let error = fit.position_error();
        let d = to_d(position)?;
        let spread = match (to_d(position + error), to_d(position - error)) {
            (Some(a), Some(b)) => (a - b).abs() / 2.0,
            _ => f64::NAN,
        };
        Some((d, spread))
    }

    /// Refines the cell on the ticked, fitted lines.
    pub fn refine(&mut self) {
        let lines: Vec<ObservedLine> = self
            .rows
            .iter()
            .filter(|r| r.checked)
            .filter_map(|row| {
                let (d, error) = self.observed_d(row)?;
                Some(ObservedLine {
                    hkl: row.hkl,
                    d_spacing: d,
                    d_error: error.is_finite().then_some(error),
                })
            })
            .collect();
        self.refinement = if lines.is_empty() {
            None
        } else {
            Some(
                refine_cell(
                    &self.constraints,
                    &self.start_cell,
                    &lines,
                    self.weighting,
                    self.wavelength,
                )
                .map_err(|e| e.to_string()),
            )
        };
    }

    pub fn refined_cell(&self) -> Option<&CellRefinement> {
        self.refinement.as_ref().and_then(|r| r.as_ref().ok())
    }

    /// Weight of a row in the refinement (None if it did not take part).
    fn weight(&self, row: &FitRow) -> Option<f64> {
        let refinement = self.refined_cell()?;
        let (d, _) = self.observed_d(row)?;
        row.checked
            .then(|| {
                refinement
                    .lines
                    .iter()
                    .find(|l| l.hkl == row.hkl && l.d_observed == d)
            })
            .flatten()
            .map(|l| l.weight)
    }

    /// Calculated position of a row for `cell` (profile axis).
    pub fn calculated_on(&self, row: &FitRow, cell: &UnitCell) -> Option<f64> {
        let d = cell.d_spacing(row.hkl).ok()?;
        convert(d, Axis::DSpacing, self.axis, self.wavelength).ok()
    }

    /// The refined cell as two tab-separated lines, in plain ASCII: the free parameters and the
    /// volume with their errors (1σ), full precision. `None` without a refined cell.
    pub fn cell_text(&self) -> Option<String> {
        let refinement = self.refined_cell()?;
        let mut header = Vec::new();
        let mut values = Vec::new();
        for parameter in CellParameter::ALL {
            if !self.constraints.is_free(parameter) {
                continue;
            }
            header.push(format!("{} ({})", parameter.label(), parameter.unit()));
            header.push(format!("σ {}", parameter.label()));
            values.push(refinement.cell.get(parameter));
            values.push(refinement.error(parameter));
        }
        header.extend(["V (Å³)".to_owned(), "σ V".to_owned()]);
        values.extend([refinement.cell.volume(), refinement.volume_error]);
        let values: Vec<String> = values.iter().map(|v| format!("{v}")).collect();
        Some(ringo_io::to_ascii(&format!(
            "{}\n{}",
            header.join("\t"),
            values.join("\t")
        )))
    }

    /// The fitted lines as a table, header row first (`separator`: the field separator it will
    /// be written with, removed from the labels). Lines that were not fitted are left out.
    pub fn table(&self, cell: &UnitCell, separator: char) -> Vec<Vec<String>> {
        let unit = self.axis.label();
        let mut table = vec![
            [
                "Checked",
                "hkl",
                &format!("Calculated {unit}"),
                &format!("Observed {unit}"),
                "Error (1 sigma)",
                "Observed - calculated",
                "FWHM",
                "Area",
                "Weight",
                "Relative residual (%)",
            ]
            .map(str::to_owned)
            .to_vec(),
        ];
        let number = |v: Option<f64>| v.map_or_else(String::new, |v| format!("{v}"));
        for row in &self.rows {
            let Some(fit) = row.fitted() else {
                continue;
            };
            let fit = Some(fit);
            let calculated = self.calculated_on(row, cell);
            let observed = fit.map(|f| f.peak.position());
            table.push(vec![
                row.checked.to_string(),
                row.label.replace(separator, " "),
                number(calculated),
                number(observed),
                number(fit.map(FittedPeak::position_error)),
                number(observed.zip(calculated).map(|(o, c)| o - c)),
                number(fit.map(|f| f.peak.fwhm())),
                number(fit.map(|f| f.peak.area())),
                number(self.weight(row)),
                number(fit.map(|f| 100.0 * f.relative_residual)),
            ]);
        }
        table
    }
}

/// A fit running on a background thread.
#[derive(Default)]
pub struct FitJob {
    receiver: Option<mpsc::Receiver<FitSession>>,
}

impl FitJob {
    pub fn is_running(&self) -> bool {
        self.receiver.is_some()
    }

    pub fn start(&mut self, ctx: &egui::Context, input: FitInput) {
        let (sender, receiver) = mpsc::channel();
        let ctx = ctx.clone();
        std::thread::spawn(move || {
            let _ = sender.send(run_fit(input));
            ctx.request_repaint();
        });
        self.receiver = Some(receiver);
    }

    pub fn poll(&mut self) -> Option<FitSession> {
        let result = self.receiver.as_ref()?.try_recv();
        match result {
            Ok(session) => {
                self.receiver = None;
                Some(session)
            }
            Err(mpsc::TryRecvError::Empty) => None,
            Err(mpsc::TryRecvError::Disconnected) => {
                self.receiver = None;
                None
            }
        }
    }
}

/// What the user asked for in the fit panel.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FitAction {
    Fit,
    /// A line was ticked or unticked (`row` `None`: every line at once).
    Check {
        row: Option<usize>,
        checked: bool,
    },
    /// The weighting changed: refine again.
    Reweighted,
    ApplyCell,
    /// Copy the refined cell and its errors.
    CopyCell,
    Copy,
    Export,
    /// Fit the active crystal on the ticked profiles.
    FitSeries,
    CancelSeries,
    ShowSeries,
}

/// State of the jobs and of the selection, for the settings row.
pub struct PanelState<'a> {
    /// Axis of the selected profile.
    pub axis: Axis,
    /// A single fit or a series is running.
    pub running: bool,
    /// Why the selected profile cannot be fitted.
    pub can_fit: Option<&'a str>,
    /// Why the series cannot be fitted.
    pub can_fit_series: Option<&'a str>,
    /// Profiles done and total of the running series.
    pub series_progress: Option<(usize, usize)>,
    /// A series has results.
    pub has_series: bool,
}

/// Settings row, table and refined cell. `cell` is the current cell of the crystal (for the
/// calculated positions).
pub fn fit_panel(
    ui: &mut egui::Ui,
    settings: &mut FitSettings,
    session: Option<&FitSession>,
    cell: Option<&UnitCell>,
    state: &PanelState,
) -> Option<FitAction> {
    let PanelState {
        axis,
        running,
        can_fit,
        ..
    } = *state;
    let mut action = None;
    ui.horizontal_wrapped(|ui| {
        let fit = ui
            .add_enabled(
                can_fit.is_none() && !running,
                egui::Button::new(if running && state.series_progress.is_none() {
                    "Fitting…"
                } else {
                    "Fit peaks"
                })
                .shortcut_text(ui.ctx().format_shortcut(&FIT)),
            )
            .on_hover_text("Fit the ticked lines of the active crystal, then refine its cell");
        if let Some(reason) = can_fit {
            fit.on_disabled_hover_text(reason);
        } else if fit.clicked() {
            action = Some(FitAction::Fit);
        }
        ui.separator();
        let label = ui.label("Profile").id;
        egui::ComboBox::from_id_salt("peak_shape")
            .selected_text(settings.shape.name())
            .show_ui(ui, |ui| {
                for shape in PeakShape::ALL {
                    ui.selectable_value(&mut settings.shape, shape, shape.name());
                }
            })
            .response
            .labelled_by(label);
        let label = ui.label("Background").id;
        egui::ComboBox::from_id_salt("background")
            .selected_text(match settings.background {
                BackgroundKind::Constant => "constant",
                BackgroundKind::Linear => "linear",
            })
            .show_ui(ui, |ui| {
                ui.selectable_value(&mut settings.background, BackgroundKind::Linear, "linear");
                ui.selectable_value(
                    &mut settings.background,
                    BackgroundKind::Constant,
                    "constant",
                );
            })
            .response
            .labelled_by(label);
        let i = axis_index(axis);
        let unit = axis_unit(axis);
        let label = ui.label("Search range ±").id;
        let speed = settings.search_ranges[i] * 0.01;
        ui.add(
            egui::DragValue::new(&mut settings.search_ranges[i])
                .speed(speed)
                .range(1e-6..=f64::INFINITY)
                .suffix(unit),
        )
        .labelled_by(label)
        .on_hover_text("Fit window around each calculated position");
        ui.checkbox(&mut settings.use_initial_fwhm, "Initial FWHM")
            .on_hover_text("Otherwise half the search range");
        if settings.use_initial_fwhm {
            let speed = settings.initial_fwhms[i] * 0.01;
            ui.add(
                egui::DragValue::new(&mut settings.initial_fwhms[i])
                    .speed(speed)
                    .range(1e-6..=f64::INFINITY)
                    .suffix(unit),
            );
        }
        ui.checkbox(&mut settings.decomposition, "Decomposition")
            .on_hover_text("Fit lines with overlapping windows together");
        ui.separator();
        let before = settings.weighting;
        let label = ui.label("Cell weights").id;
        egui::ComboBox::from_id_salt("weighting")
            .selected_text(settings.weighting.label())
            .show_ui(ui, |ui| {
                for weighting in RefinementWeighting::ALL {
                    ui.selectable_value(&mut settings.weighting, weighting, weighting.label());
                }
            })
            .response
            .labelled_by(label)
            .on_hover_text("Weights of the lines in the cell refinement (on 1/d²)");
        if settings.weighting != before {
            action = Some(FitAction::Reweighted);
        }
    });
    ui.horizontal_wrapped(|ui| {
        if let Some(a) = series_controls(ui, settings, state) {
            action = Some(a);
        }
    });
    ui.separator();
    let Some(session) = session else {
        ui.weak("Select a profile and an active crystal, then Fit peaks.");
        return action;
    };
    let cell = cell.copied().unwrap_or(session.start_cell);
    ui.horizontal_top(|ui| {
        ui.vertical(|ui| {
            ui.set_max_width((ui.available_width() - 250.0).max(300.0));
            if let Some((row, checked)) = lines_table(ui, session, &cell) {
                action = Some(FitAction::Check { row, checked });
            }
        });
        ui.separator();
        ui.vertical(|ui| {
            if let Some(a) = refinement_summary(ui, session) {
                action = Some(a);
            }
        });
    });
    action
}

/// Series button, chaining and progress (second row of the settings, below the fit controls).
fn series_controls(
    ui: &mut egui::Ui,
    settings: &mut FitSettings,
    state: &PanelState,
) -> Option<FitAction> {
    let mut action = None;
    if let Some((done, total)) = state.series_progress {
        ui.add(
            egui::ProgressBar::new(done as f32 / total.max(1) as f32)
                .desired_width(160.0)
                .text(format!("{done} / {total} profiles")),
        );
        if ui.button("Cancel").clicked() {
            action = Some(FitAction::CancelSeries);
        }
    } else {
        let button = ui
            .add_enabled(
                state.can_fit_series.is_none() && !state.running,
                egui::Button::new("Fit series"),
            )
            .on_hover_text(
                "Fit the active crystal on the ticked profiles, in list order, starting from \
                 its cell: set it on the first ticked profile. Untick profiles to leave them \
                 out, or to start further down the list",
            );
        if let Some(reason) = state.can_fit_series {
            button.on_disabled_hover_text(reason);
        } else if button.clicked() {
            action = Some(FitAction::FitSeries);
        }
        egui::ComboBox::from_id_salt("chaining")
            .selected_text(settings.chaining.label())
            .show_ui(ui, |ui| {
                for chaining in Chaining::ALL {
                    ui.selectable_value(&mut settings.chaining, chaining, chaining.label())
                        .on_hover_text(chaining.description());
                }
            })
            .response
            .on_hover_text(settings.chaining.description());
    }
    if ui
        .add_enabled(state.has_series, egui::Button::new("Series…"))
        .on_hover_text("Results along the series: map, cell and lines against the profile number")
        .clicked()
    {
        action = Some(FitAction::ShowSeries);
    }
    action
}

pub const FIT: egui::KeyboardShortcut =
    egui::KeyboardShortcut::new(egui::Modifiers::COMMAND, egui::Key::F);

fn axis_unit(axis: Axis) -> &'static str {
    match axis {
        Axis::TwoTheta => " °",
        Axis::DSpacing => " Å",
        Axis::Q => " Å⁻¹",
    }
}

/// The table of lines; returns the box ticked or unticked (`None`: the header box, every line).
fn lines_table(
    ui: &mut egui::Ui,
    session: &FitSession,
    cell: &UnitCell,
) -> Option<(Option<usize>, bool)> {
    let mut toggled = None;
    let decimals = match session.axis {
        Axis::TwoTheta => 4,
        _ => 5,
    };
    let weights: Vec<Option<f64>> = session.rows.iter().map(|r| session.weight(r)).collect();
    let calculated: Vec<Option<f64>> = session
        .rows
        .iter()
        .map(|r| session.calculated_on(r, cell))
        .collect();
    egui::ScrollArea::both()
        .id_salt("fit_table")
        .auto_shrink([false, true])
        .show(ui, |ui| {
            egui::Grid::new("fit_rows")
                .striped(true)
                .spacing([14.0, 3.0])
                .show(ui, |ui| {
                    let checked = session.rows.iter().filter(|r| r.checked).count();
                    let mut all = checked == session.rows.len();
                    let partial = checked > 0 && !all;
                    if ui
                        .add(
                            egui::Checkbox::new(&mut all, RichText::new("hkl").strong())
                                .indeterminate(partial),
                        )
                        .on_hover_text("Use every line, or none")
                        .clicked()
                    {
                        toggled = Some((None, all));
                    }
                    for header in [
                        "Calc",
                        "Obs",
                        "± 1σ",
                        "Obs − calc",
                        "FWHM",
                        "Area",
                        "Weight",
                    ] {
                        ui.label(RichText::new(header).strong());
                    }
                    ui.label(RichText::new("R (%)").strong()).on_hover_text(
                        "Relative residual of the fit window (PDIndexer's): mean of \
                         ((I_calc − I_obs) / I_calc)², in %. Lower is better; compare it \
                         between lines to spot a bad fit",
                    );
                    ui.end_row();
                    for (i, row) in session.rows.iter().enumerate() {
                        let mut checked = row.checked;
                        if ui
                            .checkbox(&mut checked, &row.label)
                            .on_hover_text("Use this line (fit and refinement)")
                            .changed()
                        {
                            toggled = Some((Some(i), checked));
                        }
                        let value = |v: Option<f64>, digits: usize| {
                            v.map_or_else(|| "–".to_owned(), |v| format!("{v:.digits$}"))
                        };
                        ui.label(value(calculated[i], decimals));
                        match &row.fit {
                            Some(Ok(fit)) => {
                                let observed = fit.peak.position();
                                ui.label(format!("{observed:.decimals$}"));
                                ui.label(format!("{:.1e}", fit.position_error()));
                                ui.label(value(calculated[i].map(|c| observed - c), decimals));
                                ui.label(format!("{:.decimals$}", fit.peak.fwhm()));
                                ui.label(significant(fit.peak.area()));
                                ui.label(value(weights[i], 3));
                                ui.label(format!("{:.3}", 100.0 * fit.relative_residual));
                            }
                            Some(Err(error)) => {
                                ui.colored_label(ui.visuals().error_fg_color, "failed")
                                    .on_hover_text(error);
                                for _ in 0..6 {
                                    ui.label("");
                                }
                            }
                            None => {
                                ui.weak(if row.checked { "not fitted" } else { "unused" });
                                for _ in 0..6 {
                                    ui.label("");
                                }
                            }
                        }
                        ui.end_row();
                    }
                });
        });
    toggled
}

fn refinement_summary(ui: &mut egui::Ui, session: &FitSession) -> Option<FitAction> {
    let mut action = None;
    ui.label(RichText::new("Refined cell").strong());
    match &session.refinement {
        None => {
            ui.weak("No fitted line.");
        }
        Some(Err(error)) => {
            ui.colored_label(ui.visuals().error_fg_color, error);
        }
        Some(Ok(refinement)) => {
            egui::Grid::new("refined_cell")
                .spacing([10.0, 2.0])
                .show(ui, |ui| {
                    for parameter in CellParameter::ALL {
                        if !session.constraints.is_free(parameter) {
                            continue;
                        }
                        let digits = if parameter.is_length() { 6 } else { 4 };
                        ui.label(parameter.label());
                        ui.label(format!("{:.digits$}", refinement.cell.get(parameter)));
                        ui.label(format_error(refinement.error(parameter), digits));
                        ui.end_row();
                    }
                    ui.label("V");
                    ui.label(format!("{:.4}", refinement.cell.volume()));
                    ui.label(format_error(refinement.volume_error, 4));
                    ui.end_row();
                });
            ui.weak(format!(
                "{} lines, χ²ᵣ = {:.3e}",
                refinement.lines.len(),
                refinement.reduced_chi2
            ))
            .on_hover_text(
                "Reduced χ² of the cell refinement: weighted Σ (1/d²_obs − 1/d²_calc)² per \
                 degree of freedom (lines minus free cell parameters). It measures how well \
                 one cell places all the lines; its scale depends on the weights, so compare \
                 it between refinements of the same profile",
            );
            if !refinement.undetermined.is_empty() {
                let names: Vec<&str> = refinement.undetermined.iter().map(|p| p.label()).collect();
                ui.colored_label(
                    ui.visuals().warn_fg_color,
                    format!("Not determined by these lines: {}", names.join(", ")),
                );
            }
            ui.horizontal(|ui| {
                if ui
                    .button("Apply to crystal")
                    .on_hover_text("Set the refined cell as the cell of the crystal")
                    .clicked()
                {
                    action = Some(FitAction::ApplyCell);
                }
                if ui
                    .button("Copy fitted cell")
                    .on_hover_text(
                        "Copy the refined parameters and volume with their errors (1σ), \
                         tab-separated",
                    )
                    .clicked()
                {
                    action = Some(FitAction::CopyCell);
                }
            });
        }
    }
    ui.horizontal(|ui| {
        if ui
            .button("Copy")
            .on_hover_text("Copy the table (tab-separated)")
            .clicked()
        {
            action = Some(FitAction::Copy);
        }
        if ui.button("Export CSV…").clicked() {
            action = Some(FitAction::Export);
        }
    });
    action
}

/// About five significant digits, without exponent for usual intensities.
fn significant(value: f64) -> String {
    let magnitude = value.abs().max(1e-300).log10().floor();
    let decimals = (4.0 - magnitude).clamp(0.0, 8.0) as usize;
    format!("{value:.decimals$}")
}

fn format_error(error: f64, digits: usize) -> String {
    if error.is_nan() {
        "± n/a".to_owned()
    } else if error == 0.0 {
        String::new()
    } else {
        format!("± {error:.digits$}")
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ringo_cryst::SpaceGroup;

    #[test]
    fn gold_fit_and_refinement() {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../tests/data/xy/gold_dioptas.xy"
        );
        let profile = ringo_io::read_xy(path).unwrap();
        let group = SpaceGroup::from_symbol("Fm-3m").unwrap();
        let cell = UnitCell::cubic(3.977).unwrap();
        let generator = ringo_cryst::ReflectionGenerator::new(&group).unwrap();
        let lines: Vec<(String, Hkl, f64)> = generator
            .generate(
                &cell,
                ringo_cryst::ReflectionRange::DSpacing { min: 0.5, max: 5.0 },
            )
            .unwrap()
            .iter()
            .map(|l| (l.label(), l.reflections[0].hkl, l.d_spacing))
            .collect();
        let excluded: HashSet<String> = ["511 + 333".to_owned()].into();
        let rows = rows_for_lines(
            &lines,
            &excluded,
            profile.x_range(),
            Axis::TwoTheta,
            profile.wavelength(),
        );
        assert_eq!(rows.len(), 10);
        assert_eq!(rows[0].label, "111");
        assert!(!rows[9].checked);
        let session = run_fit(FitInput {
            profile: 0,
            crystal: 0,
            x: profile.x().to_vec(),
            y: profile.y().to_vec(),
            axis: Axis::TwoTheta,
            wavelength: profile.wavelength(),
            rows,
            settings: FitSettings::default().peak_settings(Axis::TwoTheta),
            start_cell: cell,
            constraints: *group.constraints(),
            weighting: RefinementWeighting::PdIndexer,
        });
        assert_eq!(session.curves.len(), 9);
        assert!(session.rows[9].fit.is_none());
        let refinement = session.refined_cell().unwrap();
        // Same chain as the ringo-cryst test: a = 3.976359 ± 0.000591 Å.
        approx::assert_relative_eq!(refinement.cell.a(), 3.976359, epsilon = 2e-6);
        let table = session.table(&refinement.cell, '\t');
        // Header and the 9 fitted lines: 511 + 333, not fitted, is left out.
        assert_eq!(table.len(), 10);
        assert_eq!(table[1][1], "111");
        assert!(table[1..].iter().all(|row| !row[3].is_empty()));
        assert!(!table.iter().any(|row| row[1] == "511 + 333"));

        let text = session.cell_text().unwrap();
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines[0], "a (A)\tsigma a\tV (A^3)\tsigma V");
        let values: Vec<f64> = lines[1].split('\t').map(|v| v.parse().unwrap()).collect();
        assert_eq!(
            values,
            [
                refinement.cell.a(),
                refinement.error(CellParameter::A),
                refinement.cell.volume(),
                refinement.volume_error
            ]
        );
    }
}
