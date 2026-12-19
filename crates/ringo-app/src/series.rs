//! Series view: results of the sequential analysis along the series of profiles. A 2D map of
//! the intensity against the profile number, the refined cell, volume or one line's position or
//! FWHM against the profile number, a table, and the CSV export.

use eframe::egui::{self, Color32, ColorImage, RichText, TextureHandle, TextureOptions};
use egui_plot::{Line, MarkerShape, Plot, PlotImage, PlotPoint, PlotPoints, Points, VLine};
use ringo_core::axis::convert;
use ringo_core::{Axis, Profile};
use ringo_cryst::{CellConstraints, CellParameter};

use crate::batch::{BatchEntry, BatchRun};
use crate::fitting::FitSession;
use crate::plot::{dioptas_mouse, view_gestures, view_limit};

/// What is drawn against the profile number.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Quantity {
    Cell(CellParameter),
    Volume,
    /// Position of the chosen line (profile axis).
    Position,
    /// FWHM of the chosen line (profile axis).
    Fwhm,
}

impl Quantity {
    pub fn label(self) -> String {
        match self {
            Self::Cell(parameter) => format!("{} ({})", parameter.label(), parameter.unit()),
            Self::Volume => "V (Å³)".to_owned(),
            Self::Position => "Line position".to_owned(),
            Self::Fwhm => "Line FWHM".to_owned(),
        }
    }

    fn needs_line(self) -> bool {
        matches!(self, Self::Position | Self::Fwhm)
    }
}

/// Value and one-σ error of `quantity` for one fit (None if it was not obtained).
pub fn value(session: &FitSession, quantity: Quantity, line: Option<&str>) -> Option<(f64, f64)> {
    match quantity {
        Quantity::Cell(parameter) => {
            let refinement = session.refined_cell()?;
            Some((refinement.cell.get(parameter), refinement.error(parameter)))
        }
        Quantity::Volume => {
            let refinement = session.refined_cell()?;
            Some((refinement.cell.volume(), refinement.volume_error))
        }
        Quantity::Position | Quantity::Fwhm => {
            let line = line?;
            let fit = session
                .rows
                .iter()
                .find(|r| r.checked && r.label == line)?
                .fitted()?;
            Some(if quantity == Quantity::Position {
                (fit.peak.position(), fit.position_error())
            } else {
                // The FWHM is the third parameter of every shape.
                (
                    fit.peak.fwhm(),
                    fit.errors.get(2).copied().unwrap_or(f64::NAN),
                )
            })
        }
    }
}

/// Constraints of the crystal of the series (from any successful fit).
fn constraints(batch: &BatchRun) -> Option<CellConstraints> {
    batch
        .entries
        .iter()
        .flatten()
        .find_map(|e| e.session().map(|s| s.constraints))
}

/// Labels of the fitted lines of the series, in order of their first appearance by position.
pub fn line_labels(batch: &BatchRun) -> Vec<String> {
    let mut labels: Vec<(String, f64)> = Vec::new();
    for session in batch
        .entries
        .iter()
        .flatten()
        .filter_map(BatchEntry::session)
    {
        for row in &session.rows {
            if row.fitted().is_some() && !labels.iter().any(|(l, _)| *l == row.label) {
                let d = session.observed_d(row).map_or(0.0, |(d, _)| d);
                labels.push((row.label.clone(), d));
            }
        }
    }
    // Largest d-spacing first, the order of the lines on a 2θ or q axis.
    labels.sort_by(|a, b| b.1.total_cmp(&a.1));
    labels.into_iter().map(|(l, _)| l).collect()
}

fn entry_status(entry: Option<&BatchEntry>) -> String {
    match entry {
        None => "not fitted".to_owned(),
        Some(entry) => match &entry.result {
            Err(e) => format!("failed: {e}"),
            Ok(session) => match &session.refinement {
                Some(Ok(_)) => "ok".to_owned(),
                Some(Err(e)) => format!("refinement failed: {e}"),
                None => "no fitted line".to_owned(),
            },
        },
    }
}

/// The series as a table: one row per profile; cell, volume, then position, its error and FWHM
/// of every line (profile axis units).
pub fn series_table(batch: &BatchRun, names: &[String]) -> Vec<Vec<String>> {
    let parameters = constraints(batch).map_or_else(Vec::new, |c| c.free_parameters());
    let labels = line_labels(batch);
    let mut header: Vec<String> = ["#", "Profile", "Status", "Axis"]
        .map(str::to_owned)
        .to_vec();
    for parameter in &parameters {
        header.push(format!("{} ({})", parameter.label(), parameter.unit()));
        header.push(format!("σ {}", parameter.label()));
    }
    header.extend(
        [
            "V (Å³)",
            "σ V",
            "Lines",
            "Reduced chi2",
            "Start V (Å³)",
            "Fit passes",
        ]
        .map(str::to_owned),
    );
    for label in &labels {
        header.push(format!("{label} position"));
        header.push(format!("{label} σ position"));
        header.push(format!("{label} FWHM"));
    }
    let number = |v: Option<f64>| v.map_or_else(String::new, |v| format!("{v}"));
    let mut table = vec![header];
    for (position, entry) in batch.entries.iter().enumerate() {
        let session = entry.as_ref().and_then(BatchEntry::session);
        let refinement = session.and_then(FitSession::refined_cell);
        let mut row = vec![
            (position + 1).to_string(),
            names.get(position).cloned().unwrap_or_default(),
            entry_status(entry.as_ref()),
            session.map_or_else(String::new, |s| s.axis.label().to_owned()),
        ];
        for &parameter in &parameters {
            row.push(number(refinement.map(|r| r.cell.get(parameter))));
            row.push(number(refinement.map(|r| r.error(parameter))));
        }
        row.push(number(refinement.map(|r| r.cell.volume())));
        row.push(number(refinement.map(|r| r.volume_error)));
        row.push(number(refinement.map(|r| r.lines.len() as f64)));
        row.push(number(refinement.map(|r| r.reduced_chi2)));
        row.push(number(entry.as_ref().map(|e| e.start_cell.volume())));
        row.push(
            entry
                .as_ref()
                .map_or_else(String::new, |e| e.passes.to_string()),
        );
        for label in &labels {
            let position = session.and_then(|s| value(s, Quantity::Position, Some(label)));
            let fwhm = session.and_then(|s| value(s, Quantity::Fwhm, Some(label)));
            row.push(number(position.map(|p| p.0)));
            row.push(number(position.map(|p| p.1)));
            row.push(number(fwhm.map(|f| f.0)));
        }
        table.push(row);
    }
    table
}

/// Intensity map: one row per profile of the series (row 0 = first profile), `columns`
/// columns over the union of the ranges on `axis`, values scaled to 0..=1 (`None`: no data).
#[derive(Debug, Clone, PartialEq)]
pub struct IntensityMap {
    pub x_range: (f64, f64),
    pub columns: usize,
    pub rows: Vec<Vec<Option<f64>>>,
}

/// Profile converted to `axis`, sorted by increasing x (None if it cannot be converted).
fn on_axis(profile: &Profile, axis: Axis) -> Option<Vec<(f64, f64)>> {
    let mut points: Vec<(f64, f64)> = profile
        .x()
        .iter()
        .zip(profile.y())
        .map(|(&x, &y)| {
            convert(x, profile.axis(), axis, profile.wavelength())
                .ok()
                .filter(|x| x.is_finite())
                .map(|x| (x, y))
        })
        .collect::<Option<_>>()?;
    points.sort_by(|a, b| a.0.total_cmp(&b.0));
    Some(points)
}

pub fn intensity_map(
    profiles: &[Option<&Profile>],
    axis: Axis,
    log: bool,
    columns: usize,
) -> Option<IntensityMap> {
    let converted: Vec<Option<Vec<(f64, f64)>>> = profiles
        .iter()
        .map(|p| p.and_then(|p| on_axis(p, axis)).filter(|p| p.len() >= 2))
        .collect();
    let mut low = f64::INFINITY;
    let mut high = f64::NEG_INFINITY;
    let (mut y_min, mut y_max) = (f64::INFINITY, f64::NEG_INFINITY);
    for points in converted.iter().flatten() {
        low = low.min(points[0].0);
        high = high.max(points[points.len() - 1].0);
        for &(_, y) in points {
            y_min = y_min.min(y);
            y_max = y_max.max(y);
        }
    }
    if low.partial_cmp(&high) != Some(std::cmp::Ordering::Less) || columns < 2 {
        return None;
    }
    let span = (y_max - y_min).max(f64::MIN_POSITIVE);
    let scale = |y: f64| {
        let t = ((y - y_min) / span).clamp(0.0, 1.0);
        // Log-like scale that copes with zero and negative intensities.
        if log {
            (1.0 + 999.0 * t).log10() / 3.0
        } else {
            t
        }
    };
    let step = (high - low) / (columns - 1) as f64;
    let rows = converted
        .iter()
        .map(|points| {
            (0..columns)
                .map(|column| {
                    let points = points.as_ref()?;
                    let x = low + step * column as f64;
                    let i = points.partition_point(|p| p.0 < x);
                    if i == 0 || i == points.len() {
                        return (x == points[i.min(points.len() - 1)].0)
                            .then(|| scale(points[i.min(points.len() - 1)].1));
                    }
                    let (x0, y0) = points[i - 1];
                    let (x1, y1) = points[i];
                    let y = if x1 > x0 {
                        y0 + (y1 - y0) * (x - x0) / (x1 - x0)
                    } else {
                        y0
                    };
                    Some(scale(y))
                })
                .collect()
        })
        .collect();
    Some(IntensityMap {
        x_range: (low, high),
        columns,
        rows,
    })
}

/// Viridis, sampled at nine points.
const VIRIDIS: [[u8; 3]; 9] = [
    [68, 1, 84],
    [71, 44, 122],
    [59, 81, 139],
    [44, 113, 142],
    [33, 144, 141],
    [39, 173, 129],
    [92, 200, 99],
    [170, 220, 50],
    [253, 231, 37],
];

pub fn colormap(t: f64) -> Color32 {
    let t = t.clamp(0.0, 1.0) * (VIRIDIS.len() - 1) as f64;
    let i = (t.floor() as usize).min(VIRIDIS.len() - 2);
    let f = t - i as f64;
    let channel = |c: usize| {
        let (a, b) = (f64::from(VIRIDIS[i][c]), f64::from(VIRIDIS[i + 1][c]));
        (a + (b - a) * f).round() as u8
    };
    Color32::from_rgb(channel(0), channel(1), channel(2))
}

fn map_image(map: &IntensityMap) -> ColorImage {
    // Image row 0 is drawn at the top: last profile first.
    let pixels = map
        .rows
        .iter()
        .rev()
        .flat_map(|row| row.iter().map(|v| v.map_or(Color32::TRANSPARENT, colormap)))
        .collect();
    ColorImage::new([map.columns, map.rows.len()], pixels)
}

/// What the user asked for in the series window.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SeriesAction {
    /// Select this profile of the session.
    Select(usize),
    Export,
}

#[derive(Debug, Clone, PartialEq)]
struct MapKey {
    axis: Axis,
    log: bool,
    profiles: Vec<Option<(String, usize)>>,
}

/// The series window and its settings.
pub struct SeriesWindow {
    pub open: bool,
    pub quantity: Quantity,
    pub line: Option<String>,
    pub log_map: bool,
    pub show_positions: bool,
    map: Option<(MapKey, TextureHandle, (f64, f64))>,
    /// Re-fit the view of the map / of the quantity plot at the next frame.
    reset_map: bool,
    reset_quantity: bool,
    /// Quantity and line drawn at the previous frame (a change re-fits the view).
    drawn: Option<(Quantity, Option<String>)>,
}

impl Default for SeriesWindow {
    fn default() -> Self {
        Self {
            open: false,
            quantity: Quantity::Volume,
            line: None,
            log_map: true,
            show_positions: true,
            map: None,
            reset_map: false,
            reset_quantity: false,
            drawn: None,
        }
    }
}

/// Columns of the intensity map.
const MAP_COLUMNS: usize = 1500;

impl SeriesWindow {
    /// `profiles`: the profiles of the session; `axis`: the axis of the main plot.
    pub fn show(
        &mut self,
        ctx: &egui::Context,
        batch: Option<&BatchRun>,
        profiles: &[&Profile],
        axis: Axis,
        selected: Option<usize>,
    ) -> Option<SeriesAction> {
        let mut action = None;
        let mut open = self.open;
        egui::Window::new("Series")
            .title_frame(crate::app::window_title_frame(ctx))
            .open(&mut open)
            .default_size([900.0, 640.0])
            .resizable(true)
            .show(ctx, |ui| {
                let Some(batch) = batch else {
                    ui.weak("No series yet: Fit series in the fit panel.");
                    return;
                };
                action = self.contents(ui, batch, profiles, axis, selected);
            });
        self.open = open;
        action
    }

    fn contents(
        &mut self,
        ui: &mut egui::Ui,
        batch: &BatchRun,
        profiles: &[&Profile],
        axis: Axis,
        selected: Option<usize>,
    ) -> Option<SeriesAction> {
        let mut action = None;
        let series: Vec<Option<&Profile>> = batch
            .profiles
            .iter()
            .map(|&i| profiles.get(i).copied())
            .collect();
        let names: Vec<String> = series
            .iter()
            .map(|p| p.map_or_else(String::new, |p| p.name().to_owned()))
            .collect();
        let selected_rank = selected.and_then(|s| batch.profiles.iter().position(|&p| p == s));
        let labels = line_labels(batch);
        if self.line.as_ref().is_none_or(|l| !labels.contains(l)) {
            self.line = labels.first().cloned();
        }
        let free = constraints(batch).map_or_else(Vec::new, |c| c.free_parameters());

        ui.horizontal_wrapped(|ui| {
            ui.label(format!(
                "{} / {} profiles fitted ({}){}",
                batch.done(),
                batch.total,
                batch.chaining.label(),
                if batch.cancelled { ", cancelled" } else { "" }
            ));
            ui.separator();
            let label = ui.label("Plot").id;
            egui::ComboBox::from_id_salt("series_quantity")
                .selected_text(self.quantity.label())
                .show_ui(ui, |ui| {
                    for parameter in &free {
                        let quantity = Quantity::Cell(*parameter);
                        ui.selectable_value(&mut self.quantity, quantity, quantity.label());
                    }
                    for quantity in [Quantity::Volume, Quantity::Position, Quantity::Fwhm] {
                        ui.selectable_value(&mut self.quantity, quantity, quantity.label());
                    }
                })
                .response
                .labelled_by(label);
            if self.quantity.needs_line() {
                let label = ui.label("of").id;
                egui::ComboBox::from_id_salt("series_line")
                    .selected_text(self.line.clone().unwrap_or_else(|| "–".to_owned()))
                    .show_ui(ui, |ui| {
                        for line in &labels {
                            ui.selectable_value(&mut self.line, Some(line.clone()), line);
                        }
                    })
                    .response
                    .labelled_by(label);
            }
            ui.separator();
            ui.checkbox(&mut self.log_map, "Log map")
                .on_hover_text("Logarithmic colour scale of the map");
            ui.checkbox(&mut self.show_positions, "Fitted positions")
                .on_hover_text("Mark the fitted line positions on the map");
            ui.separator();
            if ui
                .button("Export CSV…")
                .on_hover_text("Cell, volume, positions and FWHMs of every profile")
                .clicked()
            {
                action = Some(SeriesAction::Export);
            }
        });
        ui.separator();
        // Plots above, table below; the divider between them can be dragged.
        let default_height = ((ui.available_height() - 200.0) / 2.0).max(160.0) + 8.0;
        egui::Panel::top("series_plots")
            .resizable(true)
            .default_size(default_height)
            .size_range(120.0..=(ui.available_height() - 80.0).max(121.0))
            .show(ui, |ui| {
                // The panel keeps the size of its contents from one frame to the next: fill it
                // exactly, or it shrinks a little more every frame after a drag.
                let full = ui.available_height();
                ui.set_min_height(full);
                let height = (full - 8.0).max(100.0);
                ui.columns(2, |columns| {
                    if let Some(rank) =
                        self.map_plot(&mut columns[0], batch, &series, axis, selected_rank, height)
                    {
                        action = batch.profiles.get(rank).map(|&p| SeriesAction::Select(p));
                    }
                    if let Some(rank) =
                        self.quantity_plot(&mut columns[1], batch, selected_rank, height)
                    {
                        action = batch.profiles.get(rank).map(|&p| SeriesAction::Select(p));
                    }
                });
            });
        if let Some(rank) = series_grid(ui, batch, &names, &free, selected_rank) {
            action = batch.profiles.get(rank).map(|&p| SeriesAction::Select(p));
        }
        action
    }

    /// Intensity map; returns the rank clicked.
    fn map_plot(
        &mut self,
        ui: &mut egui::Ui,
        batch: &BatchRun,
        series: &[Option<&Profile>],
        axis: Axis,
        selected: Option<usize>,
        height: f32,
    ) -> Option<usize> {
        let key = MapKey {
            axis,
            log: self.log_map,
            profiles: series
                .iter()
                .map(|p| p.map(|p| (p.name().to_owned(), p.len())))
                .collect(),
        };
        if self.map.as_ref().is_none_or(|(k, _, _)| *k != key) {
            self.map = intensity_map(series, axis, self.log_map, MAP_COLUMNS).map(|map| {
                let texture =
                    ui.ctx()
                        .load_texture("series_map", map_image(&map), TextureOptions::NEAREST);
                (key, texture, map.x_range)
            });
            self.reset_map = true;
        }
        let Some((_, texture, (low, high))) = &self.map else {
            ui.weak("No profile of the series can be drawn on this axis.");
            return None;
        };
        let count = series.len() as f64;
        let mut positions = Vec::new();
        if self.show_positions {
            for (rank, entry) in batch.entries.iter().enumerate() {
                let Some(session) = entry.as_ref().and_then(BatchEntry::session) else {
                    continue;
                };
                for row in session.rows.iter().filter(|r| r.checked) {
                    if let Some(fit) = row.fitted()
                        && let Ok(x) =
                            convert(fit.peak.position(), session.axis, axis, session.wavelength)
                    {
                        positions.push([x, rank as f64 + 1.0]);
                    }
                }
            }
        }
        let mut clicked = None;
        let reset = std::mem::take(&mut self.reset_map);
        let limit = view_limit([*low, 0.5], [*high, count + 0.5]);
        let mut plot = dioptas_mouse(Plot::new("series_map_plot"))
            .height(height)
            .x_axis_label(axis.label())
            .y_axis_label("Profile #");
        if reset {
            plot = plot.reset();
        }
        let reset_requested = plot
            .show(ui, |plot_ui| {
                plot_ui.image(PlotImage::new(
                    "map",
                    texture.id(),
                    PlotPoint::new((low + high) / 2.0, (count + 1.0) / 2.0),
                    [(high - low) as f32, count as f32],
                ));
                if !positions.is_empty() {
                    plot_ui.points(
                        Points::new("fitted positions", PlotPoints::new(positions))
                            .shape(MarkerShape::Circle)
                            .radius(1.5)
                            .color(Color32::from_rgb(255, 120, 60)),
                    );
                }
                if let Some(rank) = selected {
                    plot_ui.hline(
                        egui_plot::HLine::new("selected", rank as f64 + 1.0)
                            .color(Color32::WHITE)
                            .width(1.0),
                    );
                }
                if plot_ui.response().clicked()
                    && let Some(point) = plot_ui.pointer_coordinate()
                {
                    clicked = rank_at(point.y, series.len());
                }
                view_gestures(plot_ui, limit, reset)
            })
            .inner;
        self.reset_map |= reset_requested;
        clicked
    }

    /// Chosen quantity against the profile number; returns the rank clicked.
    fn quantity_plot(
        &mut self,
        ui: &mut egui::Ui,
        batch: &BatchRun,
        selected: Option<usize>,
        height: f32,
    ) -> Option<usize> {
        let values: Vec<(f64, f64, f64)> = batch
            .entries
            .iter()
            .enumerate()
            .filter_map(|(rank, entry)| {
                let session = entry.as_ref()?.session()?;
                let (v, e) = value(session, self.quantity, self.line.as_deref())?;
                Some((rank as f64 + 1.0, v, e))
            })
            .collect();
        let color = ui.visuals().hyperlink_color;
        let mut clicked = None;
        let name = match (self.quantity.needs_line(), &self.line) {
            (true, Some(line)) => format!("{} {line}", self.quantity.label()),
            _ => self.quantity.label(),
        };
        let drawn = Some((self.quantity, self.line.clone()));
        if self.drawn != drawn {
            self.drawn = drawn;
            self.reset_quantity = true;
        }
        let reset = std::mem::take(&mut self.reset_quantity);
        let (mut min, mut max) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for &(x, v, e) in &values {
            let e = if e.is_finite() { e } else { 0.0 };
            min = [min[0].min(x), min[1].min(v - e)];
            max = [max[0].max(x), max[1].max(v + e)];
        }
        let limit = view_limit(min, max);
        let mut plot = dioptas_mouse(Plot::new("series_quantity_plot"))
            .height(height)
            .x_axis_label("Profile #")
            .y_axis_label(name.clone());
        if reset {
            plot = plot.reset();
        }
        let reset_requested = plot
            .show(ui, |plot_ui| {
                let points: Vec<[f64; 2]> = values.iter().map(|&(x, v, _)| [x, v]).collect();
                for &(x, v, e) in &values {
                    if e.is_finite() && e > 0.0 {
                        plot_ui.line(
                            Line::new("σ", PlotPoints::new(vec![[x, v - e], [x, v + e]]))
                                .color(color.gamma_multiply(0.6))
                                .allow_hover(false),
                        );
                    }
                }
                plot_ui.line(Line::new(name.clone(), PlotPoints::new(points.clone())).color(color));
                plot_ui.points(
                    Points::new(name, PlotPoints::new(points))
                        .shape(MarkerShape::Circle)
                        .radius(3.0)
                        .filled(true)
                        .color(color),
                );
                if let Some(rank) = selected {
                    plot_ui.vline(
                        VLine::new("selected", rank as f64 + 1.0)
                            .color(ui_gray())
                            .width(1.0),
                    );
                }
                if plot_ui.response().clicked()
                    && let Some(point) = plot_ui.pointer_coordinate()
                {
                    clicked = rank_at(point.x, batch.total);
                }
                view_gestures(plot_ui, limit, reset)
            })
            .inner;
        self.reset_quantity |= reset_requested;
        clicked
    }
}

fn ui_gray() -> Color32 {
    Color32::from_gray(140)
}

/// Rank (0-based) of the profile number nearest to `coordinate` (1-based).
fn rank_at(coordinate: f64, count: usize) -> Option<usize> {
    let rank = coordinate.round() - 1.0;
    (rank >= 0.0 && rank < count as f64).then_some(rank as usize)
}

/// Table of the series; returns the rank clicked.
fn series_grid(
    ui: &mut egui::Ui,
    batch: &BatchRun,
    names: &[String],
    free: &[CellParameter],
    selected: Option<usize>,
) -> Option<usize> {
    let mut clicked = None;
    egui::ScrollArea::both()
        .id_salt("series_table")
        .auto_shrink([false, false])
        .show(ui, |ui| {
            egui::Grid::new("series_rows")
                .striped(true)
                .spacing([14.0, 3.0])
                .show(ui, |ui| {
                    ui.label(RichText::new("#").strong());
                    ui.label(RichText::new("Profile").strong());
                    for parameter in free {
                        ui.label(
                            RichText::new(format!("{} ({})", parameter.label(), parameter.unit()))
                                .strong(),
                        );
                    }
                    ui.label(RichText::new("V (Å³)").strong());
                    ui.label(RichText::new("Lines").strong());
                    ui.label(RichText::new("χ²ᵣ").strong());
                    ui.end_row();
                    for (rank, entry) in batch.entries.iter().enumerate() {
                        ui.label((rank + 1).to_string());
                        let name = names.get(rank).map_or("", String::as_str);
                        if ui.selectable_label(selected == Some(rank), name).clicked() {
                            clicked = Some(rank);
                        }
                        let refinement = entry
                            .as_ref()
                            .and_then(BatchEntry::session)
                            .and_then(FitSession::refined_cell);
                        let Some(refinement) = refinement else {
                            let status = entry_status(entry.as_ref());
                            let text = if entry.is_some() {
                                RichText::new(&status).color(ui.visuals().warn_fg_color)
                            } else {
                                RichText::new(&status).weak()
                            };
                            ui.label(text);
                            ui.end_row();
                            continue;
                        };
                        for &parameter in free {
                            let digits = if parameter.is_length() { 5 } else { 3 };
                            ui.label(with_error(
                                refinement.cell.get(parameter),
                                refinement.error(parameter),
                                digits,
                            ));
                        }
                        ui.label(with_error(
                            refinement.cell.volume(),
                            refinement.volume_error,
                            3,
                        ));
                        ui.label(refinement.lines.len().to_string());
                        ui.label(format!("{:.2e}", refinement.reduced_chi2));
                        ui.end_row();
                    }
                });
        });
    clicked
}

fn with_error(value: f64, error: f64, digits: usize) -> String {
    if error.is_finite() && error > 0.0 {
        format!("{value:.digits$} ± {error:.digits$}")
    } else {
        format!("{value:.digits$}")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn profile(axis: Axis, x: Vec<f64>, y: Vec<f64>) -> Profile {
        Profile::new("p", axis, x, y, None)
            .unwrap()
            .with_wavelength(0.4)
            .unwrap()
    }

    #[test]
    fn map_interpolates_on_the_common_range() {
        let a = profile(Axis::TwoTheta, vec![10.0, 12.0], vec![0.0, 2.0]);
        let b = profile(Axis::TwoTheta, vec![11.0, 13.0], vec![4.0, 4.0]);
        let map = intensity_map(&[Some(&a), Some(&b), None], Axis::TwoTheta, false, 7).unwrap();
        assert_eq!(map.x_range, (10.0, 13.0));
        assert_eq!(map.rows.len(), 3);
        // Columns at 10, 10.5, … 13; intensities scaled by the overall 0..4.
        let row: Vec<Option<f64>> = map.rows[0].clone();
        assert_eq!(row[0], Some(0.0));
        approx::assert_relative_eq!(row[2].unwrap(), 0.25);
        assert_eq!(row[4], Some(0.5));
        assert_eq!(row[5], None);
        assert_eq!(map.rows[1][1], None);
        assert_eq!(map.rows[1][6], Some(1.0));
        assert!(map.rows[2].iter().all(Option::is_none));
        // Log scale keeps 0 and 1 and lifts the rest.
        let log = intensity_map(&[Some(&a)], Axis::TwoTheta, true, 7).unwrap();
        assert_eq!(log.rows[0][0], Some(0.0));
        approx::assert_relative_eq!(log.rows[0][6].unwrap(), 1.0);
        assert!(log.rows[0][2].unwrap() > 0.5);
    }

    #[test]
    fn map_on_another_axis_is_sorted() {
        // 2θ profile drawn on d: decreasing d after conversion, sorted back.
        let a = profile(Axis::TwoTheta, vec![10.0, 11.0, 12.0], vec![1.0, 2.0, 3.0]);
        let map = intensity_map(&[Some(&a)], Axis::DSpacing, false, 3).unwrap();
        let d = |t: f64| 0.4 / (2.0 * (t.to_radians() / 2.0).sin());
        approx::assert_relative_eq!(map.x_range.0, d(12.0), epsilon = 1e-12);
        approx::assert_relative_eq!(map.x_range.1, d(10.0), epsilon = 1e-12);
        assert_eq!(map.rows[0][0], Some(1.0));
        assert_eq!(map.rows[0][2], Some(0.0));
    }

    #[test]
    fn colormap_ends() {
        assert_eq!(colormap(0.0), Color32::from_rgb(68, 1, 84));
        assert_eq!(colormap(1.0), Color32::from_rgb(253, 231, 37));
        assert_eq!(colormap(2.0), colormap(1.0));
    }

    #[test]
    fn rank_from_coordinate() {
        assert_eq!(rank_at(1.2, 3), Some(0));
        assert_eq!(rank_at(2.6, 3), Some(2));
        assert_eq!(rank_at(0.4, 3), None);
        assert_eq!(rank_at(3.6, 3), None);
    }
}
