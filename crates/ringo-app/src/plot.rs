//! Profile plot: several profiles with vertical offset, linear or log intensity, on 2θ, d or q,
//! and the lines of the session crystals as bars along the bottom edge.
//!
//! The data preparation ([`series_points`], [`cursor_readout`]) is pure and unit-tested; the
//! drawing itself is a thin layer over `egui_plot`.

use eframe::egui::{self, Color32};
use egui_plot::{Line, Plot, PlotBounds, PlotPoints, PlotTransform};
use ringo_core::axis::convert;
use ringo_core::{Axis, AxisError, Profile};

use crate::crystals::CrystalLine;
use crate::fitting::FitCurve;

/// Position of the residual curve: its zero sits this fraction of the largest intensity below
/// the profile's zero (linear scale only).
const RESIDUAL_OFFSET: f64 = 0.08;

/// Height of a 100 % line bar, as a fraction of the plot height.
const BAR_HEIGHT: f32 = 0.22;
/// Smallest bar height relative to a 100 % bar, so that weak lines stay visible.
const BAR_MIN: f32 = 0.06;
/// Bar height for crystals without atoms (no intensities), or when the calculated intensities
/// are not used, relative to a 100 % bar.
const BAR_UNKNOWN: f32 = 0.5;
/// Opacity of the part of a full-height line above its bar.
const FULL_HEIGHT_ALPHA: f32 = 0.35;
/// How close (screen points) the pointer must be to a bar to hover or grab it.
const GRAB_DISTANCE: f32 = 5.0;

/// Categorical colours assigned to profiles in loading order, readable on light and dark
/// backgrounds.
pub const PALETTE: [Color32; 8] = [
    Color32::from_rgb(0x3b, 0x82, 0xf6),
    Color32::from_rgb(0xef, 0x44, 0x44),
    Color32::from_rgb(0x22, 0xc5, 0x5e),
    Color32::from_rgb(0xf9, 0x73, 0x16),
    Color32::from_rgb(0xa8, 0x55, 0xf7),
    Color32::from_rgb(0x06, 0xb6, 0xd4),
    Color32::from_rgb(0xea, 0xb3, 0x08),
    Color32::from_rgb(0xec, 0x48, 0x99),
];

/// Opacity of the other profiles while a fitted profile is shown.
const DIMMED: f32 = 0.25;

/// Smallest intensity shown in log scale, relative to the largest one. Zero and negative
/// intensities (common in background-subtracted Dioptas files) are drawn at this floor.
const LOG_FLOOR_RATIO: f64 = 1e-5;

/// Largest d-spacing (Å) of the default view on the d axis. Points near 2θ = 0 map to d of
/// thousands of ångströms and would squash the useful range; double-click returns to this view,
/// zooming out still shows everything.
const D_VIEW_MAX: f64 = 10.0;

/// Default x range of the view, or `None` to fit all the data.
pub fn default_x_range(axis: Axis, data_min: f64, data_max: f64) -> Option<(f64, f64)> {
    (axis == Axis::DSpacing && data_max > D_VIEW_MAX && data_min < D_VIEW_MAX)
        .then_some((data_min, D_VIEW_MAX))
}

/// How the plot is drawn; changed from the toolbar.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PlotSettings {
    pub axis: Axis,
    pub log_scale: bool,
    /// Vertical shift between consecutive profiles, as a fraction of the largest intensity
    /// (linear scale) or in decades (log scale).
    pub offset: f64,
    /// Write the hkl of each crystal line at the foot of its bar.
    pub line_labels: bool,
    /// Bar heights follow the calculated intensities; otherwise all bars have the same height.
    pub line_intensities: bool,
    /// Extend each line, faintly, from its bar to the top of the plot.
    pub full_height_lines: bool,
}

impl Default for PlotSettings {
    fn default() -> Self {
        Self {
            axis: Axis::TwoTheta,
            log_scale: false,
            offset: 0.0,
            line_labels: true,
            line_intensities: true,
            full_height_lines: false,
        }
    }
}

/// A profile as the plot needs it.
pub struct PlotEntry<'a> {
    pub profile: &'a Profile,
    pub color: Color32,
    pub visible: bool,
    pub selected: bool,
    /// Fitted curves of this profile (model and residual of each window).
    pub fit: Option<&'a [FitCurve]>,
}

/// Points of one profile in plot coordinates.
///
/// `rank` is the position of the profile among the visible ones (0 at the bottom) and
/// `max_intensity` the largest intensity of all visible profiles, used for the offset and the
/// log floor.
pub fn series_points(
    profile: &Profile,
    settings: &PlotSettings,
    rank: usize,
    max_intensity: f64,
) -> Result<Vec<[f64; 2]>, AxisError> {
    let x = profile.positions_on(settings.axis)?;
    let shift = settings.offset * rank as f64;
    let points = if settings.log_scale {
        let floor = (max_intensity * LOG_FLOOR_RATIO).max(f64::MIN_POSITIVE);
        x.into_iter()
            .zip(profile.y())
            .map(|(x, &y)| [x, y.max(floor).log10() + shift])
            .collect()
    } else {
        let shift = shift * max_intensity;
        x.into_iter()
            .zip(profile.y())
            .map(|(x, &y)| [x, y + shift])
            .collect()
    };
    Ok(points)
}

/// Points of a curve given on the profile's own axis (a fitted model or residual), placed like
/// the profile (`rank`, `max_intensity` as in [`series_points`]) and moved down by `drop`
/// intensity units (linear scale).
fn curve_points(
    profile: &Profile,
    xs: &[f64],
    ys: &[f64],
    settings: &PlotSettings,
    rank: usize,
    max_intensity: f64,
    drop: f64,
) -> Vec<[f64; 2]> {
    let shift = settings.offset * rank as f64;
    let floor = (max_intensity * LOG_FLOOR_RATIO).max(f64::MIN_POSITIVE);
    xs.iter()
        .zip(ys)
        .filter_map(|(&x, &y)| {
            let x = convert(x, profile.axis(), settings.axis, profile.wavelength()).ok()?;
            let y = if settings.log_scale {
                y.max(floor).log10() + shift
            } else {
                y + shift * max_intensity - drop
            };
            Some([x, y])
        })
        .collect()
}

/// The same pointer position expressed as 2θ (°), d (Å) and q (Å⁻¹).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Readout {
    pub two_theta: Option<f64>,
    pub d_spacing: Option<f64>,
    pub q: Option<f64>,
}

/// Converts a pointer position on `axis` to the three axes. Values that need an unknown
/// wavelength, or that are out of range, are `None`.
pub fn cursor_readout(value: f64, axis: Axis, wavelength: Option<f64>) -> Readout {
    let on = |target| convert(value, axis, target, wavelength).ok();
    Readout {
        two_theta: on(Axis::TwoTheta),
        d_spacing: on(Axis::DSpacing),
        q: on(Axis::Q),
    }
}

/// The lines of one crystal, as the plot needs them.
pub struct CrystalOverlay<'a> {
    /// Index of the crystal in the session list.
    pub index: usize,
    pub name: &'a str,
    pub color: Color32,
    /// The active crystal is drawn on top, thicker, and its lines can be dragged.
    pub active: bool,
    pub lines: &'a [CrystalLine],
}

/// A crystal line under the pointer.
#[derive(Debug, Clone, PartialEq)]
pub struct LineHit {
    /// Index of the crystal in the session list.
    pub crystal: usize,
    /// Index of the line in the crystal's line list.
    pub line: usize,
    pub active: bool,
}

/// Dragging a line of the active crystal.
#[derive(Debug, Clone, PartialEq)]
pub enum LineDragEvent {
    Start(LineHit),
    /// The pointer is at this d-spacing (Å).
    Move {
        target_d: f64,
    },
    Stop,
}

/// What happened while drawing, for the caller to report.
#[derive(Debug, Default)]
pub struct PlotOutcome {
    /// Pointer position on the plot's x axis, if the pointer is over the plot.
    pub pointer_x: Option<f64>,
    /// Pointer intensity in data units (undoing the log transform, not the offset).
    pub pointer_y: Option<f64>,
    /// Names of visible profiles that could not be drawn on the chosen axis, with the reason.
    pub skipped: Vec<(String, AxisError)>,
    /// The user asked for the full view (right double-click): re-fit at the next frame.
    pub reset_requested: bool,
    /// Crystal line under the pointer.
    pub hovered_line: Option<LineHit>,
    /// Line drag gesture of this frame.
    pub line_drag: Option<LineDragEvent>,
    /// x range of the view drawn this frame.
    pub view_x: Option<(f64, f64)>,
    /// Excluded region drawn or clicked in the exclusion mode.
    pub exclusion: Option<ExclusionEvent>,
}

/// Edits of the excluded regions on the plot (x in plot axis units).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ExclusionEvent {
    /// A region was dragged from one x to the other.
    Add(f64, f64),
    /// A click at this x (removes the region under it).
    Remove(f64),
}

/// Margin around the data in the widest view, as a fraction of the data range (same as the
/// automatic view of `egui_plot`).
const VIEW_MARGIN: f64 = 0.05;

/// Grid lines closer than the start (points) are hidden; they are fully drawn from the end on.
/// egui_plot starts at 8 points, too dense behind a diffraction profile.
/// Opacity of the grid lines relative to the text colour (egui_plot uses the text colour).
const GRID_OPACITY: f32 = 0.5;

const GRID_SPACING: egui::Rangef = egui::Rangef {
    min: 25.0,
    max: 300.0,
};

/// Keeps the view range `[low, high]` inside `[limit_low, limit_high]`: a view wider than the
/// limit becomes the limit, a view sticking out on one side is shifted back inside.
pub fn clamp_range(low: f64, high: f64, limit_low: f64, limit_high: f64) -> (f64, f64) {
    let width = high - low;
    let limit_width = limit_high - limit_low;
    if !(limit_width > 0.0 && limit_width.is_finite()) {
        (low, high)
    } else if width >= limit_width {
        (limit_low, limit_high)
    } else if low < limit_low {
        (limit_low, limit_low + width)
    } else if high > limit_high {
        (limit_high - width, limit_high)
    } else {
        (low, high)
    }
}

/// The widest useful view: every drawn point plus a small margin. `None` without data.
pub fn view_limit(min: [f64; 2], max: [f64; 2]) -> Option<PlotBounds> {
    let ok = (0..2).all(|i| min[i].is_finite() && max[i].is_finite() && max[i] >= min[i]);
    ok.then(|| {
        let margin = |i: usize| (max[i] - min[i]) * VIEW_MARGIN;
        PlotBounds::from_min_max(
            [min[0] - margin(0), min[1] - margin(1)],
            [max[0] + margin(0), max[1] + margin(1)],
        )
    })
}

/// Zoom factor per point of mouse-wheel scroll (one wheel notch is about 50 points).
const WHEEL_ZOOM_PER_POINT: f32 = 0.003;

/// What a mouse gesture over the plot does, following Dioptas.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ViewAction {
    /// Scale both axes by this factor around the pointer (> 1 zooms in).
    ZoomAroundPointer(f32),
    /// Return to the full view.
    Reset,
}

/// Translates this frame's gestures into a view change.
///
/// Left drag draws a zoom rectangle and middle drag pans (both handled by `egui_plot`); here:
/// right double-click returns to the full view, right click zooms out by 2 around the pointer,
/// the wheel zooms around the pointer.
pub fn view_action(
    right_clicked: bool,
    right_double_clicked: bool,
    scroll: f32,
) -> Option<ViewAction> {
    if right_double_clicked {
        Some(ViewAction::Reset)
    } else if right_clicked {
        Some(ViewAction::ZoomAroundPointer(0.5))
    } else if scroll != 0.0 {
        Some(ViewAction::ZoomAroundPointer(
            (scroll * WHEEL_ZOOM_PER_POINT).exp(),
        ))
    } else {
        None
    }
}

/// Dioptas-like mouse on `plot`: left drag = zoom rectangle, middle drag = pan, double-click =
/// full view; the wheel and the right button are handled by [`view_gestures`].
pub fn dioptas_mouse(plot: Plot<'_>) -> Plot<'_> {
    plot.boxed_zoom_pointer_button(egui::PointerButton::Primary)
        .pan_pointer_button(egui::PointerButton::Middle)
        .allow_scroll(false)
        .allow_zoom(false)
        .allow_double_click_reset(true)
}

/// Applies this frame's wheel and right-button gestures (see [`view_action`]) inside a plot
/// built with [`dioptas_mouse`], then keeps the view within `limit` (the widest useful view).
/// `resetting`: the view is being re-fitted this frame. Returns whether the full view was
/// asked for: build the plot with `.reset()` at the next frame.
pub fn view_gestures(
    plot_ui: &mut egui_plot::PlotUi<'_>,
    limit: Option<PlotBounds>,
    resetting: bool,
) -> bool {
    let response = plot_ui.response().clone();
    let scroll = if response.hovered() {
        plot_ui.ctx().input(|i| i.smooth_scroll_delta.y)
    } else {
        0.0
    };
    let action = view_action(
        response.clicked_by(egui::PointerButton::Secondary),
        response.double_clicked_by(egui::PointerButton::Secondary),
        scroll,
    );
    // Zoom, then keep the view within the data (no zooming or panning out beyond the point
    // where every curve is visible). Skipped while the view is being re-fitted.
    let refitting = resetting || plot_ui.auto_bounds().any();
    let mut bounds = plot_ui.plot_bounds();
    if let (Some(ViewAction::ZoomAroundPointer(factor)), Some(center)) =
        (action, plot_ui.pointer_coordinate())
    {
        bounds.zoom(egui::vec2(factor, factor), center);
    }
    if let Some(limit) = limit.filter(|_| !refitting || action.is_some()) {
        let x = clamp_range(
            bounds.min()[0],
            bounds.max()[0],
            limit.min()[0],
            limit.max()[0],
        );
        let y = clamp_range(
            bounds.min()[1],
            bounds.max()[1],
            limit.min()[1],
            limit.max()[1],
        );
        bounds = PlotBounds::from_min_max([x.0, y.0], [x.1, y.1]);
    }
    if bounds != plot_ui.plot_bounds() && !resetting {
        plot_ui.set_plot_bounds(bounds);
    }
    action == Some(ViewAction::Reset)
}

/// Inputs of [`show_plot`] besides the profiles.
pub struct PlotContext<'a> {
    pub settings: &'a PlotSettings,
    /// Crystals whose lines are drawn (visible ones only).
    pub overlays: &'a [CrystalOverlay<'a>],
    /// Wavelength used to place the crystal lines on the 2θ axis.
    pub wavelength: Option<f64>,
    /// Re-fit the view to the data (e.g. after an axis change).
    pub reset: bool,
    /// The left button grabs lines instead of drawing a zoom rectangle: the pointer was over a
    /// line of the active crystal at the previous frame, or a line is being dragged.
    pub line_mode: bool,
    /// x range of a fit (plot axis units): the plot is greyed outside it.
    pub fit_range: Option<(f64, f64)>,
    /// Excluded regions of the fit (plot axis units), drawn over the plot.
    pub excluded: &'a [(f64, f64)],
    /// The left button draws excluded regions (drag) and removes them (click) instead of
    /// zooming.
    pub exclude_mode: bool,
}

/// Draws the plot filling `ui`.
pub fn show_plot(
    ui: &mut egui::Ui,
    entries: &[PlotEntry<'_>],
    context: &PlotContext<'_>,
) -> PlotOutcome {
    let settings = context.settings;
    let reset = context.reset;
    let visible: Vec<&PlotEntry<'_>> = entries.iter().filter(|e| e.visible).collect();
    let max_intensity = visible
        .iter()
        .flat_map(|e| e.profile.y().iter().copied())
        .fold(0.0_f64, f64::max);

    let mut outcome = PlotOutcome::default();
    let mut lines = Vec::new();
    // A profile with fitted curves stands out: drawn thicker, the others faded except the
    // selected one.
    let focus = visible
        .iter()
        .any(|e| e.fit.is_some_and(|curves| !curves.is_empty()));
    let (mut data_min, mut data_max) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for (rank, entry) in visible.iter().enumerate() {
        match series_points(entry.profile, settings, rank, max_intensity) {
            Ok(points) => {
                for p in &points {
                    for i in 0..2 {
                        data_min[i] = data_min[i].min(p[i]);
                        data_max[i] = data_max[i].max(p[i]);
                    }
                }
                let fitted = entry.fit.is_some_and(|curves| !curves.is_empty());
                // The selected profile stays bright too, to compare it with the fitted one.
                let (color, width) = match (focus, fitted, entry.selected) {
                    (true, true, _) => (entry.color, 2.2),
                    (true, false, true) => (entry.color, 2.0),
                    (true, false, false) => (entry.color.gamma_multiply(DIMMED), 1.0),
                    (false, _, selected) => (entry.color, if selected { 2.0 } else { 1.2 }),
                };
                lines.push(
                    Line::new(entry.profile.name(), PlotPoints::new(points))
                        .color(color)
                        .width(width),
                );
                for curve in entry.fit.unwrap_or_default() {
                    let model = curve_points(
                        entry.profile,
                        &curve.x,
                        &curve.model,
                        settings,
                        rank,
                        max_intensity,
                        0.0,
                    );
                    lines.push(
                        Line::new("fit", PlotPoints::new(model))
                            .color(fit_color(ui))
                            .width(1.5),
                    );
                    if !settings.log_scale {
                        let residual = curve_points(
                            entry.profile,
                            &curve.x,
                            &curve.residual,
                            settings,
                            rank,
                            max_intensity,
                            RESIDUAL_OFFSET * max_intensity,
                        );
                        for p in &residual {
                            data_min[1] = data_min[1].min(p[1]);
                        }
                        // Not-a-number values (excluded points) break the curve.
                        for segment in residual
                            .split(|p| !p[1].is_finite())
                            .filter(|segment| segment.len() > 1)
                        {
                            lines.push(
                                Line::new("residual", PlotPoints::new(segment.to_vec()))
                                    .color(Color32::GRAY)
                                    .width(1.0)
                                    // Its height is shifted: the hover value would be
                                    // misleading.
                                    .allow_hover(false),
                            );
                        }
                    }
                }
            }
            Err(e) => outcome.skipped.push((entry.profile.name().to_owned(), e)),
        }
    }

    let y_label = if settings.log_scale {
        "log₁₀ intensity"
    } else {
        "Intensity"
    };
    let log_scale = settings.log_scale;
    let mut plot = dioptas_mouse(
        Plot::new("profile_plot")
            .x_axis_label(settings.axis.label())
            .y_axis_label(y_label)
            .grid_spacing(GRID_SPACING)
            .grid_color(ui.visuals().text_color().gamma_multiply(GRID_OPACITY))
            .label_formatter(move |hover| hover_label(hover, log_scale)),
    );
    if context.line_mode || context.exclude_mode {
        // No zoom rectangle while a line is grabbed or regions are drawn (Extra2 is never used
        // for that).
        plot = plot.boxed_zoom_pointer_button(egui::PointerButton::Extra2);
    }
    if let Some((low, high)) = default_x_range(settings.axis, data_min[0], data_max[0]) {
        plot = plot.default_x_bounds(low, high);
    }
    if reset {
        plot = plot.reset();
    }
    let response = plot.show(ui, |plot_ui| {
        for line in lines {
            plot_ui.add(line);
        }
        let reset_requested = view_gestures(plot_ui, view_limit(data_min, data_max), reset);
        (plot_ui.pointer_coordinate(), reset_requested)
    });
    let (pointer, reset_requested) = response.inner;
    outcome.reset_requested = reset_requested;
    let view = response.transform.bounds();
    outcome.view_x = Some((view.min()[0], view.max()[0]));
    if let Some(range) = context.fit_range {
        shade_outside(ui, &response.transform, range);
    }
    shade_excluded(ui, &response.transform, context.excluded);
    if context.exclude_mode {
        outcome.exclusion = exclusion_interaction(ui, &response, context.excluded);
    }
    let bars = crystal_bars(context, &response.transform, &mut outcome.skipped);
    draw_bars(ui, &response.transform, &bars, settings);
    line_interaction(ui, &response, context, &bars, &mut outcome);
    if response.response.hovered()
        && let Some(point) = pointer
    {
        outcome.pointer_x = Some(point.x);
        outcome.pointer_y = Some(if log_scale {
            10f64.powf(point.y)
        } else {
            point.y
        });
    }
    outcome
}

/// Excluded regions: a veil tinted with the warning colour, and their limits.
fn shade_excluded(ui: &egui::Ui, transform: &PlotTransform, regions: &[(f64, f64)]) {
    let frame = *transform.frame();
    let painter = ui.painter().with_clip_rect(frame);
    let panel = ui.visuals().panel_fill;
    // Lighter than outside the range: what is excluded stays readable.
    let veil = Color32::from_rgba_unmultiplied(panel.r(), panel.g(), panel.b(), EXCLUDED_VEIL);
    let tint = ui.visuals().warn_fg_color.gamma_multiply(EXCLUDED_TINT);
    let limit = egui::Stroke::new(1.0, ui.visuals().warn_fg_color.gamma_multiply(0.6));
    for &(low, high) in regions {
        let (a, b) = (
            transform.position_from_point_x(low),
            transform.position_from_point_x(high),
        );
        let (left, right) = (a.min(b), a.max(b));
        if right < frame.left() || left > frame.right() {
            continue;
        }
        let rect = egui::Rect::from_x_y_ranges(left..=right, frame.y_range());
        painter.rect_filled(rect, 0.0, veil);
        painter.rect_filled(rect, 0.0, tint);
        for x in [left, right] {
            painter.vline(x, frame.y_range(), limit);
        }
    }
}

/// Drag to draw an excluded region, click to remove one; a dashed preview while dragging.
fn exclusion_interaction(
    ui: &egui::Ui,
    response: &egui_plot::PlotResponse<(Option<egui_plot::PlotPoint>, bool)>,
    regions: &[(f64, f64)],
) -> Option<ExclusionEvent> {
    let transform = &response.transform;
    let frame = *transform.frame();
    let plot = &response.response;
    let start_id = plot.id.with("exclusion_start");
    let pointer = ui.input(|i| i.pointer.hover_pos());
    let to_x = |p: egui::Pos2| transform.value_from_position(p).x;
    let mut event = None;
    if plot.drag_started_by(egui::PointerButton::Primary) {
        if let Some(origin) = ui.input(|i| i.pointer.press_origin()) {
            ui.ctx().data_mut(|d| d.insert_temp(start_id, origin.x));
        }
    } else if plot.drag_stopped_by(egui::PointerButton::Primary) {
        let start: Option<f32> = ui.ctx().data_mut(|d| d.remove_temp(start_id));
        if let (Some(start), Some(end)) = (start, pointer.or(plot.interact_pointer_pos()))
            && (end.x - start).abs() >= MIN_REGION_WIDTH
        {
            event = Some(ExclusionEvent::Add(
                to_x(egui::pos2(start, frame.center().y)),
                to_x(end),
            ));
        }
    } else if plot.clicked_by(egui::PointerButton::Primary)
        && let Some(p) = pointer
    {
        event = Some(ExclusionEvent::Remove(to_x(p)));
    }
    // Preview of the region being drawn.
    if plot.dragged_by(egui::PointerButton::Primary)
        && let (Some(start), Some(p)) = (ui.ctx().data(|d| d.get_temp::<f32>(start_id)), pointer)
    {
        let rect = egui::Rect::from_x_y_ranges(start.min(p.x)..=start.max(p.x), frame.y_range());
        ui.painter().with_clip_rect(frame).rect_filled(
            rect,
            0.0,
            ui.visuals().warn_fg_color.gamma_multiply(EXCLUDED_TINT),
        );
    }
    // A region under the pointer would be removed by a click.
    let hovered = pointer
        .filter(|p| frame.contains(*p) && !plot.dragged())
        .map(to_x)
        .and_then(|x| {
            regions
                .iter()
                .find(|&&(low, high)| (low.min(high)..=low.max(high)).contains(&x))
        });
    if let Some(&(low, high)) = hovered {
        let (a, b) = (
            transform.position_from_point_x(low),
            transform.position_from_point_x(high),
        );
        let rect = egui::Rect::from_x_y_ranges(a.min(b)..=a.max(b), frame.y_range());
        ui.painter().with_clip_rect(frame).rect_stroke(
            rect,
            0.0,
            egui::Stroke::new(2.0, ui.visuals().warn_fg_color),
            egui::StrokeKind::Inside,
        );
        ui.ctx().set_cursor_icon(egui::CursorIcon::PointingHand);
    } else if pointer.is_some_and(|p| frame.contains(p)) {
        ui.ctx().set_cursor_icon(egui::CursorIcon::ResizeHorizontal);
    }
    event
}

/// Opacity of the warning-colour tint over excluded regions.
const EXCLUDED_TINT: f32 = 0.07;

/// Opacity (0–255) of the veil over excluded regions.
const EXCLUDED_VEIL: u8 = 120;

/// Narrowest region drawn by a drag (points): below, the gesture is a click.
const MIN_REGION_WIDTH: f32 = 4.0;

/// Opacity (0–255) of the veil over the plot outside a fit range.
const OUTSIDE_VEIL: u8 = 190;

/// Greys the plot outside `[low, high]` (x, plot units) and marks the two limits.
fn shade_outside(ui: &egui::Ui, transform: &PlotTransform, (low, high): (f64, f64)) {
    let frame = *transform.frame();
    let painter = ui.painter().with_clip_rect(frame);
    let to_screen = |x: f64| transform.position_from_point_x(x);
    let (a, b) = (to_screen(low), to_screen(high));
    let (left, right) = (a.min(b), a.max(b));
    // A veil of the panel colour over the data: outside the window everything is faded.
    let panel = ui.visuals().panel_fill;
    let shade = Color32::from_rgba_unmultiplied(panel.r(), panel.g(), panel.b(), OUTSIDE_VEIL);
    let limit = egui::Stroke::new(1.0, ui.visuals().weak_text_color());
    if left > frame.left() {
        painter.rect_filled(
            egui::Rect::from_x_y_ranges(frame.left()..=left.min(frame.right()), frame.y_range()),
            0.0,
            shade,
        );
    }
    if right < frame.right() {
        painter.rect_filled(
            egui::Rect::from_x_y_ranges(right.max(frame.left())..=frame.right(), frame.y_range()),
            0.0,
            shade,
        );
    }
    for x in [left, right] {
        if (frame.left()..=frame.right()).contains(&x) {
            painter.vline(x, frame.y_range(), limit);
        }
    }
}

/// Colour of the fitted curves: the text colour, which contrasts with both themes.
fn fit_color(ui: &egui::Ui) -> Color32 {
    ui.visuals().strong_text_color()
}

/// One bar on screen.
struct Bar {
    hit: LineHit,
    x: f32,
    top: f32,
    color: Color32,
    width: f32,
    /// Hover text.
    label: String,
    /// hkl, written at the foot of the bar.
    hkl: String,
}

/// Bar height (fraction of a 100 % bar) for a relative intensity; the same for every line when
/// the calculated intensities are not used.
fn bar_fraction(intensity: Option<f64>, use_intensities: bool) -> f32 {
    match intensity {
        Some(value) if use_intensities => {
            BAR_MIN + (1.0 - BAR_MIN) * (value / 100.0).clamp(0.0, 1.0) as f32
        }
        _ => BAR_UNKNOWN,
    }
}

/// Screen bars of the visible crystals inside the plot frame, inactive crystals first.
fn crystal_bars(
    context: &PlotContext<'_>,
    transform: &PlotTransform,
    skipped: &mut Vec<(String, AxisError)>,
) -> Vec<Bar> {
    let frame = *transform.frame();
    let mut bars = Vec::new();
    let mut overlays: Vec<&CrystalOverlay<'_>> = context.overlays.iter().collect();
    overlays.sort_by_key(|overlay| overlay.active);
    for overlay in overlays {
        for (index, line) in overlay.lines.iter().enumerate() {
            let position = match convert(
                line.d_spacing,
                Axis::DSpacing,
                context.settings.axis,
                context.wavelength,
            ) {
                Ok(position) => position,
                Err(AxisError::Unreachable { .. }) => continue,
                Err(error) => {
                    skipped.push((overlay.name.to_owned(), error));
                    break;
                }
            };
            let x = transform.position_from_point_x(position);
            if x < frame.left() || x > frame.right() {
                continue;
            }
            let height = frame.height()
                * BAR_HEIGHT
                * bar_fraction(line.intensity, context.settings.line_intensities);
            let intensity = line
                .intensity
                .map_or_else(String::new, |value| format!("  I {value:.0}"));
            bars.push(Bar {
                hit: LineHit {
                    crystal: overlay.index,
                    line: index,
                    active: overlay.active,
                },
                x,
                top: frame.bottom() - height,
                color: if overlay.active {
                    overlay.color
                } else {
                    overlay.color.gamma_multiply(0.7)
                },
                width: if overlay.active { 3.0 } else { 2.0 },
                hkl: line.label.clone(),
                label: format!(
                    "{} {}\nd {:.5} Å{intensity}",
                    overlay.name, line.label, line.d_spacing
                ),
            });
        }
    }
    bars
}

/// Size of the hkl labels at the foot of the bars.
const LABEL_SIZE: f32 = 10.0;

fn draw_bars(ui: &egui::Ui, transform: &PlotTransform, bars: &[Bar], settings: &PlotSettings) {
    let frame = *transform.frame();
    let painter = ui.painter_at(frame);
    for bar in bars {
        if settings.full_height_lines {
            // Only the bar itself can be grabbed: the extension is a guide for the eye.
            painter.line_segment(
                [egui::pos2(bar.x, bar.top), egui::pos2(bar.x, frame.top())],
                egui::Stroke::new(bar.width, bar.color.gamma_multiply(FULL_HEIGHT_ALPHA)),
            );
        }
        painter.line_segment(
            [
                egui::pos2(bar.x, frame.bottom()),
                egui::pos2(bar.x, bar.top),
            ],
            egui::Stroke::new(bar.width, bar.color),
        );
    }
    if settings.line_labels {
        for (bar, galley) in label_layout(ui, bars) {
            // Turned a quarter left: the text reads upward from the foot of the bar, on its
            // right side.
            let position = egui::pos2(bar.x + 1.5, frame.bottom() - 3.0);
            painter.add(
                egui::epaint::TextShape::new(position, galley, bar.color)
                    .with_angle(-std::f32::consts::FRAC_PI_2),
            );
        }
    }
}

/// Labels that fit: the active crystal's first, then from left to right, each skipped if it
/// would overlap a label already placed.
fn label_layout<'a>(
    ui: &egui::Ui,
    bars: &'a [Bar],
) -> Vec<(&'a Bar, std::sync::Arc<egui::Galley>)> {
    let mut order: Vec<&Bar> = bars.iter().collect();
    order.sort_by(|a, b| b.hit.active.cmp(&a.hit.active).then(a.x.total_cmp(&b.x)));
    let font = egui::FontId::proportional(LABEL_SIZE);
    let mut placed: Vec<(f32, f32)> = Vec::new();
    let mut labels = Vec::new();
    for bar in order {
        let galley = ui
            .painter()
            .layout_no_wrap(bar.hkl.clone(), font.clone(), bar.color);
        // After the turn, the text height is its width on screen.
        let span = (bar.x + 1.5, bar.x + 1.5 + galley.size().y);
        if placed.iter().any(|&(a, b)| span.0 < b && a < span.1) {
            continue;
        }
        placed.push(span);
        labels.push((bar, galley));
    }
    labels
}

/// The bar under `pointer`, active crystal first; `None` if no bar is within reach.
fn bar_at(bars: &[Bar], pointer: egui::Pos2, frame: egui::Rect) -> Option<&Bar> {
    if !frame.contains(pointer) {
        return None;
    }
    let distance = |bar: &Bar| (bar.x - pointer.x).abs();
    let reachable =
        |bar: &&Bar| distance(bar) <= GRAB_DISTANCE && pointer.y >= bar.top - GRAB_DISTANCE;
    let nearest = |active: bool| {
        bars.iter()
            .filter(|bar| bar.hit.active == active)
            .filter(reachable)
            .min_by(|a, b| distance(a).total_cmp(&distance(b)))
    };
    nearest(true).or_else(|| nearest(false))
}

/// Hover label, cursor shape and dragging of the active crystal's lines.
fn line_interaction(
    ui: &egui::Ui,
    response: &egui_plot::PlotResponse<(Option<egui_plot::PlotPoint>, bool)>,
    context: &PlotContext<'_>,
    bars: &[Bar],
    outcome: &mut PlotOutcome,
) {
    let frame = *response.transform.frame();
    let plot = &response.response;
    let pointer = ui.input(|i| i.pointer.hover_pos());
    let hovered = pointer.and_then(|p| bar_at(bars, p, frame));
    let to_d = |x: f32| {
        let position = response
            .transform
            .value_from_position(egui::pos2(x, frame.center().y))
            .x;
        convert(
            position,
            context.settings.axis,
            Axis::DSpacing,
            context.wavelength,
        )
        .ok()
    };

    if context.line_mode && plot.drag_started_by(egui::PointerButton::Primary) {
        let origin = ui.input(|i| i.pointer.press_origin());
        if let Some(bar) = origin
            .and_then(|p| bar_at(bars, p, frame))
            .filter(|b| b.hit.active)
        {
            outcome.line_drag = Some(LineDragEvent::Start(bar.hit.clone()));
        }
    } else if plot.dragged_by(egui::PointerButton::Primary) && context.line_mode {
        if let Some(target_d) = pointer.and_then(|p| to_d(p.x)) {
            outcome.line_drag = Some(LineDragEvent::Move { target_d });
        }
        ui.ctx().set_cursor_icon(egui::CursorIcon::Grabbing);
    } else if plot.drag_stopped() && context.line_mode {
        outcome.line_drag = Some(LineDragEvent::Stop);
    }

    if let Some(bar) = hovered {
        if bar.hit.active && !plot.dragged() {
            ui.ctx().set_cursor_icon(egui::CursorIcon::ResizeHorizontal);
        }
        let painter = ui.painter_at(frame);
        painter.line_segment(
            [
                egui::pos2(bar.x, frame.bottom()),
                egui::pos2(bar.x, bar.top),
            ],
            egui::Stroke::new(bar.width + 2.0, bar.color),
        );
        let galley = painter.layout_no_wrap(
            bar.label.clone(),
            egui::FontId::proportional(12.0),
            ui.visuals().text_color(),
        );
        let mut position = egui::pos2(bar.x + 8.0, bar.top - galley.size().y - 4.0);
        if position.x + galley.size().x > frame.right() {
            position.x = bar.x - 8.0 - galley.size().x;
        }
        let rect = egui::Rect::from_min_size(position, galley.size()).expand(3.0);
        painter.rect_filled(rect, 3.0, ui.visuals().extreme_bg_color.gamma_multiply(0.9));
        painter.galley(position, galley, ui.visuals().text_color());
        outcome.hovered_line = Some(bar.hit.clone());
    }
}

fn hover_label(hover: &egui_plot::HoverPosition<'_>, log_scale: bool) -> Option<String> {
    let egui_plot::HoverPosition::NearDataPoint {
        plot_name,
        position,
        ..
    } = hover
    else {
        return None;
    };
    let y = if log_scale {
        10f64.powf(position.y)
    } else {
        position.y
    };
    Some(format!("{plot_name}\nx = {:.4}\nI = {y:.4}", position.x))
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;
    use ringo_core::axis::d_from_two_theta;

    fn profile() -> Profile {
        Profile::new(
            "p",
            Axis::TwoTheta,
            vec![10.0, 20.0],
            vec![-1.0, 100.0],
            None,
        )
        .unwrap()
        .with_wavelength(0.3738)
        .unwrap()
    }

    #[test]
    fn bar_heights_follow_intensities_only_when_asked() {
        assert_eq!(bar_fraction(Some(100.0), true), 1.0);
        assert_eq!(bar_fraction(Some(0.0), true), BAR_MIN);
        assert_eq!(bar_fraction(None, true), BAR_UNKNOWN);
        for intensity in [Some(100.0), Some(3.0), None] {
            assert_eq!(bar_fraction(intensity, false), BAR_UNKNOWN);
        }
    }

    #[test]
    fn linear_series_with_offset() {
        let settings = PlotSettings {
            offset: 0.5,
            ..Default::default()
        };
        let points = series_points(&profile(), &settings, 2, 100.0).unwrap();
        // Rank 2 with 50 % offset of a maximum of 100: shifted by 100.
        assert_eq!(points, vec![[10.0, 99.0], [20.0, 200.0]]);
    }

    #[test]
    fn log_series_clamps_negative_intensities_to_floor() {
        let settings = PlotSettings {
            log_scale: true,
            offset: 1.0,
            ..Default::default()
        };
        let points = series_points(&profile(), &settings, 1, 100.0).unwrap();
        assert_relative_eq!(points[0][1], (100.0 * LOG_FLOOR_RATIO).log10() + 1.0);
        assert_relative_eq!(points[1][1], 3.0);
    }

    #[test]
    fn series_on_d_axis_and_missing_wavelength() {
        let settings = PlotSettings {
            axis: Axis::DSpacing,
            ..Default::default()
        };
        let points = series_points(&profile(), &settings, 0, 100.0).unwrap();
        assert_relative_eq!(points[0][0], d_from_two_theta(10.0, 0.3738).unwrap());

        let mut p = profile();
        p.set_wavelength(None).unwrap();
        assert!(series_points(&p, &settings, 0, 100.0).is_err());
    }

    #[test]
    fn d_view_is_limited_only_when_needed() {
        assert_eq!(
            default_x_range(Axis::DSpacing, 0.8, 2700.0),
            Some((0.8, D_VIEW_MAX))
        );
        assert_eq!(default_x_range(Axis::DSpacing, 0.8, 4.0), None);
        assert_eq!(default_x_range(Axis::DSpacing, 12.0, 40.0), None);
        assert_eq!(default_x_range(Axis::TwoTheta, 0.1, 30.0), None);
    }

    #[test]
    fn view_never_goes_beyond_the_data() {
        // Inside: unchanged.
        assert_eq!(clamp_range(2.0, 4.0, 0.0, 10.0), (2.0, 4.0));
        // Wider than the data: the full data range.
        assert_eq!(clamp_range(-5.0, 20.0, 0.0, 10.0), (0.0, 10.0));
        // Sticking out on one side: shifted back, width kept.
        assert_eq!(clamp_range(-1.0, 3.0, 0.0, 10.0), (0.0, 4.0));
        assert_eq!(clamp_range(8.0, 12.0, 0.0, 10.0), (6.0, 10.0));
        // Degenerate limit (flat data): no constraint.
        assert_eq!(clamp_range(-1.0, 1.0, 5.0, 5.0), (-1.0, 1.0));

        let limit = view_limit([0.0, -1.0], [10.0, 1.0]).unwrap();
        assert_eq!(limit.min(), [-0.5, -1.1]);
        assert_eq!(limit.max(), [10.5, 1.1]);
        assert!(view_limit([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]).is_none());
    }

    #[test]
    fn mouse_gestures_follow_dioptas() {
        assert_eq!(view_action(true, true, 0.0), Some(ViewAction::Reset));
        assert_eq!(
            view_action(true, false, 0.0),
            Some(ViewAction::ZoomAroundPointer(0.5))
        );
        match view_action(false, false, 50.0) {
            Some(ViewAction::ZoomAroundPointer(f)) => assert!(f > 1.0, "wheel up zooms in"),
            other => panic!("unexpected {other:?}"),
        }
        match view_action(false, false, -50.0) {
            Some(ViewAction::ZoomAroundPointer(f)) => assert!(f < 1.0, "wheel down zooms out"),
            other => panic!("unexpected {other:?}"),
        }
        assert_eq!(view_action(false, false, 0.0), None);
    }

    #[test]
    fn readout_gives_all_three_axes() {
        let r = cursor_readout(60.0, Axis::TwoTheta, Some(1.0));
        assert_relative_eq!(r.two_theta.unwrap(), 60.0);
        assert_relative_eq!(r.d_spacing.unwrap(), 1.0, epsilon = 1e-12);
        assert_relative_eq!(r.q.unwrap(), 2.0 * std::f64::consts::PI, epsilon = 1e-12);

        let r = cursor_readout(2.0, Axis::DSpacing, None);
        assert_eq!(r.two_theta, None);
        assert_relative_eq!(r.q.unwrap(), std::f64::consts::PI);
        assert_eq!(cursor_readout(-1.0, Axis::Q, None), Readout::default());
    }
}
