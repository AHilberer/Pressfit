//! Profile plot: several profiles with vertical offset, linear or log intensity, on 2θ, d or q.
//!
//! The data preparation ([`series_points`], [`cursor_readout`]) is pure and unit-tested; the
//! drawing itself is a thin layer over `egui_plot`.

use eframe::egui::{self, Color32};
use egui_plot::{Line, Plot, PlotBounds, PlotPoints};
use pressfit_core::axis::convert;
use pressfit_core::{Axis, AxisError, Profile};

/// Categorical colours assigned to profiles in loading order, readable on light and dark
/// backgrounds.
pub const PALETTE: [Color32; 8] = [
    Color32::from_rgb(0x4e, 0x79, 0xa7),
    Color32::from_rgb(0xe1, 0x57, 0x59),
    Color32::from_rgb(0x59, 0xa1, 0x4f),
    Color32::from_rgb(0xf2, 0x8e, 0x2b),
    Color32::from_rgb(0xb0, 0x7a, 0xa1),
    Color32::from_rgb(0x76, 0xb7, 0xb2),
    Color32::from_rgb(0xed, 0xc9, 0x48),
    Color32::from_rgb(0x9c, 0x75, 0x5f),
];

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
}

impl Default for PlotSettings {
    fn default() -> Self {
        Self {
            axis: Axis::TwoTheta,
            log_scale: false,
            offset: 0.0,
        }
    }
}

/// A profile as the plot needs it.
pub struct PlotEntry<'a> {
    pub profile: &'a Profile,
    pub color: Color32,
    pub visible: bool,
    pub selected: bool,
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
}

/// Margin around the data in the widest view, as a fraction of the data range (same as the
/// automatic view of `egui_plot`).
const VIEW_MARGIN: f64 = 0.05;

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
fn view_limit(min: [f64; 2], max: [f64; 2]) -> Option<PlotBounds> {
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

/// Draws the plot filling `ui`. `reset` re-fits the view to the data (e.g. after an axis
/// change).
pub fn show_plot(
    ui: &mut egui::Ui,
    entries: &[PlotEntry<'_>],
    settings: &PlotSettings,
    reset: bool,
) -> PlotOutcome {
    let visible: Vec<&PlotEntry<'_>> = entries.iter().filter(|e| e.visible).collect();
    let max_intensity = visible
        .iter()
        .flat_map(|e| e.profile.y().iter().copied())
        .fold(0.0_f64, f64::max);

    let mut outcome = PlotOutcome::default();
    let mut lines = Vec::new();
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
                let width = if entry.selected { 2.0 } else { 1.2 };
                lines.push(
                    Line::new(entry.profile.name(), PlotPoints::new(points))
                        .color(entry.color)
                        .width(width),
                );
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
    let mut plot = Plot::new("profile_plot")
        .x_axis_label(settings.axis.label())
        .y_axis_label(y_label)
        .label_formatter(move |hover| hover_label(hover, log_scale))
        // Dioptas-like mouse: left drag = zoom rectangle, middle drag = pan; the wheel and the
        // right button are handled below.
        .boxed_zoom_pointer_button(egui::PointerButton::Primary)
        .pan_pointer_button(egui::PointerButton::Middle)
        .allow_scroll(false)
        .allow_zoom(false)
        .allow_double_click_reset(true);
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
        let refitting = reset || plot_ui.auto_bounds().any();
        let mut bounds = plot_ui.plot_bounds();
        if let (Some(ViewAction::ZoomAroundPointer(factor)), Some(center)) =
            (action, plot_ui.pointer_coordinate())
        {
            bounds.zoom(egui::vec2(factor, factor), center);
        }
        if let Some(limit) =
            view_limit(data_min, data_max).filter(|_| !refitting || action.is_some())
        {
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
        if bounds != plot_ui.plot_bounds() && !reset {
            plot_ui.set_plot_bounds(bounds);
        }
        (
            plot_ui.pointer_coordinate(),
            action == Some(ViewAction::Reset),
        )
    });
    let (pointer, reset_requested) = response.inner;
    outcome.reset_requested = reset_requested;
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
    use pressfit_core::axis::d_from_two_theta;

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
