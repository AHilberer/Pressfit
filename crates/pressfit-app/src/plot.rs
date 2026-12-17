//! Profile plot: several profiles with vertical offset, linear or log intensity, on 2θ, d or q.
//!
//! The data preparation ([`series_points`], [`cursor_readout`]) is pure and unit-tested; the
//! drawing itself is a thin layer over `egui_plot`.

use eframe::egui::{self, Color32};
use egui_plot::{Line, Plot, PlotPoints};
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
    let (mut x_min, mut x_max) = (f64::INFINITY, f64::NEG_INFINITY);
    for (rank, entry) in visible.iter().enumerate() {
        match series_points(entry.profile, settings, rank, max_intensity) {
            Ok(points) => {
                for p in &points {
                    x_min = x_min.min(p[0]);
                    x_max = x_max.max(p[0]);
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
        .label_formatter(move |hover| hover_label(hover, log_scale));
    if let Some((low, high)) = default_x_range(settings.axis, x_min, x_max) {
        plot = plot.default_x_bounds(low, high);
    }
    if reset {
        plot = plot.reset();
    }
    let response = plot.show(ui, |plot_ui| {
        for line in lines {
            plot_ui.add(line);
        }
        plot_ui.pointer_coordinate()
    });
    if response.response.hovered()
        && let Some(point) = response.inner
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
