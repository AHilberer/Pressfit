//! Peak-by-peak fits, as in PDIndexer.
//!
//! Each line is fitted in a window "calculated position ± search range" (inclusive), with one
//! profile function and a local background (constant or linear, centred on the window). With
//! pattern decomposition, lines whose windows overlap are fitted together, sharing one window
//! and one background. Points are weighted uniformly (decision 9 of `PLAN.md`); errors are
//! scaled by the reduced χ², which gives PDIndexer's σ(X) = √(s²·[(JᵀJ)⁻¹]ₓₓ).
//!
//! Starting values follow PDIndexer: position = calculated position, FWHM = initial FWHM (half
//! the search range by default), η = 0.5 or m = 2, background = lowest intensity of the window,
//! areas from the intensity above it. Several starts (FWHM ×½ and ×2, shape and area
//! variations, as PDIndexer's eleven) are tried and the lowest χ² kept.

use nalgebra::{DMatrix, DVector};
use thiserror::Error;

use crate::fit::{FitError, FitOptions, LeastSquares, levenberg_marquardt};
use crate::peak::{Background, BackgroundKind, Peak, PeakParameter, PeakShape};

/// Settings of the peak fits.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PeakFitSettings {
    pub shape: PeakShape,
    pub background: BackgroundKind,
    /// Half-width of the fit window around each calculated position (axis units; PDIndexer's
    /// "Search Range", 0.1° by default on 2θ).
    pub search_range: f64,
    /// Starting FWHM; `None` for half the search range (PDIndexer's default).
    pub initial_fwhm: Option<f64>,
    /// Fit lines with overlapping windows together.
    pub decomposition: bool,
}

impl Default for PeakFitSettings {
    fn default() -> Self {
        Self {
            shape: PeakShape::PseudoVoigt,
            background: BackgroundKind::Linear,
            search_range: 0.1,
            initial_fwhm: None,
            decomposition: false,
        }
    }
}

/// Why a line could not be fitted.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum PeakFitError {
    #[error("only {points} point(s) in the window, {parameters} parameter(s) to fit")]
    TooFewPoints { points: usize, parameters: usize },
    #[error("no positive intensity above the background in the window")]
    NoSignal,
    #[error("{0}")]
    Fit(#[from] FitError),
}

/// A fitted line.
#[derive(Debug, Clone, PartialEq)]
pub struct FittedPeak {
    pub peak: Peak,
    /// One-σ errors of the peak parameters, in the order of [`PeakShape::parameters`].
    pub errors: Vec<f64>,
    /// Local background of the window (shared by the lines fitted together).
    pub background: Background,
    /// Fit window (inclusive).
    pub window: (f64, f64),
    /// Points in the window.
    pub points: usize,
    /// Number of lines fitted together in this window (1 without decomposition).
    pub group_size: usize,
    /// Σr² / (n − p) of the window.
    pub reduced_chi2: f64,
    /// PDIndexer's "mean squared relative residual": mean of ((I_calc − I_obs)/I_calc)² over
    /// the window (points where I_calc = 0 are left out).
    pub relative_residual: f64,
    pub converged: bool,
}

impl FittedPeak {
    pub fn position_error(&self) -> f64 {
        self.errors[0]
    }
}

/// Fits the lines at `targets` (calculated positions, axis units) on the profile `x`, `y`
/// (x increasing). Returns one result per target, in the same order.
pub fn fit_peaks(
    x: &[f64],
    y: &[f64],
    targets: &[f64],
    settings: &PeakFitSettings,
) -> Vec<Result<FittedPeak, PeakFitError>> {
    let range = settings.search_range;
    let mut order: Vec<usize> = (0..targets.len()).collect();
    order.sort_by(|&a, &b| targets[a].total_cmp(&targets[b]));
    // Groups of lines whose windows overlap (PDIndexer's MakeGroups), or single lines.
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for index in order {
        match groups.last_mut() {
            Some(group)
                if settings.decomposition
                    && targets[index] - range
                        <= targets[*group.last().expect("non-empty")] + range =>
            {
                group.push(index);
            }
            _ => groups.push(vec![index]),
        }
    }
    let mut results: Vec<Option<Result<FittedPeak, PeakFitError>>> = vec![None; targets.len()];
    for group in groups {
        let positions: Vec<f64> = group.iter().map(|&i| targets[i]).collect();
        match fit_group(x, y, &positions, settings) {
            Ok(fitted) => {
                for (&index, peak) in group.iter().zip(fitted) {
                    results[index] = Some(Ok(peak));
                }
            }
            Err(error) => {
                for &index in &group {
                    results[index] = Some(Err(error.clone()));
                }
            }
        }
    }
    results
        .into_iter()
        .map(|r| r.expect("every target belongs to a group"))
        .collect()
}

/// Model of one window: peaks plus background, parameters stacked peak after peak, then the
/// background.
struct WindowModel<'a> {
    x: &'a [f64],
    y: &'a [f64],
    template: Vec<Peak>,
    background: Background,
}

impl WindowModel<'_> {
    fn peak_parameter_count(&self) -> usize {
        self.template
            .iter()
            .map(|p| p.shape().parameters().len())
            .sum()
    }

    /// Peaks and background for a parameter vector.
    fn unpack(&self, parameters: &[f64]) -> (Vec<Peak>, Background) {
        let mut offset = 0;
        let peaks = self
            .template
            .iter()
            .map(|template| {
                let mut peak = *template;
                let count = peak.shape().parameters().len();
                peak.set_values(&parameters[offset..offset + count]);
                offset += count;
                peak
            })
            .collect();
        let mut background = self.background;
        background.values[0] = parameters[offset];
        if background.kind == BackgroundKind::Linear {
            background.values[1] = parameters[offset + 1];
        }
        (peaks, background)
    }

    fn model(&self, parameters: &[f64]) -> Vec<f64> {
        let (peaks, background) = self.unpack(parameters);
        self.x
            .iter()
            .map(|&x| background.value(x) + peaks.iter().map(|p| p.value(x)).sum::<f64>())
            .collect()
    }
}

impl LeastSquares for WindowModel<'_> {
    fn residual_count(&self) -> usize {
        self.x.len()
    }

    fn evaluate(
        &mut self,
        parameters: &[f64],
        residuals: &mut DVector<f64>,
        mut jacobian: Option<&mut DMatrix<f64>>,
    ) {
        let (peaks, background) = self.unpack(parameters);
        let background_offset = self.peak_parameter_count();
        for (i, (&x, &y)) in self.x.iter().zip(self.y).enumerate() {
            let mut model = background.value(x);
            let mut offset = 0;
            for peak in &peaks {
                let count = peak.shape().parameters().len();
                match jacobian.as_deref_mut() {
                    Some(jacobian) => {
                        let (value, gradient) = peak.value_and_gradient(x);
                        model += value;
                        for k in 0..count {
                            jacobian[(i, offset + k)] = -gradient[k];
                        }
                    }
                    None => model += peak.value(x),
                }
                offset += count;
            }
            if let Some(jacobian) = jacobian.as_deref_mut() {
                let gradient = background.gradient(x);
                for k in 0..background.kind.parameter_count() {
                    jacobian[(i, background_offset + k)] = -gradient[k];
                }
            }
            residuals[i] = y - model;
        }
    }
}

/// Multipliers of the starting FWHM, shape parameter and area (PDIndexer's eleven starts).
const STARTS: [(f64, f64, f64); 11] = [
    (1.0, 1.0, 1.0),
    (1.0, 1.0, 2.0),
    (1.0, 1.0, 0.5),
    (0.5, 1.0, 1.0),
    (0.5, 1.0, 2.0),
    (0.5, 1.0, 0.5),
    (2.0, 1.0, 1.0),
    (2.0, 1.0, 0.5),
    (2.0, 1.0, 2.0),
    (1.0, 1.5, 1.0),
    (1.0, 0.5, 1.0),
];

fn fit_group(
    x: &[f64],
    y: &[f64],
    targets: &[f64],
    settings: &PeakFitSettings,
) -> Result<Vec<FittedPeak>, PeakFitError> {
    let range = settings.search_range;
    let low = targets.iter().copied().fold(f64::INFINITY, f64::min) - range;
    let high = targets.iter().copied().fold(f64::NEG_INFINITY, f64::max) + range;
    let first = x.partition_point(|&v| v < low);
    let last = x.partition_point(|&v| v <= high);
    let (wx, wy) = (&x[first..last], &y[first..last]);
    let shape = settings.shape;
    let parameter_count =
        targets.len() * shape.parameters().len() + settings.background.parameter_count();
    if wx.len() <= parameter_count {
        return Err(PeakFitError::TooFewPoints {
            points: wx.len(),
            parameters: parameter_count,
        });
    }

    // Starting background: lowest intensity of the window.
    let floor = wy.iter().copied().fold(f64::INFINITY, f64::min);
    let origin = (wx[0] + wx[wx.len() - 1]) / 2.0;
    let background = Background::new(settings.background, origin, floor);
    // Area above the floor, shared between the lines in proportion to the intensity above the
    // floor at each calculated position.
    let total_area: f64 = wx
        .windows(2)
        .zip(wy.windows(2))
        .map(|(xs, ys)| (xs[1] - xs[0]) * ((ys[0] + ys[1]) / 2.0 - floor))
        .sum();
    if total_area <= 0.0 {
        return Err(PeakFitError::NoSignal);
    }
    let above: Vec<f64> = targets
        .iter()
        .map(|&t| {
            let i = wx.partition_point(|&v| v < t).min(wx.len() - 1);
            (wy[i] - floor).max(0.0)
        })
        .collect();
    let above_sum: f64 = above.iter().sum();
    let shares: Vec<f64> = if above_sum > 0.0 {
        above.iter().map(|a| a / above_sum).collect()
    } else {
        vec![1.0 / targets.len() as f64; targets.len()]
    };
    let fwhm = settings.initial_fwhm.unwrap_or(range / 2.0);

    let template: Vec<Peak> = targets
        .iter()
        .zip(&shares)
        .map(|(&t, &share)| Peak::new(shape, t, total_area * share, fwhm))
        .collect();
    let mut model = WindowModel {
        x: wx,
        y: wy,
        template,
        background,
    };

    let mut bounds = Vec::with_capacity(parameter_count);
    for &target in targets {
        for parameter in shape.parameters() {
            bounds.push(match parameter {
                PeakParameter::Position => (target - range, target + range),
                // A peak wider than four search ranges is not a peak of this window.
                PeakParameter::Fwhm => (range * 1e-4, range * 4.0),
                other => other.bounds(),
            });
        }
    }
    for _ in 0..settings.background.parameter_count() {
        bounds.push((f64::NEG_INFINITY, f64::INFINITY));
    }

    let mut best: Option<(f64, crate::fit::FitOutcome)> = None;
    for (fwhm_factor, shape_factor, area_factor) in STARTS {
        let mut start = Vec::with_capacity(parameter_count);
        for peak in &model.template {
            for (k, parameter) in shape.parameters().iter().enumerate() {
                let value = peak.values()[k];
                let value = match parameter {
                    PeakParameter::Fwhm => value * fwhm_factor,
                    PeakParameter::Area => value * area_factor,
                    PeakParameter::Position | PeakParameter::Asymmetry => value,
                    _ => value * shape_factor,
                };
                let (min, max) = bounds[start.len()];
                start.push(value.clamp(min, max));
            }
        }
        start.extend(&background.values[..settings.background.parameter_count()]);
        let outcome = match levenberg_marquardt(&mut model, &start, &bounds, &FitOptions::default())
        {
            Ok(outcome) => outcome,
            Err(error) if best.is_none() && fwhm_factor == 1.0 && area_factor == 1.0 => {
                return Err(error.into());
            }
            Err(_) => continue,
        };
        if best.as_ref().is_none_or(|(chi2, _)| outcome.chi2 < *chi2) {
            best = Some((outcome.chi2, outcome));
        }
    }
    let (_, outcome) = best.ok_or(PeakFitError::NoSignal)?;

    let (peaks, background) = model.unpack(&outcome.parameters);
    let calculated = model.model(&outcome.parameters);
    let (sum, count) = calculated
        .iter()
        .zip(wy)
        .filter(|(c, _)| **c != 0.0)
        .fold((0.0, 0usize), |(s, n), (c, o)| {
            (s + ((c - o) / c).powi(2), n + 1)
        });
    let relative_residual = if count > 0 {
        sum / count as f64
    } else {
        f64::NAN
    };
    let mut offset = 0;
    Ok(peaks
        .into_iter()
        .map(|peak| {
            let count = peak.shape().parameters().len();
            let errors = outcome.errors[offset..offset + count].to_vec();
            offset += count;
            FittedPeak {
                peak,
                errors,
                background,
                window: (low, high),
                points: wx.len(),
                group_size: targets.len(),
                reduced_chi2: outcome.reduced_chi2(),
                relative_residual,
                converged: outcome.converged,
            }
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    /// Deterministic normal deviates (SplitMix64 + Box–Muller).
    struct Noise(u64);

    impl Noise {
        fn uniform(&mut self) -> f64 {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
        }
        fn normal(&mut self) -> f64 {
            let (u, v) = (self.uniform().max(1e-300), self.uniform());
            (-2.0 * u.ln()).sqrt() * (2.0 * std::f64::consts::PI * v).cos()
        }
        /// Counting noise: Poisson approximated by a normal of variance `mean` (counts ≫ 1).
        fn counts(&mut self, mean: f64) -> f64 {
            mean + mean.sqrt() * self.normal()
        }
    }

    fn synthetic(peaks: &[Peak], seed: u64) -> (Vec<f64>, Vec<f64>) {
        let mut noise = Noise(seed);
        let x: Vec<f64> = (0..600).map(|i| 9.0 + i as f64 * 0.002).collect();
        let y = x
            .iter()
            .map(|&x| {
                let mean = 200.0 + 30.0 * (x - 9.6) + peaks.iter().map(|p| p.value(x)).sum::<f64>();
                noise.counts(mean)
            })
            .collect();
        (x, y)
    }

    #[test]
    fn single_peak_parameters_within_errors() {
        for shape in PeakShape::ALL {
            let mut truth = Peak::new(shape, 9.5034, 300.0, 0.05);
            match shape {
                PeakShape::PseudoVoigt => truth.set_values(&[9.5034, 300.0, 0.05, 0.4]),
                PeakShape::PearsonVii => truth.set_values(&[9.5034, 300.0, 0.05, 1.8]),
                PeakShape::SplitPseudoVoigt => {
                    truth.set_values(&[9.5034, 300.0, 0.05, 0.5, 0.4, 0.4]);
                }
                PeakShape::SplitPearsonVii => {
                    truth.set_values(&[9.5034, 300.0, 0.05, 0.5, 1.8, 1.8]);
                }
            }
            let (x, y) = synthetic(&[truth], 7);
            let settings = PeakFitSettings {
                shape,
                ..PeakFitSettings::default()
            };
            // The calculated position is 0.03° off, as from a rough first guess.
            let fit = fit_peaks(&x, &y, &[9.53], &settings).remove(0).unwrap();
            assert!(fit.converged, "{shape}");
            for (k, parameter) in shape.parameters().iter().enumerate() {
                let (value, error) = (fit.peak.values()[k], fit.errors[k]);
                assert!(error.is_finite() && error > 0.0, "{shape} {parameter}");
                assert!(
                    (value - truth.values()[k]).abs() < 4.0 * error,
                    "{shape} {parameter}: {value} ± {error}, true {}",
                    truth.values()[k]
                );
            }
            // Uniform weights: the reduced χ² is the mean variance, i.e. the mean count, of
            // the window.
            let (low, high) = fit.window;
            let inside: Vec<f64> = x
                .iter()
                .copied()
                .filter(|v| (low..=high).contains(v))
                .collect();
            let mean_count = inside
                .iter()
                .map(|&v| 200.0 + 30.0 * (v - 9.6) + truth.value(v))
                .sum::<f64>()
                / inside.len() as f64;
            assert_relative_eq!(fit.reduced_chi2 / mean_count, 1.0, max_relative = 0.3);
        }
    }

    #[test]
    fn position_errors_are_calibrated() {
        // Pulls (fitted − true)/σ over 40 noise realisations: standard deviation near 1.
        let truth = Peak::new(PeakShape::PseudoVoigt, 9.5034, 300.0, 0.05);
        let pulls: Vec<f64> = (0..40)
            .map(|seed| {
                let (x, y) = synthetic(&[truth], 100 + seed);
                let fit = fit_peaks(&x, &y, &[9.51], &PeakFitSettings::default())
                    .remove(0)
                    .unwrap();
                (fit.peak.position() - truth.position()) / fit.position_error()
            })
            .collect();
        let mean = pulls.iter().sum::<f64>() / pulls.len() as f64;
        let spread = (pulls.iter().map(|p| (p - mean).powi(2)).sum::<f64>() / 39.0).sqrt();
        assert!(mean.abs() < 0.5, "mean pull {mean}");
        assert!((0.7..1.4).contains(&spread), "pull spread {spread}");
    }

    #[test]
    fn overlapping_peaks_are_decomposed() {
        let a = Peak::new(PeakShape::PseudoVoigt, 9.50, 300.0, 0.05);
        let b = Peak::new(PeakShape::PseudoVoigt, 9.56, 150.0, 0.05);
        let (x, y) = synthetic(&[a, b], 11);
        let settings = PeakFitSettings {
            decomposition: true,
            ..PeakFitSettings::default()
        };
        let fits = fit_peaks(&x, &y, &[9.565, 9.505], &settings);
        let (fb, fa) = (fits[0].as_ref().unwrap(), fits[1].as_ref().unwrap());
        assert_eq!(fa.group_size, 2);
        assert_relative_eq!(fa.window.0, 9.405, epsilon = 1e-12);
        assert_relative_eq!(fa.window.1, 9.665, epsilon = 1e-12);
        for (fit, truth) in [(fa, a), (fb, b)] {
            assert!((fit.peak.position() - truth.position()).abs() < 4.0 * fit.position_error());
            assert!((fit.peak.area() - truth.area()).abs() < 4.0 * fit.errors[1]);
        }
        // Without decomposition each line is fitted alone in its own window.
        let alone = fit_peaks(&x, &y, &[9.565, 9.505], &PeakFitSettings::default());
        assert_eq!(alone[0].as_ref().unwrap().group_size, 1);
    }

    #[test]
    fn empty_windows_are_reported() {
        let x: Vec<f64> = (0..1000).map(|i| f64::from(i) * 0.01).collect();
        let y = vec![1.0; 1000];
        let results = fit_peaks(&x, &y, &[20.0, 5.0], &PeakFitSettings::default());
        assert!(matches!(
            results[0],
            Err(PeakFitError::TooFewPoints { points: 0, .. })
        ));
        assert_eq!(results[1], Err(PeakFitError::NoSignal));
    }

    fn read_xy(path: &str) -> (Vec<f64>, Vec<f64>) {
        let text = std::fs::read_to_string(path).unwrap();
        text.lines()
            .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
            .map(|l| {
                let mut columns = l.split_whitespace().map(|v| v.parse::<f64>().unwrap());
                (columns.next().unwrap(), columns.next().unwrap())
            })
            .unzip()
    }

    /// Same fits as PDIndexer on `gold_dioptas.xy` (Sym PV, search range 0.1°, linear
    /// background, no decomposition), from the calculated positions of its CSV export.
    ///
    /// PDIndexer's positions are not reproduced exactly: it keeps the first of its eleven starts
    /// whose relative residual is "small enough" rather than the best one, and the window it
    /// used was centred on the cell of the moment, not the refined one of the CSV. Its own
    /// quality measure (mean squared relative residual, independent of the intensity scale) is
    /// lower here on every line, and the positions agree to 0.01°. Its intensity column is not
    /// in the units of the file (100 to 230 times our areas), so it is not compared.
    #[test]
    fn gold_matches_pdindexer() {
        let data = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data/");
        let (x, y) = read_xy(&format!("{data}xy/gold_dioptas.xy"));
        let csv =
            std::fs::read_to_string(format!("{data}pdindexer/res_pdindexer_gold.csv")).unwrap();
        // Calculated X, observed X, σ, FWHM, intensity, residual (%).
        let rows: Vec<Vec<f64>> = csv
            .lines()
            .skip(1)
            .map(|l| {
                l.split(',')
                    .skip(2)
                    .filter_map(|v| v.parse().ok())
                    .collect()
            })
            .filter(|r: &Vec<f64>| r.len() == 6 && r[1].is_finite())
            .collect();
        assert_eq!(rows.len(), 9);
        let targets: Vec<f64> = rows.iter().map(|r| r[0]).collect();
        let fits = fit_peaks(&x, &y, &targets, &PeakFitSettings::default());
        for (row, fit) in rows.iter().zip(fits) {
            let fit = fit.unwrap();
            assert!(fit.converged);
            assert!((fit.peak.position() - row[1]).abs() < 0.01, "{}", row[0]);
            assert!(100.0 * fit.relative_residual <= row[5], "{}", row[0]);
            assert_relative_eq!(fit.peak.fwhm(), row[3], max_relative = 0.35);
            assert!(fit.position_error() > 0.0 && fit.position_error() < 0.003);
            // 111 and 220, strong and isolated: same position within the error.
            if [9.3385391389359, 15.278120282711491].contains(&row[0]) {
                assert!((fit.peak.position() - row[1]).abs() < row[2]);
            }
        }
    }
}
