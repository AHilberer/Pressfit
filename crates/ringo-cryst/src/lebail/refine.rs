//! Le Bail refinement: extraction of the intensities alternated with least-squares passes on the
//! other parameters, freed in stages.
//!
//! Each cycle extracts the intensities ([`LeBailModel::extract_intensities`]) at the current
//! parameters, then runs Levenberg-Marquardt on the parameters of the current stage with the
//! intensities held. The stages free the parameters in the order that keeps a rough start from
//! diverging ([`LeBailStage`]): background, then cells, then W, then U, V and η₀, then
//! everything. A stage ends when Rwp stops improving.
//!
//! Weights: 1/σ² when the profile gives uncertainties, otherwise 1/y_obs (counting statistics),
//! or uniform. The errors are scaled by the reduced χ², as in the peak fits. Correlated residuals
//! (always present in a Le Bail fit) make them optimistic all the same: the statistics give a
//! correction factor for that ([`LeBailStatistics::correlation_factor`], after Bérar & Lelann,
//! J. Appl. Cryst. 24, 1–5, 1991).

use nalgebra::{DMatrix, DVector};
use ringo_core::{FitOptions, LeastSquares, levenberg_marquardt};

use super::model::{LeBailModel, LeBailParameter, WidthParameter};
use crate::error::CrystError;

/// Weights of the points.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum LeBailWeighting {
    /// 1/σ² from the uncertainties of the profile, or 1/y_obs without them (y_obs bounded below
    /// by the median of |y_obs|).
    #[default]
    Statistical,
    /// The same weight for every point.
    Uniform,
}

/// The points of a profile that a Le Bail fit uses, with their weights.
#[derive(Debug, Clone, PartialEq)]
pub struct LeBailData {
    two_theta: Vec<f64>,
    observed: Vec<f64>,
    weights: Vec<f64>,
}

impl LeBailData {
    /// The points (2θ in degrees, increasing) kept by `keep`, e.g. the fit range without its
    /// excluded regions.
    ///
    /// # Errors
    /// [`CrystError::Refinement`] if the arrays differ in length, a value is not finite, 2θ does
    /// not increase or no point is kept.
    pub fn new(
        two_theta: &[f64],
        observed: &[f64],
        sigma: Option<&[f64]>,
        weighting: LeBailWeighting,
        keep: impl Fn(f64) -> bool,
    ) -> Result<Self, CrystError> {
        let invalid = |message: &str| CrystError::Refinement(message.to_owned());
        if observed.len() != two_theta.len() || sigma.is_some_and(|s| s.len() != two_theta.len()) {
            return Err(invalid("the profile arrays differ in length"));
        }
        if two_theta.iter().chain(observed).any(|v| !v.is_finite()) {
            return Err(invalid("the profile has values that are not finite"));
        }
        if two_theta.windows(2).any(|pair| pair[1] <= pair[0]) {
            return Err(invalid("2θ must increase from point to point"));
        }
        // Floor of 1/y_obs weights, so that intensities near zero or negative (a profile whose
        // background was subtracted) do not get huge weights: the median of |y_obs| (about the
        // background level), and at least 0.1 % of the largest intensity.
        let mut magnitudes: Vec<f64> = observed.iter().map(|y| y.abs()).collect();
        magnitudes.sort_by(f64::total_cmp);
        let largest = magnitudes.last().copied().unwrap_or(0.0);
        let median = magnitudes.get(magnitudes.len() / 2).copied().unwrap_or(0.0);
        let floor = median.max(largest * 1e-3).max(f64::MIN_POSITIVE);
        let mut data = Self {
            two_theta: Vec::new(),
            observed: Vec::new(),
            weights: Vec::new(),
        };
        for i in 0..two_theta.len() {
            if !keep(two_theta[i]) {
                continue;
            }
            let weight = match (weighting, sigma) {
                (LeBailWeighting::Uniform, _) => 1.0,
                (LeBailWeighting::Statistical, Some(sigma)) if sigma[i] > 0.0 => {
                    1.0 / (sigma[i] * sigma[i])
                }
                (LeBailWeighting::Statistical, _) => 1.0 / observed[i].max(floor),
            };
            data.two_theta.push(two_theta[i]);
            data.observed.push(observed[i]);
            data.weights.push(weight);
        }
        if data.two_theta.is_empty() {
            return Err(invalid("no point in the fit range"));
        }
        Ok(data)
    }

    /// 2θ of the points (degrees).
    #[must_use]
    pub fn two_theta(&self) -> &[f64] {
        &self.two_theta
    }

    /// Observed intensities.
    #[must_use]
    pub fn observed(&self) -> &[f64] {
        &self.observed
    }

    /// Weights.
    #[must_use]
    pub fn weights(&self) -> &[f64] {
        &self.weights
    }

    /// Number of points.
    #[must_use]
    pub fn len(&self) -> usize {
        self.two_theta.len()
    }

    /// Whether there is no point (never true for data built by [`Self::new`]).
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.two_theta.is_empty()
    }
}

/// Agreement indices of a calculated profile.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LeBailStatistics {
    /// Weighted profile R: √(Σ w (y_obs − y_calc)² / Σ w y_obs²).
    pub rwp: f64,
    /// Profile R: Σ |y_obs − y_calc| / Σ |y_obs|.
    pub rp: f64,
    /// Expected R: √((N − P) / Σ w y_obs²).
    pub rexp: f64,
    /// Reduced χ²: Σ w (y_obs − y_calc)² / (N − P) = (Rwp / Rexp)².
    pub reduced_chi2: f64,
    /// Number of points N.
    pub points: usize,
    /// Number of refined parameters P (the extracted intensities are not counted).
    pub parameters: usize,
    /// Factor (≥ 1) by which serial correlation of the residuals inflates the errors: multiply
    /// the errors by it for a more realistic estimate. See [`correlation_factor`].
    pub correlation_factor: f64,
}

impl LeBailStatistics {
    /// Indices of `calculated` against `data`, with `parameters` refined parameters.
    #[must_use]
    pub fn compute(data: &LeBailData, calculated: &[f64], parameters: usize) -> Self {
        let (mut weighted_residual, mut weighted_observed) = (0.0, 0.0);
        let (mut absolute_residual, mut absolute_observed) = (0.0, 0.0);
        for i in 0..data.len() {
            let (y, w) = (data.observed[i], data.weights[i]);
            let residual = y - calculated[i];
            weighted_residual += w * residual * residual;
            weighted_observed += w * y * y;
            absolute_residual += residual.abs();
            absolute_observed += y.abs();
        }
        let freedom = data.len().saturating_sub(parameters) as f64;
        let weighted: Vec<f64> = (0..data.len())
            .map(|i| data.weights[i].sqrt() * (data.observed[i] - calculated[i]))
            .collect();
        Self {
            correlation_factor: correlation_factor(&data.two_theta, &weighted),
            rwp: (weighted_residual / weighted_observed).sqrt(),
            rp: absolute_residual / absolute_observed,
            rexp: (freedom / weighted_observed).sqrt(),
            reduced_chi2: weighted_residual / freedom,
            points: data.len(),
            parameters,
        }
    }
}

/// A stage of the refinement; each one frees the parameters of the previous ones and more.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LeBailStage {
    /// Background coefficients.
    Background,
    /// + cell parameters.
    Cell,
    /// + W.
    Width,
    /// + U, V and η₀.
    Shape,
    /// + η₁: everything.
    All,
}

impl LeBailStage {
    /// The stages in order.
    pub const ALL: [Self; 5] = [
        Self::Background,
        Self::Cell,
        Self::Width,
        Self::Shape,
        Self::All,
    ];

    /// Name for progress messages.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Background => "background",
            Self::Cell => "cells",
            Self::Width => "widths",
            Self::Shape => "peak shapes",
            Self::All => "all parameters",
        }
    }

    /// Whether the stage refines `parameter`.
    #[must_use]
    pub const fn refines(self, parameter: LeBailParameter) -> bool {
        let level = match parameter {
            LeBailParameter::Background(_) => 0,
            LeBailParameter::Cell { .. } => 1,
            LeBailParameter::Width {
                parameter: WidthParameter::W,
                ..
            } => 2,
            LeBailParameter::Width {
                parameter: WidthParameter::U | WidthParameter::V | WidthParameter::Eta0,
                ..
            } => 3,
            LeBailParameter::Width {
                parameter: WidthParameter::Eta1,
                ..
            } => 4,
        };
        level <= self as usize
    }
}

/// Settings of a refinement.
#[derive(Debug, Clone, PartialEq)]
pub struct LeBailSettings {
    /// Stages to run, in order ([`LeBailStage::ALL`] by default).
    pub stages: Vec<LeBailStage>,
    /// Parameters never refined (kept at their value).
    pub fixed: Vec<LeBailParameter>,
    /// Maximum number of cycles (extraction + least squares) per stage.
    pub max_cycles: usize,
    /// A stage ends when Rwp changes by less than this, relative, from one cycle to the next.
    pub rwp_tolerance: f64,
    /// Least-squares iterations per cycle.
    pub iterations_per_cycle: usize,
}

impl Default for LeBailSettings {
    fn default() -> Self {
        Self {
            stages: LeBailStage::ALL.to_vec(),
            fixed: Vec::new(),
            max_cycles: 20,
            rwp_tolerance: 1e-4,
            iterations_per_cycle: 20,
        }
    }
}

/// Progress of a refinement, reported after each cycle.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LeBailProgress {
    /// Stage being run.
    pub stage: LeBailStage,
    /// Its position in the list of stages (from 0).
    pub stage_index: usize,
    /// Number of stages.
    pub stage_count: usize,
    /// Cycle within the stage (from 1).
    pub cycle: usize,
    /// Rwp after the cycle.
    pub rwp: f64,
}

/// Result of a refinement.
#[derive(Debug, Clone, PartialEq)]
pub struct LeBailOutcome {
    /// The refined model, with the extracted intensities.
    pub model: LeBailModel,
    /// The parameters refined in the last stage and their one-σ errors (NaN for a parameter the
    /// data do not determine).
    pub errors: Vec<(LeBailParameter, f64)>,
    /// Agreement indices at the end.
    pub statistics: LeBailStatistics,
    /// Rwp at the end of each stage run.
    pub stage_rwp: Vec<(LeBailStage, f64)>,
    /// Whether the refinement was stopped before the end (by the progress callback).
    pub stopped: bool,
}

impl LeBailOutcome {
    /// One-σ error of a parameter refined in the last stage.
    #[must_use]
    pub fn error(&self, parameter: LeBailParameter) -> Option<f64> {
        self.errors
            .iter()
            .find(|(p, _)| *p == parameter)
            .map(|(_, e)| *e)
    }
}

/// Sets the constant term of the background to a low quantile of the observed intensities (the
/// level between the peaks) and the other terms to zero: a start for the first stage.
pub fn estimate_background(model: &mut LeBailModel, data: &LeBailData) {
    let mut sorted = data.observed.clone();
    sorted.sort_by(f64::total_cmp);
    let level = sorted[sorted.len() / 5];
    let coefficients = model.background.coefficients_mut();
    coefficients.fill(0.0);
    if let Some(first) = coefficients.first_mut() {
        *first = level;
    }
}

/// Refines `model` against `data`. `progress` is called after each cycle; returning false stops
/// the refinement, which then returns its current state.
///
/// The reflection lists of the phases are not regenerated: generate them, before, over the fit
/// range widened by a few FWHM.
///
/// # Errors
/// [`CrystError::Refinement`] if the model cannot be calculated at the start (width not
/// defined at some reflection) or a least-squares pass fails.
pub fn refine_le_bail(
    model: &LeBailModel,
    data: &LeBailData,
    settings: &LeBailSettings,
    mut progress: impl FnMut(LeBailProgress) -> bool,
) -> Result<LeBailOutcome, CrystError> {
    let mut model = model.clone();
    let all_parameters = model.parameters();
    let mut calculated = vec![0.0; data.len()];
    let mut errors = Vec::new();
    let mut stage_rwp = Vec::new();
    let mut refined_count = 0;
    let mut stopped = false;

    'stages: for (stage_index, &stage) in settings.stages.iter().enumerate() {
        let parameters: Vec<LeBailParameter> = all_parameters
            .iter()
            .copied()
            .filter(|p| stage.refines(*p) && !settings.fixed.contains(p))
            .collect();
        let mut previous_rwp = f64::INFINITY;
        let mut rwp = f64::NAN;
        for cycle in 1..=settings.max_cycles.max(1) {
            if !model.extract_intensities(&data.two_theta, &data.observed) {
                return Err(CrystError::Refinement(format!(
                    "the peak width is not defined at some reflection (U tan²θ + V tanθ + W ≤ 0) \
                     or above the largest FWHM ({}°)",
                    model.max_fwhm
                )));
            }
            if !parameters.is_empty() {
                let outcome = least_squares(&mut model, data, &parameters, settings)?;
                errors = parameters.iter().copied().zip(outcome).collect();
                refined_count = parameters.len();
            }
            model.calculate(&data.two_theta, &mut calculated);
            // Rwp only: the full statistics (correlation factor) are computed once at the end.
            rwp = weighted_profile_r(data, &calculated);
            let report = LeBailProgress {
                stage,
                stage_index,
                stage_count: settings.stages.len(),
                cycle,
                rwp,
            };
            if !progress(report) {
                stopped = true;
                stage_rwp.push((stage, rwp));
                break 'stages;
            }
            if (previous_rwp - rwp).abs() <= settings.rwp_tolerance * rwp {
                break;
            }
            previous_rwp = rwp;
        }
        stage_rwp.push((stage, rwp));
    }

    // Final extraction at the refined parameters, so that the intensities match them.
    if !stopped {
        model.extract_intensities(&data.two_theta, &data.observed);
    }
    model.calculate(&data.two_theta, &mut calculated);
    Ok(LeBailOutcome {
        statistics: LeBailStatistics::compute(data, &calculated, refined_count),
        model,
        errors,
        stage_rwp,
        stopped,
    })
}

/// One least-squares pass on `parameters` (intensities held); updates the model and returns the
/// errors of the parameters.
fn least_squares(
    model: &mut LeBailModel,
    data: &LeBailData,
    parameters: &[LeBailParameter],
    settings: &LeBailSettings,
) -> Result<Vec<f64>, CrystError> {
    let bounds: Vec<(f64, f64)> = parameters.iter().map(|p| bounds(*p)).collect();
    let initial: Vec<f64> = parameters
        .iter()
        .zip(&bounds)
        .map(|(p, (min, max))| model.get(*p).map(|value| value.clamp(*min, *max)))
        .collect::<Result<_, _>>()?;
    let mut problem = Problem {
        model: model.clone(),
        data,
        parameters,
        sqrt_weights: data.weights.iter().map(|w| w.sqrt()).collect(),
        calculated: vec![0.0; data.len()],
    };
    let options = FitOptions {
        max_iterations: settings.iterations_per_cycle.max(1),
        cost_tolerance: 1e-10,
        step_tolerance: 1e-10,
        scale_by_reduced_chi2: true,
    };
    let outcome = levenberg_marquardt(&mut problem, &initial, &bounds, &options)
        .map_err(|error| CrystError::Refinement(error.to_string()))?;
    for (parameter, value) in parameters.iter().zip(&outcome.parameters) {
        model.set(*parameter, *value)?;
    }
    Ok(outcome.errors)
}

/// Error inflation from the serial correlation of weighted residuals `residuals` at increasing
/// `two_theta`, in the spirit of Bérar & Lelann (J. Appl. Cryst. 24, 1–5, 1991): neighbouring
/// points of a profile share the misfit of the same peaks, so they count as fewer independent
/// observations than there are points, and least-squares errors are too small.
///
/// With ρₖ the autocorrelation of the residuals at lag k, the variance of a parameter grows by
/// 1 + 2 Σ ρₖ (sum over the lags until ρₖ stops being positive); the factor returned is its square
/// root, at least 1. For residuals correlated as ρₖ = ρᵏ this is √((1 + ρ) / (1 − ρ)); for
/// independent residuals, 1. Pairs of points across a gap of the data (an excluded region: a 2θ
/// step over 1.5 times the median step) are not counted.
#[must_use]
pub fn correlation_factor(two_theta: &[f64], residuals: &[f64]) -> f64 {
    let n = two_theta.len().min(residuals.len());
    if n < 4 {
        return 1.0;
    }
    let mut steps: Vec<f64> = two_theta[..n].windows(2).map(|p| p[1] - p[0]).collect();
    steps.sort_by(f64::total_cmp);
    let gap = 1.5 * steps[steps.len() / 2];
    // Segment of each point: a new one starts after each gap.
    let mut segment = vec![0usize; n];
    for i in 1..n {
        segment[i] = segment[i - 1] + usize::from(two_theta[i] - two_theta[i - 1] > gap);
    }
    let c0: f64 = residuals[..n].iter().map(|r| r * r).sum();
    if c0 <= 0.0 || !c0.is_finite() {
        return 1.0;
    }
    let mut sum = 0.0;
    for lag in 1..n / 4 {
        let ck: f64 = (0..n - lag)
            .filter(|&i| segment[i] == segment[i + lag])
            .map(|i| residuals[i] * residuals[i + lag])
            .sum();
        let rho = ck / c0;
        if rho <= 0.0 {
            break;
        }
        sum += rho;
    }
    (1.0 + 2.0 * sum).max(1.0).sqrt()
}

/// Rwp of `calculated` against `data` (see [`LeBailStatistics::rwp`]).
fn weighted_profile_r(data: &LeBailData, calculated: &[f64]) -> f64 {
    let (mut residual, mut observed) = (0.0, 0.0);
    for i in 0..data.len() {
        let (y, w) = (data.observed[i], data.weights[i]);
        residual += w * (y - calculated[i]).powi(2);
        observed += w * y * y;
    }
    (residual / observed).sqrt()
}

/// Allowed range of a parameter. Widths are not bounded: where H² ≤ 0 the model is NaN and the
/// solver rejects the step.
fn bounds(parameter: LeBailParameter) -> (f64, f64) {
    match parameter {
        LeBailParameter::Cell { parameter, .. } if parameter.is_length() => (1e-3, f64::INFINITY),
        LeBailParameter::Cell { .. } => (1.0, 179.0),
        LeBailParameter::Width {
            parameter: WidthParameter::Eta0,
            ..
        } => (0.0, 1.0),
        LeBailParameter::Width {
            parameter: WidthParameter::Eta1,
            ..
        } => (-0.05, 0.05),
        LeBailParameter::Background(_) | LeBailParameter::Width { .. } => {
            (f64::NEG_INFINITY, f64::INFINITY)
        }
    }
}

struct Problem<'a> {
    model: LeBailModel,
    data: &'a LeBailData,
    parameters: &'a [LeBailParameter],
    sqrt_weights: Vec<f64>,
    calculated: Vec<f64>,
}

impl LeastSquares for Problem<'_> {
    fn residual_count(&self) -> usize {
        self.data.len()
    }

    fn evaluate(
        &mut self,
        values: &[f64],
        residuals: &mut DVector<f64>,
        jacobian: Option<&mut DMatrix<f64>>,
    ) {
        for (parameter, value) in self.parameters.iter().zip(values) {
            if self.model.set(*parameter, *value).is_err() {
                residuals.fill(f64::NAN);
                return;
            }
        }
        let x = &self.data.two_theta;
        match jacobian {
            Some(jacobian) => {
                self.model.calculate_with_jacobian(
                    x,
                    self.parameters,
                    &mut self.calculated,
                    jacobian,
                );
                // r = √w (y_obs − y_calc): ∂r/∂p = −√w ∂y/∂p.
                for (i, sqrt_weight) in self.sqrt_weights.iter().enumerate() {
                    jacobian.row_mut(i).scale_mut(-sqrt_weight);
                }
            }
            None => self.model.calculate(x, &mut self.calculated),
        }
        for i in 0..x.len() {
            residuals[i] = self.sqrt_weights[i] * (self.data.observed[i] - self.calculated[i]);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cell::UnitCell;
    use crate::constraints::CellParameter;
    use crate::lebail::{LeBailPhase, PeakWidth};
    use crate::reflections::{ReflectionGenerator, ReflectionRange};
    use crate::space_group::SpaceGroup;
    use approx::assert_relative_eq;
    use ringo_core::ChebyshevBackground;

    const LAMBDA: f64 = 0.3738;

    /// Reproducible Gaussian noise (xorshift64* and Box-Muller).
    struct Noise(u64);

    impl Noise {
        fn uniform(&mut self) -> f64 {
            self.0 ^= self.0 >> 12;
            self.0 ^= self.0 << 25;
            self.0 ^= self.0 >> 27;
            let bits = self.0.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 11;
            (bits as f64 + 0.5) / (1_u64 << 53) as f64
        }

        fn gaussian(&mut self) -> f64 {
            let (u, v) = (self.uniform(), self.uniform());
            (-2.0 * u.ln()).sqrt() * (2.0 * std::f64::consts::PI * v).cos()
        }
    }

    fn grid(low: f64, high: f64, step: f64) -> Vec<f64> {
        let count = ((high - low) / step).round() as usize + 1;
        (0..count).map(|i| low + step * i as f64).collect()
    }

    fn phase(symbol: &str, cell: UnitCell, width: PeakWidth, range: (f64, f64)) -> LeBailPhase {
        let group = SpaceGroup::from_symbol(symbol).unwrap();
        let mut phase = LeBailPhase::new(*group.constraints(), &cell, width).unwrap();
        phase
            .generate_reflections(
                &ReflectionGenerator::new(&group).unwrap(),
                ReflectionRange::TwoTheta {
                    min: range.0,
                    max: range.1,
                    wavelength: LAMBDA,
                },
            )
            .unwrap();
        phase
    }

    /// Counts with Poisson-like noise (σ = √y) from a model.
    fn synthetic(model: &LeBailModel, x: &[f64], seed: u64) -> Vec<f64> {
        let mut y = vec![0.0; x.len()];
        model.calculate(x, &mut y);
        let mut noise = Noise(seed);
        y.iter().map(|v| v + v.sqrt() * noise.gaussian()).collect()
    }

    fn instrument() -> PeakWidth {
        PeakWidth {
            u: 0.004,
            v: -0.001,
            w: 0.0004,
            eta0: 0.4,
            eta1: 0.005,
        }
    }

    fn set_intensities(model: &mut LeBailModel, scale: f64) {
        for (k, reflection) in model
            .phases
            .iter_mut()
            .flat_map(|p| &mut p.reflections)
            .enumerate()
        {
            reflection.intensity = scale * (0.3 + 0.7 / (1.0 + k as f64 * 0.4));
        }
    }

    /// A start as after setting the cells by hand: cells off by `offset` (relative), the
    /// widths a single guessed FWHM, the background estimated, every intensity at its
    /// multiplicity.
    fn start_from(truth: &LeBailModel, data: &LeBailData, offset: f64) -> LeBailModel {
        let mut start = truth.clone();
        for phase in &mut start.phases {
            let cell = phase.cell().scaled(1.0 + offset).unwrap();
            phase.set_cell(&cell).unwrap();
            phase.width = PeakWidth::constant(0.03, 0.5);
            for reflection in &mut phase.reflections {
                reflection.intensity = reflection.multiplicity as f64;
            }
        }
        estimate_background(&mut start, data);
        start
    }

    fn refine(start: &LeBailModel, data: &LeBailData) -> LeBailOutcome {
        refine_le_bail(start, data, &LeBailSettings::default(), |_| true).unwrap()
    }

    fn check_cell(outcome: &LeBailOutcome, truth: &LeBailModel, phase: usize) {
        for parameter in outcome.model.phases[phase].constraints().free_parameters() {
            let key = LeBailParameter::Cell { phase, parameter };
            let (found, expected) = (outcome.model.get(key).unwrap(), truth.get(key).unwrap());
            let error = outcome.error(key).unwrap();
            assert!(
                (found - expected).abs() <= 4.0 * error && error < 1e-3 * expected,
                "phase {phase} {}: {found} ± {error}, expected {expected}",
                parameter.label()
            );
        }
    }

    #[test]
    fn extraction_converges_to_the_true_intensities() {
        let mut truth = LeBailModel::new(
            LAMBDA,
            ChebyshevBackground::new(5.0, 30.0, vec![200.0, -30.0]).unwrap(),
        );
        truth.phases.push(phase(
            "Fm-3m",
            UnitCell::cubic(4.0782).unwrap(),
            instrument(),
            (4.0, 31.0),
        ));
        set_intensities(&mut truth, 30.0);
        let x = grid(5.0, 30.0, 0.004);
        let mut y = vec![0.0; x.len()];
        truth.calculate(&x, &mut y);

        // The true model is a fixed point.
        let mut same = truth.clone();
        assert!(same.extract_intensities(&x, &y));
        for (a, b) in same.phases[0]
            .reflections
            .iter()
            .zip(&truth.phases[0].reflections)
        {
            assert_relative_eq!(a.intensity, b.intensity, max_relative = 1e-9);
        }
        // From wrong intensities: about 1 % off after one pass (the Lorentzian tails of the
        // neighbours still overlap), right after a few.
        let mut start = truth.clone();
        for reflection in &mut start.phases[0].reflections {
            reflection.intensity = 1.0;
        }
        for _ in 0..5 {
            assert!(start.extract_intensities(&x, &y));
        }
        // Families on the same line (511 and 333) keep their starting ratio: only their sum is
        // determined, so compare line by line.
        let lines = |model: &LeBailModel| {
            let phase = &model.phases[0];
            let mut sums: Vec<(f64, f64)> = Vec::new();
            for reflection in &phase.reflections {
                let d = phase.cell().d_spacing(reflection.hkl).unwrap();
                match sums.iter_mut().find(|(other, _)| (*other - d).abs() < 1e-9) {
                    Some((_, sum)) => *sum += reflection.intensity,
                    None => sums.push((d, reflection.intensity)),
                }
            }
            sums
        };
        let (found, expected) = (lines(&start), lines(&truth));
        assert!(
            found.len() < start.phases[0].reflections.len(),
            "511 + 333 is in the range"
        );
        for ((_, a), (_, b)) in found.iter().zip(&expected) {
            assert_relative_eq!(*a, *b, max_relative = 1e-3);
        }
    }

    /// Gaussian noise from a fixed linear congruential generator (Box-Muller).
    fn noise(count: usize, seed: u64) -> Vec<f64> {
        let mut state = seed;
        let mut uniform = || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            ((state >> 11) as f64 + 0.5) / (1u64 << 53) as f64
        };
        (0..count)
            .map(|_| (-2.0 * uniform().ln()).sqrt() * (std::f64::consts::TAU * uniform()).cos())
            .collect()
    }

    #[test]
    fn correlation_factor_of_known_series() {
        let n = 20_000;
        let x: Vec<f64> = (0..n).map(|i| i as f64 * 0.01).collect();
        // Independent residuals: no inflation (the statistical spread of the sum of the
        // positive lags is a few percent at this length).
        let white = noise(n, 7);
        let k = correlation_factor(&x, &white);
        assert!((1.0..1.1).contains(&k), "white noise: {k}");
        // AR(1) residuals, r_i = ρ r_(i−1) + e_i: √((1 + ρ) / (1 − ρ)) = 3 for ρ = 0.8.
        let mut ar = vec![0.0; n];
        for i in 1..n {
            ar[i] = 0.8 * ar[i - 1] + white[i];
        }
        let k = correlation_factor(&x, &ar);
        assert_relative_eq!(k, 3.0, max_relative = 0.1);
        // Too few points, or no residual: 1.
        assert_eq!(correlation_factor(&x[..3], &ar[..3]), 1.0);
        assert_eq!(correlation_factor(&x, &vec![0.0; n]), 1.0);
    }

    #[test]
    fn correlation_factor_ignores_gaps() {
        // The same residual value on each side of a gap would look correlated across it.
        let mut x: Vec<f64> = (0..400).map(|i| i as f64 * 0.01).collect();
        x.extend((0..400).map(|i| 10.0 + i as f64 * 0.01));
        let mut residuals = noise(800, 3);
        // Pairs straddling the gap at every lag up to 5 are perfectly correlated…
        for i in 0..5 {
            residuals[395 + i] = 50.0;
            residuals[400 + i] = 50.0;
        }
        // …but they are not counted: compare with the two halves apart.
        let joined = correlation_factor(&x, &residuals);
        let shifted: Vec<f64> = x
            .iter()
            .enumerate()
            .map(|(i, &t)| if i < 400 { t } else { t + 100.0 })
            .collect();
        assert_relative_eq!(joined, correlation_factor(&shifted, &residuals));
        let contiguous: Vec<f64> = (0..800).map(|i| i as f64 * 0.01).collect();
        assert!(correlation_factor(&contiguous, &residuals) > joined);
    }

    #[test]
    fn statistics_and_data() {
        let x = [1.0, 2.0, 3.0, 4.0];
        let y = [10.0, 20.0, 40.0, 10.0];
        let data = LeBailData::new(&x, &y, None, LeBailWeighting::Uniform, |_| true).unwrap();
        let perfect = LeBailStatistics::compute(&data, &y, 1);
        assert_eq!(
            (perfect.rwp, perfect.rp, perfect.reduced_chi2),
            (0.0, 0.0, 0.0)
        );
        let off = LeBailStatistics::compute(&data, &[11.0, 20.0, 38.0, 10.0], 1);
        assert_relative_eq!(off.rwp, (5.0_f64 / 2200.0).sqrt(), epsilon = 1e-12);
        assert_relative_eq!(off.rp, 3.0 / 80.0, epsilon = 1e-12);
        assert_relative_eq!(off.reduced_chi2, 5.0 / 3.0, epsilon = 1e-12);
        assert_relative_eq!(
            off.reduced_chi2,
            (off.rwp / off.rexp).powi(2),
            epsilon = 1e-12
        );

        // Statistical weights: 1/σ², else 1/y with a floor at the median of |y|.
        let sigma = [1.0, 2.0, 4.0, 0.5];
        let with_sigma =
            LeBailData::new(&x, &y, Some(&sigma), LeBailWeighting::Statistical, |_| true).unwrap();
        assert_eq!(with_sigma.weights(), [1.0, 0.25, 0.0625, 4.0]);
        let counts = [10.0, -5.0, 40.0, 0.0];
        let floor =
            LeBailData::new(&x, &counts, None, LeBailWeighting::Statistical, |_| true).unwrap();
        assert_eq!(floor.weights(), [0.1, 0.1, 0.025, 0.1]);
        // Selection and errors.
        let kept = LeBailData::new(&x, &y, None, LeBailWeighting::Uniform, |t| t != 2.0).unwrap();
        assert_eq!(kept.two_theta(), [1.0, 3.0, 4.0]);
        let uniform = LeBailWeighting::Uniform;
        assert!(LeBailData::new(&x, &y[..3], None, uniform, |_| true).is_err());
        assert!(LeBailData::new(&[1.0, 3.0, 2.0, 4.0], &y, None, uniform, |_| true).is_err());
        assert!(LeBailData::new(&x, &[1.0, f64::NAN, 1.0, 1.0], None, uniform, |_| true).is_err());
        assert!(LeBailData::new(&x, &y, None, uniform, |_| false).is_err());
    }

    #[test]
    fn stages_free_parameters_in_order() {
        let cell = LeBailParameter::Cell {
            phase: 0,
            parameter: CellParameter::A,
        };
        let width = |parameter| LeBailParameter::Width {
            phase: 0,
            parameter,
        };
        let order = [
            LeBailParameter::Background(2),
            cell,
            width(WidthParameter::W),
            width(WidthParameter::U),
            width(WidthParameter::Eta1),
        ];
        for (index, stage) in LeBailStage::ALL.into_iter().enumerate() {
            for (level, parameter) in order.into_iter().enumerate() {
                assert_eq!(
                    stage.refines(parameter),
                    level <= index,
                    "{stage:?} {parameter}"
                );
            }
        }
    }

    /// One cubic phase from a start 0.1 % off in a and with a wrong width.
    #[test]
    fn one_phase_is_recovered() {
        let mut truth = LeBailModel::new(
            LAMBDA,
            ChebyshevBackground::new(5.0, 30.0, vec![200.0, -30.0, 10.0]).unwrap(),
        );
        truth.phases.push(phase(
            "Fm-3m",
            UnitCell::cubic(4.0782).unwrap(),
            instrument(),
            (4.0, 31.0),
        ));
        set_intensities(&mut truth, 30.0);
        let x = grid(5.0, 30.0, 0.004);
        let y = synthetic(&truth, &x, 7);
        let data = LeBailData::new(&x, &y, None, LeBailWeighting::Statistical, |_| true).unwrap();
        let start = start_from(&truth, &data, 1e-3);
        let mut reports = Vec::new();
        let outcome = refine_le_bail(&start, &data, &LeBailSettings::default(), |report| {
            reports.push(report);
            true
        })
        .unwrap();

        check_cell(&outcome, &truth, 0);
        let fitted = &outcome.model.phases[0].width;
        for two_theta in [8.0, 18.0, 28.0] {
            assert_relative_eq!(
                fitted.fwhm(two_theta).unwrap(),
                truth.phases[0].width.fwhm(two_theta).unwrap(),
                max_relative = 0.03
            );
        }
        let statistics = outcome.statistics;
        assert!(
            (0.8..1.25).contains(&statistics.reduced_chi2),
            "{statistics:?}"
        );
        assert!(!outcome.stopped);
        assert_eq!(outcome.stage_rwp.len(), 5);
        assert!(outcome.stage_rwp[4].1 < outcome.stage_rwp[0].1 / 3.0);
        assert_eq!(reports.first().unwrap().stage, LeBailStage::Background);
        assert_eq!(reports.last().unwrap().stage, LeBailStage::All);
        // Every parameter is refined at the end: background, a, five widths.
        assert_eq!(statistics.parameters, 3 + 1 + 5);
    }

    /// Two phases whose lines overlap: cubic gold and hexagonal rhenium.
    #[test]
    fn two_overlapping_phases_are_recovered() {
        let mut truth = LeBailModel::new(
            LAMBDA,
            ChebyshevBackground::new(6.0, 22.0, vec![150.0, 20.0, -8.0]).unwrap(),
        );
        truth.phases.push(phase(
            "Fm-3m",
            UnitCell::cubic(4.0782).unwrap(),
            instrument(),
            (5.0, 23.0),
        ));
        let mut rhenium_width = instrument();
        rhenium_width.w = 0.0007;
        truth.phases.push(phase(
            "P63/mmc",
            UnitCell::hexagonal(2.761, 4.456).unwrap(),
            rhenium_width,
            (5.0, 23.0),
        ));
        set_intensities(&mut truth, 25.0);
        let x = grid(6.0, 22.0, 0.004);
        let y = synthetic(&truth, &x, 11);
        let data = LeBailData::new(&x, &y, None, LeBailWeighting::Statistical, |_| true).unwrap();
        let outcome = refine(&start_from(&truth, &data, 5e-4), &data);
        check_cell(&outcome, &truth, 0);
        check_cell(&outcome, &truth, 1);
        assert!(
            (0.8..1.25).contains(&outcome.statistics.reduced_chi2),
            "{:?}",
            outcome.statistics
        );
    }

    /// A monoclinic phase: four cell parameters, many overlapping lines.
    #[test]
    fn monoclinic_phase_is_recovered() {
        let mut truth = LeBailModel::new(
            LAMBDA,
            ChebyshevBackground::new(5.0, 12.0, vec![100.0, -10.0]).unwrap(),
        );
        truth.phases.push(phase(
            "P21/c",
            UnitCell::from_parameters([5.1, 6.2, 7.3, 90.0, 101.5, 90.0]).unwrap(),
            instrument(),
            (4.5, 12.5),
        ));
        set_intensities(&mut truth, 15.0);
        let x = grid(5.0, 12.0, 0.004);
        let y = synthetic(&truth, &x, 5);
        let data = LeBailData::new(&x, &y, None, LeBailWeighting::Statistical, |_| true).unwrap();
        let outcome = refine(&start_from(&truth, &data, 3e-4), &data);
        check_cell(&outcome, &truth, 0);
    }

    #[test]
    fn fixed_parameters_and_stopping() {
        let mut truth = LeBailModel::new(
            LAMBDA,
            ChebyshevBackground::new(8.0, 16.0, vec![100.0]).unwrap(),
        );
        truth.phases.push(phase(
            "Fm-3m",
            UnitCell::cubic(4.0782).unwrap(),
            instrument(),
            (7.0, 17.0),
        ));
        set_intensities(&mut truth, 20.0);
        let x = grid(8.0, 16.0, 0.004);
        let y = synthetic(&truth, &x, 3);
        let data = LeBailData::new(&x, &y, None, LeBailWeighting::Statistical, |_| true).unwrap();
        let start = start_from(&truth, &data, 2e-4);

        let eta1 = LeBailParameter::Width {
            phase: 0,
            parameter: WidthParameter::Eta1,
        };
        let settings = LeBailSettings {
            fixed: vec![eta1],
            ..LeBailSettings::default()
        };
        let outcome = refine_le_bail(&start, &data, &settings, |_| true).unwrap();
        assert_eq!(outcome.model.get(eta1).unwrap(), start.get(eta1).unwrap());
        assert!(outcome.error(eta1).is_none());

        let mut calls = 0;
        let stopped = refine_le_bail(&start, &data, &LeBailSettings::default(), |_| {
            calls += 1;
            false
        })
        .unwrap();
        assert!(stopped.stopped);
        assert_eq!(calls, 1);
        assert_eq!(stopped.stage_rwp.len(), 1);

        let mut broken = start.clone();
        broken.phases[0].width.w = -1.0;
        assert!(matches!(
            refine_le_bail(&broken, &data, &LeBailSettings::default(), |_| true),
            Err(CrystError::Refinement(_))
        ));
    }

    /// The gold profile of the corpus (background already subtracted by Dioptas). The lines do
    /// not share one cubic cell: from the peak fits, a(hkl) = d·√(h² + k² + l²) goes from
    /// 3.9742 Å (422) to 3.9817 Å (200), and the h00 lines are broader (non-hydrostatic stress
    /// in the cell). A single cell and isotropic Caglioti widths cannot follow that, hence a high
    /// Rwp (about 25 %) and a cell that weights the lines differently from the peak-by-peak
    /// refinement (PDIndexer: a = 3.976715 ± 0.000644 Å, 1/sin²2θ weights that favour the low
    /// angles). The Le Bail a must fall within the spread of the lines, near the peak-by-peak
    /// value.
    #[test]
    fn gold_from_the_profile() {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../tests/data/xy/gold_dioptas.xy"
        );
        let profile = ringo_io::read_xy(path).unwrap();
        let wavelength = profile.wavelength().unwrap();
        let (low, high) = (5.6, 29.2);
        let group = SpaceGroup::from_symbol("Fm-3m").unwrap();
        // First guess: a = 3.977 Å, as after dragging the 111 line; FWHM guessed at 0.03°.
        let mut phase = LeBailPhase::new(
            *group.constraints(),
            &UnitCell::cubic(3.977).unwrap(),
            PeakWidth::constant(0.03, 0.5),
        )
        .unwrap();
        phase
            .generate_reflections(
                &ReflectionGenerator::new(&group).unwrap(),
                ReflectionRange::TwoTheta {
                    min: low - 0.5,
                    max: high + 0.5,
                    wavelength,
                },
            )
            .unwrap();
        let mut model = LeBailModel::new(
            wavelength,
            ChebyshevBackground::flat(low, high, 6, 0.0).unwrap(),
        );
        model.phases.push(phase);
        let data = LeBailData::new(
            profile.x(),
            profile.y(),
            profile.sigma(),
            LeBailWeighting::Statistical,
            |x| (low..=high).contains(&x),
        )
        .unwrap();
        estimate_background(&mut model, &data);
        let outcome = refine(&model, &data);
        let a = LeBailParameter::Cell {
            phase: 0,
            parameter: CellParameter::A,
        };
        let (found, error) = (outcome.model.get(a).unwrap(), outcome.error(a).unwrap());
        let width = outcome.model.phases[0].width;
        eprintln!(
            "a = {found:.6} ± {error:.6} Å; {:?}; FWHM at 10° {:.4}°, at 25° {:.4}°; {:?}; \
             stages {:?}",
            outcome.statistics,
            width.fwhm(10.0).unwrap(),
            width.fwhm(25.0).unwrap(),
            width,
            outcome.stage_rwp
        );
        assert!((3.9742..3.9817).contains(&found), "a = {found} ± {error}");
        assert!((found - 3.976715).abs() < 0.002, "a = {found} ± {error}");
        assert!(outcome.statistics.rwp < 0.3, "{:?}", outcome.statistics);
    }

    /// Scan 15 of a synthetic compression of gold and tungsten in neon (about 24.5 GPa, from a
    /// series of a course notebook refined with `rietx`): gold, tungsten and solid neon, whose
    /// lines are weak (only 111 at 11.13° stands out, hence a ≈ 3.337 Å). Gold and tungsten
    /// come out the same with or without neon in the model (an unmodelled weak phase does not
    /// pull them); neon is near its 111 line.
    #[test]
    fn gold_tungsten_and_neon() {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../tests/data/xy/au_w_neon_scan_015.xy"
        );
        let profile = ringo_io::read_xy(path).unwrap();
        let wavelength = profile.wavelength().unwrap();
        let (low, high) = (5.0, 31.5);
        let data = LeBailData::new(
            profile.x(),
            profile.y(),
            profile.sigma(),
            LeBailWeighting::Statistical,
            |x| (low..=high).contains(&x),
        )
        .unwrap();
        // Cells as after setting them by hand; neon from its equation of state at 24.5 GPa.
        let fit = |phases: &[(&str, f64)]| {
            let mut model = LeBailModel::new(
                wavelength,
                ChebyshevBackground::flat(low, high, 6, 0.0).unwrap(),
            );
            for &(symbol, a) in phases {
                let group = SpaceGroup::from_symbol(symbol).unwrap();
                let mut phase = LeBailPhase::new(
                    *group.constraints(),
                    &UnitCell::cubic(a).unwrap(),
                    PeakWidth::constant(0.05, 0.5),
                )
                .unwrap();
                phase
                    .generate_reflections(
                        &ReflectionGenerator::new(&group).unwrap(),
                        ReflectionRange::TwoTheta {
                            min: low - 1.0,
                            max: high + 1.0,
                            wavelength,
                        },
                    )
                    .unwrap();
                model.phases.push(phase);
            }
            estimate_background(&mut model, &data);
            let outcome = refine(&model, &data);
            let cells: Vec<f64> = outcome.model.phases.iter().map(|p| p.cell().a()).collect();
            eprintln!("a = {cells:?}, {:?}", outcome.statistics);
            (cells, outcome.statistics)
        };
        let (three, statistics) = fit(&[("Fm-3m", 3.937), ("Im-3m", 3.092), ("Fm-3m", 3.33)]);
        assert!((three[0] - 3.9353).abs() < 3e-4, "Au {}", three[0]);
        assert!((three[1] - 3.0912).abs() < 3e-4, "W {}", three[1]);
        assert!((three[2] - 3.337).abs() < 0.03, "Ne {}", three[2]);
        assert!(
            statistics.rwp < 0.05 && statistics.reduced_chi2 < 1.5,
            "{statistics:?}"
        );
        let (two, _) = fit(&[("Fm-3m", 3.937), ("Im-3m", 3.092)]);
        assert!((two[0] - three[0]).abs() < 1e-4 && (two[1] - three[1]).abs() < 1e-4);
    }
}
