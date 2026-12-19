//! Whole-pattern model of a Le Bail fit: calculated profile and its exact Jacobian.
//!
//! On a 2θ axis (degrees, increasing), at the wavelength λ (Å):
//!
//! y(2θ) = B(2θ) + Σ_phases Σ_k I_k · Ω(2θ − 2θ_k; H_k, η_k)
//!
//! - B: Chebyshev background ([`ChebyshevBackground`]), shared by all phases.
//! - 2θ_k: position of reflection family k, from the cell of its phase and λ. There is **no zero
//!   shift and no sample displacement**: 2θ comes from the calibration of the integration.
//! - Ω: area-normalised pseudo-Voigt (the [`PeakShape::PseudoVoigt`] of the peak fits), so I_k is
//!   the integrated intensity of the family.
//! - Widths per phase ([`PeakWidth`]): Caglioti, H² = U tan²θ + V tanθ + W, and a mixing
//!   η = η₀ + η₁·2θ.
//!
//! The intensities I_k are not least-squares parameters: the Le Bail iteration extracts them
//! between refinement passes. The refinable parameters ([`LeBailParameter`]) are the background
//! coefficients, the free cell parameters of each phase (tied ones follow the symmetry) and the
//! width parameters. Each peak is computed only within ±[`LeBailModel::peak_window`] FWHM of its
//! position.

use std::f64::consts::PI;
use std::fmt;

use nalgebra::DMatrix;
use ringo_core::{ChebyshevBackground, Peak, PeakParameter, PeakShape};

use crate::cell::{Hkl, UnitCell};
use crate::constraints::{CellConstraints, CellParameter, ParameterRule};
use crate::crystal::Crystal;
use crate::error::CrystError;
use crate::reflections::{ReflectionGenerator, ReflectionRange};

/// Default half-width of the window over which a peak is computed, in FWHM.
pub const DEFAULT_PEAK_WINDOW: f64 = 20.0;

/// Default largest FWHM a peak may take (degrees 2θ). Without a limit, the peaks of a phase can
/// widen into a broad hump that takes up the background and the lines of unmodelled phases,
/// and its cell is then no longer determined. Synchrotron lines, even at high pressure, stay well
/// below.
pub const DEFAULT_MAX_FWHM: f64 = 1.0;

/// Smallest intensity of a family after an extraction, relative to the largest of the model.
pub const INTENSITY_FLOOR: f64 = 1e-6;

/// Fewest points within one FWHM of a peak inside the data for its intensity to be extracted.
pub const CORE_POINTS: usize = 3;

/// Degrees per radian.
const DEGREES: f64 = 180.0 / PI;

/// Peak width and shape of one phase, as functions of 2θ.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PeakWidth {
    /// Caglioti U (degrees²).
    pub u: f64,
    /// Caglioti V (degrees²).
    pub v: f64,
    /// Caglioti W (degrees²).
    pub w: f64,
    /// Lorentzian fraction η at 2θ = 0.
    pub eta0: f64,
    /// Change of η per degree of 2θ.
    pub eta1: f64,
}

impl PeakWidth {
    /// The same FWHM (degrees) and η at every angle: W = FWHM², the other terms zero.
    #[must_use]
    pub fn constant(fwhm: f64, eta: f64) -> Self {
        Self {
            u: 0.0,
            v: 0.0,
            w: fwhm * fwhm,
            eta0: eta,
            eta1: 0.0,
        }
    }

    /// FWHM (degrees) at `two_theta` (degrees); `None` where H² = U tan²θ + V tanθ + W is not
    /// positive.
    #[must_use]
    pub fn fwhm(&self, two_theta: f64) -> Option<f64> {
        let t = (two_theta / 2.0 / DEGREES).tan();
        let squared = self.u * t * t + self.v * t + self.w;
        (squared > 0.0 && squared.is_finite()).then(|| squared.sqrt())
    }

    /// Lorentzian fraction η at `two_theta` (degrees).
    #[must_use]
    pub fn eta(&self, two_theta: f64) -> f64 {
        self.eta0 + self.eta1 * two_theta
    }

    /// Value of one parameter.
    #[must_use]
    pub const fn get(&self, parameter: WidthParameter) -> f64 {
        match parameter {
            WidthParameter::U => self.u,
            WidthParameter::V => self.v,
            WidthParameter::W => self.w,
            WidthParameter::Eta0 => self.eta0,
            WidthParameter::Eta1 => self.eta1,
        }
    }

    /// Sets one parameter.
    pub fn set(&mut self, parameter: WidthParameter, value: f64) {
        match parameter {
            WidthParameter::U => self.u = value,
            WidthParameter::V => self.v = value,
            WidthParameter::W => self.w = value,
            WidthParameter::Eta0 => self.eta0 = value,
            WidthParameter::Eta1 => self.eta1 = value,
        }
    }
}

/// A parameter of [`PeakWidth`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum WidthParameter {
    U,
    V,
    W,
    Eta0,
    Eta1,
}

impl WidthParameter {
    /// All the parameters, in the order of the model.
    pub const ALL: [Self; 5] = [Self::U, Self::V, Self::W, Self::Eta0, Self::Eta1];

    /// Short label: "U", "V", "W", "η₀", "η₁".
    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::U => "U",
            Self::V => "V",
            Self::W => "W",
            Self::Eta0 => "η₀",
            Self::Eta1 => "η₁",
        }
    }

    const fn index(self) -> usize {
        match self {
            Self::U => 0,
            Self::V => 1,
            Self::W => 2,
            Self::Eta0 => 3,
            Self::Eta1 => 4,
        }
    }
}

/// One family of symmetry-equivalent reflections of a phase, with its extracted intensity.
#[derive(Debug, Clone, PartialEq)]
pub struct LeBailReflection {
    /// Representative Miller indices.
    pub hkl: Hkl,
    /// Number of reflections in the family.
    pub multiplicity: usize,
    /// Integrated intensity (area of the peak, in profile units × degrees).
    pub intensity: f64,
}

/// One phase of a Le Bail model: cell with its symmetry constraints, widths and reflections.
#[derive(Debug, Clone, PartialEq)]
pub struct LeBailPhase {
    constraints: CellConstraints,
    cell: UnitCell,
    /// Peak widths and shapes.
    pub width: PeakWidth,
    /// Reflection families, each with its own intensity. Two families on the same line (511 and
    /// 333 of a cubic phase) keep separate intensities; the fit cannot tell them apart and keeps
    /// their initial ratio.
    pub reflections: Vec<LeBailReflection>,
}

impl LeBailPhase {
    /// A phase with no reflection yet; the cell is made to obey the constraints.
    ///
    /// # Errors
    /// [`CrystError::InvalidCell`] if the constrained cell is not valid.
    pub fn new(
        constraints: CellConstraints,
        cell: &UnitCell,
        width: PeakWidth,
    ) -> Result<Self, CrystError> {
        Ok(Self {
            cell: constraints.apply(cell)?,
            constraints,
            width,
            reflections: Vec::new(),
        })
    }

    /// A phase with the cell and symmetry of a crystal, and no reflection yet.
    ///
    /// # Errors
    /// As [`Self::new`].
    pub fn from_crystal(crystal: &Crystal, width: PeakWidth) -> Result<Self, CrystError> {
        Self::new(*crystal.group().constraints(), crystal.cell(), width)
    }

    /// Unit cell (obeys the constraints).
    #[must_use]
    pub const fn cell(&self) -> &UnitCell {
        &self.cell
    }

    /// Symmetry constraints of the cell.
    #[must_use]
    pub const fn constraints(&self) -> &CellConstraints {
        &self.constraints
    }

    /// Replaces the cell, with the constraints applied.
    ///
    /// # Errors
    /// [`CrystError::InvalidCell`] if the constrained cell is not valid.
    pub fn set_cell(&mut self, cell: &UnitCell) -> Result<(), CrystError> {
        self.cell = self.constraints.apply(cell)?;
        Ok(())
    }

    /// Replaces the reflection list by the families within `range` at the current cell. A family
    /// already in the list keeps its intensity; a new one starts at its multiplicity.
    ///
    /// # Errors
    /// As [`ReflectionGenerator::generate`].
    pub fn generate_reflections(
        &mut self,
        generator: &ReflectionGenerator,
        range: ReflectionRange,
    ) -> Result<(), CrystError> {
        let lines = generator.generate(&self.cell, range)?;
        let previous = std::mem::take(&mut self.reflections);
        self.reflections = lines
            .iter()
            .flat_map(|line| &line.reflections)
            .map(|reflection| LeBailReflection {
                hkl: reflection.hkl,
                multiplicity: reflection.multiplicity,
                intensity: previous
                    .iter()
                    .find(|old| old.hkl == reflection.hkl)
                    .map_or(reflection.multiplicity as f64, |old| old.intensity),
            })
            .collect();
        Ok(())
    }
}

/// A refinable parameter of a [`LeBailModel`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum LeBailParameter {
    /// Coefficient of the Chebyshev term of this order.
    Background(usize),
    /// A free cell parameter of a phase.
    Cell {
        phase: usize,
        parameter: CellParameter,
    },
    /// A width parameter of a phase.
    Width {
        phase: usize,
        parameter: WidthParameter,
    },
}

impl fmt::Display for LeBailParameter {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Background(order) => write!(f, "background term {order}"),
            Self::Cell { phase, parameter } => write!(f, "phase {phase} {}", parameter.label()),
            Self::Width { phase, parameter } => write!(f, "phase {phase} {}", parameter.label()),
        }
    }
}

/// Whole-pattern model: wavelength, background and phases.
#[derive(Debug, Clone, PartialEq)]
pub struct LeBailModel {
    /// Wavelength (Å).
    pub wavelength: f64,
    /// Background shared by the phases.
    pub background: ChebyshevBackground,
    /// Phases.
    pub phases: Vec<LeBailPhase>,
    /// Half-width of the window over which each peak is computed, in FWHM
    /// ([`DEFAULT_PEAK_WINDOW`]).
    pub peak_window: f64,
    /// Every phase takes the widths of the first one (instrumental widths, as in most Le Bail
    /// programs); the widths of the other phases are then ignored and not parameters.
    pub shared_widths: bool,
    /// Largest FWHM (degrees 2θ) a peak may take; beyond it the profile is NaN, like where the
    /// width is not defined ([`DEFAULT_MAX_FWHM`]).
    pub max_fwhm: f64,
}

/// Position and shape of one peak at the current parameters, with the derivatives that the
/// Jacobian needs.
pub(super) struct PeakGeometry {
    /// Position 2θ (degrees).
    position: f64,
    /// ∂(2θ)/∂d (degrees per Å).
    position_per_d: f64,
    /// FWHM (degrees).
    fwhm: f64,
    /// ∂H/∂(2θ) through tan θ.
    fwhm_per_position: f64,
    /// tan θ.
    tangent: f64,
    /// Lorentzian fraction, kept within [0, 1].
    eta: f64,
    /// Whether η = η₀ + η₁·2θ is inside [0, 1] (otherwise it is held at the limit, and does not
    /// depend on η₀ or η₁).
    eta_free: bool,
    /// ∂d/∂(cell parameter), as returned by the cell.
    d_derivatives: [f64; 6],
}

impl LeBailModel {
    /// A model with no phase, a flat background and the default peak window.
    #[must_use]
    pub const fn new(wavelength: f64, background: ChebyshevBackground) -> Self {
        Self {
            wavelength,
            background,
            phases: Vec::new(),
            peak_window: DEFAULT_PEAK_WINDOW,
            shared_widths: false,
            max_fwhm: DEFAULT_MAX_FWHM,
        }
    }

    /// Widths that the peaks of a phase use: its own, or those of the first phase when they are
    /// shared.
    #[must_use]
    pub fn width(&self, phase: usize) -> Option<&PeakWidth> {
        let source = if self.shared_widths { 0 } else { phase };
        (phase < self.phases.len()).then(|| &self.phases[source].width)
    }

    /// Whether the widths of `phase` are parameters (not when they follow the first phase).
    const fn has_own_widths(&self, phase: usize) -> bool {
        !self.shared_widths || phase == 0
    }

    /// Every refinable parameter: background terms, then for each phase its free cell
    /// parameters and its width parameters (the first phase only, when they are shared).
    #[must_use]
    pub fn parameters(&self) -> Vec<LeBailParameter> {
        let mut parameters: Vec<_> = (0..self.background.term_count())
            .map(LeBailParameter::Background)
            .collect();
        for (phase, model) in self.phases.iter().enumerate() {
            parameters.extend(
                model
                    .constraints
                    .free_parameters()
                    .into_iter()
                    .map(|parameter| LeBailParameter::Cell { phase, parameter }),
            );
            if self.has_own_widths(phase) {
                parameters.extend(
                    WidthParameter::ALL
                        .into_iter()
                        .map(|parameter| LeBailParameter::Width { phase, parameter }),
                );
            }
        }
        parameters
    }

    /// Value of a parameter.
    ///
    /// # Errors
    /// [`CrystError::NoSuchParameter`] for a term or phase out of range, or a cell parameter that
    /// is not free.
    pub fn get(&self, parameter: LeBailParameter) -> Result<f64, CrystError> {
        let missing = || CrystError::NoSuchParameter(parameter.to_string());
        match parameter {
            LeBailParameter::Background(order) => self
                .background
                .coefficients()
                .get(order)
                .copied()
                .ok_or_else(missing),
            LeBailParameter::Cell {
                phase,
                parameter: cell_parameter,
            } => {
                let model = self.phases.get(phase).ok_or_else(missing)?;
                if model.constraints.is_free(cell_parameter) {
                    Ok(model.cell.get(cell_parameter))
                } else {
                    Err(missing())
                }
            }
            LeBailParameter::Width {
                phase,
                parameter: width_parameter,
            } => {
                if !self.has_own_widths(phase) {
                    return Err(missing());
                }
                Ok(self
                    .phases
                    .get(phase)
                    .ok_or_else(missing)?
                    .width
                    .get(width_parameter))
            }
        }
    }

    /// Sets a parameter; a cell parameter brings the parameters tied to it along.
    ///
    /// # Errors
    /// [`CrystError::NoSuchParameter`] as for [`Self::get`]; [`CrystError::InvalidCell`] if the
    /// new cell is not valid.
    pub fn set(&mut self, parameter: LeBailParameter, value: f64) -> Result<(), CrystError> {
        let missing = || CrystError::NoSuchParameter(parameter.to_string());
        match parameter {
            LeBailParameter::Background(order) => {
                *self
                    .background
                    .coefficients_mut()
                    .get_mut(order)
                    .ok_or_else(missing)? = value;
            }
            LeBailParameter::Cell {
                phase,
                parameter: cell_parameter,
            } => {
                let model = self.phases.get_mut(phase).ok_or_else(missing)?;
                model.cell = model
                    .constraints
                    .set(&model.cell, cell_parameter, value)
                    .map_err(|error| match error {
                        CrystError::NotFree(_) => missing(),
                        other => other,
                    })?;
            }
            LeBailParameter::Width {
                phase,
                parameter: width_parameter,
            } => {
                if !self.has_own_widths(phase) {
                    return Err(missing());
                }
                self.phases
                    .get_mut(phase)
                    .ok_or_else(missing)?
                    .width
                    .set(width_parameter, value);
            }
        }
        Ok(())
    }

    /// Calculated profile at the points `two_theta` (degrees, increasing) into `out`. Where a
    /// width is not defined (H² ≤ 0 at some reflection) or above [`Self::max_fwhm`], the whole
    /// profile is NaN, so that a fit rejects the step.
    pub fn calculate(&self, two_theta: &[f64], out: &mut [f64]) {
        self.evaluate(two_theta, out, &[], None);
    }

    /// Calculated profile, as [`Self::calculate`], and its derivatives with respect to
    /// `parameters`: column j of `jacobian` (n × `parameters.len()`) receives ∂y/∂pⱼ. A
    /// parameter the model does not have gets a zero column.
    pub fn calculate_with_jacobian(
        &self,
        two_theta: &[f64],
        parameters: &[LeBailParameter],
        out: &mut [f64],
        jacobian: &mut DMatrix<f64>,
    ) {
        jacobian.fill(0.0);
        self.evaluate(two_theta, out, parameters, Some(jacobian));
    }

    /// Profile of one reflection family alone (no background), at the current parameters:
    /// Ω(2θᵢ) · I_k at every point; zero outside the peak window, NaN if the width is not
    /// defined. For the extraction of intensities.
    pub fn reflection_profile(
        &self,
        phase: usize,
        reflection: usize,
        two_theta: &[f64],
        out: &mut [f64],
    ) {
        out.fill(0.0);
        let Some(model) = self.phases.get(phase) else {
            return;
        };
        let Some(family) = model.reflections.get(reflection) else {
            return;
        };
        let Some(width) = self.width(phase) else {
            return;
        };
        match self.geometry(model, width, family.hkl) {
            Ok(Some(geometry)) => {
                let peak = pseudo_voigt(&geometry, family.intensity);
                for i in self.window(&geometry, two_theta) {
                    out[i] = peak.value(two_theta[i]);
                }
            }
            Ok(None) => {}
            Err(()) => out.fill(f64::NAN),
        }
    }

    /// One Le Bail extraction: every intensity becomes what the observed profile gives it when
    /// the overlap of the peaks is shared as the current model shares it,
    ///
    /// I_k ← I_k · Σᵢ Ω_ik rᵢ / Σᵢ Ω_ik,  rᵢ = (y_obs,i − Bᵢ) / (y_calc,i − Bᵢ),
    ///
    /// over the points of its window (the ratio form keeps a profile that matches the data
    /// unchanged, even for a peak cut by the window or the edge of the data). Negative results
    /// become zero; a family with no point, or a point where the peaks add up to nothing, is left
    /// alone. Returns false (and changes nothing) if the calculated profile is not finite.
    pub fn extract_intensities(&mut self, two_theta: &[f64], observed: &[f64]) -> bool {
        assert_eq!(
            observed.len(),
            two_theta.len(),
            "one observed value per point"
        );
        let mut calculated = vec![0.0; two_theta.len()];
        self.calculate(two_theta, &mut calculated);
        if calculated.iter().any(|value| !value.is_finite()) {
            return false;
        }
        // Ratio of the observed to the calculated peak sum at each point (NaN where the peaks
        // add up to nothing).
        let ratio: Vec<f64> = two_theta
            .iter()
            .zip(observed)
            .zip(&calculated)
            .map(|((&x, &y_obs), &y_calc)| {
                let background = self.background.value(x);
                let peaks = y_calc - background;
                if peaks.abs() > f64::MIN_POSITIVE * 1e10 {
                    (y_obs - background) / peaks
                } else {
                    f64::NAN
                }
            })
            .collect();
        // Intensities never reach zero: the update multiplies them, so a zero could not grow
        // back once the background or the cell has moved (e.g. a line pushed down while the
        // background is still above the data). The floor is negligible in the profile.
        let floor = self
            .phases
            .iter()
            .flat_map(|phase| phase.reflections.iter().map(|r| r.intensity))
            .fold(0.0_f64, f64::max)
            * INTENSITY_FLOOR;
        let mut updates = Vec::new();
        for (phase_index, phase) in self.phases.iter().enumerate() {
            for (reflection_index, family) in phase.reflections.iter().enumerate() {
                let Some(width) = self.width(phase_index) else {
                    continue;
                };
                let Ok(Some(geometry)) = self.geometry(phase, width, family.hkl) else {
                    continue;
                };
                if !self.core_is_observed(&geometry, two_theta) {
                    // Inside the data but its core is excluded: only its tails would be seen,
                    // which do not determine it. It is left out of the model (at the floor).
                    updates.push((phase_index, reflection_index, floor));
                    continue;
                }
                let peak = pseudo_voigt(&geometry, 1.0);
                let (mut weighted, mut total) = (0.0, 0.0);
                for i in self.window(&geometry, two_theta) {
                    if ratio[i].is_finite() {
                        let value = peak.value(two_theta[i]);
                        weighted += value * ratio[i];
                        total += value;
                    }
                }
                if total > 0.0 {
                    let intensity = (family.intensity.max(floor) * weighted / total).max(floor);
                    updates.push((phase_index, reflection_index, intensity));
                }
            }
        }
        for (phase, reflection, intensity) in updates {
            self.phases[phase].reflections[reflection].intensity = intensity;
        }
        true
    }

    /// Indices of the points within the peak window.
    /// Families inside the span of `two_theta` (the kept points) with fewer than
    /// [`CORE_POINTS`] points within one FWHM of their position: their core is in an excluded
    /// region, so their intensity is not extracted and stays at the floor. As (phase, family)
    /// indices.
    #[must_use]
    pub fn unobserved_reflections(&self, two_theta: &[f64]) -> Vec<(usize, usize)> {
        let mut unobserved = Vec::new();
        for (phase_index, phase) in self.phases.iter().enumerate() {
            let Some(width) = self.width(phase_index) else {
                continue;
            };
            for (reflection_index, family) in phase.reflections.iter().enumerate() {
                if let Ok(Some(geometry)) = self.geometry(phase, width, family.hkl)
                    && !self.core_is_observed(&geometry, two_theta)
                {
                    unobserved.push((phase_index, reflection_index));
                }
            }
        }
        unobserved
    }

    /// False for a peak inside the span of `two_theta` with fewer than [`CORE_POINTS`] points
    /// within one FWHM of its position. A peak outside the span (beyond the fit range) is
    /// "observed" through its tail, which reaches into the data.
    fn core_is_observed(&self, geometry: &PeakGeometry, two_theta: &[f64]) -> bool {
        let (Some(&first), Some(&last)) = (two_theta.first(), two_theta.last()) else {
            return false;
        };
        if !(first..=last).contains(&geometry.position) {
            return true;
        }
        let start = two_theta.partition_point(|&x| x < geometry.position - geometry.fwhm);
        let end = two_theta.partition_point(|&x| x <= geometry.position + geometry.fwhm);
        end.saturating_sub(start) >= CORE_POINTS
    }

    pub(super) fn window(
        &self,
        geometry: &PeakGeometry,
        two_theta: &[f64],
    ) -> std::ops::Range<usize> {
        let half = self.peak_window * geometry.fwhm;
        let start = two_theta.partition_point(|&x| x < geometry.position - half);
        let end = two_theta.partition_point(|&x| x <= geometry.position + half);
        start..end.max(start)
    }

    /// Position and width of a reflection: `Ok(None)` if it is out of reach (d < λ/2),
    /// `Err(())` if its width is not defined or above the largest allowed.
    pub(super) fn geometry(
        &self,
        phase: &LeBailPhase,
        width: &PeakWidth,
        hkl: Hkl,
    ) -> Result<Option<PeakGeometry>, ()> {
        let Ok((d, d_derivatives)) = phase.cell.d_spacing_and_derivatives(hkl) else {
            return Ok(None);
        };
        let sine = self.wavelength / (2.0 * d);
        if !(sine > 0.0 && sine < 1.0) {
            return Ok(None);
        }
        let theta = sine.asin();
        let tangent = theta.tan();
        let position = 2.0 * theta * DEGREES;
        let fwhm = width
            .fwhm(position)
            .filter(|&fwhm| fwhm <= self.max_fwhm)
            .ok_or(())?;
        // dθ/dd = −tan θ / d (radians); 2θ in degrees.
        let position_per_d = -2.0 * tangent / d * DEGREES;
        // dH/dθ = (2U tan θ + V) sec²θ / (2H), and dθ/d(2θ) = 1/2 rad per degree.
        let fwhm_per_position = (2.0 * width.u * tangent + width.v) * (1.0 + tangent * tangent)
            / (2.0 * fwhm)
            / (2.0 * DEGREES);
        Ok(Some(PeakGeometry {
            position,
            position_per_d,
            fwhm,
            fwhm_per_position,
            tangent,
            // Outside [0, 1] the pseudo-Voigt is no longer a mixture of two peaks (η < 0 gives a
            // negative Lorentzian part): held at the limit.
            eta: width.eta(position).clamp(0.0, 1.0),
            eta_free: (0.0..=1.0).contains(&width.eta(position)),
            d_derivatives,
        }))
    }

    fn evaluate(
        &self,
        two_theta: &[f64],
        out: &mut [f64],
        parameters: &[LeBailParameter],
        mut jacobian: Option<&mut DMatrix<f64>>,
    ) {
        assert_eq!(out.len(), two_theta.len(), "one output value per point");
        // Column of each parameter, looked up once.
        let column = |wanted: LeBailParameter| parameters.iter().position(|p| *p == wanted);
        let background_columns: Vec<Option<usize>> = (0..self.background.term_count())
            .map(|order| column(LeBailParameter::Background(order)))
            .collect();
        let mut basis = vec![0.0; self.background.term_count()];
        for (i, &x) in two_theta.iter().enumerate() {
            out[i] = self.background.value(x);
            if let Some(jacobian) = jacobian.as_deref_mut() {
                self.background.basis(x, &mut basis);
                for (k, column) in background_columns.iter().enumerate() {
                    if let Some(j) = column {
                        jacobian[(i, *j)] = basis[k];
                    }
                }
            }
        }

        for (phase_index, phase) in self.phases.iter().enumerate() {
            // Column of each cell parameter: the free parameter it follows, if refined.
            let cell_columns: [Option<usize>; 6] = CellParameter::ALL.map(|parameter| {
                let source = match phase.constraints.rule(parameter) {
                    ParameterRule::Free => parameter,
                    ParameterRule::SameAs(other) => other,
                    ParameterRule::Fixed(_) => return None,
                };
                column(LeBailParameter::Cell {
                    phase: phase_index,
                    parameter: source,
                })
            });
            let width_phase = if self.shared_widths { 0 } else { phase_index };
            let width_columns: [Option<usize>; 5] = WidthParameter::ALL.map(|parameter| {
                column(LeBailParameter::Width {
                    phase: width_phase,
                    parameter,
                })
            });
            let width = &self.phases[width_phase].width;
            for family in &phase.reflections {
                let geometry = match self.geometry(phase, width, family.hkl) {
                    Ok(Some(geometry)) => geometry,
                    Ok(None) => continue,
                    Err(()) => {
                        out.fill(f64::NAN);
                        return;
                    }
                };
                let peak = pseudo_voigt(&geometry, family.intensity);
                for i in self.window(&geometry, two_theta) {
                    let (value, gradient) = peak.value_and_gradient(two_theta[i]);
                    out[i] += value;
                    let Some(jacobian) = jacobian.as_deref_mut() else {
                        continue;
                    };
                    // Gradient order of the pseudo-Voigt: position, area, FWHM, η.
                    let per_eta = if geometry.eta_free { gradient[3] } else { 0.0 };
                    let (per_position, per_fwhm) = (gradient[0], gradient[2]);
                    let per_two_theta =
                        per_position + per_fwhm * geometry.fwhm_per_position + per_eta * width.eta1;
                    let per_d = per_two_theta * geometry.position_per_d;
                    for (k, column) in cell_columns.iter().enumerate() {
                        if let Some(j) = column {
                            jacobian[(i, *j)] += per_d * geometry.d_derivatives[k];
                        }
                    }
                    let t = geometry.tangent;
                    let half_inverse = 1.0 / (2.0 * geometry.fwhm);
                    let width_derivatives = [
                        per_fwhm * t * t * half_inverse,
                        per_fwhm * t * half_inverse,
                        per_fwhm * half_inverse,
                        per_eta,
                        per_eta * geometry.position,
                    ];
                    for parameter in WidthParameter::ALL {
                        if let Some(j) = width_columns[parameter.index()] {
                            jacobian[(i, j)] += width_derivatives[parameter.index()];
                        }
                    }
                }
            }
        }
    }
}

pub(super) fn pseudo_voigt(geometry: &PeakGeometry, intensity: f64) -> Peak {
    let mut peak = Peak::new(
        PeakShape::PseudoVoigt,
        geometry.position,
        intensity,
        geometry.fwhm,
    );
    peak.set(PeakParameter::Eta, geometry.eta);
    peak
}

#[cfg(test)]
mod tests {
    use super::*;

    /// η = η₀ + η₁·2θ outside [0, 1] is held at the limit, with no derivative: a peak whose η
    /// would be negative is a pure Gaussian, never one with a negative Lorentzian part.
    #[test]
    fn eta_is_held_within_its_limits() {
        let group = crate::SpaceGroup::from_symbol("Fm-3m").unwrap();
        let generator = ReflectionGenerator::new(&group).unwrap();
        let phase = |eta0: f64, eta1: f64| {
            let mut phase = LeBailPhase::new(
                *group.constraints(),
                &UnitCell::cubic(4.0).unwrap(),
                PeakWidth {
                    eta0,
                    eta1,
                    ..PeakWidth::constant(0.1, 0.0)
                },
            )
            .unwrap();
            phase
                .generate_reflections(
                    &generator,
                    ReflectionRange::TwoTheta {
                        min: 9.0,
                        max: 12.0,
                        wavelength: 0.4,
                    },
                )
                .unwrap();
            phase
        };
        let model = |eta0: f64, eta1: f64| {
            let mut model =
                LeBailModel::new(0.4, ChebyshevBackground::flat(9.0, 12.0, 1, 0.0).unwrap());
            model.phases.push(phase(eta0, eta1));
            model
        };
        let x: Vec<f64> = (0..300).map(|i| 9.0 + 0.01 * f64::from(i)).collect();
        let (mut negative, mut gaussian) = (vec![0.0; x.len()], vec![0.0; x.len()]);
        // η = −0.01·2θ ≈ −0.1 here: as η = 0.
        model(0.0, -0.01).calculate(&x, &mut negative);
        model(0.0, 0.0).calculate(&x, &mut gaussian);
        assert!(negative.iter().all(|v| *v >= 0.0));
        for (a, b) in negative.iter().zip(&gaussian) {
            assert!((a - b).abs() <= 1e-12 * b.abs().max(1.0), "{a} {b}");
        }
        // No derivative on η₀ or η₁ while η is held.
        let parameters = [
            LeBailParameter::Width {
                phase: 0,
                parameter: WidthParameter::Eta0,
            },
            LeBailParameter::Width {
                phase: 0,
                parameter: WidthParameter::Eta1,
            },
        ];
        let mut jacobian = DMatrix::zeros(x.len(), parameters.len());
        model(0.0, -0.01).calculate_with_jacobian(&x, &parameters, &mut negative, &mut jacobian);
        assert!(jacobian.iter().all(|v| *v == 0.0));
    }
    use crate::space_group::SpaceGroup;
    use approx::assert_relative_eq;
    use ringo_core::axis::two_theta_from_d;

    const LAMBDA: f64 = 0.3738;

    fn grid(low: f64, high: f64, step: f64) -> Vec<f64> {
        let count = ((high - low) / step).round() as usize + 1;
        (0..count).map(|i| low + step * i as f64).collect()
    }

    fn phase(symbol: &str, cell: UnitCell, width: PeakWidth, range: (f64, f64)) -> LeBailPhase {
        let group = SpaceGroup::from_symbol(symbol).unwrap();
        let mut phase = LeBailPhase::new(*group.constraints(), &cell, width).unwrap();
        let generator = ReflectionGenerator::new(&group).unwrap();
        phase
            .generate_reflections(
                &generator,
                ReflectionRange::TwoTheta {
                    min: range.0,
                    max: range.1,
                    wavelength: LAMBDA,
                },
            )
            .unwrap();
        phase
    }

    fn gold(width: PeakWidth) -> LeBailPhase {
        phase(
            "Fm-3m",
            UnitCell::cubic(4.0782).unwrap(),
            width,
            (5.0, 30.0),
        )
    }

    #[test]
    fn caglioti_width() {
        let width = PeakWidth {
            u: 0.02,
            v: -0.004,
            w: 0.0009,
            eta0: 0.3,
            eta1: 0.01,
        };
        let t = (20.0_f64 / 2.0).to_radians().tan();
        assert_relative_eq!(
            width.fwhm(20.0).unwrap(),
            (0.02 * t * t - 0.004 * t + 0.0009).sqrt(),
            epsilon = 1e-15
        );
        assert_relative_eq!(width.eta(20.0), 0.5, epsilon = 1e-15);
        assert!(PeakWidth::constant(0.0, 0.5).fwhm(10.0).is_none());
        assert_relative_eq!(PeakWidth::constant(0.03, 0.5).fwhm(25.0).unwrap(), 0.03);
    }

    #[test]
    fn a_single_peak_has_its_position_and_area() {
        let mut phase = gold(PeakWidth::constant(0.02, 0.5));
        phase.reflections.retain(|r| r.hkl == [1, 1, 1]);
        phase.reflections[0].intensity = 250.0;
        let mut model = LeBailModel::new(
            LAMBDA,
            ChebyshevBackground::flat(5.0, 30.0, 3, 0.0).unwrap(),
        );
        model.phases.push(phase);
        model.peak_window = 1e6;
        let x = grid(5.0, 14.0, 0.0005);
        let mut y = vec![0.0; x.len()];
        model.calculate(&x, &mut y);

        let expected = two_theta_from_d(4.0782 / 3.0_f64.sqrt(), LAMBDA).unwrap();
        let top = (0..x.len()).max_by(|&i, &j| y[i].total_cmp(&y[j])).unwrap();
        assert!(
            (x[top] - expected).abs() <= 0.0005,
            "{} vs {expected}",
            x[top]
        );
        // Trapezoid area; the Lorentzian tails beyond the grid hold less than 0.1 %.
        let area: f64 = y
            .windows(2)
            .map(|pair| (pair[0] + pair[1]) * 0.0005 / 2.0)
            .sum();
        assert_relative_eq!(area, 250.0, max_relative = 1e-3);
    }

    #[test]
    fn background_alone_and_window_truncation() {
        let background = ChebyshevBackground::new(5.0, 30.0, vec![100.0, 10.0, -5.0]).unwrap();
        let mut model = LeBailModel::new(LAMBDA, background.clone());
        let x = grid(5.0, 30.0, 0.01);
        let mut y = vec![0.0; x.len()];
        model.calculate(&x, &mut y);
        for (xi, yi) in x.iter().zip(&y) {
            assert_relative_eq!(*yi, background.value(*xi), epsilon = 1e-12);
        }
        // With a window of 5 FWHM, points far from every peak see only the background.
        model.phases.push(gold(PeakWidth::constant(0.02, 0.5)));
        model.peak_window = 5.0;
        model.calculate(&x, &mut y);
        let first = two_theta_from_d(4.0782 / 3.0_f64.sqrt(), LAMBDA).unwrap();
        let i = x.partition_point(|&value| value < first - 0.2);
        assert_relative_eq!(y[i], background.value(x[i]), epsilon = 1e-12);
    }

    #[test]
    fn parameters_follow_the_symmetry() {
        let mut model = LeBailModel::new(
            LAMBDA,
            ChebyshevBackground::flat(5.0, 30.0, 2, 0.0).unwrap(),
        );
        model.phases.push(gold(PeakWidth::constant(0.02, 0.5)));
        model.phases.push(phase(
            "P63/mmc",
            UnitCell::hexagonal(2.761, 4.456).unwrap(),
            PeakWidth::constant(0.02, 0.5),
            (5.0, 30.0),
        ));
        let cell = |phase, parameter| LeBailParameter::Cell { phase, parameter };
        let cells: Vec<_> = model
            .parameters()
            .into_iter()
            .filter(|p| matches!(p, LeBailParameter::Cell { .. }))
            .collect();
        assert_eq!(
            cells,
            [
                cell(0, CellParameter::A),
                cell(1, CellParameter::A),
                cell(1, CellParameter::C)
            ]
        );
        assert_eq!(model.parameters().len(), 2 + 1 + 5 + 2 + 5);

        model.set(cell(0, CellParameter::A), 4.1).unwrap();
        assert_eq!(model.phases[0].cell().parameters()[..3], [4.1, 4.1, 4.1]);
        assert!(matches!(
            model.set(cell(0, CellParameter::B), 4.2),
            Err(CrystError::NoSuchParameter(_))
        ));
        assert!(model.get(cell(2, CellParameter::A)).is_err());
        assert!(model.get(LeBailParameter::Background(2)).is_err());
        let w = LeBailParameter::Width {
            phase: 1,
            parameter: WidthParameter::W,
        };
        model.set(w, 0.0016).unwrap();
        assert_relative_eq!(model.get(w).unwrap(), 0.0016);
    }

    #[test]
    fn shared_widths_and_largest_fwhm() {
        let mut model = LeBailModel::new(
            LAMBDA,
            ChebyshevBackground::flat(5.0, 30.0, 2, 10.0).unwrap(),
        );
        model.phases.push(gold(PeakWidth::constant(0.02, 0.5)));
        model.phases.push(phase(
            "P63/mmc",
            UnitCell::hexagonal(2.761, 4.456).unwrap(),
            PeakWidth::constant(0.05, 0.3),
            (5.0, 30.0),
        ));
        let x = grid(5.0, 30.0, 0.01);
        let mut own = vec![0.0; x.len()];
        model.calculate(&x, &mut own);

        // Shared: the second phase takes the widths of the first, which alone are parameters.
        model.shared_widths = true;
        let widths = model
            .parameters()
            .into_iter()
            .filter(|p| matches!(p, LeBailParameter::Width { .. }))
            .count();
        assert_eq!(widths, 5);
        let second = LeBailParameter::Width {
            phase: 1,
            parameter: WidthParameter::W,
        };
        assert!(model.get(second).is_err() && model.set(second, 1e-3).is_err());
        assert_eq!(model.width(1), Some(&model.phases[0].width));
        let mut shared = vec![0.0; x.len()];
        model.calculate(&x, &mut shared);
        let mut copied = model.clone();
        copied.shared_widths = false;
        copied.phases[1].width = copied.phases[0].width;
        let mut expected = vec![0.0; x.len()];
        copied.calculate(&x, &mut expected);
        assert_eq!(shared, expected);
        assert_ne!(shared, own);

        // A peak wider than the limit makes the profile NaN, as an undefined width does.
        model.max_fwhm = 0.015;
        model.calculate(&x, &mut shared);
        assert!(shared.iter().all(|v| v.is_nan()));
    }

    #[test]
    fn excluded_cores_are_not_extracted() {
        let mut truth = LeBailModel::new(
            LAMBDA,
            ChebyshevBackground::flat(8.0, 20.0, 1, 5.0).unwrap(),
        );
        truth.phases.push(gold(PeakWidth::constant(0.03, 0.5)));
        let x = grid(8.0, 20.0, 0.005);
        let mut y = vec![0.0; x.len()];
        truth.calculate(&x, &mut y);
        // 111 of gold (λ = 0.3738 Å, a = 4.0782 Å) at about 9.10°: its core is excluded.
        let position = 9.10;
        let keep: Vec<usize> = (0..x.len())
            .filter(|&i| (x[i] - position).abs() > 0.08)
            .collect();
        let (kx, ky): (Vec<f64>, Vec<f64>) = keep.iter().map(|&i| (x[i], y[i])).unzip();
        let mut model = truth.clone();
        for family in &mut model.phases[0].reflections {
            family.intensity *= 2.0;
        }
        assert!(model.extract_intensities(&kx, &ky));
        let unobserved = model.unobserved_reflections(&kx);
        assert_eq!(unobserved.len(), 1);
        let (phase, family) = unobserved[0];
        assert_eq!(model.phases[phase].reflections[family].hkl, [1, 1, 1]);
        let largest = model.phases[0]
            .reflections
            .iter()
            .map(|r| r.intensity)
            .fold(0.0, f64::max);
        assert!(model.phases[0].reflections[family].intensity <= largest * INTENSITY_FLOOR);
        // The others in the data are extracted as usual (those beyond 20° are out of reach).
        let mut checked = 0;
        for (index, (found, expected)) in model.phases[0]
            .reflections
            .iter()
            .zip(&truth.phases[0].reflections)
            .enumerate()
        {
            let d = model.phases[0].cell().d_spacing(found.hkl).unwrap();
            let position = 2.0 * (LAMBDA / (2.0 * d)).asin().to_degrees();
            if index != family && position < 19.5 {
                checked += 1;
                let ratio = found.intensity / expected.intensity;
                assert!((ratio - 1.0).abs() < 0.1, "{:?}: {ratio}", found.hkl);
            }
        }
        assert!(checked >= 3);
        // Without the gap, every family is observed.
        assert!(truth.unobserved_reflections(&x).is_empty());
    }

    /// A line pushed down while the background is above the data comes back once the
    /// background is right (it used to stay at zero: the update is a product).
    #[test]
    fn a_line_pushed_down_grows_back() {
        let mut truth = LeBailModel::new(
            LAMBDA,
            ChebyshevBackground::flat(8.0, 20.0, 1, 5.0).unwrap(),
        );
        truth.phases.push(gold(PeakWidth::constant(0.03, 0.5)));
        let x = grid(8.0, 20.0, 0.005);
        let mut y = vec![0.0; x.len()];
        truth.calculate(&x, &mut y);
        let mut model = truth.clone();
        // Background far above every peak: every intensity goes to the floor.
        model.background.coefficients_mut()[0] = 1e6;
        assert!(model.extract_intensities(&x, &y));
        // 111 (9.1°) and 200 (10.5°), inside the data: at the floor, not at zero.
        for index in 0..2 {
            let intensity = model.phases[0].reflections[index].intensity;
            let expected = truth.phases[0].reflections[index].intensity;
            assert!(
                intensity > 0.0 && intensity < expected * 1e-3,
                "{intensity}"
            );
        }
        model.background.coefficients_mut()[0] = 5.0;
        for _ in 0..3 {
            assert!(model.extract_intensities(&x, &y));
        }
        for (found, expected) in model.phases[0]
            .reflections
            .iter()
            .zip(&truth.phases[0].reflections)
        {
            let d = model.phases[0].cell().d_spacing(found.hkl).unwrap();
            let position = 2.0 * (LAMBDA / (2.0 * d)).asin().to_degrees();
            if position < 19.5 {
                let ratio = found.intensity / expected.intensity;
                assert!((ratio - 1.0).abs() < 0.05, "{:?}: {ratio}", found.hkl);
            }
        }
    }

    #[test]
    fn regenerating_keeps_the_intensities() {
        let mut phase = gold(PeakWidth::constant(0.02, 0.5));
        let count = phase.reflections.len();
        assert_eq!(
            phase.reflections[0].intensity, 8.0,
            "starts at the multiplicity"
        );
        phase.reflections[0].intensity = 123.0;
        let group = SpaceGroup::from_symbol("Fm-3m").unwrap();
        phase
            .generate_reflections(
                &ReflectionGenerator::new(&group).unwrap(),
                ReflectionRange::TwoTheta {
                    min: 5.0,
                    max: 30.0,
                    wavelength: LAMBDA,
                },
            )
            .unwrap();
        assert_eq!(phase.reflections.len(), count);
        assert_eq!(phase.reflections[0].intensity, 123.0);
    }

    #[test]
    fn undefined_width_gives_nan() {
        let mut model = LeBailModel::new(
            LAMBDA,
            ChebyshevBackground::flat(5.0, 30.0, 1, 0.0).unwrap(),
        );
        model.phases.push(gold(PeakWidth {
            u: 0.0,
            v: 0.0,
            w: -1e-4,
            eta0: 0.5,
            eta1: 0.0,
        }));
        let x = grid(5.0, 30.0, 0.1);
        let mut y = vec![0.0; x.len()];
        model.calculate(&x, &mut y);
        assert!(y.iter().all(|v| v.is_nan()));
    }

    #[test]
    fn reflection_profiles_add_up_to_the_model() {
        let mut model = LeBailModel::new(
            LAMBDA,
            ChebyshevBackground::new(5.0, 30.0, vec![50.0, 5.0]).unwrap(),
        );
        model.phases.push(gold(PeakWidth::constant(0.03, 0.4)));
        let x = grid(5.0, 30.0, 0.005);
        let mut total = vec![0.0; x.len()];
        model.calculate(&x, &mut total);
        let mut sum: Vec<f64> = x.iter().map(|&xi| model.background.value(xi)).collect();
        let mut single = vec![0.0; x.len()];
        for k in 0..model.phases[0].reflections.len() {
            model.reflection_profile(0, k, &x, &mut single);
            for (s, v) in sum.iter_mut().zip(&single) {
                *s += v;
            }
        }
        for (a, b) in total.iter().zip(&sum) {
            assert_relative_eq!(*a, *b, epsilon = 1e-9);
        }
    }

    /// Analytic Jacobian against central differences, for three phases of different symmetry
    /// (cubic, hexagonal with tied b, monoclinic with a free β) and every kind of parameter.
    #[test]
    fn jacobian_matches_finite_differences() {
        let width = |u, eta1| PeakWidth {
            u,
            v: -0.002,
            w: 0.0006,
            eta0: 0.35,
            eta1,
        };
        let mut model = LeBailModel::new(
            LAMBDA,
            ChebyshevBackground::new(8.0, 14.0, vec![80.0, -12.0, 6.0, 3.0]).unwrap(),
        );
        model.phases.push(phase(
            "Fm-3m",
            UnitCell::cubic(4.0782).unwrap(),
            width(0.01, 0.008),
            (8.0, 14.0),
        ));
        model.phases.push(phase(
            "P63/mmc",
            UnitCell::hexagonal(2.761, 4.456).unwrap(),
            width(0.02, -0.004),
            (8.0, 14.0),
        ));
        model.phases.push(phase(
            "P21/c",
            UnitCell::from_parameters([5.1, 6.2, 7.3, 90.0, 101.5, 90.0]).unwrap(),
            width(0.015, 0.002),
            (8.0, 14.0),
        ));
        for (k, reflection) in model
            .phases
            .iter_mut()
            .flat_map(|p| &mut p.reflections)
            .enumerate()
        {
            reflection.intensity = 20.0 + (k % 7) as f64 * 15.0;
        }
        // The whole profile in every window: no point enters or leaves a window between the
        // two evaluations of a difference.
        model.peak_window = 1e6;
        let x = grid(8.0, 14.0, 0.005);
        let parameters = model.parameters();
        let monoclinic: Vec<_> = parameters
            .iter()
            .filter(|p| matches!(p, LeBailParameter::Cell { phase: 2, .. }))
            .collect();
        assert_eq!(monoclinic.len(), 4, "a, b, c and β");

        let mut y = vec![0.0; x.len()];
        let mut jacobian = DMatrix::zeros(x.len(), parameters.len());
        model.calculate_with_jacobian(&x, &parameters, &mut y, &mut jacobian);

        let (mut plus, mut minus) = (vec![0.0; x.len()], vec![0.0; x.len()]);
        for (j, &parameter) in parameters.iter().enumerate() {
            let value = model.get(parameter).unwrap();
            let step = 1e-6 * value.abs().max(1e-2);
            let mut shifted = model.clone();
            shifted.set(parameter, value + step).unwrap();
            shifted.calculate(&x, &mut plus);
            shifted.set(parameter, value - step).unwrap();
            shifted.calculate(&x, &mut minus);
            let scale = jacobian.column(j).amax().max(1e-12);
            for i in 0..x.len() {
                let numeric = (plus[i] - minus[i]) / (2.0 * step);
                assert!(
                    (jacobian[(i, j)] - numeric).abs() <= 1e-5 * scale,
                    "{parameter} at 2θ = {}: analytic {} vs numeric {numeric}",
                    x[i],
                    jacobian[(i, j)]
                );
            }
        }

        // A subset of parameters fills only its own columns.
        let subset = [parameters[3], parameters[0]];
        let mut partial = DMatrix::zeros(x.len(), 2);
        model.calculate_with_jacobian(&x, &subset, &mut y, &mut partial);
        assert_eq!(partial.column(0), jacobian.column(3));
        assert_eq!(partial.column(1), jacobian.column(0));
    }
}
