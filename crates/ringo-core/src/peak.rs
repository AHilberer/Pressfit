//! Peak profile functions and the local background of a fit window.
//!
//! Four shapes, as in PDIndexer: pseudo-Voigt and Pearson VII, symmetric or split (two
//! half-widths, and two η or two exponents, on each side of the maximum). The intensity
//! parameter is always the **integrated area** (PDIndexer uses the area for the symmetric
//! pseudo-Voigt but the height for the three others; the area is what a table of observed
//! intensities should hold). Derivatives with respect to every parameter are exact, computed by
//! forward-mode automatic differentiation ([`crate::dual`]).
//!
//! Positions and widths are in the units of the profile axis (degrees 2θ, Å or Å⁻¹).

use std::f64::consts::{LN_2, PI};
use std::fmt;

use crate::dual::Dual;

/// Largest number of parameters of one peak.
pub const MAX_PEAK_PARAMETERS: usize = 6;

type D = Dual<MAX_PEAK_PARAMETERS>;

/// Profile function of a peak.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum PeakShape {
    /// η·Lorentzian + (1 − η)·Gaussian of the same FWHM (PDIndexer "Sym PV").
    #[default]
    PseudoVoigt,
    /// [1 + 4(2^(1/m) − 1)(x − x₀)²/H²]^(−m) (PDIndexer "Sym Pearson VII").
    PearsonVii,
    /// Pseudo-Voigt with different half-widths and η below and above the maximum.
    SplitPseudoVoigt,
    /// Pearson VII with different half-widths and exponents below and above the maximum.
    SplitPearsonVii,
}

impl PeakShape {
    pub const ALL: [Self; 4] = [
        Self::PseudoVoigt,
        Self::PearsonVii,
        Self::SplitPseudoVoigt,
        Self::SplitPearsonVii,
    ];

    pub const fn name(self) -> &'static str {
        match self {
            Self::PseudoVoigt => "Pseudo-Voigt",
            Self::PearsonVii => "Pearson VII",
            Self::SplitPseudoVoigt => "Split pseudo-Voigt",
            Self::SplitPearsonVii => "Split Pearson VII",
        }
    }

    /// Parameters of the shape, in the order of [`Peak::values`] and of the gradients.
    pub const fn parameters(self) -> &'static [PeakParameter] {
        use PeakParameter::*;
        match self {
            Self::PseudoVoigt => &[Position, Area, Fwhm, Eta],
            Self::PearsonVii => &[Position, Area, Fwhm, Exponent],
            Self::SplitPseudoVoigt => &[Position, Area, Fwhm, Asymmetry, EtaLow, EtaHigh],
            Self::SplitPearsonVii => &[Position, Area, Fwhm, Asymmetry, ExponentLow, ExponentHigh],
        }
    }

    pub const fn is_split(self) -> bool {
        matches!(self, Self::SplitPseudoVoigt | Self::SplitPearsonVii)
    }
}

impl fmt::Display for PeakShape {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// A parameter of a peak.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum PeakParameter {
    /// Position of the maximum.
    Position,
    /// Integrated intensity (area above the background).
    Area,
    /// Full width at half maximum (sum of both half-widths for split shapes).
    Fwhm,
    /// Lorentzian fraction of a pseudo-Voigt, 0 to 1.
    Eta,
    /// Pearson VII exponent m (m = 1: Lorentzian; m → ∞: Gaussian).
    Exponent,
    /// Asymmetry A of split shapes: half-widths H/(1 + e^(−A)) below and H/(1 + e^A) above
    /// the maximum (A > 0: tail towards low x). Same convention as PDIndexer.
    Asymmetry,
    /// η below the maximum.
    EtaLow,
    /// η above the maximum.
    EtaHigh,
    /// Exponent below the maximum.
    ExponentLow,
    /// Exponent above the maximum.
    ExponentHigh,
}

impl PeakParameter {
    pub const fn label(self) -> &'static str {
        match self {
            Self::Position => "position",
            Self::Area => "area",
            Self::Fwhm => "FWHM",
            Self::Eta => "η",
            Self::Exponent => "m",
            Self::Asymmetry => "asymmetry",
            Self::EtaLow => "η low",
            Self::EtaHigh => "η high",
            Self::ExponentLow => "m low",
            Self::ExponentHigh => "m high",
        }
    }

    /// Allowed range of the parameter during a fit (the position is bounded by the window).
    pub const fn bounds(self) -> (f64, f64) {
        match self {
            Self::Position => (f64::NEG_INFINITY, f64::INFINITY),
            Self::Area => (0.0, f64::INFINITY),
            Self::Fwhm => (1e-9, f64::INFINITY),
            Self::Eta | Self::EtaLow | Self::EtaHigh => (0.0, 1.0),
            // Below m = 0.5 the area diverges; PDIndexer keeps 0.5 < m < 10.
            Self::Exponent | Self::ExponentLow | Self::ExponentHigh => (0.6, 20.0),
            // As PDIndexer: a width ratio up to e² ≈ 7.4.
            Self::Asymmetry => (-2.0, 2.0),
        }
    }

    /// Starting value of the shape parameters (PDIndexer: η = 0.5, m = 2, A = 0).
    pub const fn default_value(self) -> f64 {
        match self {
            Self::Eta | Self::EtaLow | Self::EtaHigh => 0.5,
            Self::Exponent | Self::ExponentLow | Self::ExponentHigh => 2.0,
            _ => 0.0,
        }
    }
}

impl fmt::Display for PeakParameter {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.label())
    }
}

/// One peak: a shape and its parameter values.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Peak {
    shape: PeakShape,
    values: [f64; MAX_PEAK_PARAMETERS],
}

impl Peak {
    /// A peak with default shape parameters (η = 0.5, m = 2, symmetric).
    pub fn new(shape: PeakShape, position: f64, area: f64, fwhm: f64) -> Self {
        let mut values = [0.0; MAX_PEAK_PARAMETERS];
        for (value, parameter) in values.iter_mut().zip(shape.parameters()) {
            *value = parameter.default_value();
        }
        values[0] = position;
        values[1] = area;
        values[2] = fwhm;
        Self { shape, values }
    }

    pub const fn shape(&self) -> PeakShape {
        self.shape
    }

    /// Parameter values, in the order of [`PeakShape::parameters`].
    pub fn values(&self) -> &[f64] {
        &self.values[..self.shape.parameters().len()]
    }

    /// Sets the values, in the order of [`PeakShape::parameters`] (extra values are ignored).
    pub fn set_values(&mut self, values: &[f64]) {
        let count = self.shape.parameters().len();
        for (target, value) in self.values[..count].iter_mut().zip(values) {
            *target = *value;
        }
    }

    pub fn get(&self, parameter: PeakParameter) -> Option<f64> {
        self.index(parameter).map(|i| self.values[i])
    }

    /// Sets a parameter of the shape; returns false if the shape has no such parameter.
    pub fn set(&mut self, parameter: PeakParameter, value: f64) -> bool {
        match self.index(parameter) {
            Some(i) => {
                self.values[i] = value;
                true
            }
            None => false,
        }
    }

    fn index(&self, parameter: PeakParameter) -> Option<usize> {
        self.shape.parameters().iter().position(|p| *p == parameter)
    }

    pub fn position(&self) -> f64 {
        self.values[0]
    }

    pub fn area(&self) -> f64 {
        self.values[1]
    }

    pub fn fwhm(&self) -> f64 {
        self.values[2]
    }

    /// Half-widths at half maximum below and above the maximum (both FWHM/2 if symmetric).
    pub fn half_widths(&self) -> (f64, f64) {
        if self.shape.is_split() {
            let (h, a) = (self.values[2], self.values[3]);
            (h / (1.0 + (-a).exp()), h / (1.0 + a.exp()))
        } else {
            (self.values[2] / 2.0, self.values[2] / 2.0)
        }
    }

    /// Value at the maximum, above the background.
    pub fn height(&self) -> f64 {
        self.value(self.position())
    }

    /// Profile value at `x` (without background).
    pub fn value(&self, x: f64) -> f64 {
        self.evaluate(x).value
    }

    /// Profile value at `x` and its derivatives with respect to the parameters, in the order of
    /// [`PeakShape::parameters`] (entries past the parameter count are zero).
    pub fn value_and_gradient(&self, x: f64) -> (f64, [f64; MAX_PEAK_PARAMETERS]) {
        let result = self.evaluate(x);
        (result.value, result.gradient)
    }

    fn evaluate(&self, x: f64) -> D {
        let p = |i: usize| D::variable(self.values[i], i);
        let (position, area, fwhm) = (p(0), p(1), p(2));
        let dx = D::constant(x) - position;
        match self.shape {
            PeakShape::PseudoVoigt => {
                let eta = p(3);
                let u = dx * dx * 4.0 / (fwhm * fwhm);
                let lorentz = (u + 1.0).recip() * (2.0 / PI) / fwhm;
                let gauss = (u * -LN_2).exp() * (2.0 * (LN_2 / PI).sqrt()) / fwhm;
                area * (eta * lorentz + (1.0 - eta) * gauss)
            }
            PeakShape::PearsonVii => {
                let m = p(3);
                let (profile, unit_area) = pearson_side(dx, fwhm / 2.0, m);
                area * profile / (unit_area * 2.0)
            }
            PeakShape::SplitPseudoVoigt | PeakShape::SplitPearsonVii => {
                let asymmetry = p(3);
                let low_width = fwhm / ((-asymmetry).exp() + 1.0);
                let high_width = fwhm / (asymmetry.exp() + 1.0);
                let side = |width: D, shape: D| {
                    if self.shape == PeakShape::SplitPseudoVoigt {
                        pseudo_voigt_side(dx, width, shape)
                    } else {
                        pearson_side(dx, width, shape)
                    }
                };
                let (low, low_area) = side(low_width, p(4));
                let (high, high_area) = side(high_width, p(5));
                let profile = if dx.value < 0.0 { low } else { high };
                area * profile / (low_area + high_area)
            }
        }
    }
}

/// Pseudo-Voigt half-profile of half-width `width`, height 1 at the maximum, and the area
/// under it on one side. η is the Lorentzian fraction of the area (as in PDIndexer's split
/// pseudo-Voigt).
fn pseudo_voigt_side(dx: D, width: D, eta: D) -> (D, D) {
    // Height of a unit-area Gaussian relative to a unit-area Lorentzian of the same width.
    let gauss_weight = (LN_2 * PI).sqrt();
    let t = dx * dx / (width * width);
    let norm = eta + (1.0 - eta) * gauss_weight;
    let profile = (eta / (t + 1.0) + (1.0 - eta) * gauss_weight * (t * -LN_2).exp()) / norm;
    (profile, width * (PI / 2.0) / norm)
}

/// Pearson VII half-profile of half-width `width` and exponent `m`, height 1 at the maximum,
/// and the area under it on one side: w √π Γ(m − ½) / (2 √(2^(1/m) − 1) Γ(m)).
fn pearson_side(dx: D, width: D, m: D) -> (D, D) {
    let a = D::constant(2.0).pow(m.recip()) - 1.0;
    let profile = (a * dx * dx / (width * width) + 1.0).pow(-m);
    let ln_area = (m - 0.5).ln_gamma() - m.ln_gamma() - a.ln() * 0.5;
    (profile, width * ln_area.exp() * (PI.sqrt() / 2.0))
}

/// Shape of the local background under the peaks of a fit window.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum BackgroundKind {
    Constant,
    /// Straight line (PDIndexer's choice).
    #[default]
    Linear,
}

impl BackgroundKind {
    pub const fn parameter_count(self) -> usize {
        match self {
            Self::Constant => 1,
            Self::Linear => 2,
        }
    }
}

/// Local background b₀ + b₁·(x − origin), the origin being the middle of the fit window (so
/// that b₀ and b₁ are uncorrelated, as in PDIndexer).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Background {
    pub kind: BackgroundKind,
    pub origin: f64,
    /// b₀ (intensity) and b₁ (intensity per axis unit; zero for a constant background).
    pub values: [f64; 2],
}

impl Background {
    pub fn new(kind: BackgroundKind, origin: f64, level: f64) -> Self {
        Self {
            kind,
            origin,
            values: [level, 0.0],
        }
    }

    pub fn value(&self, x: f64) -> f64 {
        match self.kind {
            BackgroundKind::Constant => self.values[0],
            BackgroundKind::Linear => self.values[0] + self.values[1] * (x - self.origin),
        }
    }

    /// Derivatives with respect to b₀ (and b₁ for a linear background).
    pub fn gradient(&self, x: f64) -> [f64; 2] {
        [1.0, x - self.origin]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    fn examples() -> Vec<Peak> {
        let mut peaks = Vec::new();
        for shape in PeakShape::ALL {
            let mut peak = Peak::new(shape, 9.3366, 190.6, 0.058);
            match shape {
                PeakShape::PseudoVoigt => {
                    peak.set(PeakParameter::Eta, 0.37);
                }
                PeakShape::PearsonVii => {
                    peak.set(PeakParameter::Exponent, 1.7);
                }
                PeakShape::SplitPseudoVoigt => {
                    peak.set_values(&[9.3366, 190.6, 0.058, 0.6, 0.2, 0.8]);
                }
                PeakShape::SplitPearsonVii => {
                    peak.set_values(&[9.3366, 190.6, 0.058, -0.5, 1.6, 3.5]);
                }
            }
            peaks.push(peak);
        }
        peaks
    }

    /// ∫ f over [x₀ − R, x₀ + R] by Simpson's rule with `n` (even) intervals.
    fn integral(peak: &Peak, range: f64, n: usize) -> f64 {
        let (a, h) = (peak.position() - range, 2.0 * range / n as f64);
        let mut sum = peak.value(a) + peak.value(a + 2.0 * range);
        for i in 1..n {
            sum += peak.value(a + i as f64 * h) * if i % 2 == 1 { 4.0 } else { 2.0 };
        }
        sum * h / 3.0
    }

    #[test]
    fn pseudo_voigt_matches_pdindexer_formula() {
        // PDIndexer: Int·(η/π/(1+u) + (1−η)·√(ln2/π)·exp(−ln2·u))·2/H, u = 4(x−X)²/H².
        let peak = examples()[0];
        let (x0, area, h, eta) = (9.3366, 190.6, 0.058, 0.37);
        for x in [9.30, 9.33, 9.3366, 9.35, 9.40] {
            let u = 4.0 * (x - x0) * (x - x0) / (h * h);
            let expected = area
                * (eta / PI / (1.0 + u) + (1.0 - eta) * (LN_2 / PI).sqrt() * (-LN_2 * u).exp())
                * 2.0
                / h;
            assert_relative_eq!(peak.value(x), expected, max_relative = 1e-14);
        }
    }

    #[test]
    fn area_is_the_area() {
        for peak in examples() {
            let h = peak.fwhm();
            // Pseudo-Voigt: the Lorentzian tail beyond ±R is (1 − 2/π·atan(2R/H)) of its area.
            let range = 400.0 * h;
            let missing = match peak.shape() {
                PeakShape::PseudoVoigt => {
                    peak.get(PeakParameter::Eta).unwrap()
                        * (1.0 - 2.0 / PI * (2.0 * range / h).atan())
                }
                _ => 0.0,
            };
            let tolerance = if peak.shape() == PeakShape::SplitPseudoVoigt {
                // Lorentzian tails of the two sides, not corrected: ~ η w/(πR) each.
                2e-3
            } else {
                1e-6
            };
            let measured = integral(&peak, range, 100_000) / peak.area() + missing;
            assert_relative_eq!(measured, 1.0, max_relative = tolerance);
        }
        // Exact check of the split pseudo-Voigt with Gaussian sides only.
        let mut gaussian = Peak::new(PeakShape::SplitPseudoVoigt, 0.0, 2.5, 0.1);
        gaussian.set_values(&[0.0, 2.5, 0.1, 0.8, 0.0, 0.0]);
        assert_relative_eq!(integral(&gaussian, 2.0, 200_000), 2.5, max_relative = 1e-10);
    }

    #[test]
    fn widths_are_widths() {
        for peak in examples() {
            let height = peak.height();
            let (low, high) = peak.half_widths();
            assert_relative_eq!(low + high, peak.fwhm(), max_relative = 1e-14);
            assert_relative_eq!(
                peak.value(peak.position() - low),
                height / 2.0,
                max_relative = 1e-12
            );
            assert_relative_eq!(
                peak.value(peak.position() + high),
                height / 2.0,
                max_relative = 1e-12
            );
            // Continuous at the maximum.
            let x0 = peak.position();
            assert_relative_eq!(
                peak.value(x0 - 1e-12),
                peak.value(x0 + 1e-12),
                max_relative = 1e-9
            );
        }
        // A > 0 puts the wider half below the maximum.
        let split = examples()[2];
        let (low, high) = split.half_widths();
        assert!(low > high);
    }

    #[test]
    fn pearson_limits() {
        // m = 1 is a Lorentzian of the same FWHM and area.
        let mut pearson = Peak::new(PeakShape::PearsonVii, 1.0, 3.0, 0.2);
        pearson.set(PeakParameter::Exponent, 1.0);
        let mut lorentz = Peak::new(PeakShape::PseudoVoigt, 1.0, 3.0, 0.2);
        lorentz.set(PeakParameter::Eta, 1.0);
        for x in [0.7, 0.95, 1.0, 1.08, 1.6] {
            assert_relative_eq!(pearson.value(x), lorentz.value(x), max_relative = 1e-12);
        }
        // Large m tends to the Gaussian.
        pearson.set(PeakParameter::Exponent, 20.0);
        let mut gauss = lorentz;
        gauss.set(PeakParameter::Eta, 0.0);
        assert_relative_eq!(pearson.value(1.0), gauss.value(1.0), max_relative = 2e-2);
    }

    #[test]
    fn gradients_match_finite_differences() {
        for peak in examples() {
            let count = peak.shape().parameters().len();
            for x in [9.28, 9.33, 9.3366 - 1e-4, 9.3366 + 1e-4, 9.36, 9.45] {
                let (_, gradient) = peak.value_and_gradient(x);
                for i in 0..count {
                    let step = 1e-6 * peak.values()[i].abs().max(1e-3);
                    let mut plus = peak;
                    let mut minus = peak;
                    let mut values = peak.values().to_vec();
                    values[i] += step;
                    plus.set_values(&values);
                    values[i] -= 2.0 * step;
                    minus.set_values(&values);
                    let numeric = (plus.value(x) - minus.value(x)) / (2.0 * step);
                    let scale = peak.height() / peak.values()[i].abs().max(1e-3);
                    assert!(
                        (gradient[i] - numeric).abs() <= 1e-6 * scale.max(numeric.abs()),
                        "{} ∂/∂{} at {x}: {} vs {numeric}",
                        peak.shape(),
                        peak.shape().parameters()[i],
                        gradient[i]
                    );
                }
                assert!(gradient[count..].iter().all(|g| *g == 0.0));
            }
        }
    }

    #[test]
    fn parameters_by_name() {
        let mut peak = Peak::new(PeakShape::SplitPearsonVii, 1.0, 2.0, 0.1);
        assert_eq!(peak.get(PeakParameter::ExponentHigh), Some(2.0));
        assert_eq!(peak.get(PeakParameter::Eta), None);
        assert!(!peak.set(PeakParameter::Eta, 0.3));
        assert!(peak.set(PeakParameter::Asymmetry, 0.4));
        assert_eq!(peak.values(), &[1.0, 2.0, 0.1, 0.4, 2.0, 2.0]);
    }

    #[test]
    fn background() {
        let mut linear = Background::new(BackgroundKind::Linear, 10.0, 5.0);
        linear.values[1] = 2.0;
        assert_eq!(linear.value(10.5), 6.0);
        assert_eq!(linear.gradient(10.5), [1.0, 0.5]);
        let constant = Background {
            kind: BackgroundKind::Constant,
            ..linear
        };
        assert_eq!(constant.value(10.5), 5.0);
    }
}
