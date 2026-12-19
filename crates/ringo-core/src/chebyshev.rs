//! Chebyshev polynomial background over a range of the profile axis, for whole-pattern (Le Bail)
//! fits.
//!
//! B(x) = Σₖ cₖ Tₖ(t), where t maps the range [low, high] onto [−1, 1] and Tₖ are the Chebyshev
//! polynomials of the first kind (T₀ = 1, T₁ = t, Tₖ₊₁ = 2t Tₖ − Tₖ₋₁). The basis is
//! orthogonal on the range, so the coefficients stay well conditioned as terms are added. Outside
//! the range the polynomial is extrapolated.

/// Chebyshev background: a range and one coefficient per term.
#[derive(Debug, Clone, PartialEq)]
pub struct ChebyshevBackground {
    low: f64,
    high: f64,
    coefficients: Vec<f64>,
}

impl ChebyshevBackground {
    /// A background over `[low, high]` with the given coefficients (c₀ first); `None` if the
    /// range is empty, reversed or not finite.
    #[must_use]
    pub fn new(low: f64, high: f64, coefficients: Vec<f64>) -> Option<Self> {
        (low.is_finite() && high.is_finite() && low < high).then_some(Self {
            low,
            high,
            coefficients,
        })
    }

    /// A flat background at `level` with `terms` terms (at least one).
    #[must_use]
    pub fn flat(low: f64, high: f64, terms: usize, level: f64) -> Option<Self> {
        let mut coefficients = vec![0.0; terms.max(1)];
        coefficients[0] = level;
        Self::new(low, high, coefficients)
    }

    /// The range over which the polynomial is defined.
    #[must_use]
    pub const fn range(&self) -> (f64, f64) {
        (self.low, self.high)
    }

    /// Coefficients, c₀ first.
    #[must_use]
    pub fn coefficients(&self) -> &[f64] {
        &self.coefficients
    }

    /// Coefficients, c₀ first, for a fit to change them.
    pub fn coefficients_mut(&mut self) -> &mut [f64] {
        &mut self.coefficients
    }

    /// Number of terms.
    #[must_use]
    pub fn term_count(&self) -> usize {
        self.coefficients.len()
    }

    /// Reduced coordinate t ∈ [−1, 1] of `x` (outside for x outside the range).
    fn reduced(&self, x: f64) -> f64 {
        (2.0 * x - self.low - self.high) / (self.high - self.low)
    }

    /// Value of the background at `x`.
    #[must_use]
    pub fn value(&self, x: f64) -> f64 {
        let t = self.reduced(x);
        let (mut previous, mut current) = (1.0, t);
        let mut sum = 0.0;
        for (k, coefficient) in self.coefficients.iter().enumerate() {
            let term = match k {
                0 => 1.0,
                1 => t,
                _ => {
                    let next = 2.0 * t * current - previous;
                    previous = current;
                    current = next;
                    next
                }
            };
            sum += coefficient * term;
        }
        sum
    }

    /// Basis values Tₖ(t(x)) for k = 0 … `out.len()` − 1: the derivatives of the background
    /// with respect to its coefficients.
    pub fn basis(&self, x: f64, out: &mut [f64]) {
        let t = self.reduced(x);
        for k in 0..out.len() {
            out[k] = match k {
                0 => 1.0,
                1 => t,
                _ => 2.0 * t * out[k - 1] - out[k - 2],
            };
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    #[test]
    fn rejects_bad_ranges() {
        assert!(ChebyshevBackground::new(2.0, 1.0, vec![1.0]).is_none());
        assert!(ChebyshevBackground::new(1.0, 1.0, vec![1.0]).is_none());
        assert!(ChebyshevBackground::new(f64::NAN, 1.0, vec![1.0]).is_none());
        assert_eq!(
            ChebyshevBackground::flat(0.0, 1.0, 0, 3.0)
                .unwrap()
                .term_count(),
            1
        );
    }

    #[test]
    fn matches_the_explicit_polynomials() {
        // Range [10, 30]: t = (x − 20)/10. T₂ = 2t² − 1, T₃ = 4t³ − 3t, T₄ = 8t⁴ − 8t² + 1.
        let background =
            ChebyshevBackground::new(10.0, 30.0, vec![1.5, -0.7, 0.3, 0.2, -0.1]).unwrap();
        for x in [10.0, 13.7, 20.0, 26.2, 30.0, 34.0] {
            let t: f64 = (x - 20.0) / 10.0;
            let explicit = [
                1.0,
                t,
                2.0 * t * t - 1.0,
                4.0 * t.powi(3) - 3.0 * t,
                8.0 * t.powi(4) - 8.0 * t * t + 1.0,
            ];
            let mut basis = [0.0; 5];
            background.basis(x, &mut basis);
            for (computed, expected) in basis.iter().zip(explicit) {
                assert_relative_eq!(*computed, expected, epsilon = 1e-12);
            }
            let value: f64 = explicit
                .iter()
                .zip(background.coefficients())
                .map(|(term, coefficient)| term * coefficient)
                .sum();
            assert_relative_eq!(background.value(x), value, epsilon = 1e-12);
        }
    }

    #[test]
    fn flat_background() {
        let background = ChebyshevBackground::flat(5.0, 25.0, 6, 120.0).unwrap();
        assert_eq!(background.term_count(), 6);
        assert_eq!(background.range(), (5.0, 25.0));
        for x in [5.0, 11.0, 25.0] {
            assert_relative_eq!(background.value(x), 120.0);
        }
    }
}
