//! Forward-mode automatic differentiation: a value carried with its gradient.
//!
//! Peak profiles are written once, with ordinary formulas on [`Dual`] numbers, and give exact
//! (analytic) derivatives with respect to their parameters, without hand-derived expressions to
//! keep in step with the formulas.

use std::ops::{Add, Div, Mul, Neg, Sub};

/// A value and its derivatives with respect to `N` parameters.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Dual<const N: usize> {
    pub value: f64,
    pub gradient: [f64; N],
}

impl<const N: usize> Dual<N> {
    /// A constant (zero gradient).
    pub const fn constant(value: f64) -> Self {
        Self {
            value,
            gradient: [0.0; N],
        }
    }

    /// Parameter number `index`: unit derivative with respect to itself.
    pub fn variable(value: f64, index: usize) -> Self {
        let mut gradient = [0.0; N];
        gradient[index] = 1.0;
        Self { value, gradient }
    }

    /// Applies a function of known derivative: `f(self)` with `f'(self) = derivative`.
    fn chain(self, value: f64, derivative: f64) -> Self {
        Self {
            value,
            gradient: self.gradient.map(|g| g * derivative),
        }
    }

    pub fn exp(self) -> Self {
        let value = self.value.exp();
        self.chain(value, value)
    }

    pub fn ln(self) -> Self {
        self.chain(self.value.ln(), 1.0 / self.value)
    }

    pub fn sqrt(self) -> Self {
        let value = self.value.sqrt();
        self.chain(value, 0.5 / value)
    }

    pub fn recip(self) -> Self {
        let value = 1.0 / self.value;
        self.chain(value, -value * value)
    }

    /// `self` to a constant power.
    pub fn powf(self, exponent: f64) -> Self {
        let value = self.value.powf(exponent);
        self.chain(value, exponent * self.value.powf(exponent - 1.0))
    }

    /// `self` to a variable power (`self` > 0).
    pub fn pow(self, exponent: Self) -> Self {
        (self.ln() * exponent).exp()
    }

    /// Natural logarithm of the gamma function (argument > 0).
    pub fn ln_gamma(self) -> Self {
        self.chain(ln_gamma(self.value), digamma(self.value))
    }
}

impl<const N: usize> Add for Dual<N> {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        let mut gradient = self.gradient;
        for (g, o) in gradient.iter_mut().zip(other.gradient) {
            *g += o;
        }
        Self {
            value: self.value + other.value,
            gradient,
        }
    }
}

impl<const N: usize> Sub for Dual<N> {
    type Output = Self;
    fn sub(self, other: Self) -> Self {
        self + (-other)
    }
}

impl<const N: usize> Neg for Dual<N> {
    type Output = Self;
    fn neg(self) -> Self {
        Self {
            value: -self.value,
            gradient: self.gradient.map(|g| -g),
        }
    }
}

impl<const N: usize> Mul for Dual<N> {
    type Output = Self;
    fn mul(self, other: Self) -> Self {
        let mut gradient = [0.0; N];
        for (i, g) in gradient.iter_mut().enumerate() {
            *g = self.gradient[i] * other.value + self.value * other.gradient[i];
        }
        Self {
            value: self.value * other.value,
            gradient,
        }
    }
}

impl<const N: usize> Div for Dual<N> {
    type Output = Self;
    // Division is multiplication by the reciprocal.
    #[allow(clippy::suspicious_arithmetic_impl)]
    fn div(self, other: Self) -> Self {
        self * other.recip()
    }
}

impl<const N: usize> Add<f64> for Dual<N> {
    type Output = Self;
    fn add(self, other: f64) -> Self {
        Self {
            value: self.value + other,
            gradient: self.gradient,
        }
    }
}

impl<const N: usize> Sub<f64> for Dual<N> {
    type Output = Self;
    fn sub(self, other: f64) -> Self {
        self + (-other)
    }
}

impl<const N: usize> Mul<f64> for Dual<N> {
    type Output = Self;
    fn mul(self, other: f64) -> Self {
        Self {
            value: self.value * other,
            gradient: self.gradient.map(|g| g * other),
        }
    }
}

impl<const N: usize> Div<f64> for Dual<N> {
    type Output = Self;
    fn div(self, other: f64) -> Self {
        self * (1.0 / other)
    }
}

impl<const N: usize> Sub<Dual<N>> for f64 {
    type Output = Dual<N>;
    fn sub(self, other: Dual<N>) -> Dual<N> {
        -other + self
    }
}

impl<const N: usize> Div<Dual<N>> for f64 {
    type Output = Dual<N>;
    // Division is multiplication by the reciprocal.
    #[allow(clippy::suspicious_arithmetic_impl)]
    fn div(self, other: Dual<N>) -> Dual<N> {
        other.recip() * self
    }
}

/// ln Γ(x) for x > 0 (Lanczos approximation, g = 7, 9 terms: relative error ~1e-15).
pub fn ln_gamma(x: f64) -> f64 {
    const G: f64 = 7.0;
    const COEFFICIENTS: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if x < 0.5 {
        // Reflection formula.
        let pi = std::f64::consts::PI;
        return (pi / (pi * x).sin()).ln() - ln_gamma(1.0 - x);
    }
    let x = x - 1.0;
    let mut sum = COEFFICIENTS[0];
    for (i, c) in COEFFICIENTS.iter().enumerate().skip(1) {
        sum += c / (x + i as f64);
    }
    let t = x + G + 0.5;
    0.5 * (2.0 * std::f64::consts::PI).ln() + (x + 0.5) * t.ln() - t + sum.ln()
}

/// Digamma function ψ(x) = d ln Γ / dx for x > 0 (recurrence to x ≥ 12, then asymptotic series).
pub fn digamma(mut x: f64) -> f64 {
    let mut result = 0.0;
    while x < 12.0 {
        result -= 1.0 / x;
        x += 1.0;
    }
    let inverse2 = 1.0 / (x * x);
    result + x.ln()
        - 0.5 / x
        - inverse2
            * (1.0 / 12.0
                - inverse2
                    * (1.0 / 120.0
                        - inverse2 * (1.0 / 252.0 - inverse2 * (1.0 / 240.0 - inverse2 / 132.0))))
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    #[test]
    fn gamma_and_digamma() {
        // Γ(1) = Γ(2) = 1, Γ(1/2) = √π, Γ(5) = 24.
        assert_relative_eq!(ln_gamma(1.0), 0.0, epsilon = 1e-14);
        assert_relative_eq!(ln_gamma(2.0), 0.0, epsilon = 1e-14);
        assert_relative_eq!(
            ln_gamma(0.5),
            std::f64::consts::PI.sqrt().ln(),
            epsilon = 1e-14
        );
        assert_relative_eq!(ln_gamma(5.0), 24f64.ln(), epsilon = 1e-13);
        assert_relative_eq!(
            ln_gamma(0.1),
            9.513_507_698_668_732f64.ln(),
            epsilon = 1e-13
        );
        // ψ(1) = −γ, ψ(1/2) = −γ − 2 ln 2.
        let euler = std::f64::consts::EULER_GAMMA;
        assert_relative_eq!(digamma(1.0), -euler, epsilon = 1e-13);
        assert_relative_eq!(digamma(0.5), -euler - 2.0 * 2f64.ln(), epsilon = 1e-13);
        // ψ is the derivative of ln Γ.
        for x in [0.6, 1.3, 2.5, 7.0, 15.0] {
            let h = 1e-5;
            let numeric = (ln_gamma(x + h) - ln_gamma(x - h)) / (2.0 * h);
            assert_relative_eq!(digamma(x), numeric, max_relative = 1e-8);
        }
    }

    #[test]
    fn derivatives_are_exact() {
        // f(x, y) = exp(x y) / (1 + x²) + y^x + ln Γ(y) at (0.7, 2.3).
        let f = |x: Dual<2>, y: Dual<2>| (x * y).exp() / (x * x + 1.0) + y.pow(x) + y.ln_gamma();
        let (x0, y0) = (0.7, 2.3);
        let result = f(Dual::variable(x0, 0), Dual::variable(y0, 1));
        let value = |x: f64, y: f64| f(Dual::constant(x), Dual::constant(y)).value;
        let h = 1e-6;
        let dx = (value(x0 + h, y0) - value(x0 - h, y0)) / (2.0 * h);
        let dy = (value(x0, y0 + h) - value(x0, y0 - h)) / (2.0 * h);
        assert_relative_eq!(result.gradient[0], dx, max_relative = 1e-8);
        assert_relative_eq!(result.gradient[1], dy, max_relative = 1e-8);
    }
}
