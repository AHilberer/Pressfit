//! Levenberg–Marquardt least squares with box bounds and covariance.
//!
//! Generic solver used by the peak fits and the cell refinement. The caller provides the
//! residuals rᵢ = √wᵢ·(yᵢ − modelᵢ) and their Jacobian; the solver minimises Σ rᵢ². Weights are
//! the caller's business: uniform for peak fits (decision 9 of `PLAN.md`), 1/sin²(2θ) for the
//! PDIndexer cell refinement.
//!
//! Errors on the parameters come from the covariance (JᵀJ)⁻¹, scaled by the reduced χ²
//! (Σ r² / (n − p)) by default: with uniform or relative weights the absolute scale of the data
//! errors is unknown and is estimated from the scatter of the residuals.

use nalgebra::{DMatrix, DVector};
use thiserror::Error;

/// Why a fit could not be done.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum FitError {
    /// Fewer data points than free parameters.
    #[error("{points} data point(s) for {parameters} free parameter(s)")]
    NotEnoughData { points: usize, parameters: usize },
    /// A residual or a derivative is not a finite number at the starting point.
    #[error("the model is not defined at the starting values")]
    NonFinite,
    /// Starting values and bounds disagree.
    #[error("parameter {index}: starting value {value} outside [{min}, {max}]")]
    OutOfBounds {
        index: usize,
        value: f64,
        min: f64,
        max: f64,
    },
}

/// Settings of the solver.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FitOptions {
    /// Maximum number of iterations (accepted or rejected steps).
    pub max_iterations: usize,
    /// Stop when the relative decrease of Σr² of an accepted step is below this.
    pub cost_tolerance: f64,
    /// Stop when every parameter moves by less than this, relative to its value (absolute when
    /// the value is near zero).
    pub step_tolerance: f64,
    /// Multiply the covariance by the reduced χ² (unknown absolute error scale).
    pub scale_by_reduced_chi2: bool,
}

impl Default for FitOptions {
    fn default() -> Self {
        Self {
            max_iterations: 500,
            cost_tolerance: 1e-12,
            step_tolerance: 1e-12,
            scale_by_reduced_chi2: true,
        }
    }
}

/// Result of a fit.
#[derive(Debug, Clone, PartialEq)]
pub struct FitOutcome {
    pub parameters: Vec<f64>,
    /// One-σ errors; NaN for a parameter the data do not determine, 0 for a fixed one.
    pub errors: Vec<f64>,
    /// Covariance of the parameters (same scaling as `errors`); NaN rows and columns for
    /// undetermined parameters.
    pub covariance: DMatrix<f64>,
    /// Σ r² at the solution.
    pub chi2: f64,
    /// Degrees of freedom n − p (p: free parameters).
    pub degrees_of_freedom: usize,
    pub iterations: usize,
    /// Whether a convergence criterion was met before the iteration limit.
    pub converged: bool,
}

impl FitOutcome {
    /// χ² / (n − p), NaN without degrees of freedom.
    pub fn reduced_chi2(&self) -> f64 {
        if self.degrees_of_freedom == 0 {
            f64::NAN
        } else {
            self.chi2 / self.degrees_of_freedom as f64
        }
    }
}

/// Residuals and Jacobian of a least-squares problem.
pub trait LeastSquares {
    /// Number of residuals (data points).
    fn residual_count(&self) -> usize;
    /// Fills `residuals` (length n) and, if given, `jacobian` (n × p, ∂rᵢ/∂pⱼ) at `parameters`.
    fn evaluate(
        &mut self,
        parameters: &[f64],
        residuals: &mut DVector<f64>,
        jacobian: Option<&mut DMatrix<f64>>,
    );
}

/// Minimises Σ rᵢ² from `initial`, keeping every parameter within `bounds` (min, max); a
/// parameter with min = max is fixed.
pub fn levenberg_marquardt(
    problem: &mut impl LeastSquares,
    initial: &[f64],
    bounds: &[(f64, f64)],
    options: &FitOptions,
) -> Result<FitOutcome, FitError> {
    let p = initial.len();
    let n = problem.residual_count();
    assert_eq!(bounds.len(), p, "one (min, max) pair per parameter");
    for (index, (&value, &(min, max))) in initial.iter().zip(bounds).enumerate() {
        if !(value >= min && value <= max) {
            return Err(FitError::OutOfBounds {
                index,
                value,
                min,
                max,
            });
        }
    }
    let fixed: Vec<bool> = bounds.iter().map(|(min, max)| min == max).collect();
    let free_count = fixed.iter().filter(|f| !**f).count();
    if n < free_count {
        return Err(FitError::NotEnoughData {
            points: n,
            parameters: free_count,
        });
    }

    let mut parameters = DVector::from_column_slice(initial);
    let mut residuals = DVector::zeros(n);
    let mut jacobian = DMatrix::zeros(n, p);
    problem.evaluate(parameters.as_slice(), &mut residuals, Some(&mut jacobian));
    let mut cost = residuals.norm_squared();
    if !cost.is_finite() || jacobian.iter().any(|v| !v.is_finite()) {
        return Err(FitError::NonFinite);
    }

    let mut trial_residuals = DVector::zeros(n);
    let mut lambda = 1e-3;
    let mut nu = 2.0;
    let mut iterations = 0;
    let mut converged = free_count == 0;
    while !converged && iterations < options.max_iterations {
        iterations += 1;
        let gradient = jacobian.transpose() * &residuals;
        // Parameters held this step: fixed, or on a bound with the descent pointing outwards.
        let held: Vec<bool> = (0..p)
            .map(|j| {
                let (min, max) = bounds[j];
                fixed[j]
                    || (parameters[j] <= min && gradient[j] > 0.0)
                    || (parameters[j] >= max && gradient[j] < 0.0)
            })
            .collect();
        let normal = jacobian.transpose() * &jacobian;
        let mut system = normal.clone();
        let mut rhs = -gradient.clone();
        for j in 0..p {
            // Marquardt scaling, with a floor so that a parameter with no effect yet can move.
            let diagonal = normal[(j, j)].max(1e-12 * normal.diagonal().max().max(1e-300));
            system[(j, j)] = normal[(j, j)] + lambda * diagonal;
            if held[j] {
                system.row_mut(j).fill(0.0);
                system.column_mut(j).fill(0.0);
                system[(j, j)] = 1.0;
                rhs[j] = 0.0;
            }
        }
        let Some(step) = system.cholesky().map(|c| c.solve(&rhs)) else {
            lambda *= nu;
            nu *= 2.0;
            continue;
        };
        let mut trial = &parameters + &step;
        for j in 0..p {
            trial[j] = trial[j].clamp(bounds[j].0, bounds[j].1);
        }
        let actual_step = &trial - &parameters;
        problem.evaluate(trial.as_slice(), &mut trial_residuals, None);
        let trial_cost = trial_residuals.norm_squared();
        // Predicted decrease of the linear model for the step actually taken.
        let linear = &residuals + &jacobian * &actual_step;
        let predicted = cost - linear.norm_squared();
        if trial_cost.is_finite() && trial_cost < cost {
            let rho = if predicted > 0.0 {
                (cost - trial_cost) / predicted
            } else {
                1.0
            };
            lambda *= (1.0 - (2.0 * rho - 1.0).powi(3)).max(1.0 / 3.0);
            nu = 2.0;
            let decrease = (cost - trial_cost) / cost.max(f64::MIN_POSITIVE);
            let small_step = (0..p).all(|j| {
                actual_step[j].abs() <= options.step_tolerance * parameters[j].abs().max(1e-300)
                    || actual_step[j] == 0.0
            });
            parameters = trial;
            residuals.copy_from(&trial_residuals);
            problem.evaluate(parameters.as_slice(), &mut residuals, Some(&mut jacobian));
            cost = trial_cost;
            converged = decrease < options.cost_tolerance || small_step || cost == 0.0;
        } else {
            lambda *= nu;
            nu *= 2.0;
            // Nothing can decrease the cost any more: at the minimum to machine precision.
            if lambda > 1e16 {
                converged = true;
            }
        }
    }

    let degrees_of_freedom = n - free_count;
    let covariance = covariance(&jacobian, &fixed);
    let scale = if options.scale_by_reduced_chi2 {
        if degrees_of_freedom > 0 {
            cost / degrees_of_freedom as f64
        } else {
            f64::NAN
        }
    } else {
        1.0
    };
    let covariance = covariance * scale;
    let errors = (0..p)
        .map(|j| {
            if fixed[j] {
                0.0
            } else {
                covariance[(j, j)].sqrt()
            }
        })
        .collect();
    Ok(FitOutcome {
        parameters: parameters.as_slice().to_vec(),
        errors,
        covariance,
        chi2: cost,
        degrees_of_freedom,
        iterations,
        converged,
    })
}

/// Relative singular value below which a direction of parameter space counts as undetermined.
const SINGULAR_THRESHOLD: f64 = 1e-10;

/// (JᵀJ)⁻¹ over the free parameters (zero rows and columns for fixed ones). Parameters along
/// directions the data do not constrain get NaN rows and columns instead of huge numbers.
fn covariance(jacobian: &DMatrix<f64>, fixed: &[bool]) -> DMatrix<f64> {
    let p = fixed.len();
    let free: Vec<usize> = (0..p).filter(|&j| !fixed[j]).collect();
    let mut result = DMatrix::zeros(p, p);
    if free.is_empty() {
        return result;
    }
    // Columns scaled to unit norm, so that the singular values compare parameters of any unit.
    let mut scaled = DMatrix::zeros(jacobian.nrows(), free.len());
    let mut norms = vec![0.0; free.len()];
    for (k, &j) in free.iter().enumerate() {
        norms[k] = jacobian.column(j).norm();
        if norms[k] > 0.0 {
            scaled.set_column(k, &(jacobian.column(j) / norms[k]));
        }
    }
    // A column negligible next to the others (a parameter with no effect, up to rounding)
    // would be blown up by the scaling: mark it undetermined directly.
    let largest_norm = norms.iter().copied().fold(0.0, f64::max);
    let negligible: Vec<bool> = norms.iter().map(|&n| n <= 1e-12 * largest_norm).collect();
    for (k, &flag) in negligible.iter().enumerate() {
        if flag {
            scaled.column_mut(k).fill(0.0);
        }
    }
    let svd = scaled.svd(false, true);
    let largest = svd.singular_values.max();
    let v_t = svd.v_t.as_ref().expect("V requested");
    let mut inverse = DMatrix::zeros(free.len(), free.len());
    let mut undetermined = negligible.clone();
    for (i, &sigma) in svd.singular_values.iter().enumerate() {
        let row = v_t.row(i);
        if sigma > SINGULAR_THRESHOLD * largest && largest > 0.0 {
            inverse += row.transpose() * row / (sigma * sigma);
        } else {
            // Every parameter taking part in this direction is undetermined.
            for (k, flag) in undetermined.iter_mut().enumerate() {
                if row[k].abs() > 1e-6 {
                    *flag = true;
                }
            }
        }
    }
    for (a, &i) in free.iter().enumerate() {
        for (b, &j) in free.iter().enumerate() {
            result[(i, j)] =
                if undetermined[a] || undetermined[b] || norms[a] == 0.0 || norms[b] == 0.0 {
                    f64::NAN
                } else {
                    inverse[(a, b)] / (norms[a] * norms[b])
                };
        }
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    /// y = a·exp(−b·x) + c sampled with deterministic noise.
    struct Exponential {
        x: Vec<f64>,
        y: Vec<f64>,
    }

    impl LeastSquares for Exponential {
        fn residual_count(&self) -> usize {
            self.x.len()
        }
        fn evaluate(
            &mut self,
            p: &[f64],
            residuals: &mut DVector<f64>,
            jacobian: Option<&mut DMatrix<f64>>,
        ) {
            for (i, (&x, &y)) in self.x.iter().zip(&self.y).enumerate() {
                let e = (-p[1] * x).exp();
                residuals[i] = y - (p[0] * e + p[2]);
            }
            if let Some(jacobian) = jacobian {
                for (i, &x) in self.x.iter().enumerate() {
                    let e = (-p[1] * x).exp();
                    jacobian[(i, 0)] = -e;
                    jacobian[(i, 1)] = p[0] * x * e;
                    jacobian[(i, 2)] = -1.0;
                }
            }
        }
    }

    fn data(noise: f64) -> Exponential {
        let x: Vec<f64> = (0..40).map(|i| i as f64 * 0.25).collect();
        let y = x
            .iter()
            .enumerate()
            .map(|(i, &x)| 5.0 * (-0.7 * x).exp() + 1.0 + noise * ((i * 7919 % 13) as f64 - 6.0))
            .collect();
        Exponential { x, y }
    }

    #[test]
    fn exact_data_are_recovered() {
        let mut problem = data(0.0);
        let unbounded = [(f64::NEG_INFINITY, f64::INFINITY); 3];
        let fit = levenberg_marquardt(
            &mut problem,
            &[1.0, 0.1, 0.0],
            &unbounded,
            &FitOptions::default(),
        )
        .unwrap();
        assert!(fit.converged);
        assert_relative_eq!(fit.parameters[0], 5.0, max_relative = 1e-9);
        assert_relative_eq!(fit.parameters[1], 0.7, max_relative = 1e-9);
        assert_relative_eq!(fit.parameters[2], 1.0, max_relative = 1e-9);
        assert!(fit.chi2 < 1e-18);
    }

    #[test]
    fn errors_follow_the_scatter() {
        // Linear model y = p0 + p1 x: errors equal the textbook formula
        // σ²(p1) = s² / Σ(x − x̄)², s² = Σr²/(n − 2).
        struct Line(Vec<f64>, Vec<f64>);
        impl LeastSquares for Line {
            fn residual_count(&self) -> usize {
                self.0.len()
            }
            fn evaluate(&mut self, p: &[f64], r: &mut DVector<f64>, j: Option<&mut DMatrix<f64>>) {
                for i in 0..self.0.len() {
                    r[i] = self.1[i] - p[0] - p[1] * self.0[i];
                }
                if let Some(j) = j {
                    for i in 0..self.0.len() {
                        j[(i, 0)] = -1.0;
                        j[(i, 1)] = -self.0[i];
                    }
                }
            }
        }
        let x: Vec<f64> = (0..10).map(f64::from).collect();
        let y: Vec<f64> = [0.1, 1.9, 4.2, 5.8, 8.1, 10.2, 11.7, 14.1, 16.0, 17.9].to_vec();
        let mut line = Line(x.clone(), y);
        let unbounded = [(f64::NEG_INFINITY, f64::INFINITY); 2];
        let fit = levenberg_marquardt(&mut line, &[0.0, 0.0], &unbounded, &FitOptions::default())
            .unwrap();
        let mean = x.iter().sum::<f64>() / 10.0;
        let sxx: f64 = x.iter().map(|v| (v - mean).powi(2)).sum();
        let s2 = fit.chi2 / 8.0;
        assert_eq!(fit.degrees_of_freedom, 8);
        assert_relative_eq!(fit.errors[1], (s2 / sxx).sqrt(), max_relative = 1e-9);
        assert_relative_eq!(
            fit.errors[0],
            (s2 * (1.0 / 10.0 + mean * mean / sxx)).sqrt(),
            max_relative = 1e-9
        );
        assert_relative_eq!(fit.reduced_chi2(), s2);
    }

    #[test]
    fn bounds_and_fixed_parameters() {
        let mut problem = data(0.05);
        // Offset fixed at 1.2 and decay rate kept below 0.6: the rate ends on its bound.
        let bounds = [(0.0, 100.0), (0.0, 0.6), (1.2, 1.2)];
        let fit = levenberg_marquardt(
            &mut problem,
            &[1.0, 0.1, 1.2],
            &bounds,
            &FitOptions::default(),
        )
        .unwrap();
        assert_eq!(fit.parameters[2], 1.2);
        assert_eq!(fit.errors[2], 0.0);
        assert_eq!(fit.parameters[1], 0.6);
        assert_eq!(fit.degrees_of_freedom, 38);
        // Starting outside the bounds is refused.
        assert!(matches!(
            levenberg_marquardt(
                &mut problem,
                &[1.0, 0.9, 1.2],
                &bounds,
                &FitOptions::default()
            ),
            Err(FitError::OutOfBounds { index: 1, .. })
        ));
    }

    #[test]
    fn undetermined_parameters_are_flagged() {
        // y = (p0 + p1)·x: only the sum is determined.
        struct Degenerate;
        impl LeastSquares for Degenerate {
            fn residual_count(&self) -> usize {
                5
            }
            fn evaluate(&mut self, p: &[f64], r: &mut DVector<f64>, j: Option<&mut DMatrix<f64>>) {
                for i in 0..5 {
                    let x = i as f64;
                    r[i] = 3.0 * x + 0.01 * (i % 2) as f64 - (p[0] + p[1]) * x;
                }
                if let Some(j) = j {
                    for i in 0..5 {
                        j[(i, 0)] = -(i as f64);
                        j[(i, 1)] = -(i as f64);
                    }
                }
            }
        }
        let unbounded = [(f64::NEG_INFINITY, f64::INFINITY); 2];
        let fit = levenberg_marquardt(
            &mut Degenerate,
            &[1.0, 1.0],
            &unbounded,
            &FitOptions::default(),
        )
        .unwrap();
        assert_relative_eq!(
            fit.parameters[0] + fit.parameters[1],
            3.0,
            max_relative = 1e-2
        );
        assert!(fit.errors.iter().all(|e| e.is_nan()));
        assert!(matches!(
            levenberg_marquardt(
                &mut Degenerate,
                &[1.0, 1.0, 0.0, 0.0, 0.0, 0.0],
                &[(f64::NEG_INFINITY, f64::INFINITY); 6],
                &FitOptions::default()
            ),
            Err(FitError::NotEnoughData {
                points: 5,
                parameters: 6
            })
        ));
    }
}
