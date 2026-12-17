//! Cell refinement from observed d-spacings.
//!
//! Default: PDIndexer's algorithm, least squares on Q = 1/d² with weights 1/sin²(2θ_obs) (the
//! same 2θ uncertainty for every line, propagated to Q), errors scaled by the reduced χ². Only
//! the free parameters of the cell move; tied ones follow and fixed ones stay. **No 2θ zero
//! shift is ever refined**: on high-pressure data it is correlated with the cell and would bias
//! the pressure (rule of `CLAUDE.md`).

use nalgebra::{DMatrix, DVector};
use pressfit_core::fit::{FitError, FitOptions, LeastSquares, levenberg_marquardt};

use crate::cell::{Hkl, UnitCell};
use crate::constraints::{CellConstraints, CellParameter, ParameterRule};
use crate::error::CrystError;

/// A fitted line: its indices and observed d-spacing.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ObservedLine {
    pub hkl: Hkl,
    /// Observed d-spacing (Å).
    pub d_spacing: f64,
    /// One-σ error of the observed d-spacing (Å), if known.
    pub d_error: Option<f64>,
}

/// Weights of the lines in the refinement.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum RefinementWeighting {
    /// PDIndexer: 1/sin²(2θ_obs) on Q = 1/d² (needs the wavelength).
    #[default]
    PdIndexer,
    /// 1/σ_Q² from the errors of the fitted positions (σ_Q = 2σ_d/d³).
    PositionErrors,
    /// Same weight for every line on Q.
    Uniform,
}

impl RefinementWeighting {
    pub const ALL: [Self; 3] = [Self::PdIndexer, Self::PositionErrors, Self::Uniform];

    pub const fn label(self) -> &'static str {
        match self {
            Self::PdIndexer => "1/sin²2θ (PDIndexer)",
            Self::PositionErrors => "1/σ² of the fitted positions",
            Self::Uniform => "uniform",
        }
    }
}

/// One line after the refinement.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RefinedLine {
    pub hkl: Hkl,
    pub d_observed: f64,
    pub d_calculated: f64,
    /// Weight of the line on Q (before normalisation).
    pub weight: f64,
}

/// Result of a cell refinement.
#[derive(Debug, Clone, PartialEq)]
pub struct CellRefinement {
    pub cell: UnitCell,
    /// One-σ errors of a, b, c, α, β, γ: tied parameters carry the error of their source,
    /// fixed ones 0; NaN when undetermined or without degrees of freedom.
    pub errors: [f64; 6],
    pub volume_error: f64,
    /// Free parameters the lines do not determine (e.g. c from hk0 lines only).
    pub undetermined: Vec<CellParameter>,
    /// Weighted Σ (Q_obs − Q_calc)² / (n − p).
    pub reduced_chi2: f64,
    pub degrees_of_freedom: usize,
    pub lines: Vec<RefinedLine>,
}

impl CellRefinement {
    pub fn error(&self, parameter: CellParameter) -> f64 {
        self.errors[parameter.index()]
    }
}

/// Refines the free parameters of `start` (which must satisfy `constraints`) on `lines`.
/// `wavelength` (Å) is needed for the PDIndexer weighting.
pub fn refine_cell(
    constraints: &CellConstraints,
    start: &UnitCell,
    lines: &[ObservedLine],
    weighting: RefinementWeighting,
    wavelength: Option<f64>,
) -> Result<CellRefinement, CrystError> {
    let free = constraints.free_parameters();
    if lines.len() < free.len() {
        return Err(CrystError::NotEnoughLines {
            lines: lines.len(),
            parameters: free.len(),
        });
    }
    let mut weights = Vec::with_capacity(lines.len());
    for line in lines {
        let d = line.d_spacing;
        if !(d.is_finite() && d > 0.0) {
            return Err(CrystError::Refinement(format!(
                "invalid observed d-spacing {d} for {:?}",
                line.hkl
            )));
        }
        let weight = match weighting {
            RefinementWeighting::PdIndexer => {
                let lambda = wavelength
                    .filter(|w| w.is_finite() && *w > 0.0)
                    .ok_or_else(|| {
                        CrystError::Refinement("the 1/sin²2θ weighting needs the wavelength".into())
                    })?;
                let sin_theta = lambda / (2.0 * d);
                if sin_theta >= 1.0 {
                    return Err(CrystError::Refinement(format!(
                        "d = {d} Å cannot be observed at λ = {lambda} Å"
                    )));
                }
                let two_theta = 2.0 * sin_theta.asin();
                1.0 / two_theta.sin().powi(2)
            }
            RefinementWeighting::PositionErrors => {
                let sigma = line
                    .d_error
                    .filter(|e| e.is_finite() && *e > 0.0)
                    .ok_or_else(|| {
                        CrystError::Refinement(format!(
                            "no position error for {:?}: choose another weighting",
                            line.hkl
                        ))
                    })?;
                let sigma_q = 2.0 * sigma / d.powi(3);
                1.0 / (sigma_q * sigma_q)
            }
            RefinementWeighting::Uniform => 1.0,
        };
        weights.push(weight);
    }
    // Weights only matter relative to each other (errors are scaled by the reduced χ²):
    // normalise them to keep the numbers of the solver of order one.
    let mean_weight = weights.iter().sum::<f64>() / weights.len().max(1) as f64;
    let sqrt_weights: Vec<f64> = weights.iter().map(|w| (w / mean_weight).sqrt()).collect();

    let mut problem = Problem {
        constraints,
        start: *start,
        free: free.clone(),
        lines,
        sqrt_weights: &sqrt_weights,
    };
    let initial: Vec<f64> = free.iter().map(|&p| start.get(p)).collect();
    let bounds: Vec<(f64, f64)> = free
        .iter()
        .map(|p| {
            if p.is_length() {
                (1e-3, f64::INFINITY)
            } else {
                (1.0, 179.0)
            }
        })
        .collect();
    let outcome = levenberg_marquardt(&mut problem, &initial, &bounds, &FitOptions::default())
        .map_err(|error| match error {
            FitError::NotEnoughData { points, parameters } => CrystError::NotEnoughLines {
                lines: points,
                parameters,
            },
            other => CrystError::Refinement(other.to_string()),
        })?;
    let cell = problem
        .cell(&outcome.parameters)
        .ok_or_else(|| CrystError::Refinement("the refined cell is not valid".into()))?;

    let mut errors = [0.0; 6];
    let mut undetermined = Vec::new();
    for parameter in CellParameter::ALL {
        let source = match constraints.rule(parameter) {
            ParameterRule::Free => parameter,
            ParameterRule::SameAs(source) => source,
            ParameterRule::Fixed(_) => continue,
        };
        let k = free
            .iter()
            .position(|p| *p == source)
            .expect("source is free");
        errors[parameter.index()] = outcome.errors[k];
        if parameter == source && outcome.covariance[(k, k)].is_nan() {
            undetermined.push(parameter);
        }
    }
    if outcome.degrees_of_freedom == 0 {
        // Exact solution: no scatter to estimate the errors from.
        for (error, parameter) in errors.iter_mut().zip(CellParameter::ALL) {
            if !matches!(constraints.rule(parameter), ParameterRule::Fixed(_)) {
                *error = f64::NAN;
            }
        }
    }

    // σ(V)² = gᵀ C g, g = ∂V/∂(free parameters) by central differences.
    let gradient: Vec<f64> = (0..free.len())
        .map(|k| {
            let step = 1e-6 * outcome.parameters[k].abs().max(1e-3);
            let volume = |delta: f64| {
                let mut values = outcome.parameters.clone();
                values[k] += delta;
                problem.cell(&values).map_or(f64::NAN, |c| c.volume())
            };
            (volume(step) - volume(-step)) / (2.0 * step)
        })
        .collect();
    let g = DVector::from_vec(gradient);
    let volume_error = (g.transpose() * &outcome.covariance * &g)[(0, 0)].sqrt();

    let refined_lines = lines
        .iter()
        .zip(&weights)
        .map(|(line, &weight)| RefinedLine {
            hkl: line.hkl,
            d_observed: line.d_spacing,
            d_calculated: cell.d_spacing(line.hkl).unwrap_or(f64::NAN),
            weight,
        })
        .collect();
    Ok(CellRefinement {
        cell,
        errors,
        volume_error,
        undetermined,
        reduced_chi2: outcome.reduced_chi2() * mean_weight,
        degrees_of_freedom: outcome.degrees_of_freedom,
        lines: refined_lines,
    })
}

struct Problem<'a> {
    constraints: &'a CellConstraints,
    start: UnitCell,
    free: Vec<CellParameter>,
    lines: &'a [ObservedLine],
    sqrt_weights: &'a [f64],
}

impl Problem<'_> {
    /// Cell with the free parameters set to `values` (tied ones following).
    fn cell(&self, values: &[f64]) -> Option<UnitCell> {
        let mut cell = self.start;
        for (&parameter, &value) in self.free.iter().zip(values) {
            cell = self.constraints.set(&cell, parameter, value).ok()?;
        }
        Some(cell)
    }
}

impl LeastSquares for Problem<'_> {
    fn residual_count(&self) -> usize {
        self.lines.len()
    }

    fn evaluate(
        &mut self,
        parameters: &[f64],
        residuals: &mut DVector<f64>,
        mut jacobian: Option<&mut DMatrix<f64>>,
    ) {
        let Some(cell) = self.cell(parameters) else {
            residuals.fill(f64::NAN);
            return;
        };
        for (i, (line, &sqrt_weight)) in self.lines.iter().zip(self.sqrt_weights).enumerate() {
            let Ok((d, derivatives)) = cell.d_spacing_and_derivatives(line.hkl) else {
                residuals[i] = f64::NAN;
                continue;
            };
            let q_observed = 1.0 / (line.d_spacing * line.d_spacing);
            residuals[i] = sqrt_weight * (q_observed - 1.0 / (d * d));
            if let Some(jacobian) = jacobian.as_deref_mut() {
                // ∂r/∂p = √w · 2/d³ · ∂d/∂p, tied parameters moving with their source.
                for (k, &parameter) in self.free.iter().enumerate() {
                    let derivative: f64 = CellParameter::ALL
                        .into_iter()
                        .filter(|&other| {
                            other == parameter
                                || self.constraints.rule(other) == ParameterRule::SameAs(parameter)
                        })
                        .map(|other| derivatives[other.index()])
                        .sum();
                    jacobian[(i, k)] = sqrt_weight * 2.0 / d.powi(3) * derivative;
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::space_group::SpaceGroup;
    use approx::assert_relative_eq;

    const WAVELENGTH: f64 = 0.3738;

    fn constraints(symbol: &str) -> CellConstraints {
        *SpaceGroup::from_symbol(symbol).unwrap().constraints()
    }

    /// Observed lines of the PDIndexer CSV (checked lines, 2θ in degrees) with their 2θ errors.
    fn pdindexer_lines() -> Vec<(ObservedLine, f64)> {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../tests/data/pdindexer/res_pdindexer_gold.csv"
        );
        std::fs::read_to_string(path)
            .unwrap()
            .lines()
            .skip(1)
            .filter(|l| l.starts_with("True"))
            .map(|l| {
                let columns: Vec<&str> = l.split(',').collect();
                let hkl: Vec<i32> = columns[1].split(' ').map(|v| v.parse().unwrap()).collect();
                let two_theta: f64 = columns[4].parse().unwrap();
                let two_theta_error: f64 = columns[5].parse().unwrap();
                let theta = (two_theta / 2.0).to_radians();
                let d = WAVELENGTH / (2.0 * theta.sin());
                // σ_d = d·cot θ·σ_θ.
                let d_error = d / theta.tan() * (two_theta_error / 2.0).to_radians();
                let line = ObservedLine {
                    hkl: [hkl[0], hkl[1], hkl[2]],
                    d_spacing: d,
                    d_error: Some(d_error),
                };
                (line, two_theta)
            })
            .collect()
    }

    #[test]
    fn reproduces_pdindexer() {
        let lines: Vec<ObservedLine> = pdindexer_lines().into_iter().map(|(l, _)| l).collect();
        assert_eq!(lines.len(), 9);
        let start = UnitCell::cubic(4.0782).unwrap();
        let result = refine_cell(
            &constraints("Fm-3m"),
            &start,
            &lines,
            RefinementWeighting::PdIndexer,
            Some(WAVELENGTH),
        )
        .unwrap();
        // PDIndexer: a = 3.976715 ± 0.000644 Å, V = 62.888799 ± 0.030573 Å³ (printed to 6
        // decimals).
        assert_relative_eq!(result.cell.a(), 3.976715, epsilon = 5e-7);
        assert_relative_eq!(result.error(CellParameter::A), 0.000644, epsilon = 5e-7);
        assert_relative_eq!(result.error(CellParameter::C), 0.000644, epsilon = 5e-7);
        assert_eq!(result.error(CellParameter::Alpha), 0.0);
        assert_relative_eq!(result.cell.volume(), 62.888799, epsilon = 2e-6);
        assert_relative_eq!(result.volume_error, 0.030573, epsilon = 5e-7);
        assert_eq!(result.degrees_of_freedom, 8);
        assert!(result.undetermined.is_empty());
        // Weights of the PDIndexer fit window ("Weight" column of the capture): 1/sin²2θ.
        assert_relative_eq!(result.lines[0].weight, 37.994, epsilon = 1e-3);
        assert_relative_eq!(result.lines[8].weight, 4.9744, epsilon = 1e-4);
    }

    #[test]
    fn position_error_weighting() {
        // tests/data/REFERENCE.md: a = 3.977111 ± 0.000519 Å with 1/σ_Q², σ_Q propagated from
        // the 2θ errors of the CSV (same as PDIndexer's weight × 1/σ(2θ)²).
        let lines: Vec<ObservedLine> = pdindexer_lines().into_iter().map(|(l, _)| l).collect();
        let result = refine_cell(
            &constraints("Fm-3m"),
            &UnitCell::cubic(4.0).unwrap(),
            &lines,
            RefinementWeighting::PositionErrors,
            None,
        )
        .unwrap();
        assert_relative_eq!(result.cell.a(), 3.977111, epsilon = 5e-7);
        assert_relative_eq!(result.error(CellParameter::A), 0.000519, epsilon = 5e-7);
        // The PDIndexer weighting needs λ.
        assert!(matches!(
            refine_cell(
                &constraints("Fm-3m"),
                &UnitCell::cubic(4.0).unwrap(),
                &lines,
                RefinementWeighting::PdIndexer,
                None
            ),
            Err(CrystError::Refinement(_))
        ));
    }

    fn exact_lines(cell: &UnitCell, hkls: &[Hkl]) -> Vec<ObservedLine> {
        hkls.iter()
            .map(|&hkl| ObservedLine {
                hkl,
                d_spacing: cell.d_spacing(hkl).unwrap(),
                d_error: Some(1e-4),
            })
            .collect()
    }

    #[test]
    fn exact_cells_are_recovered() {
        let hexagonal = UnitCell::hexagonal(2.701, 4.312).unwrap();
        let hkls = [
            [1, 0, 0],
            [0, 0, 2],
            [1, 0, 1],
            [1, 0, 2],
            [1, 1, 0],
            [1, 0, 3],
        ];
        let result = refine_cell(
            &constraints("P63/mmc"),
            &UnitCell::hexagonal(2.761, 4.458).unwrap(),
            &exact_lines(&hexagonal, &hkls),
            RefinementWeighting::PdIndexer,
            Some(WAVELENGTH),
        )
        .unwrap();
        assert_relative_eq!(result.cell.a(), 2.701, max_relative = 1e-10);
        assert_relative_eq!(result.cell.c(), 4.312, max_relative = 1e-10);
        assert_eq!(result.cell.gamma(), 120.0);
        assert!(result.error(CellParameter::A) < 1e-9);

        let monoclinic = UnitCell::new(5.08, 6.11, 7.25, 90.0, 104.3, 90.0).unwrap();
        let hkls = [
            [1, 0, 0],
            [0, 1, 1],
            [1, 1, 0],
            [0, 0, 2],
            [1, 0, -2],
            [1, 1, -1],
            [2, 0, 0],
            [1, 2, 1],
        ];
        let result = refine_cell(
            &constraints("P21/c"),
            &UnitCell::new(5.1, 6.2, 7.3, 90.0, 103.5, 90.0).unwrap(),
            &exact_lines(&monoclinic, &hkls),
            RefinementWeighting::Uniform,
            None,
        )
        .unwrap();
        for (refined, expected) in result.cell.parameters().iter().zip(monoclinic.parameters()) {
            assert_relative_eq!(*refined, expected, max_relative = 1e-9);
        }
    }

    #[test]
    fn underdetermined_cases() {
        let cell = UnitCell::hexagonal(2.701, 4.312).unwrap();
        let p63 = constraints("P63/mmc");
        // One line for two parameters.
        assert_eq!(
            refine_cell(
                &p63,
                &cell,
                &exact_lines(&cell, &[[1, 0, 1]]),
                RefinementWeighting::Uniform,
                None
            ),
            Err(CrystError::NotEnoughLines {
                lines: 1,
                parameters: 2
            })
        );
        // hk0 lines only: c is undetermined.
        let mut lines = exact_lines(&cell, &[[1, 0, 0], [1, 1, 0], [2, 0, 0], [2, 1, 0]]);
        lines[1].d_spacing *= 1.0001;
        let result = refine_cell(&p63, &cell, &lines, RefinementWeighting::Uniform, None).unwrap();
        assert_eq!(result.undetermined, vec![CellParameter::C]);
        assert!(result.error(CellParameter::C).is_nan());
        assert!(result.error(CellParameter::A).is_finite());
        // As many lines as parameters: exact, no error estimate.
        let result = refine_cell(
            &p63,
            &cell,
            &exact_lines(&cell, &[[1, 0, 0], [0, 0, 2]]),
            RefinementWeighting::Uniform,
            None,
        )
        .unwrap();
        assert_eq!(result.degrees_of_freedom, 0);
        assert!(result.error(CellParameter::A).is_nan());
        assert_eq!(result.error(CellParameter::Gamma), 0.0);
    }

    /// Whole chain on `gold_dioptas.xy`: Pressfit's own peak fits from the ambient cell moved by
    /// hand (T3.6), then the refinement: close to PDIndexer's cell.
    #[test]
    fn gold_from_the_profile() {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../tests/data/xy/gold_dioptas.xy"
        );
        let profile = pressfit_io::read_xy(path).unwrap();
        let group = SpaceGroup::from_symbol("Fm-3m").unwrap();
        // First guess: a = 3.977 Å, as after dragging the 111 line.
        let first_guess = UnitCell::cubic(3.977).unwrap();
        let generator = crate::reflections::ReflectionGenerator::new(&group).unwrap();
        let lines: Vec<_> = generator
            .generate(
                &first_guess,
                crate::reflections::ReflectionRange::TwoTheta {
                    min: 5.5,
                    max: 27.5,
                    wavelength: WAVELENGTH,
                },
            )
            .unwrap();
        assert_eq!(lines.len(), 9);
        let targets: Vec<f64> = lines
            .iter()
            .map(|l| l.two_theta(WAVELENGTH).unwrap())
            .collect();
        let fits = pressfit_core::fit_peaks(
            profile.x(),
            profile.y(),
            &targets,
            &pressfit_core::PeakFitSettings::default(),
        );
        let observed: Vec<ObservedLine> = lines
            .iter()
            .zip(fits)
            .map(|(line, fit)| {
                let fit = fit.unwrap();
                let theta = (fit.peak.position() / 2.0).to_radians();
                ObservedLine {
                    hkl: line.reflections[0].hkl,
                    d_spacing: WAVELENGTH / (2.0 * theta.sin()),
                    d_error: None,
                }
            })
            .collect();
        let result = refine_cell(
            group.constraints(),
            &first_guess,
            &observed,
            RefinementWeighting::PdIndexer,
            Some(WAVELENGTH),
        )
        .unwrap();
        // PDIndexer: 3.976715 ± 0.000644 Å.
        eprintln!(
            "a = {:.6} ± {:.6} Å, V = {:.4} ± {:.4} Å³",
            result.cell.a(),
            result.error(CellParameter::A),
            result.cell.volume(),
            result.volume_error
        );
        assert!(
            (result.cell.a() - 3.976715).abs() < 0.000644,
            "a = {} ± {}",
            result.cell.a(),
            result.error(CellParameter::A)
        );
    }
}
