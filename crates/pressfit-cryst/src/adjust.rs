//! Moving a cell so that one reflection lands at a chosen d-spacing: the manual adjustment of
//! the first guess, when a line is dragged onto a peak.

use crate::cell::{Hkl, UnitCell};
use crate::constraints::{CellConstraints, CellParameter, ParameterRule};
use crate::error::CrystError;

/// Newton iterations allowed to solve for one parameter; convergence is quadratic, a handful
/// is enough from any reasonable start.
const MAX_ITERATIONS: usize = 30;

/// Relative accuracy on d of the single-parameter solution.
const TOLERANCE: f64 = 1e-12;

/// Isotropic dilatation of `cell` that puts reflection `hkl` at `target_d` (Å). Angles and
/// axial ratios are kept, so the constraints of any group still hold.
///
/// # Errors
/// [`CrystError::ZeroReflection`] for hkl = 000; [`CrystError::InvalidCell`] for a target that
/// is not positive and finite.
pub fn scale_to_d(cell: &UnitCell, hkl: Hkl, target_d: f64) -> Result<UnitCell, CrystError> {
    let d = cell.d_spacing(hkl)?;
    cell.scaled(target_d / d)
}

/// Cell in which only `parameter` (and the parameters tied to it) changed, so that reflection
/// `hkl` lands at `target_d` (Å); e.g. move c alone to put a 00l line on its peak.
///
/// A tied parameter (b of a tetragonal cell) is replaced by the free one it follows (a).
///
/// # Errors
/// [`CrystError::NotFree`] for a fixed parameter; [`CrystError::InvalidRange`] when d(hkl) does
/// not depend on the parameter (c for an hk0 line) or no valid cell reaches `target_d`.
pub fn fit_parameter_to_d(
    constraints: &CellConstraints,
    cell: &UnitCell,
    hkl: Hkl,
    parameter: CellParameter,
    target_d: f64,
) -> Result<UnitCell, CrystError> {
    let parameter = match constraints.rule(parameter) {
        ParameterRule::Free => parameter,
        ParameterRule::SameAs(source) => source,
        ParameterRule::Fixed(_) => return Err(CrystError::NotFree(parameter)),
    };
    if !(target_d.is_finite() && target_d > 0.0) {
        return Err(CrystError::InvalidRange(
            "the target d-spacing must be positive".into(),
        ));
    }
    let unreachable = || {
        CrystError::InvalidRange(format!(
            "{parameter} alone cannot move this line to d = {target_d:.5} Å"
        ))
    };
    let mut current = *cell;
    for _ in 0..MAX_ITERATIONS {
        let d = current.d_spacing(hkl)?;
        let residual = d - target_d;
        if residual.abs() <= TOLERANCE * target_d {
            return Ok(current);
        }
        // Total derivative along the free parameter: tied parameters move with it.
        let (_, derivatives) = current.d_spacing_and_derivatives(hkl)?;
        let slope: f64 = CellParameter::ALL
            .into_iter()
            .filter(|other| {
                *other == parameter || constraints.rule(*other) == ParameterRule::SameAs(parameter)
            })
            .map(|other| derivatives[other.index()])
            .sum();
        if slope.abs() < 1e-12 {
            return Err(unreachable());
        }
        let value = current.get(parameter);
        let mut step = residual / slope;
        // Damped step: never change a length by more than 20 % or an angle by more than 10° in
        // one iteration, to stay in the valid domain.
        let limit = if parameter.is_length() {
            0.2 * value
        } else {
            10.0
        };
        step = step.clamp(-limit, limit);
        current = constraints
            .set(&current, parameter, value - step)
            .map_err(|_| unreachable())?;
    }
    Err(unreachable())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::space_group::SpaceGroup;
    use approx::assert_relative_eq;

    fn constraints(symbol: &str) -> CellConstraints {
        *SpaceGroup::from_symbol(symbol).unwrap().constraints()
    }

    #[test]
    fn isotropic_drag_hits_the_target() {
        // Gold: drag 111 from a = 4.0782 Å onto the PDIndexer peak (a = 3.976715 Å).
        let cell = UnitCell::cubic(4.0782).unwrap();
        let target = 3.976715 / 3f64.sqrt();
        let moved = scale_to_d(&cell, [1, 1, 1], target).unwrap();
        assert_relative_eq!(moved.a(), 3.976715, max_relative = 1e-12);
        assert_eq!(moved.alpha(), 90.0);
    }

    #[test]
    fn single_parameter_drag() {
        let hexagonal = constraints("P63/mmc");
        let re = UnitCell::hexagonal(2.761, 4.458).unwrap();
        // 002 only depends on c.
        let moved = fit_parameter_to_d(&hexagonal, &re, [0, 0, 2], CellParameter::C, 2.1).unwrap();
        assert_relative_eq!(moved.c(), 4.2, max_relative = 1e-10);
        assert_eq!(moved.a(), 2.761);
        // 101 with a: c kept, a solved.
        let moved = fit_parameter_to_d(&hexagonal, &re, [1, 0, 1], CellParameter::A, 2.0).unwrap();
        assert_relative_eq!(
            moved.d_spacing([1, 0, 1]).unwrap(),
            2.0,
            max_relative = 1e-10
        );
        assert_eq!((moved.c(), moved.b()), (4.458, moved.a()));
        // b is tied to a: a moves.
        let moved = fit_parameter_to_d(&hexagonal, &re, [1, 0, 0], CellParameter::B, 2.3).unwrap();
        assert_relative_eq!(
            moved.d_spacing([1, 0, 0]).unwrap(),
            2.3,
            max_relative = 1e-10
        );
        // c cannot move an hk0 line; γ is fixed.
        assert!(matches!(
            fit_parameter_to_d(&hexagonal, &re, [1, 1, 0], CellParameter::C, 1.3),
            Err(CrystError::InvalidRange(_))
        ));
        assert_eq!(
            fit_parameter_to_d(&hexagonal, &re, [1, 0, 0], CellParameter::Gamma, 2.3),
            Err(CrystError::NotFree(CellParameter::Gamma))
        );
    }

    #[test]
    fn monoclinic_angle_drag() {
        let mono = constraints("P21/c");
        let cell = UnitCell::new(5.1, 6.2, 7.3, 90.0, 103.5, 90.0).unwrap();
        let target = cell.d_spacing([1, 0, -2]).unwrap() * 1.01;
        let moved =
            fit_parameter_to_d(&mono, &cell, [1, 0, -2], CellParameter::Beta, target).unwrap();
        assert_relative_eq!(
            moved.d_spacing([1, 0, -2]).unwrap(),
            target,
            max_relative = 1e-10
        );
        assert_eq!((moved.a(), moved.b(), moved.c()), (5.1, 6.2, 7.3));
    }
}
