//! Cell-parameter constraints imposed by a space group.
//!
//! A space group fixes some cell parameters (α = 90°, γ = 120°…) and ties others together
//! (b = a, c = a…). The remaining *free* parameters are the ones a user may adjust by hand and a
//! cell refinement may vary: a for a cubic cell; a and c for a hexagonal one; a, b, c and β for a
//! monoclinic one (unique axis b), and so on.
//!
//! The rules are derived from the exact metric constraints that PhaseSmith computes from the
//! group's rotations, so non-standard settings (unique axis c, rhombohedral axes…) are handled
//! without a hand-written table. The derivation is checked: the number of free parameters must
//! equal the dimension of the allowed metric subspace.

use std::fmt;

use phasesmith_crystallography::symmetry::MetricConstraints;

use crate::cell::UnitCell;
use crate::error::CrystError;

/// One of the six cell parameters.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum CellParameter {
    /// Edge a (Å).
    A,
    /// Edge b (Å).
    B,
    /// Edge c (Å).
    C,
    /// Angle α between b and c (degrees).
    Alpha,
    /// Angle β between a and c (degrees).
    Beta,
    /// Angle γ between a and b (degrees).
    Gamma,
}

impl CellParameter {
    /// The six parameters in the order a, b, c, α, β, γ.
    pub const ALL: [Self; 6] = [
        Self::A,
        Self::B,
        Self::C,
        Self::Alpha,
        Self::Beta,
        Self::Gamma,
    ];

    /// Position in the order a, b, c, α, β, γ.
    #[must_use]
    pub fn index(self) -> usize {
        match self {
            Self::A => 0,
            Self::B => 1,
            Self::C => 2,
            Self::Alpha => 3,
            Self::Beta => 4,
            Self::Gamma => 5,
        }
    }

    /// Short label: "a", "b", "c", "α", "β", "γ".
    #[must_use]
    pub fn label(self) -> &'static str {
        match self {
            Self::A => "a",
            Self::B => "b",
            Self::C => "c",
            Self::Alpha => "α",
            Self::Beta => "β",
            Self::Gamma => "γ",
        }
    }

    /// Unit: "Å" for lengths, "°" for angles.
    #[must_use]
    pub fn unit(self) -> &'static str {
        if self.is_length() { "Å" } else { "°" }
    }

    /// Whether this is an edge length (a, b or c).
    #[must_use]
    pub fn is_length(self) -> bool {
        matches!(self, Self::A | Self::B | Self::C)
    }
}

impl fmt::Display for CellParameter {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.label())
    }
}

/// What the symmetry imposes on one cell parameter.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ParameterRule {
    /// Free: may be adjusted or refined.
    Free,
    /// Always equal to another (free) parameter, e.g. b = a.
    SameAs(CellParameter),
    /// Fixed value, e.g. α = 90° or γ = 120°.
    Fixed(f64),
}

/// The rules of the six cell parameters for one space-group setting.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CellConstraints {
    rules: [ParameterRule; 6],
}

/// Components of the direct metric, in PhaseSmith's order (g11, g22, g33, g23, g13, g12).
const G11: usize = 0;
const G22: usize = 1;
const G33: usize = 2;
const G23: usize = 3;
const G13: usize = 4;
const G12: usize = 5;

impl CellConstraints {
    /// No constraint at all (triclinic).
    pub const TRICLINIC: Self = Self {
        rules: [ParameterRule::Free; 6],
    };

    /// Derive the rules from PhaseSmith's metric constraints.
    ///
    /// Every allowed metric is a combination of the rows of `parameterization_basis`, so a
    /// relation that holds for every row holds for every allowed cell. The rules found this way
    /// can only be weaker than the true constraints; they are exact when the number of free
    /// parameters equals the dimension of the allowed subspace, which is checked.
    pub(crate) fn from_metric(metric: &MetricConstraints, group: &str) -> Result<Self, CrystError> {
        let rows = &metric.parameterization_basis;
        let holds = |relation: &dyn Fn(&[i64; 6]) -> bool| rows.iter().all(relation);

        let b_is_a = holds(&|g| g[G22] == g[G11]);
        let c_is_a = holds(&|g| g[G33] == g[G11]);
        let c_is_b = holds(&|g| g[G33] == g[G22]);
        let b = if b_is_a {
            ParameterRule::SameAs(CellParameter::A)
        } else {
            ParameterRule::Free
        };
        let c = if c_is_a {
            ParameterRule::SameAs(CellParameter::A)
        } else if c_is_b {
            ParameterRule::SameAs(CellParameter::B)
        } else {
            ParameterRule::Free
        };

        // Equal metric components only mean equal angles when the lengths are equal too.
        let all_lengths_equal = b_is_a && c_is_a;
        let alpha = if holds(&|g| g[G23] == 0) {
            ParameterRule::Fixed(90.0)
        } else {
            ParameterRule::Free
        };
        let beta = if holds(&|g| g[G13] == 0) {
            ParameterRule::Fixed(90.0)
        } else if all_lengths_equal && holds(&|g| g[G13] == g[G23]) {
            ParameterRule::SameAs(CellParameter::Alpha)
        } else {
            ParameterRule::Free
        };
        let gamma = if holds(&|g| g[G12] == 0) {
            ParameterRule::Fixed(90.0)
        } else if b_is_a && holds(&|g| 2 * g[G12] == -g[G11]) {
            ParameterRule::Fixed(120.0)
        } else if b_is_a && holds(&|g| 2 * g[G12] == g[G11]) {
            ParameterRule::Fixed(60.0)
        } else if all_lengths_equal && holds(&|g| g[G12] == g[G23]) {
            ParameterRule::SameAs(CellParameter::Alpha)
        } else {
            ParameterRule::Free
        };

        let constraints = Self {
            rules: [ParameterRule::Free, b, c, alpha, beta, gamma],
        };
        if constraints.free_parameters().len() == metric.independent_parameter_count {
            Ok(constraints)
        } else {
            Err(CrystError::UnsupportedMetric(group.to_owned()))
        }
    }

    /// Rule of one parameter.
    #[must_use]
    pub fn rule(&self, parameter: CellParameter) -> ParameterRule {
        self.rules[parameter.index()]
    }

    /// Whether the parameter may be adjusted or refined.
    #[must_use]
    pub fn is_free(&self, parameter: CellParameter) -> bool {
        self.rule(parameter) == ParameterRule::Free
    }

    /// The free parameters, in the order a, b, c, α, β, γ.
    #[must_use]
    pub fn free_parameters(&self) -> Vec<CellParameter> {
        CellParameter::ALL
            .into_iter()
            .filter(|&parameter| self.is_free(parameter))
            .collect()
    }

    /// Copy of `cell` that obeys the constraints: tied parameters take the value of their free
    /// parameter, fixed ones their fixed value. Free parameters are kept as they are.
    ///
    /// # Errors
    /// [`CrystError::InvalidCell`] if the result is not a valid cell.
    pub fn apply(&self, cell: &UnitCell) -> Result<UnitCell, CrystError> {
        let source = cell.parameters();
        let mut parameters = source;
        for parameter in CellParameter::ALL {
            parameters[parameter.index()] = match self.rule(parameter) {
                ParameterRule::Free => source[parameter.index()],
                ParameterRule::SameAs(other) => source[other.index()],
                ParameterRule::Fixed(value) => value,
            };
        }
        UnitCell::from_parameters(parameters)
    }

    /// Copy of `cell` with one free parameter changed, constraints applied.
    ///
    /// # Errors
    /// [`CrystError::NotFree`] if the parameter is fixed or tied;
    /// [`CrystError::InvalidCell`] if the result is not a valid cell.
    pub fn set(
        &self,
        cell: &UnitCell,
        parameter: CellParameter,
        value: f64,
    ) -> Result<UnitCell, CrystError> {
        if !self.is_free(parameter) {
            return Err(CrystError::NotFree(parameter));
        }
        let mut parameters = cell.parameters();
        parameters[parameter.index()] = value;
        self.apply(&UnitCell::from_parameters(parameters)?)
    }

    /// Whether `cell` obeys the constraints, within `tolerance` (Å or degrees).
    #[must_use]
    pub fn is_satisfied(&self, cell: &UnitCell, tolerance: f64) -> bool {
        CellParameter::ALL.into_iter().all(|parameter| {
            let value = cell.get(parameter);
            match self.rule(parameter) {
                ParameterRule::Free => true,
                ParameterRule::SameAs(other) => (value - cell.get(other)).abs() <= tolerance,
                ParameterRule::Fixed(fixed) => (value - fixed).abs() <= tolerance,
            }
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::space_group::SpaceGroup;
    use CellParameter::*;

    fn constraints(symbol: &str) -> CellConstraints {
        *SpaceGroup::from_symbol(symbol).unwrap().constraints()
    }

    #[test]
    fn free_parameters_per_crystal_system() {
        let cases: [(&str, &[CellParameter]); 12] = [
            ("P 1", &[A, B, C, Alpha, Beta, Gamma]),
            ("P 1 21/c 1", &[A, B, C, Beta]),
            ("P 1 1 21/b", &[A, B, C, Gamma]), // unique axis c
            ("C 2/m", &[A, B, C, Beta]),
            ("Pnma", &[A, B, C]),
            ("I 41/a m d", &[A, C]),
            ("P 63/m m c", &[A, C]),
            ("R -3 m", &[A, C]),
            ("R-3m:H", &[A, C]),
            ("R-3m:R", &[A, Alpha]),
            ("Fm-3m", &[A]),
            ("Ia-3d", &[A]),
        ];
        for (symbol, expected) in cases {
            assert_eq!(constraints(symbol).free_parameters(), expected, "{symbol}");
        }
    }

    #[test]
    fn tied_and_fixed_parameters() {
        let hexagonal = constraints("P63/mmc");
        assert_eq!(hexagonal.rule(B), ParameterRule::SameAs(A));
        assert_eq!(hexagonal.rule(Gamma), ParameterRule::Fixed(120.0));
        assert_eq!(hexagonal.rule(Alpha), ParameterRule::Fixed(90.0));
        let rhombohedral = constraints("R-3m:R");
        assert_eq!(rhombohedral.rule(C), ParameterRule::SameAs(A));
        assert_eq!(rhombohedral.rule(Gamma), ParameterRule::SameAs(Alpha));
    }

    #[test]
    fn apply_and_set_follow_the_rules() {
        let cubic = constraints("Fm-3m");
        let rough = UnitCell::new(4.0, 4.01, 3.99, 90.2, 89.9, 90.0).unwrap();
        assert!(!cubic.is_satisfied(&rough, 1e-9));
        let clean = cubic.apply(&rough).unwrap();
        assert_eq!(clean.parameters(), [4.0, 4.0, 4.0, 90.0, 90.0, 90.0]);

        // Manual adjustment of the first guess: only a moves, b and c follow.
        let shifted = cubic.set(&clean, A, 3.9767).unwrap();
        assert_eq!(
            shifted.parameters(),
            [3.9767, 3.9767, 3.9767, 90.0, 90.0, 90.0]
        );
        assert_eq!(cubic.set(&clean, B, 4.1), Err(CrystError::NotFree(B)));
        assert!(matches!(
            cubic.set(&clean, A, -1.0),
            Err(CrystError::InvalidCell(_))
        ));

        let hexagonal = constraints("P63/mmc");
        let re = hexagonal
            .apply(&UnitCell::new(2.761, 2.0, 4.456, 90.0, 90.0, 90.0).unwrap())
            .unwrap();
        assert_eq!(re.parameters(), [2.761, 2.761, 4.456, 90.0, 90.0, 120.0]);
        assert!(hexagonal.is_satisfied(&re, 0.0));

        let triclinic = CellConstraints::TRICLINIC;
        assert_eq!(triclinic.apply(&rough).unwrap(), rough);
    }

    #[test]
    fn every_tabulated_setting_is_supported() {
        // All 530 settings of the table (527 distinct Hall symbols): the rules must be exact.
        let table_size = crate::space_group::TABLE_SIZE;
        for hall_number in 1..=table_size {
            let entry = moyo::data::hall_symbol_entry(hall_number).unwrap();
            let hall = entry.hall_symbol.replace('=', "\"");
            let group = SpaceGroup::from_hall_symbol(&hall)
                .unwrap_or_else(|error| panic!("{} ({hall}): {error}", entry.hm_full));
            assert_eq!(group.number(), entry.number, "{hall}");
        }
    }
}
