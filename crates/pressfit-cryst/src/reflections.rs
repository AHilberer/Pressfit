//! Reflection lists: allowed families of a space group within a d-spacing or 2θ range.
//!
//! A *family* gathers the reflections equivalent by symmetry (and by Friedel's law: X-ray powder
//! diffraction does not tell hkl from -h-k-l); its multiplicity is its number of members. Two
//! different families can have exactly the same d-spacing, like 511 and 333 in a cubic cell:
//! they are one *line* of the pattern, as in PDIndexer's "5 1 1 + 3 3 3".

use std::fmt::Write as _;

use phasesmith_crystallography::reflection::{
    PreparedReflectionGenerator, ReflectionGenerationError, ReflectionRange as BackendRange,
};
use pressfit_core::axis::{d_from_two_theta, two_theta_from_d};

use crate::cell::{Hkl, UnitCell};
use crate::error::CrystError;
use crate::space_group::SpaceGroup;

/// Safety limit on the number of hkl triplets examined for one list.
const MAX_CANDIDATES: usize = 5_000_000;

/// Relative d-spacing difference below which two families form a single line. Symmetry-related
/// coincidences (511/333) are exact to rounding; 1e-9 keeps accidental near-overlaps apart.
const SAME_LINE_TOLERANCE: f64 = 1e-9;

/// Range of a reflection list.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ReflectionRange {
    /// d-spacings between `min` and `max` (Å), inclusive.
    DSpacing {
        /// Smallest d-spacing (Å).
        min: f64,
        /// Largest d-spacing (Å).
        max: f64,
    },
    /// 2θ between `min` and `max` (degrees, 0 < min ≤ max ≤ 180) at a wavelength (Å).
    TwoTheta {
        /// Smallest 2θ (degrees).
        min: f64,
        /// Largest 2θ (degrees).
        max: f64,
        /// Wavelength (Å).
        wavelength: f64,
    },
}

impl ReflectionRange {
    /// Inclusive d-spacing interval (Å) covered by the range.
    ///
    /// # Errors
    /// [`CrystError::InvalidRange`] for a reversed, empty, non-finite or out-of-domain range.
    pub fn d_spacing_bounds(self) -> Result<(f64, f64), CrystError> {
        let invalid = |message: &str| Err(CrystError::InvalidRange(message.to_owned()));
        match self {
            Self::DSpacing { min, max } => {
                if !(min.is_finite() && max.is_finite()) || min <= 0.0 || min > max {
                    return invalid("d-spacings must satisfy 0 < min ≤ max");
                }
                Ok((min, max))
            }
            Self::TwoTheta {
                min,
                max,
                wavelength,
            } => {
                if !(wavelength.is_finite() && wavelength > 0.0) {
                    return invalid("the wavelength must be positive");
                }
                if !(min.is_finite() && max.is_finite()) || min <= 0.0 || min > max || max > 180.0 {
                    return invalid("2θ must satisfy 0 < min ≤ max ≤ 180°");
                }
                // d decreases when 2θ increases.
                match (
                    d_from_two_theta(max, wavelength),
                    d_from_two_theta(min, wavelength),
                ) {
                    (Some(d_min), Some(d_max)) => Ok((d_min, d_max)),
                    _ => invalid("2θ outside 0 to 180°"),
                }
            }
        }
    }
}

/// One family of symmetry-equivalent reflections.
#[derive(Debug, Clone, PartialEq)]
pub struct Reflection {
    /// Readable representative of the family, e.g. [1, 1, 1] rather than [1, -1, -1].
    pub hkl: Hkl,
    /// Number of reflections in the family (Friedel mates included).
    pub multiplicity: usize,
    /// d-spacing (Å).
    pub d_spacing: f64,
    /// Derivatives of d with respect to a, b, c (Å/Å) and α, β, γ (Å/degree), for the cell
    /// refinement.
    pub d_spacing_derivatives: [f64; 6],
}

/// One line of the pattern: one or more families with the same d-spacing.
#[derive(Debug, Clone, PartialEq)]
pub struct ReflectionLine {
    /// d-spacing (Å).
    pub d_spacing: f64,
    /// Families on this line, by decreasing first index (511 before 333).
    pub reflections: Vec<Reflection>,
}

impl ReflectionLine {
    /// Total multiplicity of the line.
    #[must_use]
    pub fn multiplicity(&self) -> usize {
        self.reflections.iter().map(|r| r.multiplicity).sum()
    }

    /// Label such as "111" or "511 + 333".
    #[must_use]
    pub fn label(&self) -> String {
        self.reflections
            .iter()
            .map(|r| format_hkl(r.hkl))
            .collect::<Vec<_>>()
            .join(" + ")
    }

    /// Position in 2θ (degrees) at this wavelength (Å); `None` if the line is out of reach
    /// (d < λ/2).
    #[must_use]
    pub fn two_theta(&self, wavelength: f64) -> Option<f64> {
        two_theta_from_d(self.d_spacing, wavelength)
    }
}

/// Miller indices as text: "111", "1-10", "-2-13"; separated by spaces when one index has two
/// digits or more ("10 0 2").
#[must_use]
pub fn format_hkl(hkl: Hkl) -> String {
    let separator = if hkl.iter().any(|index| index.abs() >= 10) {
        " "
    } else {
        ""
    };
    let mut text = String::new();
    for (position, index) in hkl.iter().enumerate() {
        if position > 0 {
            text.push_str(separator);
        }
        let _ = write!(text, "{index}");
    }
    text
}

/// Reflection lists of one space group, for any cell that has its symmetry.
///
/// Preparing the generator analyses the group once; [`Self::generate`] is then cheap enough to
/// be called on every change of the cell (manual adjustment, refinement).
#[derive(Debug, Clone)]
pub struct ReflectionGenerator {
    generator: PreparedReflectionGenerator,
    group_name: String,
}

impl ReflectionGenerator {
    /// Prepare the generator for a space group.
    ///
    /// # Errors
    /// [`CrystError::Backend`] on an internal failure of the symmetry backend.
    pub fn new(group: &SpaceGroup) -> Result<Self, CrystError> {
        // Friedel mates merged: X-ray powder diffraction, anomalous scattering ignored.
        let generator =
            PreparedReflectionGenerator::new(group.backend().clone(), true, MAX_CANDIDATES)
                .map_err(|error| CrystError::Backend(error.to_string()))?;
        Ok(Self {
            generator,
            group_name: group.name(),
        })
    }

    /// Lines of the pattern within the range, by decreasing d-spacing (increasing 2θ).
    /// Systematically absent reflections are left out.
    ///
    /// # Errors
    /// [`CrystError::InvalidRange`] for a bad range; [`CrystError::CellSymmetryMismatch`] if the
    /// cell breaks the symmetry of the group (apply the group's constraints first);
    /// [`CrystError::TooManyReflections`] if the range would hold millions of reflections.
    pub fn generate(
        &self,
        cell: &UnitCell,
        range: ReflectionRange,
    ) -> Result<Vec<ReflectionLine>, CrystError> {
        let (d_min, d_max) = range.d_spacing_bounds()?;
        let families = self
            .generator
            .generate(
                cell.to_backend(),
                BackendRange::DSpacing {
                    min_angstrom: d_min,
                    max_angstrom: d_max,
                },
            )
            .map_err(|error| match error {
                ReflectionGenerationError::CellSymmetryMismatch => {
                    CrystError::CellSymmetryMismatch(self.group_name.clone())
                }
                ReflectionGenerationError::CandidateLimitExceeded => CrystError::TooManyReflections,
                ReflectionGenerationError::InvalidRange => {
                    CrystError::InvalidRange("rejected by the reflection generator".to_owned())
                }
                ReflectionGenerationError::Cell(error) => {
                    CrystError::InvalidCell(error.to_string())
                }
                other => CrystError::Backend(other.to_string()),
            })?;

        // Families come sorted by increasing 1/d; group equal d-spacings into lines.
        let mut lines: Vec<ReflectionLine> = Vec::new();
        for family in families {
            let hkl = self.readable_representative(family.hkl)?;
            // Derivatives for the representative shown: along symmetry-breaking directions
            // (e.g. α of a monoclinic cell) they differ between members of a family.
            let (d_spacing, d_spacing_derivatives) = cell.d_spacing_and_derivatives(hkl)?;
            let reflection = Reflection {
                hkl,
                multiplicity: family.multiplicity,
                d_spacing,
                d_spacing_derivatives,
            };
            match lines.last_mut() {
                Some(line)
                    if (line.d_spacing - reflection.d_spacing).abs()
                        <= SAME_LINE_TOLERANCE * line.d_spacing =>
                {
                    line.reflections.push(reflection);
                }
                _ => lines.push(ReflectionLine {
                    d_spacing: reflection.d_spacing,
                    reflections: vec![reflection],
                }),
            }
        }
        for line in &mut lines {
            line.reflections
                .sort_by_key(|reflection| std::cmp::Reverse(reflection.hkl));
        }
        Ok(lines)
    }
}

impl ReflectionGenerator {
    /// The member of the family that reads best: fewest negative indices, then the smallest
    /// indices, then the largest in lexicographic order. 111 rather than 1-1-1, 110 rather than
    /// 2-10 (hexagonal), 11-1 rather than 2-11 (trigonal), 420 rather than 024.
    fn readable_representative(&self, hkl: Hkl) -> Result<Hkl, CrystError> {
        let orbit = self
            .generator
            .space_group()
            .reflection_orbit(hkl, true)
            .map_err(|error| CrystError::Backend(error.to_string()))?;
        let key = |member: &Hkl| {
            let negatives = member.iter().filter(|&&index| index < 0).count();
            let size: i32 = member.iter().map(|index| index.abs()).sum();
            (negatives, size)
        };
        Ok(orbit
            .into_iter()
            .min_by(|left, right| key(left).cmp(&key(right)).then(right.cmp(left)))
            .unwrap_or(hkl))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    const LAMBDA: f64 = 0.3738;

    fn lines(symbol: &str, cell: UnitCell, range: ReflectionRange) -> Vec<ReflectionLine> {
        let group = SpaceGroup::from_symbol(symbol).unwrap();
        ReflectionGenerator::new(&group)
            .unwrap()
            .generate(&cell, range)
            .unwrap()
    }

    #[test]
    fn gold_lines_match_pdindexer() {
        // res_pdindexer_gold.csv: hkl and "Calculated X" at a = 3.976715 Å, λ = 0.3738 Å.
        let expected = [
            ("111", 8, 9.3385391389359),
            ("200", 6, 10.7872093461102),
            ("220", 12, 15.278120282711491),
            ("311", 24, 17.935291356862272),
            ("222", 8, 18.739829796165807),
            ("400", 6, 21.671522852283502),
            ("331", 24, 23.64285596578482),
            ("420", 24, 24.266282776191908),
            ("422", 24, 26.623010272350292),
            ("511 + 333", 32, 28.270523752853148),
        ];
        let range = ReflectionRange::TwoTheta {
            min: 1.0,
            max: 28.5,
            wavelength: LAMBDA,
        };
        let found = lines("Fm-3m", UnitCell::cubic(3.976715).unwrap(), range);
        assert_eq!(found.len(), expected.len());
        for (line, (label, multiplicity, two_theta)) in found.iter().zip(expected) {
            assert_eq!(line.label(), label);
            assert_eq!(line.multiplicity(), multiplicity, "{label}");
            // a is rounded to 1e-6 Å in the CSV, hence 1e-5° (as in the axis tests).
            assert_relative_eq!(line.two_theta(LAMBDA).unwrap(), two_theta, epsilon = 1e-5);
        }
        let last = &found[9].reflections;
        assert_eq!((last[0].multiplicity, last[1].multiplicity), (24, 8));
    }

    #[test]
    fn hexagonal_rhenium() {
        // P63/mmc: 001 absent (63 screw), 002 present; 6/mmm multiplicities.
        let cell = UnitCell::hexagonal(2.761, 4.456).unwrap();
        let found = lines(
            "P63/mmc",
            cell,
            ReflectionRange::DSpacing {
                min: 1.3,
                max: 10.0,
            },
        );
        let summary: Vec<(String, usize)> = found
            .iter()
            .map(|line| (line.label(), line.multiplicity()))
            .collect();
        let expected = [("100", 6), ("002", 2), ("101", 12), ("102", 12), ("110", 6)];
        assert_eq!(summary.len(), expected.len(), "{summary:?}");
        for ((label, multiplicity), (expected_label, expected_multiplicity)) in
            summary.iter().zip(expected)
        {
            assert_eq!(
                (label.as_str(), *multiplicity),
                (expected_label, expected_multiplicity)
            );
        }
        for line in &found {
            assert_relative_eq!(
                line.d_spacing,
                cell.d_spacing(line.reflections[0].hkl).unwrap(),
                max_relative = 1e-12
            );
        }
    }

    #[test]
    fn monoclinic_multiplicities_and_absences() {
        let cell = UnitCell::new(5.1, 6.2, 7.3, 90.0, 103.5, 90.0).unwrap();
        let found = lines(
            "P21/c",
            cell,
            ReflectionRange::DSpacing {
                min: 1.5,
                max: 10.0,
            },
        );
        let all: Vec<&Reflection> = found.iter().flat_map(|l| &l.reflections).collect();
        for reflection in &all {
            let [h, k, l] = reflection.hkl;
            assert!(
                !(h == 0 && l == 0 && k % 2 != 0),
                "0k0 with k odd: {:?}",
                reflection.hkl
            );
            assert!(
                !(k == 0 && l % 2 != 0),
                "h0l with l odd: {:?}",
                reflection.hkl
            );
            // 2/m: general hkl ×4, h0l and 0k0 ×2.
            let expected = if k == 0 || (h == 0 && l == 0) { 2 } else { 4 };
            assert_eq!(reflection.multiplicity, expected, "{:?}", reflection.hkl);
        }
        // 10-2 and 102 are distinct in monoclinic symmetry.
        let has = |hkl: Hkl| all.iter().any(|r| r.hkl == hkl);
        assert!(has([1, 0, 2]) && has([1, 0, -2]));
        assert!(has([0, 2, 0]) && !has([0, 1, 0]));
    }

    #[test]
    fn d_spacing_derivatives_match_finite_differences() {
        let cell = UnitCell::new(5.1, 6.2, 7.3, 90.0, 103.5, 90.0).unwrap();
        let found = lines(
            "P21/c",
            cell,
            ReflectionRange::DSpacing {
                min: 2.0,
                max: 10.0,
            },
        );
        let step = 1e-6;
        for reflection in found.iter().flat_map(|l| &l.reflections) {
            for (index, derivative) in reflection.d_spacing_derivatives.iter().enumerate() {
                let mut parameters = cell.parameters();
                parameters[index] += step;
                let shifted = UnitCell::from_parameters(parameters).unwrap();
                let numeric =
                    (shifted.d_spacing(reflection.hkl).unwrap() - reflection.d_spacing) / step;
                assert_relative_eq!(*derivative, numeric, epsilon = 1e-5);
            }
        }
    }

    #[test]
    fn lines_are_sorted_and_within_range() {
        let range = ReflectionRange::TwoTheta {
            min: 5.0,
            max: 20.0,
            wavelength: LAMBDA,
        };
        let found = lines("Ia-3d", UnitCell::cubic(11.46).unwrap(), range);
        assert!(!found.is_empty());
        for pair in found.windows(2) {
            assert!(pair[0].d_spacing > pair[1].d_spacing);
        }
        for line in &found {
            let two_theta = line.two_theta(LAMBDA).unwrap();
            assert!((5.0..=20.0).contains(&two_theta));
        }
        // Ia-3d: 211 is the first line; 200 and 310 are absent.
        let first = lines(
            "Ia-3d",
            UnitCell::cubic(11.46).unwrap(),
            ReflectionRange::DSpacing {
                min: 3.5,
                max: 20.0,
            },
        );
        let labels: Vec<String> = first.iter().map(ReflectionLine::label).collect();
        assert_eq!(labels, ["211", "220"]);
    }

    #[test]
    fn bad_input_is_reported() {
        let group = SpaceGroup::from_symbol("Fm-3m").unwrap();
        let generator = ReflectionGenerator::new(&group).unwrap();
        let cubic = UnitCell::cubic(4.0).unwrap();
        for range in [
            ReflectionRange::DSpacing { min: 2.0, max: 1.0 },
            ReflectionRange::DSpacing { min: 0.0, max: 1.0 },
            ReflectionRange::TwoTheta {
                min: 5.0,
                max: 190.0,
                wavelength: LAMBDA,
            },
            ReflectionRange::TwoTheta {
                min: 5.0,
                max: 20.0,
                wavelength: 0.0,
            },
        ] {
            assert!(
                matches!(
                    generator.generate(&cubic, range),
                    Err(CrystError::InvalidRange(_))
                ),
                "{range:?}"
            );
        }
        let tetragonal = UnitCell::new(4.0, 4.0, 4.2, 90.0, 90.0, 90.0).unwrap();
        let range = ReflectionRange::DSpacing { min: 1.0, max: 5.0 };
        assert_eq!(
            generator.generate(&tetragonal, range),
            Err(CrystError::CellSymmetryMismatch("Fm-3m".to_owned()))
        );
        let tiny = ReflectionRange::DSpacing {
            min: 0.01,
            max: 5.0,
        };
        assert_eq!(
            generator.generate(&UnitCell::cubic(40.0).unwrap(), tiny),
            Err(CrystError::TooManyReflections)
        );
    }

    #[test]
    fn readable_labels_in_other_systems() {
        let labels = |symbol: &str, cell: UnitCell| -> Vec<String> {
            lines(
                symbol,
                cell,
                ReflectionRange::DSpacing {
                    min: 1.6,
                    max: 30.0,
                },
            )
            .iter()
            .map(|line| format!("{}/{}", line.label(), line.multiplicity()))
            .collect()
        };
        // R-3m, hexagonal axes: -h+k+l = 3n.
        assert_eq!(
            labels("R-3m", UnitCell::hexagonal(3.0, 20.0).unwrap()),
            [
                "003/2", "006/2", "101/6", "012/6", "104/6", "009/2", "015/6", "107/6", "018/6",
                "0 0 12/2"
            ]
        );
        // P-3: Laue class -3 splits hkl and khl into two families of the same d.
        let trigonal = labels("P-3", UnitCell::hexagonal(5.0, 4.0).unwrap());
        assert_eq!(trigonal[2], "101 + 011/12");
        assert_eq!(trigonal[5], "111 + 11-1/12");
        // I41/amd: h+k+l = 2n, hhl 2h+l = 4n.
        assert_eq!(
            labels(
                "I41/amd",
                UnitCell::new(3.8, 3.8, 9.5, 90.0, 90.0, 90.0).unwrap()
            ),
            [
                "101/8", "103/8", "004/2", "112/8", "200/4", "202/8", "105/8", "211/16"
            ]
        );
    }

    #[test]
    fn hkl_formatting() {
        assert_eq!(format_hkl([1, 1, 1]), "111");
        assert_eq!(format_hkl([1, -1, 0]), "1-10");
        assert_eq!(format_hkl([10, 0, 2]), "10 0 2");
        assert_eq!(format_hkl([-2, -1, 3]), "-2-13");
    }
}
