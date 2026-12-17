//! Integrated one-dimensional diffraction profile.
//!
//! A [`Profile`] holds intensity as a function of a single axis (2θ, d or q), exactly as it was
//! read from an integrated `.xy` file. Pressfit never preprocesses profiles: no background
//! subtraction, smoothing or resampling is applied here or anywhere else.
//!
//! # Weighting
//!
//! Intensities from pyFAI or Dioptas are corrected and normalised values, not raw counts, and may
//! be negative (Dioptas files are often already background-subtracted). Peak fits therefore use
//! uniform weights inside each fit window, and parameter uncertainties are rescaled by the reduced
//! χ² of the residuals. An optional per-point uncertainty column is kept when a file provides one,
//! for possible later use, but it is not used by default.

use std::ops::Range;
use std::path::{Path, PathBuf};

use thiserror::Error;

/// Quantity and unit of a profile's horizontal axis.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Axis {
    /// Scattering angle 2θ, in degrees.
    TwoTheta,
    /// Interplanar spacing d, in ångströms.
    DSpacing,
    /// Scattering vector magnitude q = 2π/d, in inverse ångströms.
    Q,
}

impl Axis {
    /// Short label with unit, for display and export (e.g. `2θ (°)`).
    pub fn label(self) -> &'static str {
        match self {
            Axis::TwoTheta => "2θ (°)",
            Axis::DSpacing => "d (Å)",
            Axis::Q => "q (Å⁻¹)",
        }
    }

    /// Whether `value` is a physically meaningful position on this axis.
    fn accepts(self, value: f64) -> bool {
        match self {
            Axis::TwoTheta => value > 0.0 && value < 180.0,
            Axis::DSpacing | Axis::Q => value > 0.0,
        }
    }
}

/// Reasons a profile cannot be built.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum ProfileError {
    /// Fewer than two points.
    #[error("a profile needs at least 2 points, got {0}")]
    TooFewPoints(usize),
    /// The x and y (or σ) columns differ in length.
    #[error("column `{column}` has {found} values, expected {expected}")]
    LengthMismatch {
        column: &'static str,
        expected: usize,
        found: usize,
    },
    /// A NaN or infinite value.
    #[error("non-finite value in column `{column}` at index {index}")]
    NonFinite { column: &'static str, index: usize },
    /// A position outside the valid range of the axis (2θ in (0, 180)°, d and q > 0).
    #[error("position {value} at index {index} is out of range for axis {axis}")]
    OutOfRange {
        axis: &'static str,
        index: usize,
        value: f64,
    },
    /// Positions are neither strictly increasing nor strictly decreasing.
    #[error("positions must be strictly monotonic (problem at index {0})")]
    NotMonotonic(usize),
    /// A σ value that is zero or negative.
    #[error("uncertainty at index {index} must be positive, got {value}")]
    NonPositiveSigma { index: usize, value: f64 },
    /// A wavelength that is zero, negative or not finite.
    #[error("wavelength must be a positive finite number of ångströms, got {0}")]
    InvalidWavelength(f64),
}

/// An integrated diffraction profile: intensity versus 2θ, d or q.
///
/// Invariants, checked by [`Profile::new`]:
/// - at least two points, all columns of equal length, all values finite;
/// - positions valid for the axis and strictly increasing (a strictly decreasing input is
///   reversed on construction);
/// - σ values, when present, strictly positive;
/// - wavelength, when known, positive (in Å).
#[derive(Debug, Clone, PartialEq)]
pub struct Profile {
    name: String,
    path: Option<PathBuf>,
    axis: Axis,
    wavelength: Option<f64>,
    x: Vec<f64>,
    y: Vec<f64>,
    sigma: Option<Vec<f64>>,
    metadata: Vec<(String, String)>,
}

impl Profile {
    /// Builds a profile from its columns, checking every invariant.
    ///
    /// `x` is in the unit of `axis` (degrees, Å or Å⁻¹), `sigma` is the optional uncertainty on
    /// each intensity. Strictly decreasing positions are accepted and stored in increasing order.
    pub fn new(
        name: impl Into<String>,
        axis: Axis,
        mut x: Vec<f64>,
        mut y: Vec<f64>,
        mut sigma: Option<Vec<f64>>,
    ) -> Result<Self, ProfileError> {
        let n = x.len();
        if n < 2 {
            return Err(ProfileError::TooFewPoints(n));
        }
        check_length("y", n, y.len())?;
        check_finite("x", &x)?;
        check_finite("y", &y)?;
        if let Some(s) = &sigma {
            check_length("sigma", n, s.len())?;
            check_finite("sigma", s)?;
            if let Some((index, &value)) = s.iter().enumerate().find(|(_, v)| **v <= 0.0) {
                return Err(ProfileError::NonPositiveSigma { index, value });
            }
        }
        if let Some((index, &value)) = x.iter().enumerate().find(|(_, v)| !axis.accepts(**v)) {
            return Err(ProfileError::OutOfRange {
                axis: axis.label(),
                index,
                value,
            });
        }

        if x[1] < x[0] {
            x.reverse();
            y.reverse();
            if let Some(s) = &mut sigma {
                s.reverse();
            }
        }
        if let Some(i) = x.windows(2).position(|w| w[1] <= w[0]) {
            return Err(ProfileError::NotMonotonic(i + 1));
        }

        Ok(Self {
            name: name.into(),
            path: None,
            axis,
            wavelength: None,
            x,
            y,
            sigma,
            metadata: Vec::new(),
        })
    }

    /// Sets the wavelength (Å) the profile was measured with.
    pub fn with_wavelength(mut self, wavelength: f64) -> Result<Self, ProfileError> {
        self.set_wavelength(Some(wavelength))?;
        Ok(self)
    }

    /// Records the file the profile was read from.
    pub fn with_path(mut self, path: impl Into<PathBuf>) -> Self {
        self.path = Some(path.into());
        self
    }

    /// Attaches free-form header metadata, in file order.
    pub fn with_metadata(mut self, metadata: Vec<(String, String)>) -> Self {
        self.metadata = metadata;
        self
    }

    /// Display name (usually the file stem).
    pub fn name(&self) -> &str {
        &self.name
    }

    /// Renames the profile.
    pub fn set_name(&mut self, name: impl Into<String>) {
        self.name = name.into();
    }

    /// Source file, if the profile was read from disk.
    pub fn path(&self) -> Option<&Path> {
        self.path.as_deref()
    }

    /// Axis of the positions as stored.
    pub fn axis(&self) -> Axis {
        self.axis
    }

    /// Wavelength in Å, if known.
    pub fn wavelength(&self) -> Option<f64> {
        self.wavelength
    }

    /// Sets or clears the wavelength (Å). Rejects non-positive or non-finite values.
    pub fn set_wavelength(&mut self, wavelength: Option<f64>) -> Result<(), ProfileError> {
        match wavelength {
            Some(w) if !(w.is_finite() && w > 0.0) => Err(ProfileError::InvalidWavelength(w)),
            _ => {
                self.wavelength = wavelength;
                Ok(())
            }
        }
    }

    /// Positions, strictly increasing, in the unit of [`Profile::axis`].
    pub fn x(&self) -> &[f64] {
        &self.x
    }

    /// Intensities (arbitrary units, may be negative).
    pub fn y(&self) -> &[f64] {
        &self.y
    }

    /// Per-point intensity uncertainties, when the file provided them.
    pub fn sigma(&self) -> Option<&[f64]> {
        self.sigma.as_deref()
    }

    /// Header metadata as `(key, value)` pairs, in file order.
    pub fn metadata(&self) -> &[(String, String)] {
        &self.metadata
    }

    /// Number of points.
    pub fn len(&self) -> usize {
        self.x.len()
    }

    /// Always `false`: a valid profile has at least two points.
    pub fn is_empty(&self) -> bool {
        self.x.is_empty()
    }

    /// First and last positions.
    pub fn x_range(&self) -> (f64, f64) {
        (self.x[0], self.x[self.x.len() - 1])
    }

    /// Index range of the points with `low <= x <= high` (bounds in either order).
    ///
    /// Used to cut a fit window out of the profile; the range is empty when no point falls
    /// inside.
    pub fn window(&self, low: f64, high: f64) -> Range<usize> {
        let (low, high) = if low <= high {
            (low, high)
        } else {
            (high, low)
        };
        let start = self.x.partition_point(|&v| v < low);
        let end = self.x.partition_point(|&v| v <= high);
        start..end.max(start)
    }
}

fn check_length(column: &'static str, expected: usize, found: usize) -> Result<(), ProfileError> {
    if found == expected {
        Ok(())
    } else {
        Err(ProfileError::LengthMismatch {
            column,
            expected,
            found,
        })
    }
}

fn check_finite(column: &'static str, values: &[f64]) -> Result<(), ProfileError> {
    match values.iter().position(|v| !v.is_finite()) {
        Some(index) => Err(ProfileError::NonFinite { column, index }),
        None => Ok(()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn simple() -> Profile {
        Profile::new(
            "p",
            Axis::TwoTheta,
            vec![1.0, 2.0, 3.0, 4.0],
            vec![10.0, -1.0, 5.0, 0.0],
            None,
        )
        .unwrap()
    }

    #[test]
    fn builds_valid_profile_with_negative_intensities() {
        let p = simple();
        assert_eq!(p.len(), 4);
        assert!(!p.is_empty());
        assert_eq!(p.y()[1], -1.0);
        assert_eq!(p.x_range(), (1.0, 4.0));
        assert_eq!(p.wavelength(), None);
        assert_eq!(p.sigma(), None);
    }

    #[test]
    fn reverses_decreasing_positions_with_all_columns() {
        let p = Profile::new(
            "d",
            Axis::DSpacing,
            vec![3.0, 2.0, 1.0],
            vec![30.0, 20.0, 10.0],
            Some(vec![3.0, 2.0, 1.0]),
        )
        .unwrap();
        assert_eq!(p.x(), &[1.0, 2.0, 3.0]);
        assert_eq!(p.y(), &[10.0, 20.0, 30.0]);
        assert_eq!(p.sigma().unwrap(), &[1.0, 2.0, 3.0]);
    }

    #[test]
    fn rejects_too_few_points() {
        let err = Profile::new("p", Axis::Q, vec![1.0], vec![1.0], None).unwrap_err();
        assert_eq!(err, ProfileError::TooFewPoints(1));
    }

    #[test]
    fn rejects_length_mismatch() {
        let err = Profile::new("p", Axis::Q, vec![1.0, 2.0], vec![1.0], None).unwrap_err();
        assert!(matches!(
            err,
            ProfileError::LengthMismatch {
                column: "y",
                expected: 2,
                found: 1
            }
        ));
        let err = Profile::new(
            "p",
            Axis::Q,
            vec![1.0, 2.0],
            vec![1.0, 2.0],
            Some(vec![1.0]),
        )
        .unwrap_err();
        assert!(matches!(
            err,
            ProfileError::LengthMismatch {
                column: "sigma",
                ..
            }
        ));
    }

    #[test]
    fn rejects_non_finite_values() {
        let err =
            Profile::new("p", Axis::Q, vec![1.0, 2.0], vec![1.0, f64::NAN], None).unwrap_err();
        assert_eq!(
            err,
            ProfileError::NonFinite {
                column: "y",
                index: 1
            }
        );
    }

    #[test]
    fn rejects_non_monotonic_positions() {
        let err = Profile::new("p", Axis::Q, vec![1.0, 2.0, 2.0], vec![0.0; 3], None).unwrap_err();
        assert_eq!(err, ProfileError::NotMonotonic(2));
        let err = Profile::new("p", Axis::Q, vec![3.0, 2.0, 2.5], vec![0.0; 3], None).unwrap_err();
        assert_eq!(err, ProfileError::NotMonotonic(1));
    }

    #[test]
    fn rejects_positions_outside_axis_domain() {
        let err =
            Profile::new("p", Axis::TwoTheta, vec![170.0, 180.0], vec![0.0; 2], None).unwrap_err();
        assert!(matches!(err, ProfileError::OutOfRange { index: 1, .. }));
        let err =
            Profile::new("p", Axis::DSpacing, vec![0.0, 1.0], vec![0.0; 2], None).unwrap_err();
        assert!(matches!(err, ProfileError::OutOfRange { index: 0, .. }));
        let err =
            Profile::new("p", Axis::TwoTheta, vec![0.0, 1.0], vec![0.0; 2], None).unwrap_err();
        assert!(matches!(err, ProfileError::OutOfRange { index: 0, .. }));
    }

    #[test]
    fn rejects_non_positive_sigma() {
        let err = Profile::new(
            "p",
            Axis::Q,
            vec![1.0, 2.0],
            vec![1.0, 1.0],
            Some(vec![1.0, 0.0]),
        )
        .unwrap_err();
        assert_eq!(
            err,
            ProfileError::NonPositiveSigma {
                index: 1,
                value: 0.0
            }
        );
    }

    #[test]
    fn validates_wavelength() {
        let p = simple().with_wavelength(0.3738).unwrap();
        assert_eq!(p.wavelength(), Some(0.3738));
        for bad in [0.0, -0.1, f64::INFINITY, f64::NAN] {
            assert!(matches!(
                simple().with_wavelength(bad),
                Err(ProfileError::InvalidWavelength(_))
            ));
        }
        let mut p = p;
        p.set_wavelength(None).unwrap();
        assert_eq!(p.wavelength(), None);
    }

    #[test]
    fn window_selects_inclusive_index_range() {
        let p = simple();
        assert_eq!(p.window(2.0, 3.0), 1..3);
        assert_eq!(p.window(3.5, 1.5), 1..3);
        assert_eq!(p.window(0.0, 10.0), 0..4);
        assert_eq!(p.window(2.2, 2.8), 2..2);
        assert_eq!(p.window(5.0, 6.0), 4..4);
    }

    #[test]
    fn keeps_path_name_and_metadata() {
        let mut p = simple()
            .with_path("/data/gold.xy")
            .with_metadata(vec![("source".into(), "Dioptas".into())]);
        p.set_name("gold");
        assert_eq!(p.name(), "gold");
        assert_eq!(p.path(), Some(Path::new("/data/gold.xy")));
        assert_eq!(p.metadata()[0].1, "Dioptas");
        assert_eq!(Axis::DSpacing.label(), "d (Å)");
    }
}
