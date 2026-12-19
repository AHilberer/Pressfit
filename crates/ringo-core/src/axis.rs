//! Conversions between the 2θ, d and q axes for monochromatic X-rays.
//!
//! Bragg's law, λ = 2 d sin θ, and q = 2π/d = 4π sin θ / λ. Angles are in degrees, d and λ in Å,
//! q in Å⁻¹. These are pure conversions at a given wavelength: no zero shift is ever applied.

use std::f64::consts::PI;

use thiserror::Error;

use crate::profile::{Axis, Profile};

/// Reasons a position cannot be converted to another axis.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum AxisError {
    /// The conversion involves 2θ but no wavelength is known.
    #[error("a wavelength is needed to convert between {from} and {to}")]
    MissingWavelength {
        from: &'static str,
        to: &'static str,
    },
    /// The wavelength is zero, negative or not finite.
    #[error("wavelength must be a positive finite number of ångströms, got {0}")]
    InvalidWavelength(f64),
    /// The value lies outside the domain of its axis (2θ in (0, 180]°, d and q > 0).
    #[error("{value} is not a valid position on axis {axis}")]
    OutOfDomain { axis: &'static str, value: f64 },
    /// The d-spacing is shorter than λ/2 (or q larger than 4π/λ): the reflection cannot be
    /// observed at this wavelength.
    #[error("{value} on axis {axis} cannot be reached with λ = {wavelength} Å")]
    Unreachable {
        axis: &'static str,
        value: f64,
        wavelength: f64,
    },
}

/// h·c in keV·Å (CODATA 2018, exact SI values), to convert between photon energy and wavelength.
pub const HC_KEV_ANGSTROM: f64 = 12.398_419_843_320_026;

/// Wavelength (Å) of a photon of `energy` keV: λ = hc / E. `None` unless the energy is positive
/// and finite.
pub fn wavelength_from_energy(energy: f64) -> Option<f64> {
    (energy.is_finite() && energy > 0.0).then(|| HC_KEV_ANGSTROM / energy)
}

/// Photon energy (keV) of a wavelength in Å: E = hc / λ. `None` unless λ is positive and finite.
pub fn energy_from_wavelength(wavelength: f64) -> Option<f64> {
    valid_wavelength(wavelength).then(|| HC_KEV_ANGSTROM / wavelength)
}

/// d-spacing (Å) of a reflection at `two_theta` (degrees), by Bragg's law.
///
/// Returns `None` unless 0 < 2θ ≤ 180° and λ is positive and finite.
pub fn d_from_two_theta(two_theta: f64, wavelength: f64) -> Option<f64> {
    if !(valid_wavelength(wavelength) && two_theta > 0.0 && two_theta <= 180.0) {
        return None;
    }
    let theta = (two_theta / 2.0).to_radians();
    Some(wavelength / (2.0 * theta.sin()))
}

/// Scattering angle 2θ (degrees) of a reflection with spacing `d_spacing` (Å).
///
/// Returns `None` when d ≤ 0, when λ is invalid, or when d < λ/2 (reflection unreachable).
pub fn two_theta_from_d(d_spacing: f64, wavelength: f64) -> Option<f64> {
    if !(valid_wavelength(wavelength) && d_spacing > 0.0 && d_spacing.is_finite()) {
        return None;
    }
    let sin_theta = wavelength / (2.0 * d_spacing);
    (sin_theta <= 1.0).then(|| 2.0 * sin_theta.asin().to_degrees())
}

/// q (Å⁻¹) of a spacing `d_spacing` (Å): q = 2π/d. `None` unless d is positive and finite.
pub fn q_from_d(d_spacing: f64) -> Option<f64> {
    (d_spacing > 0.0 && d_spacing.is_finite()).then(|| 2.0 * PI / d_spacing)
}

/// d-spacing (Å) of a scattering vector `q` (Å⁻¹): d = 2π/q. `None` unless q is positive and
/// finite.
pub fn d_from_q(q: f64) -> Option<f64> {
    (q > 0.0 && q.is_finite()).then(|| 2.0 * PI / q)
}

/// q (Å⁻¹) at `two_theta` (degrees): q = 4π sin θ / λ.
pub fn q_from_two_theta(two_theta: f64, wavelength: f64) -> Option<f64> {
    if !(valid_wavelength(wavelength) && two_theta > 0.0 && two_theta <= 180.0) {
        return None;
    }
    let theta = (two_theta / 2.0).to_radians();
    Some(4.0 * PI * theta.sin() / wavelength)
}

/// 2θ (degrees) at scattering vector `q` (Å⁻¹). `None` when q > 4π/λ (unreachable).
pub fn two_theta_from_q(q: f64, wavelength: f64) -> Option<f64> {
    if !(valid_wavelength(wavelength) && q > 0.0 && q.is_finite()) {
        return None;
    }
    let sin_theta = q * wavelength / (4.0 * PI);
    (sin_theta <= 1.0).then(|| 2.0 * sin_theta.asin().to_degrees())
}

/// Converts one position from axis `from` to axis `to`.
///
/// `wavelength` (Å) is only needed when exactly one of the two axes is 2θ.
pub fn convert(
    value: f64,
    from: Axis,
    to: Axis,
    wavelength: Option<f64>,
) -> Result<f64, AxisError> {
    let domain_ok = match from {
        Axis::TwoTheta => value > 0.0 && value <= 180.0,
        Axis::DSpacing | Axis::Q => value > 0.0 && value.is_finite(),
    };
    if !domain_ok {
        return Err(AxisError::OutOfDomain {
            axis: from.label(),
            value,
        });
    }
    if from == to {
        return Ok(value);
    }
    let needs_wavelength = from == Axis::TwoTheta || to == Axis::TwoTheta;
    let wavelength = match wavelength {
        Some(w) if !valid_wavelength(w) => return Err(AxisError::InvalidWavelength(w)),
        Some(w) => w,
        None if needs_wavelength => {
            return Err(AxisError::MissingWavelength {
                from: from.label(),
                to: to.label(),
            });
        }
        None => f64::NAN, // never read: the conversion is between d and q
    };
    let converted = match (from, to) {
        (Axis::TwoTheta, Axis::DSpacing) => d_from_two_theta(value, wavelength),
        (Axis::TwoTheta, Axis::Q) => q_from_two_theta(value, wavelength),
        (Axis::DSpacing, Axis::TwoTheta) => two_theta_from_d(value, wavelength),
        (Axis::DSpacing, Axis::Q) => q_from_d(value),
        (Axis::Q, Axis::TwoTheta) => two_theta_from_q(value, wavelength),
        (Axis::Q, Axis::DSpacing) => d_from_q(value),
        _ => Some(value),
    };
    converted.ok_or(AxisError::Unreachable {
        axis: from.label(),
        value,
        wavelength,
    })
}

impl Profile {
    /// Positions of every point expressed on `axis`, in the same order as [`Profile::y`].
    ///
    /// Converting between 2θ and d reverses the direction of the axis, so the result is
    /// increasing or decreasing depending on the target. Fails if a wavelength is needed and
    /// unknown, or if a point cannot be reached at the profile's wavelength.
    pub fn positions_on(&self, axis: Axis) -> Result<Vec<f64>, AxisError> {
        self.x()
            .iter()
            .map(|&v| convert(v, self.axis(), axis, self.wavelength()))
            .collect()
    }
}

fn valid_wavelength(wavelength: f64) -> bool {
    wavelength.is_finite() && wavelength > 0.0
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;
    use proptest::prelude::*;

    /// Wavelength of the gold test corpus (Å).
    const LAMBDA: f64 = 0.3738;

    #[test]
    fn matches_pdindexer_calculated_positions_for_gold() {
        // `Calculated X` column of tests/data/pdindexer/res_pdindexer_gold.csv, a = 3.976715 Å.
        // a is printed to 1e-6 Å, which moves 2θ by at most ~5e-6° at these angles.
        let a = 3.976715;
        for (hkl_sq, expected) in [
            (3.0, 9.3385391389359),
            (4.0, 10.7872093461102),
            (8.0, 15.278120282711491),
        ] {
            let d = a / f64::sqrt(hkl_sq);
            let two_theta = two_theta_from_d(d, LAMBDA).unwrap();
            assert_relative_eq!(two_theta, expected, epsilon = 1e-5);
        }
    }

    #[test]
    fn energy_wavelength_conversion() {
        // Cu Kα1 (Hölzer et al. 1997): 8.047823 keV ↔ 1.5405929 Å.
        assert_relative_eq!(
            wavelength_from_energy(8.047823).unwrap(),
            1.5405929,
            epsilon = 1e-6
        );
        // Corpus wavelength 0.3738 Å ↔ 33.1686 keV.
        assert_relative_eq!(
            energy_from_wavelength(LAMBDA).unwrap(),
            33.1686,
            epsilon = 1e-4
        );
        assert_eq!(wavelength_from_energy(0.0), None);
        assert_eq!(energy_from_wavelength(-1.0), None);
    }

    #[test]
    fn known_values() {
        // 2θ = 60°: sin θ = 1/2, so d = λ and q = 2π/λ.
        assert_relative_eq!(
            d_from_two_theta(60.0, LAMBDA).unwrap(),
            LAMBDA,
            epsilon = 1e-12
        );
        assert_relative_eq!(
            q_from_two_theta(60.0, LAMBDA).unwrap(),
            2.0 * PI / LAMBDA,
            epsilon = 1e-12
        );
        // Backscattering: d = λ/2 at 2θ = 180°.
        assert_relative_eq!(two_theta_from_d(LAMBDA / 2.0, LAMBDA).unwrap(), 180.0);
        assert_relative_eq!(q_from_d(2.0 * PI).unwrap(), 1.0);
    }

    #[test]
    fn rejects_invalid_inputs() {
        assert_eq!(d_from_two_theta(0.0, LAMBDA), None);
        assert_eq!(d_from_two_theta(10.0, 0.0), None);
        assert_eq!(two_theta_from_d(LAMBDA / 2.1, LAMBDA), None);
        assert_eq!(two_theta_from_q(4.0 * PI / LAMBDA * 1.01, LAMBDA), None);
        assert_eq!(q_from_d(-1.0), None);
        assert_eq!(d_from_q(f64::INFINITY), None);
    }

    #[test]
    fn convert_reports_errors() {
        assert!(matches!(
            convert(10.0, Axis::TwoTheta, Axis::DSpacing, None),
            Err(AxisError::MissingWavelength { .. })
        ));
        // d ↔ q does not need a wavelength.
        assert_relative_eq!(
            convert(2.0 * PI, Axis::DSpacing, Axis::Q, None).unwrap(),
            1.0
        );
        assert!(matches!(
            convert(0.1, Axis::DSpacing, Axis::TwoTheta, Some(LAMBDA)),
            Err(AxisError::Unreachable { .. })
        ));
        assert!(matches!(
            convert(-1.0, Axis::Q, Axis::DSpacing, None),
            Err(AxisError::OutOfDomain { .. })
        ));
        assert!(matches!(
            convert(10.0, Axis::TwoTheta, Axis::Q, Some(-1.0)),
            Err(AxisError::InvalidWavelength(_))
        ));
        assert_eq!(
            convert(12.5, Axis::TwoTheta, Axis::TwoTheta, None),
            Ok(12.5)
        );
    }

    #[test]
    fn profile_positions_on_other_axes() {
        let p = Profile::new("p", Axis::TwoTheta, vec![10.0, 20.0], vec![1.0, 2.0], None)
            .unwrap()
            .with_wavelength(LAMBDA)
            .unwrap();
        let d = p.positions_on(Axis::DSpacing).unwrap();
        assert!(d[0] > d[1], "d decreases when 2θ increases");
        assert_relative_eq!(d[0], d_from_two_theta(10.0, LAMBDA).unwrap());
        assert_eq!(p.positions_on(Axis::TwoTheta).unwrap(), p.x());

        let mut no_lambda = p.clone();
        no_lambda.set_wavelength(None).unwrap();
        assert!(no_lambda.positions_on(Axis::Q).is_err());
    }

    proptest! {
        #[test]
        fn two_theta_d_round_trip(two_theta in 0.1f64..179.9, wavelength in 0.1f64..2.5) {
            let d = d_from_two_theta(two_theta, wavelength).unwrap();
            let back = two_theta_from_d(d, wavelength).unwrap();
            prop_assert!((back - two_theta).abs() < 1e-9 * two_theta.max(1.0));
        }

        #[test]
        fn two_theta_q_round_trip(two_theta in 0.1f64..179.9, wavelength in 0.1f64..2.5) {
            let q = q_from_two_theta(two_theta, wavelength).unwrap();
            let back = two_theta_from_q(q, wavelength).unwrap();
            prop_assert!((back - two_theta).abs() < 1e-9 * two_theta.max(1.0));
        }

        #[test]
        fn d_q_round_trip(d in 0.01f64..1.0e4) {
            let back = d_from_q(q_from_d(d).unwrap()).unwrap();
            prop_assert!((back - d).abs() <= 1e-12 * d);
        }

        #[test]
        fn convert_is_consistent_through_every_path(
            two_theta in 0.5f64..170.0, wavelength in 0.1f64..2.5
        ) {
            let w = Some(wavelength);
            let q_direct = convert(two_theta, Axis::TwoTheta, Axis::Q, w).unwrap();
            let d = convert(two_theta, Axis::TwoTheta, Axis::DSpacing, w).unwrap();
            let q_via_d = convert(d, Axis::DSpacing, Axis::Q, w).unwrap();
            prop_assert!((q_direct - q_via_d).abs() <= 1e-12 * q_direct);
        }
    }
}
