//! Validated unit cell: volume and d-spacings.

use phasesmith_crystallography as ps;

use crate::constraints::CellParameter;
use crate::error::CrystError;

/// Miller indices.
pub type Hkl = [i32; 3];

/// A validated unit cell, lengths in Å and angles in degrees.
///
/// The parameters are checked on construction (finite, positive lengths, angles strictly between
/// 0° and 180°, positive volume), so the volume and d-spacings are always defined.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UnitCell {
    parameters: [f64; 6],
    geometry: ps::CellGeometry,
}

impl UnitCell {
    /// Build a cell from a, b, c (Å) and α, β, γ (degrees).
    ///
    /// # Errors
    /// [`CrystError::InvalidCell`] when the parameters do not define a cell.
    pub fn new(
        a: f64,
        b: f64,
        c: f64,
        alpha: f64,
        beta: f64,
        gamma: f64,
    ) -> Result<Self, CrystError> {
        Self::from_parameters([a, b, c, alpha, beta, gamma])
    }

    /// Build a cell from its parameters in the order a, b, c, α, β, γ.
    ///
    /// # Errors
    /// [`CrystError::InvalidCell`] when the parameters do not define a cell.
    pub fn from_parameters(parameters: [f64; 6]) -> Result<Self, CrystError> {
        let [a, b, c, alpha, beta, gamma] = parameters;
        let geometry = ps::UnitCell {
            a_angstrom: a,
            b_angstrom: b,
            c_angstrom: c,
            alpha_deg: alpha,
            beta_deg: beta,
            gamma_deg: gamma,
        }
        .geometry()
        .map_err(|error| CrystError::InvalidCell(error.to_string()))?;
        Ok(Self {
            parameters,
            geometry,
        })
    }

    /// Cubic cell of edge `a`.
    ///
    /// # Errors
    /// [`CrystError::InvalidCell`] when `a` is not a positive finite length.
    pub fn cubic(a: f64) -> Result<Self, CrystError> {
        Self::new(a, a, a, 90.0, 90.0, 90.0)
    }

    /// Hexagonal cell (a = b, γ = 120°).
    ///
    /// # Errors
    /// [`CrystError::InvalidCell`] when a length is not positive and finite.
    pub fn hexagonal(a: f64, c: f64) -> Result<Self, CrystError> {
        Self::new(a, a, c, 90.0, 90.0, 120.0)
    }

    /// Parameters in the order a, b, c, α, β, γ.
    #[must_use]
    pub fn parameters(&self) -> [f64; 6] {
        self.parameters
    }

    /// Value of one parameter (Å or degrees).
    #[must_use]
    pub fn get(&self, parameter: CellParameter) -> f64 {
        self.parameters[parameter.index()]
    }

    /// Edge a (Å).
    #[must_use]
    pub fn a(&self) -> f64 {
        self.parameters[0]
    }

    /// Edge b (Å).
    #[must_use]
    pub fn b(&self) -> f64 {
        self.parameters[1]
    }

    /// Edge c (Å).
    #[must_use]
    pub fn c(&self) -> f64 {
        self.parameters[2]
    }

    /// Angle α between b and c (degrees).
    #[must_use]
    pub fn alpha(&self) -> f64 {
        self.parameters[3]
    }

    /// Angle β between a and c (degrees).
    #[must_use]
    pub fn beta(&self) -> f64 {
        self.parameters[4]
    }

    /// Angle γ between a and b (degrees).
    #[must_use]
    pub fn gamma(&self) -> f64 {
        self.parameters[5]
    }

    /// Same cell with every length multiplied by `factor` (angles kept): an isotropic
    /// dilatation, which multiplies every d-spacing by `factor` and the volume by `factor`³.
    ///
    /// # Errors
    /// [`CrystError::InvalidCell`] unless `factor` is positive and finite.
    pub fn scaled(&self, factor: f64) -> Result<Self, CrystError> {
        let mut parameters = self.parameters;
        for length in &mut parameters[..3] {
            *length *= factor;
        }
        Self::from_parameters(parameters)
    }

    /// Cell volume (Å³).
    #[must_use]
    pub fn volume(&self) -> f64 {
        self.geometry.volume_angstrom3
    }

    /// Interplanar spacing d(hkl) in Å.
    ///
    /// # Errors
    /// [`CrystError::ZeroReflection`] for hkl = (0, 0, 0).
    pub fn d_spacing(&self, hkl: Hkl) -> Result<f64, CrystError> {
        self.geometry
            .d_spacing_and_derivatives(hkl)
            .map(|(d, _)| d)
            .map_err(|_| CrystError::ZeroReflection)
    }

    /// d(hkl) in Å and its derivatives with respect to a, b, c (Å/Å) and α, β, γ (Å per
    /// degree), for the cell refinement.
    ///
    /// # Errors
    /// [`CrystError::ZeroReflection`] for hkl = (0, 0, 0).
    pub fn d_spacing_and_derivatives(&self, hkl: Hkl) -> Result<(f64, [f64; 6]), CrystError> {
        self.geometry
            .d_spacing_and_derivatives(hkl)
            .map_err(|_| CrystError::ZeroReflection)
    }

    /// The same cell in PhaseSmith's representation.
    pub(crate) fn to_backend(self) -> ps::UnitCell {
        let [a, b, c, alpha, beta, gamma] = self.parameters;
        ps::UnitCell {
            a_angstrom: a,
            b_angstrom: b,
            c_angstrom: c,
            alpha_deg: alpha,
            beta_deg: beta,
            gamma_deg: gamma,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;
    use pressfit_core::axis::two_theta_from_d;

    /// PDIndexer refined gold cell and wavelength (`tests/data/REFERENCE.md`).
    const AU_A: f64 = 3.976715;
    const LAMBDA: f64 = 0.3738;

    #[test]
    fn gold_positions_match_pdindexer() {
        // "Calculated X" column of res_pdindexer_gold.csv; a is rounded to 1e-6 Å in the CSV
        // header, hence the 1e-5° tolerance (as in pressfit-core's axis tests).
        let expected = [
            ([1, 1, 1], 9.3385391389359),
            ([2, 0, 0], 10.7872093461102),
            ([2, 2, 0], 15.278120282711491),
            ([3, 1, 1], 17.935291356862272),
            ([2, 2, 2], 18.739829796165807),
            ([4, 0, 0], 21.671522852283502),
            ([3, 3, 1], 23.64285596578482),
            ([4, 2, 0], 24.266282776191908),
            ([4, 2, 2], 26.623010272350292),
            ([5, 1, 1], 28.270523752853148),
            ([3, 3, 3], 28.270523752853148),
        ];
        let cell = UnitCell::cubic(AU_A).unwrap();
        for (hkl, two_theta) in expected {
            let d = cell.d_spacing(hkl).unwrap();
            assert_relative_eq!(
                two_theta_from_d(d, LAMBDA).unwrap(),
                two_theta,
                epsilon = 1e-5
            );
        }
        assert_relative_eq!(cell.volume(), AU_A.powi(3), max_relative = 1e-12);
    }

    #[test]
    fn hexagonal_d_spacing_and_volume() {
        // Re: 1/d² = 4/3 (h² + hk + k²)/a² + l²/c², V = √3/2 a² c.
        let (a, c) = (2.761, 4.456);
        let cell = UnitCell::hexagonal(a, c).unwrap();
        for [h, k, l] in [
            [1, 0, 0],
            [0, 0, 2],
            [1, 0, 1],
            [1, 1, 0],
            [1, 0, 3],
            [2, 1, 1],
        ] {
            let (h, k, l) = (f64::from(h), f64::from(k), f64::from(l));
            let inverse_d2 = 4.0 / 3.0 * (h * h + h * k + k * k) / (a * a) + l * l / (c * c);
            let hkl = [h as i32, k as i32, l as i32];
            assert_relative_eq!(
                cell.d_spacing(hkl).unwrap(),
                inverse_d2.sqrt().recip(),
                max_relative = 1e-12
            );
        }
        assert_relative_eq!(
            cell.volume(),
            3f64.sqrt() / 2.0 * a * a * c,
            max_relative = 1e-12
        );
    }

    #[test]
    fn monoclinic_d_spacing_and_volume() {
        // Unique axis b: 1/d² = [h²/a² + k² sin²β/b² + l²/c² − 2hl cosβ/(ac)] / sin²β.
        let (a, b, c, beta) = (5.1, 6.2, 7.3, 103.5_f64);
        let cell = UnitCell::new(a, b, c, 90.0, beta, 90.0).unwrap();
        let (sin, cos) = (beta.to_radians().sin(), beta.to_radians().cos());
        for [h, k, l] in [
            [1, 0, 0],
            [1, 0, 1],
            [1, 0, -1],
            [0, 1, 0],
            [2, 1, -3],
            [1, 2, 3],
        ] {
            let (hf, kf, lf) = (f64::from(h), f64::from(k), f64::from(l));
            let inverse_d2 =
                (hf * hf / (a * a) + kf * kf * sin * sin / (b * b) + lf * lf / (c * c)
                    - 2.0 * hf * lf * cos / (a * c))
                    / (sin * sin);
            assert_relative_eq!(
                cell.d_spacing([h, k, l]).unwrap(),
                inverse_d2.sqrt().recip(),
                max_relative = 1e-12
            );
        }
        assert_relative_eq!(cell.volume(), a * b * c * sin, max_relative = 1e-12);
    }

    #[test]
    fn triclinic_volume() {
        // V = abc √(1 − cos²α − cos²β − cos²γ + 2 cosα cosβ cosγ).
        let (a, b, c) = (4.1, 5.2, 6.3);
        let (alpha, beta, gamma) = (81.0_f64, 95.5_f64, 103.2_f64);
        let (ca, cb, cg) = (
            alpha.to_radians().cos(),
            beta.to_radians().cos(),
            gamma.to_radians().cos(),
        );
        let expected = a * b * c * (1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg).sqrt();
        let cell = UnitCell::new(a, b, c, alpha, beta, gamma).unwrap();
        assert_relative_eq!(cell.volume(), expected, max_relative = 1e-12);
        assert_eq!(cell.parameters(), [a, b, c, alpha, beta, gamma]);
        assert_eq!(cell.get(CellParameter::Gamma), gamma);
    }

    #[test]
    fn isotropic_scaling() {
        let cell = UnitCell::new(5.1, 6.2, 7.3, 90.0, 103.5, 90.0).unwrap();
        let scaled = cell.scaled(0.98).unwrap();
        assert_relative_eq!(
            scaled.volume(),
            cell.volume() * 0.98f64.powi(3),
            max_relative = 1e-12
        );
        assert_relative_eq!(
            scaled.d_spacing([1, 2, -3]).unwrap(),
            0.98 * cell.d_spacing([1, 2, -3]).unwrap(),
            max_relative = 1e-12
        );
        assert_eq!(scaled.beta(), 103.5);
        assert!(cell.scaled(0.0).is_err());
    }

    #[test]
    fn invalid_cells_are_rejected() {
        assert!(matches!(
            UnitCell::cubic(0.0),
            Err(CrystError::InvalidCell(_))
        ));
        assert!(matches!(
            UnitCell::cubic(f64::NAN),
            Err(CrystError::InvalidCell(_))
        ));
        assert!(matches!(
            UnitCell::new(4.0, 4.0, 4.0, 90.0, 180.0, 90.0),
            Err(CrystError::InvalidCell(_))
        ));
        // Angles that cannot close a cell: α + β < γ.
        assert!(matches!(
            UnitCell::new(4.0, 4.0, 4.0, 30.0, 30.0, 120.0),
            Err(CrystError::InvalidCell(_))
        ));
        let cell = UnitCell::cubic(4.0).unwrap();
        assert_eq!(cell.d_spacing([0, 0, 0]), Err(CrystError::ZeroReflection));
    }
}
