//! Relative X-ray intensities of the lines of a powder pattern.
//!
//! For each line, I ∝ Σ m·|F(hkl)|² × angular factors, the sum running over the families of the
//! line (511 + 333):
//! - F(hkl) is the structure factor of the conventional cell, computed by PhaseSmith from the
//!   atomic sites expanded by the space group, with Waasmaier–Kirfel X-ray form factors f₀(s),
//!   s = sin θ/λ = 1/(2d), and an isotropic Debye–Waller factor exp(−8π²·U·s²) per site;
//! - m is the multiplicity of the family;
//! - the Lorentz factor of a powder ring, 1/(sin²θ·cos θ), when the wavelength is known;
//! - optionally the polarisation factor (1 + cos²2θ)/2, which is the azimuthal average for a
//!   full ring whatever the polarisation of the beam. It is off by default: pyFAI and Dioptas
//!   usually correct it during the integration.
//!
//! Intensities are relative: the strongest line is 100. Anomalous dispersion (f′, f″),
//! absorption and preferred orientation are not modelled: these intensities help to recognise
//! a phase and to place its lines, they are not refined.

use std::f64::consts::PI;

use phasesmith_crystallography::scattering::PreparedXrayScattering;
use phasesmith_crystallography::structure_factor::{
    StructureFactorBatchError, StructureFactorBatchView, calculate_structure_factor_values,
};
use phasesmith_crystallography::symmetry as ps;

use crate::cell::{Hkl, UnitCell};
use crate::error::CrystError;
use crate::reflections::ReflectionLine;
use crate::space_group::SpaceGroup;

/// Periodic tolerance (fractional) under which two symmetry images of a site are the same atom.
/// CIF coordinates are often rounded to 4 decimals (0.3333 for 1/3): 1e-3 merges those images.
const COORDINATE_TOLERANCE: f64 = 1e-3;

/// Largest s = 1/(2d) covered by the Waasmaier–Kirfel form factors (Å⁻¹): d ≥ 0.083 Å.
const MAX_S: f64 = 6.0;

/// One crystallographic site of the asymmetric unit.
#[derive(Debug, Clone, PartialEq)]
pub struct AtomSite {
    /// Site label, e.g. "Au1".
    pub label: String,
    /// Chemical species as in a CIF `_atom_site_type_symbol`: "Au", "O2-", "Na+", "Fe3+".
    pub species: String,
    /// Fractional coordinates x, y, z.
    pub position: [f64; 3],
    /// Occupancy, 0 to 1.
    pub occupancy: f64,
    /// Isotropic displacement parameter U (Å²); B = 8π²U.
    pub u_iso: f64,
    /// Anisotropic displacement tensor U (Å², CIF convention, order 11 22 33 23 13 12). When
    /// present it replaces `u_iso`.
    pub u_aniso: Option<[f64; 6]>,
}

impl AtomSite {
    /// Fully occupied site without thermal displacement.
    #[must_use]
    pub fn new(label: &str, species: &str, position: [f64; 3]) -> Self {
        Self {
            label: label.to_owned(),
            species: species.to_owned(),
            position,
            occupancy: 1.0,
            u_iso: 0.0,
            u_aniso: None,
        }
    }

    /// Same site with this occupancy.
    #[must_use]
    pub fn with_occupancy(mut self, occupancy: f64) -> Self {
        self.occupancy = occupancy;
        self
    }

    /// Same site with this isotropic U (Å²).
    #[must_use]
    pub fn with_u_iso(mut self, u_iso: f64) -> Self {
        self.u_iso = u_iso;
        self
    }

    /// Same site with this isotropic B (Å²), converted to U = B/(8π²).
    #[must_use]
    pub fn with_b_iso(self, b_iso: f64) -> Self {
        self.with_u_iso(b_iso / (8.0 * PI * PI))
    }
}

/// Options of the intensity calculation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct IntensityOptions {
    /// Apply the polarisation factor (1 + cos²2θ)/2. Off by default: usually corrected by the
    /// integration software.
    pub polarisation: bool,
}

/// Intensity calculator for one structure (space group + sites), reusable for any cell.
#[derive(Debug, Clone)]
pub struct IntensityCalculator {
    group: ps::SpaceGroup,
    group_name: String,
    scattering: PreparedXrayScattering,
    positions: Vec<[f64; 3]>,
    occupancies: Vec<f64>,
    u_iso: Vec<f64>,
    anisotropic: Vec<bool>,
    u_aniso: Vec<[f64; 6]>,
    warnings: Vec<String>,
}

impl IntensityCalculator {
    /// Prepare the calculation: check the sites and resolve their form factors.
    ///
    /// A charged species missing from the table ("Ti2-") falls back to the neutral atom, with a
    /// warning (see [`Self::warnings`]).
    ///
    /// # Errors
    /// [`CrystError::NoAtoms`] without sites; [`CrystError::InvalidSite`] for a non-finite
    /// coordinate, an occupancy outside 0 to 1 or a negative U; [`CrystError::UnknownSpecies`]
    /// for an unknown element.
    pub fn new(group: &SpaceGroup, sites: &[AtomSite]) -> Result<Self, CrystError> {
        if sites.is_empty() {
            return Err(CrystError::NoAtoms);
        }
        let mut keys = Vec::with_capacity(sites.len());
        let mut warnings = Vec::new();
        for site in sites {
            let invalid = |message: &str| {
                Err(CrystError::InvalidSite {
                    label: site.label.clone(),
                    message: message.to_owned(),
                })
            };
            if site.position.iter().any(|x| !x.is_finite()) {
                return invalid("coordinates must be finite");
            }
            if !(0.0..=1.0).contains(&site.occupancy) {
                return invalid("occupancy must be between 0 and 1");
            }
            if !(site.u_iso.is_finite() && site.u_iso >= 0.0) {
                return invalid("U must be positive or zero");
            }
            if site
                .u_aniso
                .is_some_and(|u| u.iter().any(|value| !value.is_finite()))
            {
                return invalid("anisotropic U must be finite");
            }
            let (key, fallback) = species_key(&site.species)
                .ok_or_else(|| CrystError::UnknownSpecies(site.species.clone()))?;
            if fallback {
                warnings.push(format!(
                    "{}: no form factor for {}, neutral {key} used",
                    site.label, site.species
                ));
            }
            keys.push(key);
        }
        let scattering = PreparedXrayScattering::new(keys.iter().map(String::as_str))
            .map_err(|error| CrystError::Backend(error.to_string()))?;
        Ok(Self {
            group: group.backend().clone(),
            group_name: group.name(),
            scattering,
            positions: sites.iter().map(|site| site.position).collect(),
            occupancies: sites.iter().map(|site| site.occupancy).collect(),
            u_iso: sites.iter().map(|site| site.u_iso).collect(),
            anisotropic: sites.iter().map(|site| site.u_aniso.is_some()).collect(),
            u_aniso: sites
                .iter()
                .map(|site| site.u_aniso.unwrap_or_default())
                .collect(),
            warnings,
        })
    }

    /// Notes about the preparation, e.g. a charged species replaced by the neutral atom.
    #[must_use]
    pub fn warnings(&self) -> &[String] {
        &self.warnings
    }

    /// |F(hkl)|² (electrons²) of the conventional cell, Debye–Waller factor included.
    ///
    /// # Errors
    /// [`CrystError::CellSymmetryMismatch`] if the cell breaks the symmetry;
    /// [`CrystError::InvalidRange`] if a d-spacing is below the range of the form factors.
    pub fn structure_factors_squared(
        &self,
        cell: &UnitCell,
        hkls: &[Hkl],
    ) -> Result<Vec<f64>, CrystError> {
        let multiplicities = vec![1; hkls.len()];
        Ok(self.evaluate(cell, hkls, &multiplicities, None)?.f_squared)
    }

    /// Relative intensity of each line (strongest = 100), in the order of `lines`.
    ///
    /// Without a wavelength (profile known only in d), the Lorentz and polarisation factors are
    /// left out.
    ///
    /// # Errors
    /// [`CrystError::CellSymmetryMismatch`] if the cell breaks the symmetry;
    /// [`CrystError::InvalidRange`] if a line is out of reach at this wavelength or below the
    /// range of the form factors.
    pub fn line_intensities(
        &self,
        cell: &UnitCell,
        lines: &[ReflectionLine],
        wavelength: Option<f64>,
        options: IntensityOptions,
    ) -> Result<Vec<f64>, CrystError> {
        let mut hkls = Vec::new();
        let mut multiplicities = Vec::new();
        let mut owner = Vec::new();
        let mut corrections = Vec::new();
        for (index, line) in lines.iter().enumerate() {
            let correction = match wavelength {
                Some(wavelength) => {
                    let two_theta = line.two_theta(wavelength).ok_or_else(|| {
                        CrystError::InvalidRange(format!(
                            "{} is out of reach at λ = {wavelength} Å",
                            line.label()
                        ))
                    })?;
                    angular_factor(two_theta, options)
                }
                None => 1.0,
            };
            for reflection in &line.reflections {
                hkls.push(reflection.hkl);
                multiplicities.push(reflection.multiplicity);
                owner.push(index);
                corrections.push(correction);
            }
        }
        let values = self.evaluate(cell, &hkls, &multiplicities, Some(&corrections))?;
        let mut intensities = vec![0.0; lines.len()];
        for (value, &index) in values.intensity.iter().zip(&owner) {
            intensities[index] += value;
        }
        let strongest = intensities.iter().copied().fold(0.0, f64::max);
        if strongest > 0.0 {
            for intensity in &mut intensities {
                *intensity *= 100.0 / strongest;
            }
        }
        Ok(intensities)
    }

    fn evaluate(
        &self,
        cell: &UnitCell,
        hkls: &[Hkl],
        multiplicities: &[usize],
        corrections: Option<&[f64]>,
    ) -> Result<phasesmith_crystallography::structure_factor::StructureFactorValues, CrystError>
    {
        let mut s_values = Vec::with_capacity(hkls.len());
        for &hkl in hkls {
            let s = 0.5 / cell.d_spacing(hkl)?;
            if s > MAX_S {
                return Err(CrystError::InvalidRange(format!(
                    "d = {:.4} Å is below the range of the X-ray form factors (0.083 Å)",
                    0.5 / s
                )));
            }
            s_values.push(s);
        }
        let amplitudes = self
            .scattering
            .evaluate(&s_values)
            .map_err(|error| CrystError::Backend(error.to_string()))?;
        let ones = vec![1.0; hkls.len()];
        let zeros = vec![0.0; hkls.len()];
        calculate_structure_factor_values(
            cell.to_backend(),
            &self.group,
            StructureFactorBatchView {
                hkl: hkls,
                multiplicity: multiplicities,
                fractional_xyz: &self.positions,
                occupancy: &self.occupancies,
                u_iso_angstrom2: &self.u_iso,
                anisotropic_mask: &self.anisotropic,
                u_aniso_cif_angstrom2: &self.u_aniso,
                scattering_real: &amplitudes.real,
                scattering_imag: &amplitudes.imag,
                d_scattering_real_d_s: &amplitudes.d_real_d_s,
                d_scattering_imag_d_s: &amplitudes.d_imag_d_s,
                correction: corrections.unwrap_or(&ones),
                d_correction_d_q_squared: &zeros,
                scale: 1.0,
                coordinate_tolerance: COORDINATE_TOLERANCE,
            },
        )
        .map_err(|error| match error {
            StructureFactorBatchError::CellSymmetryMismatch => {
                CrystError::CellSymmetryMismatch(self.group_name.clone())
            }
            other => CrystError::Backend(other.to_string()),
        })
    }
}

/// Lorentz factor of a powder ring, times the polarisation factor if requested.
fn angular_factor(two_theta: f64, options: IntensityOptions) -> f64 {
    let theta = (two_theta / 2.0).to_radians();
    let lorentz = 1.0 / (theta.sin().powi(2) * theta.cos());
    if options.polarisation {
        let cos_2theta = two_theta.to_radians().cos();
        lorentz * (1.0 + cos_2theta * cos_2theta) / 2.0
    } else {
        lorentz
    }
}

/// Table key of a species ("Na+" → "Na1+", "O2-", "Fe+3" → "Fe3+", "AU" → "Au"), and whether
/// the neutral atom had to replace a charged species missing from the table. `None` for an
/// unknown element.
fn species_key(species: &str) -> Option<(String, bool)> {
    let species = species.trim();
    let letters: String = species
        .chars()
        .take_while(char::is_ascii_alphabetic)
        .take(2)
        .collect();
    let rest = &species[letters.len()..];
    let mut element = String::new();
    for (position, letter) in letters.chars().enumerate() {
        if position == 0 {
            element.push(letter.to_ascii_uppercase());
        } else {
            element.push(letter.to_ascii_lowercase());
        }
    }
    // One-letter elements followed by a letter (e.g. a label "O1a" used as type): try the
    // two-letter symbol first, then the first letter alone.
    let mut elements = vec![element.clone()];
    if element.len() == 2 {
        elements.push(element[..1].to_owned());
    }
    let digits: String = rest.chars().filter(char::is_ascii_digit).collect();
    let sign = rest.chars().find(|c| *c == '+' || *c == '-');
    for element in elements {
        if !is_known(&element) {
            continue;
        }
        let Some(sign) = sign else {
            return Some((element, false));
        };
        let charge = if digits.is_empty() { "1" } else { &digits };
        let ion = format!("{element}{charge}{sign}");
        return Some(if is_known(&ion) {
            (ion, false)
        } else {
            (element, true)
        });
    }
    None
}

fn is_known(key: &str) -> bool {
    phasesmith_crystallography::scattering::xray_species_metadata(key).is_some()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reflections::{ReflectionGenerator, ReflectionRange};
    use approx::assert_relative_eq;

    fn pattern(
        symbol: &str,
        cell: UnitCell,
        sites: &[AtomSite],
        range: ReflectionRange,
        wavelength: Option<f64>,
        options: IntensityOptions,
    ) -> Vec<(String, f64)> {
        let group = SpaceGroup::from_symbol(symbol).unwrap();
        let lines = ReflectionGenerator::new(&group)
            .unwrap()
            .generate(&cell, range)
            .unwrap();
        let intensities = IntensityCalculator::new(&group, sites)
            .unwrap()
            .line_intensities(&cell, &lines, wavelength, options)
            .unwrap();
        lines
            .iter()
            .map(ReflectionLine::label)
            .zip(intensities)
            .collect()
    }

    fn form_factor(species: &str, d: f64) -> f64 {
        PreparedXrayScattering::new([species])
            .unwrap()
            .evaluate(&[0.5 / d])
            .unwrap()
            .real[0]
    }

    #[test]
    fn form_factors_at_zero_angle_count_electrons() {
        // The Waasmaier–Kirfel fits reproduce Z − charge within a few hundredths of an electron.
        let at_zero = |species: &str| {
            PreparedXrayScattering::new([species])
                .unwrap()
                .evaluate(&[0.0])
                .unwrap()
                .real[0]
        };
        assert_relative_eq!(at_zero("Au"), 79.0, epsilon = 0.05);
        assert_relative_eq!(at_zero("Na1+"), 10.0, epsilon = 0.05);
        assert_relative_eq!(at_zero("Cl1-"), 18.0, epsilon = 0.05);
    }

    #[test]
    fn rock_salt_structure_factors() {
        // NaCl: F(111) = 4 (f_Na − f_Cl), F(200) = 4 (f_Na + f_Cl).
        let a = 5.64;
        let cell = UnitCell::cubic(a).unwrap();
        let group = SpaceGroup::from_symbol("Fm-3m").unwrap();
        let sites = [
            AtomSite::new("Na", "Na+", [0.0, 0.0, 0.0]),
            AtomSite::new("Cl", "Cl-", [0.5, 0.5, 0.5]),
        ];
        let calculator = IntensityCalculator::new(&group, &sites).unwrap();
        assert!(calculator.warnings().is_empty());
        let f_squared = calculator
            .structure_factors_squared(&cell, &[[1, 1, 1], [2, 0, 0]])
            .unwrap();
        let d111 = a / 3f64.sqrt();
        let d200 = a / 2.0;
        let f111 = 4.0 * (form_factor("Na1+", d111) - form_factor("Cl1-", d111));
        let f200 = 4.0 * (form_factor("Na1+", d200) + form_factor("Cl1-", d200));
        assert_relative_eq!(f_squared[0], f111 * f111, max_relative = 1e-10);
        assert_relative_eq!(f_squared[1], f200 * f200, max_relative = 1e-10);
    }

    #[test]
    fn gold_intensities_follow_the_formula() {
        // Au: F = 4 f_Au for every allowed line, so I ∝ m f² L with L = 1/(sin²θ cosθ).
        let wavelength = 0.3738;
        let cell = UnitCell::cubic(3.976715).unwrap();
        let group = SpaceGroup::from_symbol("Fm-3m").unwrap();
        let lines = ReflectionGenerator::new(&group)
            .unwrap()
            .generate(
                &cell,
                ReflectionRange::TwoTheta {
                    min: 1.0,
                    max: 28.5,
                    wavelength,
                },
            )
            .unwrap();
        let calculator =
            IntensityCalculator::new(&group, &[AtomSite::new("Au1", "Au", [0.0; 3])]).unwrap();
        for options in [
            IntensityOptions::default(),
            IntensityOptions { polarisation: true },
        ] {
            let computed = calculator
                .line_intensities(&cell, &lines, Some(wavelength), options)
                .unwrap();
            let expected: Vec<f64> = lines
                .iter()
                .map(|line| {
                    let f = 4.0 * form_factor("Au", line.d_spacing);
                    line.multiplicity() as f64
                        * f
                        * f
                        * angular_factor(line.two_theta(wavelength).unwrap(), options)
                })
                .collect();
            let strongest = expected.iter().copied().fold(0.0, f64::max);
            for (value, reference) in computed.iter().zip(&expected) {
                assert_relative_eq!(*value, 100.0 * reference / strongest, max_relative = 1e-10);
            }
            assert_relative_eq!(computed[0], 100.0); // 111 strongest
        }
    }

    #[test]
    fn gold_matches_the_nbs_reference_pattern() {
        // Swanson & Tatge, NBS Circular 539 vol. 1 (1953), ICDD 04-0784: Au, Cu Kα1, measured
        // relative intensities 100, 52, 32, 36, 12, 6. Laboratory beam, so polarisation on;
        // B = 0.6 Å² is a typical room-temperature value for gold. Measured intensities carry
        // a few units of error, hence the tolerance.
        let found = pattern(
            "Fm-3m",
            UnitCell::cubic(4.0786).unwrap(),
            &[AtomSite::new("Au1", "Au", [0.0; 3]).with_b_iso(0.6)],
            ReflectionRange::TwoTheta {
                min: 10.0,
                max: 100.0,
                wavelength: 1.5406,
            },
            Some(1.5406),
            IntensityOptions { polarisation: true },
        );
        let reference = [
            ("111", 100.0),
            ("200", 52.0),
            ("220", 32.0),
            ("311", 36.0),
            ("222", 12.0),
            ("400", 6.0),
        ];
        for ((label, value), (expected_label, expected)) in found.iter().zip(reference) {
            assert_eq!(label, expected_label);
            assert!(
                (value - expected).abs() < 4.0,
                "{label}: {value:.1} vs {expected}"
            );
        }
    }

    #[test]
    fn debye_waller_factor() {
        // I(U) / I(0) = exp(−16π² U s²) = exp(−2 B s²), s = 1/(2d).
        let cell = UnitCell::cubic(4.0782).unwrap();
        let group = SpaceGroup::from_symbol("Fm-3m").unwrap();
        let hkls = [[1, 1, 1], [4, 2, 2]];
        let b_iso = 0.6;
        let cold = IntensityCalculator::new(&group, &[AtomSite::new("Au1", "Au", [0.0; 3])])
            .unwrap()
            .structure_factors_squared(&cell, &hkls)
            .unwrap();
        let warm = IntensityCalculator::new(
            &group,
            &[AtomSite::new("Au1", "Au", [0.0; 3]).with_b_iso(b_iso)],
        )
        .unwrap()
        .structure_factors_squared(&cell, &hkls)
        .unwrap();
        for (index, hkl) in hkls.iter().enumerate() {
            let s = 0.5 / cell.d_spacing(*hkl).unwrap();
            assert_relative_eq!(
                warm[index] / cold[index],
                (-2.0 * b_iso * s * s).exp(),
                max_relative = 1e-10
            );
        }
    }

    #[test]
    fn occupancy_scales_the_amplitude() {
        let cell = UnitCell::cubic(4.0).unwrap();
        let group = SpaceGroup::from_symbol("Fm-3m").unwrap();
        let f2 = |occupancy: f64| {
            IntensityCalculator::new(
                &group,
                &[AtomSite::new("Pt1", "Pt", [0.0; 3]).with_occupancy(occupancy)],
            )
            .unwrap()
            .structure_factors_squared(&cell, &[[1, 1, 1]])
            .unwrap()[0]
        };
        assert_relative_eq!(f2(0.5) / f2(1.0), 0.25, max_relative = 1e-12);
    }

    #[test]
    fn rounded_coordinates_are_merged_on_special_positions() {
        // Re on 2c (1/3, 2/3, 1/4) written with 4 decimals: still 2 atoms per cell, so F(002)
        // = 2 f (the 2 atoms scatter in phase) and F(001) = 0.
        let cell = UnitCell::hexagonal(2.761, 4.456).unwrap();
        let group = SpaceGroup::from_symbol("P63/mmc").unwrap();
        let calculator = IntensityCalculator::new(
            &group,
            &[AtomSite::new("Re1", "Re", [0.3333, 0.6667, 0.25])],
        )
        .unwrap();
        let f_squared = calculator
            .structure_factors_squared(&cell, &[[0, 0, 2]])
            .unwrap();
        let f = 2.0 * form_factor("Re", 4.456 / 2.0);
        assert_relative_eq!(f_squared[0], f * f, max_relative = 1e-9);
    }

    #[test]
    fn rhenium_pattern() {
        // hcp: 101 strongest; 002 and 100 weaker; 001 absent.
        let found = pattern(
            "P63/mmc",
            UnitCell::hexagonal(2.761, 4.456).unwrap(),
            &[AtomSite::new("Re1", "Re", [1.0 / 3.0, 2.0 / 3.0, 0.25])],
            ReflectionRange::TwoTheta {
                min: 1.0,
                max: 15.0,
                wavelength: 0.3738,
            },
            Some(0.3738),
            IntensityOptions::default(),
        );
        let labels: Vec<&str> = found.iter().map(|(label, _)| label.as_str()).collect();
        assert_eq!(labels[..3], ["100", "002", "101"]);
        assert_relative_eq!(found[2].1, 100.0);
        assert!(found[0].1 < 50.0 && found[1].1 < 50.0);
    }

    #[test]
    fn without_wavelength_only_structure_factors_count() {
        // NaCl on a d axis: m |F|² only; 200 strongest, 111 weak.
        let found = pattern(
            "Fm-3m",
            UnitCell::cubic(5.64).unwrap(),
            &[
                AtomSite::new("Na", "Na", [0.0; 3]),
                AtomSite::new("Cl", "Cl", [0.5; 3]),
            ],
            ReflectionRange::DSpacing {
                min: 1.5,
                max: 10.0,
            },
            None,
            IntensityOptions::default(),
        );
        assert_eq!(found[0].0, "111");
        assert_eq!(found[1].0, "200");
        assert!(found[0].1 < 5.0, "{found:?}");
        assert!(found[1].1 > 50.0, "{found:?}");
    }

    #[test]
    fn species_names_are_normalised() {
        assert_eq!(species_key("Au"), Some(("Au".to_owned(), false)));
        assert_eq!(species_key("AU"), Some(("Au".to_owned(), false)));
        assert_eq!(species_key("Na+"), Some(("Na1+".to_owned(), false)));
        assert_eq!(species_key("O2-"), Some(("O2-".to_owned(), false)));
        assert_eq!(species_key("Fe+3"), Some(("Fe3+".to_owned(), false)));
        assert_eq!(species_key("Ti2-"), Some(("Ti".to_owned(), true)));
        assert_eq!(species_key("Oa"), Some(("O".to_owned(), false)));
        assert_eq!(species_key("Xx"), None);
        assert_eq!(species_key(""), None);
    }

    #[test]
    fn bad_sites_are_reported() {
        let group = SpaceGroup::from_symbol("Fm-3m").unwrap();
        assert_eq!(
            IntensityCalculator::new(&group, &[]).err(),
            Some(CrystError::NoAtoms)
        );
        assert_eq!(
            IntensityCalculator::new(&group, &[AtomSite::new("X1", "Xx", [0.0; 3])]).err(),
            Some(CrystError::UnknownSpecies("Xx".to_owned()))
        );
        let over = AtomSite::new("Au1", "Au", [0.0; 3]).with_occupancy(1.5);
        assert!(matches!(
            IntensityCalculator::new(&group, &[over]),
            Err(CrystError::InvalidSite { .. })
        ));
        let charged =
            IntensityCalculator::new(&group, &[AtomSite::new("Ti1", "Ti2-", [0.0; 3])]).unwrap();
        assert_eq!(charged.warnings().len(), 1);
    }
}
