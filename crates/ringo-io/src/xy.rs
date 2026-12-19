//! Reader for integrated `.xy` profiles written by pyFAI and Dioptas.
//!
//! The format is plain text: comment lines start with `#`, data lines hold two or three numeric
//! columns (position, intensity, optional uncertainty) separated by spaces, tabs, commas or
//! semicolons. The reader understands:
//!
//! - the axis unit from the column-name line (`#2th_deg I`, `# 2th_deg<TAB>I`, `#d_A`, `#q_A^-1`,
//!   `#q_nm^-1`, `#2th_rad`, `#d_nm`), converted to degrees, Å or Å⁻¹;
//! - the wavelength from Dioptas (`# wavelength_m: …`), from the PONI block pyFAI writes as JSON
//!   (`"wavelength": …`) or from a generic `Wavelength: <value> [m|nm|Å]` or
//!   `lambda = <value> [m|nm|A]` line. Values in metres are converted to Å.
//!
//! Rows with a NaN or infinite position or intensity are skipped and counted. No other change is
//! made to the data.

use std::path::Path;

use ringo_core::{Axis, Profile, ProfileError};
use thiserror::Error;

/// Reasons an `.xy` file cannot be read.
#[derive(Debug, Error)]
pub enum XyError {
    /// The file could not be opened or read.
    #[error("cannot read {path}: {source}")]
    Io {
        path: String,
        #[source]
        source: std::io::Error,
    },
    /// A data line that is not two or three numbers.
    #[error("line {line}: {message}")]
    Syntax { line: usize, message: String },
    /// The header does not say which axis the first column is, and no fallback was given.
    #[error("the file does not state its axis unit (2θ, d or q)")]
    UnknownAxis,
    /// The header names an axis Ringo does not handle (e.g. a radius in mm).
    #[error("unsupported axis unit `{0}`")]
    UnsupportedUnit(String),
    /// The columns do not form a valid profile.
    #[error(transparent)]
    Profile(#[from] ProfileError),
}

/// Raw content of an `.xy` file, before it becomes a [`Profile`].
///
/// Lets the interface ask for the axis or wavelength when the header does not give them.
#[derive(Debug, Clone, PartialEq)]
pub struct XyData {
    /// Positions, already converted to degrees, Å or Å⁻¹ when the unit is known.
    pub x: Vec<f64>,
    /// Intensities as written in the file.
    pub y: Vec<f64>,
    /// Third column, when present.
    pub sigma: Option<Vec<f64>>,
    /// Axis stated in the header, if any.
    pub axis: Option<Axis>,
    /// Wavelength in Å, if the header gives it.
    pub wavelength: Option<f64>,
    /// `key: value` pairs found in the header, in file order.
    pub metadata: Vec<(String, String)>,
    /// Rows dropped because a position or intensity was NaN or infinite.
    pub skipped_rows: usize,
    /// Non-fatal remarks for the user (e.g. an unusable uncertainty column).
    pub warnings: Vec<String>,
}

impl XyData {
    /// Builds the profile, using `fallback_axis` if the header did not state one.
    ///
    /// An uncertainty column with a zero or negative value is dropped (with a warning already
    /// recorded by [`parse_xy`]); it is not used by the default fits anyway.
    pub fn into_profile(
        self,
        name: impl Into<String>,
        fallback_axis: Option<Axis>,
    ) -> Result<Profile, XyError> {
        let axis = self.axis.or(fallback_axis).ok_or(XyError::UnknownAxis)?;
        let mut profile =
            Profile::new(name, axis, self.x, self.y, self.sigma)?.with_metadata(self.metadata);
        profile.set_wavelength(self.wavelength)?;
        Ok(profile)
    }
}

/// Reads an `.xy` file into a [`Profile`] named after the file stem.
///
/// Fails with [`XyError::UnknownAxis`] when the header does not state the axis; use
/// [`read_xy_data`] to ask the user in that case.
pub fn read_xy(path: impl AsRef<Path>) -> Result<Profile, XyError> {
    let path = path.as_ref();
    let name = path
        .file_stem()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_default();
    Ok(read_xy_data(path)?
        .into_profile(name, None)?
        .with_path(path))
}

/// Reads and parses an `.xy` file without deciding on missing information.
pub fn read_xy_data(path: impl AsRef<Path>) -> Result<XyData, XyError> {
    let path = path.as_ref();
    let bytes = std::fs::read(path).map_err(|source| XyError::Io {
        path: path.display().to_string(),
        source,
    })?;
    parse_xy(&String::from_utf8_lossy(&bytes))
}

/// Parses the text of an `.xy` file.
pub fn parse_xy(text: &str) -> Result<XyData, XyError> {
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    let mut data = XyData {
        x: Vec::new(),
        y: Vec::new(),
        sigma: None,
        axis: None,
        wavelength: None,
        metadata: Vec::new(),
        skipped_rows: 0,
        warnings: Vec::new(),
    };
    let mut x_scale = 1.0;
    let mut sigma = Vec::new();
    let mut columns: Option<usize> = None;

    for (index, raw) in text.lines().enumerate() {
        let line_number = index + 1;
        let line = raw.trim();
        if line.is_empty() {
            continue;
        }
        if let Some(comment) = line.strip_prefix('#') {
            let comment = comment.trim();
            let first_token = comment.split_whitespace().next().unwrap_or("");
            if let Some((axis, scale)) = axis_unit(first_token)? {
                (data.axis, x_scale) = (Some(axis), scale);
                continue;
            }
            if let Some((key, value)) = key_value(comment) {
                let lowered = key.to_ascii_lowercase();
                if data.wavelength.is_none()
                    && (lowered.contains("wavelength") || lowered == "lambda")
                {
                    data.wavelength = wavelength_in_angstrom(&key, &value);
                }
                data.metadata.push((key, value));
            }
            continue;
        }

        let values = parse_numbers(line).map_err(|message| XyError::Syntax {
            line: line_number,
            message,
        })?;
        match (columns, values.len()) {
            (_, n) if !(2..=3).contains(&n) => {
                return Err(XyError::Syntax {
                    line: line_number,
                    message: format!("expected 2 or 3 columns, found {n}"),
                });
            }
            (Some(expected), n) if n != expected => {
                return Err(XyError::Syntax {
                    line: line_number,
                    message: format!(
                        "expected {expected} columns like the previous lines, found {n}"
                    ),
                });
            }
            (_, n) => columns = Some(n),
        }
        if !(values[0].is_finite() && values[1].is_finite()) {
            data.skipped_rows += 1;
            continue;
        }
        data.x.push(values[0] * x_scale);
        data.y.push(values[1]);
        if let Some(&s) = values.get(2) {
            sigma.push(s);
        }
    }

    if columns == Some(3) {
        if sigma.iter().all(|s| s.is_finite() && *s > 0.0) {
            data.sigma = Some(sigma);
        } else {
            data.warnings.push(
                "the uncertainty column has zero, negative or invalid values and was ignored"
                    .to_owned(),
            );
        }
    }
    if data.skipped_rows > 0 {
        data.warnings.push(format!(
            "{} rows with a NaN or infinite value were skipped",
            data.skipped_rows
        ));
    }
    Ok(data)
}

/// Recognises a column-name token, returning the axis and the factor to degrees, Å or Å⁻¹.
fn axis_unit(token: &str) -> Result<Option<(Axis, f64)>, XyError> {
    let unit = match token.to_ascii_lowercase().as_str() {
        "2th_deg" => (Axis::TwoTheta, 1.0),
        "2th_rad" => (Axis::TwoTheta, 180.0 / std::f64::consts::PI),
        "d_a" => (Axis::DSpacing, 1.0),
        "d_nm" => (Axis::DSpacing, 10.0),
        "q_a^-1" => (Axis::Q, 1.0),
        "q_nm^-1" => (Axis::Q, 0.1),
        "r_mm" | "chi_deg" | "chi_rad" | "2th_deg_iso" => {
            return Err(XyError::UnsupportedUnit(token.to_owned()));
        }
        _ => return Ok(None),
    };
    Ok(Some(unit))
}

/// Splits `key: value` (also JSON-like `"key": value,`, or `key = value`) into trimmed,
/// unquoted parts.
fn key_value(comment: &str) -> Option<(String, String)> {
    let (key, value) = comment
        .split_once(':')
        .or_else(|| comment.split_once('='))?;
    let clean = |s: &str| {
        s.trim()
            .trim_end_matches(',')
            .trim()
            .trim_matches('"')
            .to_owned()
    };
    let (key, value) = (clean(key), clean(value));
    (!key.is_empty() && !value.is_empty() && !value.starts_with('{')).then_some((key, value))
}

/// Interprets a wavelength header entry and returns it in Å.
///
/// The unit comes from the key (`wavelength_m`), a unit after the number (`m`, `nm`, `A`, `Å`),
/// or, failing both, from the magnitude: a value below 1e-6 can only be in metres.
fn wavelength_in_angstrom(key: &str, value: &str) -> Option<f64> {
    let mut parts = value.split_whitespace();
    let number: f64 = parts.next()?.parse().ok()?;
    let unit = parts.next().unwrap_or("").to_ascii_lowercase();
    let key = key.to_ascii_lowercase();
    let factor = if key.ends_with("_m") || unit == "m" {
        1e10
    } else if key.ends_with("_nm") || unit == "nm" {
        10.0
    } else if key.ends_with("_a") || matches!(unit.as_str(), "a" | "å" | "angstrom") {
        1.0
    } else if number < 1e-6 {
        1e10
    } else {
        1.0
    };
    let wavelength = number * factor;
    (wavelength.is_finite() && wavelength > 0.0).then_some(wavelength)
}

fn parse_numbers(line: &str) -> Result<Vec<f64>, String> {
    line.split(|c: char| c.is_whitespace() || c == ',' || c == ';')
        .filter(|s| !s.is_empty())
        .map(|s| {
            s.parse::<f64>()
                .map_err(|_| format!("`{s}` is not a number"))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;
    use std::path::PathBuf;

    fn corpus(name: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../../tests/data/xy")
            .join(name)
    }

    fn value<'a>(profile: &'a Profile, key: &str) -> Option<&'a str> {
        profile
            .metadata()
            .iter()
            .find(|(k, _)| k == key)
            .map(|(_, v)| v.as_str())
    }

    #[test]
    // Literals are copied verbatim from the file, digits beyond f64 precision included.
    #[allow(clippy::excessive_precision)]
    fn reads_dioptas_file() {
        let p = read_xy(corpus("gold_dioptas.xy")).unwrap();
        assert_eq!(p.name(), "gold_dioptas");
        assert_eq!(p.axis(), Axis::TwoTheta);
        assert_relative_eq!(p.wavelength().unwrap(), 0.3738, epsilon = 1e-12);
        assert_eq!(p.len(), 3913);
        assert_eq!(p.x()[0], 5.43326258221058467);
        assert_eq!(p.y()[0], -0.342573573937841047);
        assert_eq!(p.x()[3912], 29.3842884880653337);
        assert_eq!(p.sigma(), None);
        assert!(p.path().unwrap().ends_with("gold_dioptas.xy"));
    }

    #[test]
    fn reads_pyfai_two_theta_file() {
        let p = read_xy(corpus("gold_pyFAI.xy")).unwrap();
        assert_eq!(p.axis(), Axis::TwoTheta);
        assert_relative_eq!(p.wavelength().unwrap(), 0.3738, epsilon = 1e-12);
        assert_eq!(p.len(), 2000);
        assert_eq!(p.x()[0], 7.924049e-3);
        assert_eq!(p.x()[1999], 31.68827);
        assert_eq!(p.y()[1999], 473.9446);
        assert_eq!(value(&p, "detector"), Some("Eiger2CdTe_9M"));
        assert_eq!(value(&p, "Polarization factor"), Some("0.99"));
    }

    #[test]
    fn reads_pyfai_d_spacing_file() {
        let p = read_xy(corpus("gold_pyFAI_d.xy")).unwrap();
        assert_eq!(p.axis(), Axis::DSpacing);
        assert_relative_eq!(p.wavelength().unwrap(), 0.3738, epsilon = 1e-12);
        assert_eq!(p.len(), 2000);
        assert_eq!(p.x()[0], 1.347528);
        assert_eq!(p.x()[1999], 5388.764);
    }

    #[test]
    fn converts_units_and_reads_third_column() {
        let text = "# Wavelength: 0.4 A\n#q_nm^-1 I sigma\n10, 5, 1\n20, 6, 2\r\n";
        let d = parse_xy(text).unwrap();
        assert_eq!(d.axis, Some(Axis::Q));
        assert_eq!(d.wavelength, Some(0.4));
        assert_eq!(d.x, vec![1.0, 2.0]);
        assert_eq!(d.sigma, Some(vec![1.0, 2.0]));

        let d = parse_xy("#2th_rad I\n0.1 1\n0.2 2\n").unwrap();
        assert_relative_eq!(d.x[1], 0.2f64.to_degrees());
        let lambda = parse_xy("# lambda = 0.3738 A\n# 2th_deg  I\n5 1\n6 2\n").unwrap();
        assert_relative_eq!(lambda.wavelength.unwrap(), 0.3738);
        assert_eq!(lambda.axis, Some(Axis::TwoTheta));
        let d = parse_xy("# wavelength_nm: 0.05\n#d_nm I\n0.3 1\n0.4 2\n").unwrap();
        assert_relative_eq!(d.wavelength.unwrap(), 0.5);
        assert_relative_eq!(d.x[0], 3.0);
    }

    #[test]
    fn skips_non_finite_rows_and_bad_sigma() {
        let d = parse_xy("#2th_deg I s\n1 nan 1\n2 3 0\n3 4 1\n").unwrap();
        assert_eq!(d.skipped_rows, 1);
        assert_eq!(d.x, vec![2.0, 3.0]);
        assert_eq!(d.sigma, None);
        assert_eq!(d.warnings.len(), 2);
    }

    #[test]
    fn missing_axis_needs_a_fallback() {
        let d = parse_xy("1 2\n3 4\n").unwrap();
        assert!(matches!(
            d.clone().into_profile("p", None),
            Err(XyError::UnknownAxis)
        ));
        let p = d.into_profile("p", Some(Axis::DSpacing)).unwrap();
        assert_eq!(p.axis(), Axis::DSpacing);
        assert_eq!(p.wavelength(), None);
    }

    #[test]
    fn reports_syntax_errors_with_line_numbers() {
        let err = parse_xy("#2th_deg I\n1 2\n3 x\n").unwrap_err();
        assert!(matches!(err, XyError::Syntax { line: 3, .. }), "{err}");
        let err = parse_xy("1 2\n3 4 5\n").unwrap_err();
        assert!(matches!(err, XyError::Syntax { line: 2, .. }), "{err}");
        let err = parse_xy("1 2 3 4\n").unwrap_err();
        assert!(matches!(err, XyError::Syntax { line: 1, .. }), "{err}");
        assert!(matches!(
            parse_xy("#r_mm I\n1 2\n"),
            Err(XyError::UnsupportedUnit(_))
        ));
        assert!(matches!(
            read_xy(corpus("missing.xy")),
            Err(XyError::Io { .. })
        ));
    }
}
