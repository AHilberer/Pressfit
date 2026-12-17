//! CSV export of tables and profiles.
//!
//! Fields are comma-separated and quoted only when needed (RFC 4180). Numbers are written with
//! Rust's shortest round-trip representation, so reading them back gives the exact same `f64`.

use std::io::{self, Write};

use pressfit_core::{Axis, AxisError, Profile};
use thiserror::Error;

/// Reasons an export fails.
#[derive(Debug, Error)]
pub enum CsvError {
    /// Writing to the destination failed.
    #[error("cannot write CSV: {0}")]
    Io(#[from] io::Error),
    /// The profile cannot be expressed on the requested axis.
    #[error(transparent)]
    Axis(#[from] AxisError),
}

/// Writes a header line then one line per row.
pub fn write_csv<W, R, F>(mut out: W, header: &[&str], rows: R) -> io::Result<()>
where
    W: Write,
    R: IntoIterator,
    R::Item: IntoIterator<Item = F>,
    F: AsRef<str>,
{
    write_record(&mut out, header.iter())?;
    for row in rows {
        write_record(&mut out, row.into_iter())?;
    }
    out.flush()
}

/// Exports a profile with its positions on `axis`, its intensities and, when present, its
/// uncertainties.
pub fn write_profile_csv<W: Write>(out: W, profile: &Profile, axis: Axis) -> Result<(), CsvError> {
    let positions = profile.positions_on(axis)?;
    let mut header = vec![axis.label(), "intensity"];
    if profile.sigma().is_some() {
        header.push("sigma");
    }
    let rows = (0..profile.len()).map(|i| {
        let mut row = vec![positions[i].to_string(), profile.y()[i].to_string()];
        if let Some(sigma) = profile.sigma() {
            row.push(sigma[i].to_string());
        }
        row
    });
    write_csv(out, &header, rows)?;
    Ok(())
}

fn write_record<W: Write, F: AsRef<str>>(
    out: &mut W,
    fields: impl Iterator<Item = F>,
) -> io::Result<()> {
    for (i, field) in fields.enumerate() {
        if i > 0 {
            out.write_all(b",")?;
        }
        let field = field.as_ref();
        if field.contains([',', '"', '\n', '\r']) {
            write!(out, "\"{}\"", field.replace('"', "\"\""))?;
        } else {
            out.write_all(field.as_bytes())?;
        }
    }
    out.write_all(b"\n")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quotes_only_when_needed() {
        let mut buf = Vec::new();
        let rows = [["1 1 1", "9.3385"], ["a,b", "say \"hi\""]];
        write_csv(&mut buf, &["hkl", "2θ (°)"], rows).unwrap();
        assert_eq!(
            String::from_utf8(buf).unwrap(),
            "hkl,2θ (°)\n1 1 1,9.3385\n\"a,b\",\"say \"\"hi\"\"\"\n"
        );
    }

    #[test]
    fn exports_profile_on_another_axis_exactly() {
        let p = Profile::new(
            "p",
            Axis::TwoTheta,
            vec![10.0, 20.0],
            vec![-0.1, 3.0],
            Some(vec![0.5, 0.25]),
        )
        .unwrap()
        .with_wavelength(0.3738)
        .unwrap();
        let mut buf = Vec::new();
        write_profile_csv(&mut buf, &p, Axis::DSpacing).unwrap();
        let text = String::from_utf8(buf).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines[0], "d (Å),intensity,sigma");
        let first: Vec<f64> = lines[1].split(',').map(|v| v.parse().unwrap()).collect();
        assert_eq!(
            first,
            vec![p.positions_on(Axis::DSpacing).unwrap()[0], -0.1, 0.5]
        );

        let mut no_lambda = p.clone();
        no_lambda.set_wavelength(None).unwrap();
        assert!(matches!(
            write_profile_csv(Vec::new(), &no_lambda, Axis::Q),
            Err(CsvError::Axis(_))
        ));
    }
}
