//! Export of a Le Bail result as JSON: the refined model with its errors, the agreement indices,
//! the reflections of each phase, and the curves of the plot (observed, calculated, background,
//! each phase alone and the difference), all on 2θ.
//!
//! The file is self-contained, so that a figure can be drawn from it without Ringo
//! (`scripts/plot_le_bail.py`). Lengths are in Å, angles in degrees, R indices in percent.
//! Values that are not defined (an error that was not computed, the difference over an excluded
//! region) are `null`.

use ringo_core::Profile;
use ringo_cryst::{CellParameter, LeBailParameter, LeBailWeighting, WidthParameter};
use serde::Serialize;

use crate::lebail::{LeBailSession, is_in, points};

/// Name of the format, in the file.
pub const FORMAT: &str = "ringo-le-bail";
/// Version of the format, raised when a field changes meaning or disappears.
pub const FORMAT_VERSION: u32 = 1;

#[derive(Debug, Serialize)]
pub struct LeBailExport {
    pub format: &'static str,
    pub format_version: u32,
    pub software: String,
    pub profile: ProfileInfo,
    pub refinement: RefinementInfo,
    pub statistics: Statistics,
    pub background: Background,
    pub phases: Vec<Phase>,
    pub data: Curves,
}

#[derive(Debug, Serialize)]
pub struct ProfileInfo {
    pub name: String,
    pub file: Option<String>,
    /// Å.
    pub wavelength: f64,
    /// Axis of the file ("2theta", "d", "q"); the curves below are on 2θ whatever it is.
    pub axis: &'static str,
    pub has_sigma: bool,
}

#[derive(Debug, Serialize)]
pub struct RefinementInfo {
    /// "statistical" (1/σ² or 1/y), "uniform", or null if unknown.
    pub weighting: Option<&'static str>,
    /// 2θ range of the fit (degrees); null for the whole profile.
    pub range: Option<[f64; 2]>,
    /// Excluded 2θ regions (degrees).
    pub excluded: Vec<[f64; 2]>,
    pub shared_widths: bool,
    /// Half-width of the window over which each peak is computed, in FWHM.
    pub peak_window: f64,
    /// Largest FWHM a peak may take (degrees).
    pub max_fwhm: f64,
    /// Peak shape: pseudo-Voigt, FWHM² = U tan²θ + V tan θ + W, η = η₀ + η₁·2θ.
    pub profile_function: &'static str,
    /// The refinement was stopped before the end.
    pub stopped: bool,
    /// Rwp (%) at the end of each stage.
    pub stages: Vec<Stage>,
}

#[derive(Debug, Serialize)]
pub struct Stage {
    pub name: &'static str,
    pub rwp: f64,
}

#[derive(Debug, Serialize)]
pub struct Statistics {
    /// Percent.
    pub rwp: f64,
    pub rp: f64,
    pub rexp: f64,
    pub reduced_chi2: f64,
    /// Goodness of fit √χ²ᵣ.
    pub gof: f64,
    /// Points of the fit (excluded points left out).
    pub points: usize,
    pub excluded_points: usize,
    pub parameters: usize,
    /// Bérar & Lelann correlation factor k; the `k_sigma` errors are σ·k.
    pub correlation_factor: f64,
}

/// A refined value with its error σ (scaled by √χ²ᵣ) and k·σ.
#[derive(Debug, Serialize)]
pub struct Value {
    pub value: f64,
    /// False if the parameter was held (by symmetry or by the settings).
    pub refined: bool,
    pub sigma: Option<f64>,
    pub k_sigma: Option<f64>,
}

#[derive(Debug, Serialize)]
pub struct Background {
    /// Chebyshev polynomial of the first kind; t maps `range` onto [−1, 1].
    pub function: &'static str,
    /// 2θ range (degrees).
    pub range: [f64; 2],
    pub coefficients: Vec<Value>,
}

#[derive(Debug, Serialize)]
pub struct Phase {
    pub name: String,
    pub space_group: Option<String>,
    pub space_group_number: Option<i32>,
    pub hall_symbol: String,
    pub cell: Cell,
    /// Widths and shape; with shared widths, those of the first phase.
    pub width: Width,
    /// The widths are those of the first phase.
    pub shared_widths: bool,
    pub reflections: Vec<Reflection>,
}

#[derive(Debug, Serialize)]
pub struct Cell {
    pub a: Value,
    pub b: Value,
    pub c: Value,
    pub alpha: Value,
    pub beta: Value,
    pub gamma: Value,
    /// Å³; its error follows from those of the free cell parameters, neglecting correlations.
    pub volume: Value,
}

#[derive(Debug, Serialize)]
pub struct Width {
    pub u: Value,
    pub v: Value,
    pub w: Value,
    pub eta0: Value,
    pub eta1: Value,
}

#[derive(Debug, Serialize)]
pub struct Reflection {
    pub hkl: [i32; 3],
    pub multiplicity: usize,
    /// Å.
    pub d_spacing: f64,
    /// Degrees.
    pub two_theta: f64,
    /// Degrees 2θ.
    pub fwhm: Option<f64>,
    pub eta: Option<f64>,
    /// Extracted integrated intensity (profile units × degrees).
    pub intensity: f64,
    /// Inside the 2θ range of the fit.
    pub in_range: bool,
    /// Its core is in an excluded region: intensity not determined.
    pub excluded: bool,
}

/// The plot, point by point on 2θ, over the fit range.
#[derive(Debug, Serialize)]
pub struct Curves {
    /// Degrees.
    pub two_theta: Vec<f64>,
    pub observed: Vec<f64>,
    pub sigma: Option<Vec<f64>>,
    /// Background plus every phase.
    pub calculated: Vec<f64>,
    pub background: Vec<f64>,
    /// Observed − calculated; null in the excluded regions.
    pub difference: Vec<Option<f64>>,
    /// The point is in an excluded region.
    pub excluded: Vec<bool>,
    /// Peaks of each phase alone (no background), in the order of `phases`.
    pub phases: Vec<Vec<f64>>,
}

fn axis_name(axis: ringo_core::Axis) -> &'static str {
    match axis {
        ringo_core::Axis::TwoTheta => "2theta",
        ringo_core::Axis::DSpacing => "d",
        ringo_core::Axis::Q => "q",
    }
}

/// The export of a session refined on `profile` (the profile it was refined on).
///
/// # Errors
/// The refinement failed, or the profile no longer gives points in its range.
pub fn export(session: &LeBailSession, profile: &Profile) -> Result<LeBailExport, String> {
    let outcome = session
        .result
        .as_ref()
        .map_err(|e| format!("no result to export: {e}"))?;
    let model = &outcome.model;
    let s = &outcome.statistics;
    let k = s.correlation_factor;
    let value = |parameter: LeBailParameter, value: f64, free: bool| {
        let sigma = free
            .then(|| outcome.error(parameter))
            .flatten()
            .filter(|e| e.is_finite());
        Value {
            value,
            refined: sigma.is_some(),
            sigma,
            k_sigma: sigma.map(|e| e * k).filter(|e| e.is_finite()),
        }
    };

    let (order, two_theta) = points(profile.x(), profile.axis(), model.wavelength, session.range)?;
    let observed: Vec<f64> = order.iter().map(|&i| profile.y()[i]).collect();
    let mut calculated = vec![0.0; two_theta.len()];
    model.calculate(&two_theta, &mut calculated);
    let background_curve: Vec<f64> = two_theta
        .iter()
        .map(|&t| model.background.value(t))
        .collect();
    let excluded: Vec<bool> = two_theta
        .iter()
        .map(|&t| is_in(&session.excluded, t))
        .collect();
    let mut phase_curves = Vec::with_capacity(model.phases.len());
    let mut peak = vec![0.0; two_theta.len()];
    for (index, phase) in model.phases.iter().enumerate() {
        let mut sum = vec![0.0; two_theta.len()];
        for family in 0..phase.reflections.len() {
            model.reflection_profile(index, family, &two_theta, &mut peak);
            for (total, value) in sum.iter_mut().zip(&peak) {
                *total += value;
            }
        }
        phase_curves.push(sum);
    }
    let kept: Vec<f64> = two_theta
        .iter()
        .zip(&excluded)
        .filter(|(_, out)| !**out)
        .map(|(&t, _)| t)
        .collect();
    let unobserved = model.unobserved_reflections(&kept);
    let (low, high) = model.background.range();

    let phases = model
        .phases
        .iter()
        .enumerate()
        .map(|(index, phase)| {
            let cell = phase.cell();
            let cell_value = |parameter: CellParameter| {
                value(
                    LeBailParameter::Cell {
                        phase: index,
                        parameter,
                    },
                    cell.get(parameter),
                    phase.constraints().is_free(parameter),
                )
            };
            let [a, b, c, alpha, beta, gamma] = CellParameter::ALL.map(cell_value);
            let volume = volume_with_error(
                cell,
                phase.constraints(),
                &[&a, &b, &c, &alpha, &beta, &gamma],
            );
            // With shared widths every phase takes those of the first, and the parameters are
            // those of the first.
            let width_phase = if model.shared_widths { 0 } else { index };
            let width = model.width(index).unwrap_or(&phase.width);
            let width_value = |parameter: WidthParameter| {
                value(
                    LeBailParameter::Width {
                        phase: width_phase,
                        parameter,
                    },
                    width.get(parameter),
                    true,
                )
            };
            let [u, v, w, eta0, eta1] = WidthParameter::ALL.map(width_value);
            let group = ringo_cryst::SpaceGroup::from_hall_symbol(&session.groups[index]).ok();
            let reflections = phase
                .reflections
                .iter()
                .enumerate()
                .filter_map(|(family, reflection)| {
                    let d = cell.d_spacing(reflection.hkl).ok()?;
                    let sine = model.wavelength / (2.0 * d);
                    if !(sine > 0.0 && sine < 1.0) {
                        return None;
                    }
                    let position = 2.0 * sine.asin().to_degrees();
                    Some(Reflection {
                        hkl: reflection.hkl,
                        multiplicity: reflection.multiplicity,
                        d_spacing: d,
                        two_theta: position,
                        fwhm: width.fwhm(position),
                        eta: Some(width.eta(position).clamp(0.0, 1.0)),
                        intensity: reflection.intensity,
                        in_range: (low..=high).contains(&position),
                        excluded: unobserved.contains(&(index, family)),
                    })
                })
                .collect();
            Phase {
                name: session.names.get(index).cloned().unwrap_or_default(),
                space_group: group.as_ref().map(|g| g.hm_symbol().to_owned()),
                space_group_number: group.as_ref().map(ringo_cryst::SpaceGroup::number),
                hall_symbol: session.groups.get(index).cloned().unwrap_or_default(),
                cell: Cell {
                    a,
                    b,
                    c,
                    alpha,
                    beta,
                    gamma,
                    volume,
                },
                width: Width {
                    u,
                    v,
                    w,
                    eta0,
                    eta1,
                },
                shared_widths: model.shared_widths && index > 0,
                reflections,
            }
        })
        .collect();

    Ok(LeBailExport {
        format: FORMAT,
        format_version: FORMAT_VERSION,
        software: format!("Ringo {}", env!("CARGO_PKG_VERSION")),
        profile: ProfileInfo {
            name: profile.name().to_owned(),
            file: profile.path().map(|p| p.display().to_string()),
            wavelength: model.wavelength,
            axis: axis_name(profile.axis()),
            has_sigma: profile.sigma().is_some(),
        },
        refinement: RefinementInfo {
            weighting: session.weighting.map(|w| match w {
                LeBailWeighting::Statistical => "statistical",
                LeBailWeighting::Uniform => "uniform",
            }),
            range: session.range.map(|(l, h)| [l, h]),
            excluded: session.excluded.iter().map(|&(l, h)| [l, h]).collect(),
            shared_widths: model.shared_widths,
            peak_window: model.peak_window,
            max_fwhm: model.max_fwhm,
            profile_function: "pseudo-Voigt; FWHM^2 = U tan^2(theta) + V tan(theta) + W; \
                               eta = eta0 + eta1 * 2theta",
            stopped: outcome.stopped,
            stages: outcome
                .stage_rwp
                .iter()
                .map(|&(stage, rwp)| Stage {
                    name: stage.name(),
                    rwp: rwp * 100.0,
                })
                .collect(),
        },
        statistics: Statistics {
            rwp: s.rwp * 100.0,
            rp: s.rp * 100.0,
            rexp: s.rexp * 100.0,
            reduced_chi2: s.reduced_chi2,
            gof: s.reduced_chi2.sqrt(),
            points: s.points,
            excluded_points: excluded.iter().filter(|&&out| out).count(),
            parameters: s.parameters,
            correlation_factor: k,
        },
        background: Background {
            function: "chebyshev-first-kind",
            range: [low, high],
            coefficients: model
                .background
                .coefficients()
                .iter()
                .enumerate()
                .map(|(order, &c)| value(LeBailParameter::Background(order), c, true))
                .collect(),
        },
        phases,
        data: Curves {
            difference: observed
                .iter()
                .zip(&calculated)
                .zip(&excluded)
                .map(|((o, c), &out)| (!out).then_some(o - c))
                .collect(),
            sigma: profile
                .sigma()
                .map(|sigma| order.iter().map(|&i| sigma[i]).collect()),
            two_theta,
            observed,
            calculated,
            background: background_curve,
            excluded,
            phases: phase_curves,
        },
    })
}

/// The volume with its error propagated from the free cell parameters (numerical derivatives
/// through the symmetry constraints, correlations neglected).
fn volume_with_error(
    cell: &ringo_cryst::UnitCell,
    constraints: &ringo_cryst::CellConstraints,
    parameters: &[&Value; 6],
) -> Value {
    let volume = cell.volume();
    let (mut variance, mut variance_k, mut refined, mut scaled) = (0.0, 0.0, false, false);
    for (index, parameter) in CellParameter::ALL.into_iter().enumerate() {
        let Some(sigma) = parameters[index].sigma else {
            continue;
        };
        let current = cell.get(parameter);
        let step = current.abs().max(1.0) * 1e-6;
        // A tied parameter (b = a in a cubic cell) moves with its free one.
        let Ok(moved) = constraints.set(cell, parameter, current + step) else {
            continue;
        };
        refined = true;
        let derivative = (moved.volume() - volume) / step;
        variance += (derivative * sigma).powi(2);
        if let Some(k_sigma) = parameters[index].k_sigma {
            variance_k += (derivative * k_sigma).powi(2);
            scaled = true;
        }
    }
    Value {
        value: volume,
        refined,
        sigma: refined.then(|| variance.sqrt()),
        k_sigma: scaled.then(|| variance_k.sqrt()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::lebail::{LeBailInput, LeBailUiSettings, PhaseInput, run};
    use approx::assert_relative_eq;
    use ringo_core::Axis;
    use ringo_cryst::{Crystal, SpaceGroup, UnitCell};

    #[test]
    fn gold_export_is_complete_and_consistent() {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../tests/data/xy/gold_dioptas.xy"
        );
        let profile = ringo_io::read_xy(path).unwrap();
        let wavelength = profile.wavelength().unwrap();
        let group = SpaceGroup::from_symbol("Fm-3m").unwrap();
        let gold = Crystal::new("Au", group, UnitCell::cubic(3.977).unwrap(), Vec::new()).unwrap();
        let mut settings = LeBailUiSettings::default();
        // 200 of gold at about 10.78°.
        settings.exclude((10.6, 11.0));
        let session = run(
            LeBailInput {
                profile: 0,
                x: profile.x().to_vec(),
                y: profile.y().to_vec(),
                sigma: None,
                axis: Axis::TwoTheta,
                wavelength,
                phases: vec![PhaseInput {
                    crystal: 0,
                    name: "Au".to_owned(),
                    crystal_data: gold,
                }],
                settings,
            },
            |_| true,
        );
        let outcome = session.result.as_ref().unwrap();
        let export = export(&session, &profile).unwrap();

        // Indices as in the panel, in percent.
        assert_relative_eq!(export.statistics.rwp, outcome.statistics.rwp * 100.0);
        assert_eq!(export.statistics.excluded_points, session.excluded_points);
        assert_eq!(export.refinement.weighting, Some("statistical"));
        assert_eq!(export.phases[0].space_group.as_deref(), Some("Fm-3m"));

        // Cubic cell: a refined, the others tied or fixed; V = a³, σ(V) = 3a²σ(a).
        let cell = &export.phases[0].cell;
        assert!(cell.a.refined && !cell.b.refined && !cell.alpha.refined);
        let (a, sigma_a) = (cell.a.value, cell.a.sigma.unwrap());
        assert_relative_eq!(cell.volume.value, a.powi(3), max_relative = 1e-12);
        assert_relative_eq!(
            cell.volume.sigma.unwrap(),
            3.0 * a * a * sigma_a,
            max_relative = 1e-4
        );

        // Curves: calculated = background + the phase; difference only outside the region.
        let data = &export.data;
        assert_eq!(data.two_theta.len(), profile.len());
        for i in 0..data.two_theta.len() {
            assert_relative_eq!(
                data.calculated[i],
                data.background[i] + data.phases[0][i],
                max_relative = 1e-9,
                epsilon = 1e-9
            );
            let inside = (10.6..=11.0).contains(&data.two_theta[i]);
            assert_eq!(data.excluded[i], inside);
            assert_eq!(data.difference[i].is_none(), inside);
        }
        let excluded: Vec<[i32; 3]> = export.phases[0]
            .reflections
            .iter()
            .filter(|r| r.excluded)
            .map(|r| r.hkl)
            .collect();
        assert_eq!(excluded.len(), 1);
        assert_eq!(excluded[0].map(i32::abs).iter().sum::<i32>(), 2);

        let text = serde_json::to_string_pretty(&export).unwrap();
        let json: serde_json::Value = serde_json::from_str(&text).unwrap();
        assert_eq!(json["format"], FORMAT);
        assert!(
            json["data"]["difference"]
                .as_array()
                .unwrap()
                .iter()
                .any(|v| v.is_null())
        );
        // For trying the plotting script on a real export.
        if let Ok(dir) = std::env::var("RINGO_EXPORT_DIR") {
            std::fs::write(std::path::Path::new(&dir).join("gold_le_bail.json"), text).unwrap();
        }
    }
}
