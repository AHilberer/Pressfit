//! Project files (`.ringo`): the whole session in gzip-compressed JSON.
//!
//! A project holds the profiles **with their data** (as PDIndexer's `.pdi` files do, so a
//! project still opens when the `.xy` files have moved; the original path is kept for
//! information), the crystals of the session, the fit settings, the last peak fits and the
//! series, and the Le Bail settings and result. Fits are stored as their results (peak parameters and errors), not re-run on opening:
//! the values shown are those that were saved. The fitted curves and the cell refinement, quick
//! and fully determined by the stored fits, are recomputed.
//!
//! The file is versioned ([`VERSION`]); a newer version is refused with a clear message. Every
//! enumeration is written under a stable name of its own, independent of the code's type names.
//! Non-finite numbers (a σ that could not be estimated) are written as strings, since JSON has
//! no NaN.

use std::collections::HashSet;
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use anyhow::{Context, anyhow, bail, ensure};
use eframe::egui::{self, Color32};
use ringo_core::{
    Axis, Background, BackgroundKind, ChebyshevBackground, FittedPeak, Peak, PeakShape, Profile,
};
use ringo_cryst::{
    CellParameter, Crystal, CrystalRecord, IntensityOptions, LeBailModel, LeBailOutcome,
    LeBailParameter, LeBailPhase, LeBailReflection, LeBailStage, LeBailStatistics, LeBailWeighting,
    PeakWidth, RefinementWeighting, SpaceGroup, UnitCell, WidthParameter,
};
use serde::{Deserialize, Serialize};

use crate::batch::{BatchEntry, BatchRun, Chaining};
use crate::crystals::SessionCrystal;
use crate::fitting::{FitRow, FitSession, FitSettings, curves};
use crate::lebail::{LeBailSession, LeBailUiSettings};
use crate::prefs::SavedAxis;

/// File extension of projects.
pub const EXTENSION: &str = "ringo";
/// Written in every project, checked on reading.
const FORMAT: &str = "ringo-project";
/// Version of the format written by this build.
pub const VERSION: u32 = 1;

/// Whether `path` names a project file.
pub fn is_project(path: &Path) -> bool {
    path.extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case(EXTENSION))
}

/// A project file as stored on disk.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ProjectFile {
    format: String,
    version: u32,
    /// Ringo version that wrote the file (for information).
    written_by: String,
    profiles: Vec<ProfileRecord>,
    #[serde(default)]
    selected: Option<usize>,
    #[serde(default)]
    crystals: Vec<CrystalEntry>,
    #[serde(default)]
    active_crystal: Option<usize>,
    view: ViewRecord,
    fit_settings: FitSettingsRecord,
    #[serde(default)]
    polarisation: bool,
    #[serde(default)]
    show_fit_panel: bool,
    #[serde(default)]
    fit: Option<FitRecord>,
    #[serde(default)]
    series: Option<SeriesRecord>,
    /// The fit panel shows the Le Bail mode (added in 1.1; absent before).
    #[serde(default)]
    le_bail_mode: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    le_bail_settings: Option<LeBailSettingsRecord>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    le_bail: Option<LeBailRecord>,
}

/// The session as the application holds it, borrowed for saving.
pub struct SessionView<'a> {
    /// Profile, colour, shown.
    pub profiles: Vec<(&'a Profile, Color32, bool)>,
    pub selected: Option<usize>,
    pub crystals: &'a [SessionCrystal],
    pub active_crystal: Option<usize>,
    pub axis: Axis,
    pub log_scale: bool,
    pub offset: f64,
    pub fit_settings: &'a FitSettings,
    pub intensity_options: IntensityOptions,
    pub show_fit_panel: bool,
    pub fit: Option<&'a FitSession>,
    pub series: Option<&'a BatchRun>,
    pub le_bail_mode: bool,
    pub le_bail_settings: &'a LeBailUiSettings,
    pub le_bail: Option<&'a LeBailSession>,
}

/// A session rebuilt from a project, ready to replace the application's.
pub struct Session {
    /// Profile, colour, shown.
    pub profiles: Vec<(Profile, Color32, bool)>,
    pub selected: Option<usize>,
    pub crystals: Vec<SessionCrystal>,
    pub active_crystal: Option<usize>,
    pub axis: Axis,
    pub log_scale: bool,
    pub offset: f64,
    pub fit_settings: FitSettings,
    pub intensity_options: IntensityOptions,
    pub show_fit_panel: bool,
    pub fit: Option<FitSession>,
    pub series: Option<BatchRun>,
    pub le_bail_mode: bool,
    pub le_bail_settings: LeBailUiSettings,
    pub le_bail: Option<LeBailSession>,
}

impl ProjectFile {
    /// Copies the session into a project.
    pub fn from_session(session: &SessionView<'_>) -> Self {
        Self {
            format: FORMAT.to_owned(),
            version: VERSION,
            written_by: format!("Ringo {}", env!("CARGO_PKG_VERSION")),
            profiles: session
                .profiles
                .iter()
                .map(|&(profile, color, visible)| ProfileRecord::new(profile, color, visible))
                .collect(),
            selected: session.selected,
            crystals: session.crystals.iter().map(CrystalEntry::new).collect(),
            active_crystal: session.active_crystal,
            view: ViewRecord {
                axis: session.axis.into(),
                log_scale: session.log_scale,
                offset: session.offset,
            },
            fit_settings: session.fit_settings.into(),
            polarisation: session.intensity_options.polarisation,
            show_fit_panel: session.show_fit_panel,
            fit: session.fit.map(FitRecord::new),
            series: session.series.map(SeriesRecord::new),
            le_bail_mode: session.le_bail_mode,
            le_bail_settings: Some(session.le_bail_settings.into()),
            le_bail: session.le_bail.map(LeBailRecord::new),
        }
    }

    /// Rebuilds the session, checking every value as if it had been loaded or typed.
    ///
    /// # Errors
    /// The first invalid item, named (profile, crystal, fit).
    pub fn into_session(self) -> anyhow::Result<Session> {
        let profiles = self
            .profiles
            .into_iter()
            .enumerate()
            .map(|(i, record)| {
                let name = record.name.clone();
                record
                    .into_profile()
                    .with_context(|| format!("profile {} ({name})", i + 1))
            })
            .collect::<anyhow::Result<Vec<_>>>()?;
        let crystals = self
            .crystals
            .into_iter()
            .enumerate()
            .map(|(i, entry)| {
                let name = entry.crystal.name.clone();
                entry
                    .into_session_crystal()
                    .with_context(|| format!("crystal {} ({name})", i + 1))
            })
            .collect::<anyhow::Result<Vec<_>>>()?;
        let context = Rebuild {
            profiles: &profiles,
            crystals: &crystals,
        };
        let fit = self
            .fit
            .map(|record| context.fit_session(record))
            .transpose()
            .context("fit")?;
        let series = self
            .series
            .map(|record| context.series(record))
            .transpose()
            .context("series")?;
        let le_bail = self
            .le_bail
            .map(|record| context.le_bail(record))
            .transpose()
            .context("Le Bail result")?;
        let le_bail_settings = self
            .le_bail_settings
            .map(LeBailUiSettings::try_from)
            .transpose()
            .context("Le Bail settings")?
            .unwrap_or_default();
        Ok(Session {
            selected: self.selected.filter(|&i| i < profiles.len()),
            active_crystal: self.active_crystal.filter(|&i| i < crystals.len()),
            profiles,
            crystals,
            axis: self.view.axis.into(),
            log_scale: self.view.log_scale,
            offset: if self.view.offset.is_finite() {
                self.view.offset.max(0.0)
            } else {
                0.0
            },
            fit_settings: self.fit_settings.try_into()?,
            intensity_options: IntensityOptions {
                polarisation: self.polarisation,
            },
            show_fit_panel: self.show_fit_panel,
            fit,
            series,
            le_bail_mode: self.le_bail_mode,
            le_bail_settings,
            le_bail,
        })
    }
}

/// Writes a project: gzip-compressed JSON, through a temporary file renamed at the end so an
/// interrupted save never leaves a truncated project.
///
/// # Errors
/// The file cannot be created or written.
pub fn write(path: &Path, project: &ProjectFile) -> anyhow::Result<()> {
    let temporary = path.with_extension(format!("{EXTENSION}.part"));
    let result = (|| {
        let file = std::fs::File::create(&temporary)?;
        let mut encoder = flate2::write::GzEncoder::new(
            std::io::BufWriter::new(file),
            flate2::Compression::default(),
        );
        serde_json::to_writer(&mut encoder, project)?;
        encoder.finish()?.flush()?;
        std::fs::rename(&temporary, path)?;
        anyhow::Ok(())
    })();
    if result.is_err() {
        let _ = std::fs::remove_file(&temporary);
    }
    result.with_context(|| format!("cannot write {}", path.display()))
}

/// Reads a project (gzip-compressed or plain JSON).
///
/// # Errors
/// The file cannot be read, is not a Ringo project, or was written by a newer version.
pub fn read(path: &Path) -> anyhow::Result<ProjectFile> {
    let bytes = std::fs::read(path).with_context(|| format!("cannot read {}", path.display()))?;
    parse(&bytes).with_context(|| format!("{} is not a valid project", path.display()))
}

fn parse(bytes: &[u8]) -> anyhow::Result<ProjectFile> {
    let text = if bytes.starts_with(&[0x1f, 0x8b]) {
        let mut text = Vec::new();
        flate2::read::GzDecoder::new(bytes).read_to_end(&mut text)?;
        text
    } else {
        bytes.to_vec()
    };
    // Header first: a clear message for another file or a newer version, rather than the
    // first field this version does not know.
    #[derive(Deserialize)]
    struct Header {
        format: String,
        version: u32,
        #[serde(default)]
        written_by: String,
    }
    let header: Header =
        serde_json::from_slice(&text).map_err(|_| anyhow!("not a Ringo project"))?;
    ensure!(header.format == FORMAT, "not a Ringo project");
    ensure!(
        header.version <= VERSION,
        "written by a newer version ({}, format {}); this one reads format {VERSION} at most",
        header.written_by,
        header.version
    );
    Ok(serde_json::from_slice(&text)?)
}

/// Saving or opening a project on a background thread (large series take a moment to
/// compress or parse).
#[derive(Default)]
pub struct ProjectJob {
    receiver: Option<mpsc::Receiver<ProjectEvent>>,
}

pub enum ProjectEvent {
    Saved(PathBuf, anyhow::Result<()>),
    Opened(PathBuf, anyhow::Result<Box<ProjectFile>>),
}

impl ProjectJob {
    pub fn is_running(&self) -> bool {
        self.receiver.is_some()
    }

    pub fn save(&mut self, ctx: &egui::Context, path: PathBuf, project: ProjectFile) {
        self.spawn(ctx, move || {
            let result = write(&path, &project);
            ProjectEvent::Saved(path, result)
        });
    }

    pub fn open(&mut self, ctx: &egui::Context, path: PathBuf) {
        self.spawn(ctx, move || {
            let result = read(&path).map(Box::new);
            ProjectEvent::Opened(path, result)
        });
    }

    fn spawn(&mut self, ctx: &egui::Context, work: impl FnOnce() -> ProjectEvent + Send + 'static) {
        let (sender, receiver) = mpsc::channel();
        let ctx = ctx.clone();
        std::thread::spawn(move || {
            let _ = sender.send(work());
            ctx.request_repaint();
        });
        self.receiver = Some(receiver);
    }

    pub fn poll(&mut self) -> Option<ProjectEvent> {
        let result = self.receiver.as_ref()?.try_recv();
        match result {
            Ok(event) => {
                self.receiver = None;
                Some(event)
            }
            Err(mpsc::TryRecvError::Empty) => None,
            Err(mpsc::TryRecvError::Disconnected) => {
                self.receiver = None;
                None
            }
        }
    }
}

// ----- records -----

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
struct ProfileRecord {
    name: String,
    /// File the profile was read from, for information.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    path: Option<PathBuf>,
    axis: SavedAxis,
    /// Å.
    #[serde(default)]
    wavelength: Option<f64>,
    x: Vec<f64>,
    y: Vec<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    sigma: Option<Vec<f64>>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    metadata: Vec<(String, String)>,
    color: [u8; 3],
    visible: bool,
}

impl ProfileRecord {
    fn new(profile: &Profile, color: Color32, visible: bool) -> Self {
        Self {
            name: profile.name().to_owned(),
            path: profile.path().map(Path::to_path_buf),
            axis: profile.axis().into(),
            wavelength: profile.wavelength(),
            x: profile.x().to_vec(),
            y: profile.y().to_vec(),
            sigma: profile.sigma().map(<[f64]>::to_vec),
            metadata: profile.metadata().to_vec(),
            color: rgb(color),
            visible,
        }
    }

    fn into_profile(self) -> anyhow::Result<(Profile, Color32, bool)> {
        let mut profile = Profile::new(self.name, self.axis.into(), self.x, self.y, self.sigma)?
            .with_metadata(self.metadata);
        if let Some(path) = self.path {
            profile = profile.with_path(path);
        }
        if let Some(wavelength) = self.wavelength {
            profile = profile.with_wavelength(wavelength)?;
        }
        Ok((profile, color(self.color), self.visible))
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
struct CrystalEntry {
    crystal: CrystalRecord,
    /// Cell of the CIF or the database, to come back to.
    reference_cell: [f64; 6],
    #[serde(default, skip_serializing_if = "Option::is_none")]
    last_refined: Option<[f64; 6]>,
    color: [u8; 3],
    visible: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    drag_parameter: Option<ParameterRecord>,
    /// Labels of the lines left out of the fits.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    excluded: Vec<String>,
}

impl CrystalEntry {
    fn new(session: &SessionCrystal) -> Self {
        let mut excluded: Vec<String> = session.excluded.iter().cloned().collect();
        excluded.sort();
        Self {
            crystal: CrystalRecord::from(&session.crystal),
            reference_cell: session.reference.parameters(),
            last_refined: session.last_refined.map(|cell| cell.parameters()),
            color: rgb(session.color),
            visible: session.visible,
            drag_parameter: session.drag_parameter.map(Into::into),
            excluded,
        }
    }

    fn into_session_crystal(self) -> anyhow::Result<SessionCrystal> {
        let crystal = Crystal::try_from(self.crystal)?;
        let mut session = SessionCrystal::new(crystal, color(self.color))?;
        session.reference =
            UnitCell::from_parameters(self.reference_cell).context("reference cell")?;
        session.last_refined = self
            .last_refined
            .map(UnitCell::from_parameters)
            .transpose()
            .context("last refined cell")?;
        session.visible = self.visible;
        let free = session.crystal.group().constraints().free_parameters();
        if let Some(parameter) = self.drag_parameter.map(CellParameter::from)
            && free.contains(&parameter)
        {
            session.drag_parameter = Some(parameter);
        }
        session.excluded = self.excluded.into_iter().collect::<HashSet<_>>();
        Ok(session)
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
struct ViewRecord {
    axis: SavedAxis,
    log_scale: bool,
    offset: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
struct FitSettingsRecord {
    shape: ShapeRecord,
    background: BackgroundRecord,
    /// On the 2θ (°), d (Å) and q (Å⁻¹) axes.
    search_ranges: [f64; 3],
    use_initial_fwhm: bool,
    initial_fwhms: [f64; 3],
    decomposition: bool,
    weighting: WeightingRecord,
    chaining: ChainingRecord,
}

impl From<&FitSettings> for FitSettingsRecord {
    fn from(settings: &FitSettings) -> Self {
        Self {
            shape: settings.shape.into(),
            background: settings.background.into(),
            search_ranges: settings.search_ranges,
            use_initial_fwhm: settings.use_initial_fwhm,
            initial_fwhms: settings.initial_fwhms,
            decomposition: settings.decomposition,
            weighting: settings.weighting.into(),
            chaining: settings.chaining.into(),
        }
    }
}

impl TryFrom<FitSettingsRecord> for FitSettings {
    type Error = anyhow::Error;

    fn try_from(record: FitSettingsRecord) -> anyhow::Result<Self> {
        let positive = |values: [f64; 3]| values.iter().all(|v| v.is_finite() && *v > 0.0);
        ensure!(
            positive(record.search_ranges) && positive(record.initial_fwhms),
            "fit settings: search ranges and initial FWHMs must be positive"
        );
        Ok(Self {
            shape: record.shape.into(),
            background: record.background.into(),
            search_ranges: record.search_ranges,
            use_initial_fwhm: record.use_initial_fwhm,
            initial_fwhms: record.initial_fwhms,
            decomposition: record.decomposition,
            weighting: record.weighting.into(),
            chaining: record.chaining.into(),
        })
    }
}

/// Peak fits of one crystal on one profile.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
struct FitRecord {
    /// Index of the profile in the project.
    profile: usize,
    /// Index of the crystal in the project.
    crystal: usize,
    axis: SavedAxis,
    #[serde(default)]
    wavelength: Option<f64>,
    /// Cell the fit started from.
    start_cell: [f64; 6],
    weighting: WeightingRecord,
    rows: Vec<RowRecord>,
}

impl FitRecord {
    fn new(session: &FitSession) -> Self {
        Self {
            profile: session.profile,
            crystal: session.crystal,
            axis: session.axis.into(),
            wavelength: session.wavelength,
            start_cell: session.start_cell.parameters(),
            weighting: session.weighting.into(),
            rows: session.rows.iter().map(RowRecord::new).collect(),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
struct RowRecord {
    label: String,
    hkl: [i32; 3],
    /// Calculated position when the fit started (profile axis).
    calculated: f64,
    checked: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    fit: Option<PeakFitRecord>,
}

impl RowRecord {
    fn new(row: &FitRow) -> Self {
        Self {
            label: row.label.clone(),
            hkl: row.hkl,
            calculated: row.calculated,
            checked: row.checked,
            fit: row.fit.as_ref().map(|fit| match fit {
                Ok(peak) => PeakFitRecord::Fitted(FittedPeakRecord::new(peak)),
                Err(message) => PeakFitRecord::Failed(message.clone()),
            }),
        }
    }

    fn into_row(self) -> anyhow::Result<FitRow> {
        let fit = match self.fit {
            None => None,
            Some(PeakFitRecord::Failed(message)) => Some(Err(message)),
            Some(PeakFitRecord::Fitted(peak)) => Some(Ok(peak
                .into_fitted()
                .with_context(|| format!("line {}", self.label))?)),
        };
        Ok(FitRow {
            label: self.label,
            hkl: self.hkl,
            calculated: self.calculated,
            checked: self.checked,
            fit,
        })
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
enum PeakFitRecord {
    Fitted(FittedPeakRecord),
    Failed(String),
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
struct FittedPeakRecord {
    shape: ShapeRecord,
    /// In the order of the shape's parameters: position, area, FWHM, then the shape ones.
    values: Vec<Real>,
    /// One-σ errors, same order.
    errors: Vec<Real>,
    background: BackgroundRecord,
    background_origin: Real,
    /// b₀ and b₁.
    background_values: [Real; 2],
    window: [Real; 2],
    points: usize,
    group_size: usize,
    reduced_chi2: Real,
    relative_residual: Real,
    converged: bool,
}

impl FittedPeakRecord {
    fn new(fit: &FittedPeak) -> Self {
        Self {
            shape: fit.peak.shape().into(),
            values: fit.peak.values().iter().copied().map(Real).collect(),
            errors: fit.errors.iter().copied().map(Real).collect(),
            background: fit.background.kind.into(),
            background_origin: Real(fit.background.origin),
            background_values: fit.background.values.map(Real),
            window: [Real(fit.window.0), Real(fit.window.1)],
            points: fit.points,
            group_size: fit.group_size,
            reduced_chi2: Real(fit.reduced_chi2),
            relative_residual: Real(fit.relative_residual),
            converged: fit.converged,
        }
    }

    fn into_fitted(self) -> anyhow::Result<FittedPeak> {
        let shape = PeakShape::from(self.shape);
        let count = shape.parameters().len();
        ensure!(
            self.values.len() == count && self.errors.len() == count,
            "{} needs {count} parameters and errors",
            shape.name()
        );
        let mut peak = Peak::new(shape, 0.0, 0.0, 0.0);
        peak.set_values(&self.values.iter().map(|v| v.0).collect::<Vec<_>>());
        Ok(FittedPeak {
            peak,
            errors: self.errors.iter().map(|v| v.0).collect(),
            background: Background {
                kind: self.background.into(),
                origin: self.background_origin.0,
                values: self.background_values.map(|v| v.0),
            },
            window: (self.window[0].0, self.window[1].0),
            points: self.points,
            group_size: self.group_size,
            reduced_chi2: self.reduced_chi2.0,
            relative_residual: self.relative_residual.0,
            converged: self.converged,
        })
    }
}

/// Results of a series.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
struct SeriesRecord {
    crystal: usize,
    chaining: ChainingRecord,
    /// Indices of the profiles in series order.
    profiles: Vec<usize>,
    /// One per profile of the series; `None` if not fitted (series cancelled).
    entries: Vec<Option<EntryRecord>>,
    cancelled: bool,
}

impl SeriesRecord {
    fn new(run: &BatchRun) -> Self {
        Self {
            crystal: run.crystal,
            chaining: run.chaining.into(),
            profiles: run.profiles.clone(),
            entries: run
                .entries
                .iter()
                .map(|entry| entry.as_ref().map(EntryRecord::new))
                .collect(),
            cancelled: run.cancelled,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
struct EntryRecord {
    position: usize,
    profile: usize,
    start_cell: [f64; 6],
    passes: usize,
    result: EntryResultRecord,
}

impl EntryRecord {
    fn new(entry: &BatchEntry) -> Self {
        Self {
            position: entry.position,
            profile: entry.profile,
            start_cell: entry.start_cell.parameters(),
            passes: entry.passes,
            result: match &entry.result {
                Ok(session) => EntryResultRecord::Fitted(FitRecord::new(session)),
                Err(message) => EntryResultRecord::Failed(message.clone()),
            },
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
enum EntryResultRecord {
    Fitted(FitRecord),
    Failed(String),
}

/// What fits and series are rebuilt against.
struct Rebuild<'a> {
    profiles: &'a [(Profile, Color32, bool)],
    crystals: &'a [SessionCrystal],
}

impl Rebuild<'_> {
    fn fit_session(&self, record: FitRecord) -> anyhow::Result<FitSession> {
        let (profile, _, _) = self
            .profiles
            .get(record.profile)
            .ok_or_else(|| anyhow!("no profile {}", record.profile + 1))?;
        let crystal = self
            .crystals
            .get(record.crystal)
            .ok_or_else(|| anyhow!("no crystal {}", record.crystal + 1))?;
        let axis = Axis::from(record.axis);
        ensure!(
            axis == profile.axis(),
            "fit on the {} axis, profile on {}",
            axis.label(),
            profile.axis().label()
        );
        let rows = record
            .rows
            .into_iter()
            .map(RowRecord::into_row)
            .collect::<anyhow::Result<Vec<_>>>()?;
        let mut session = FitSession {
            profile: record.profile,
            crystal: record.crystal,
            axis,
            wavelength: record.wavelength,
            curves: curves(profile.x(), profile.y(), &rows),
            rows,
            refinement: None,
            start_cell: UnitCell::from_parameters(record.start_cell).context("start cell")?,
            constraints: *crystal.crystal.group().constraints(),
            weighting: record.weighting.into(),
        };
        session.refine();
        Ok(session)
    }

    fn le_bail(&self, record: LeBailRecord) -> anyhow::Result<LeBailSession> {
        let (profile, _, _) = self
            .profiles
            .get(record.profile)
            .ok_or_else(|| anyhow!("no profile {}", record.profile + 1))?;
        if let Some(&crystal) = record.crystals.iter().find(|&&c| c >= self.crystals.len()) {
            bail!("no crystal {}", crystal + 1);
        }
        ensure!(
            record.names.len() == record.crystals.len()
                && record.groups.len() == record.crystals.len(),
            "phases, names and space groups differ in number"
        );
        let range = record.range.map(interval).transpose()?;
        let excluded = record
            .excluded
            .into_iter()
            .map(interval)
            .collect::<anyhow::Result<Vec<_>>>()?;
        let result = match record.result {
            LeBailResultRecord::Refined(outcome) => Ok(outcome.into_outcome(&record.groups)?),
            LeBailResultRecord::Failed(message) => Err(message),
        };
        let mut session = LeBailSession {
            profile: record.profile,
            crystals: record.crystals,
            names: record.names,
            groups: record.groups,
            range,
            excluded,
            weighting: record.weighting.map(Into::into),
            result,
            curves: Vec::new(),
            excluded_points: 0,
            unobserved: Vec::new(),
        };
        session
            .rebuild(profile.x(), profile.y(), profile.axis())
            .map_err(|e| anyhow!(e))?;
        Ok(session)
    }

    fn series(&self, record: SeriesRecord) -> anyhow::Result<BatchRun> {
        ensure!(
            record.crystal < self.crystals.len(),
            "no crystal {}",
            record.crystal + 1
        );
        ensure!(
            record.entries.len() == record.profiles.len(),
            "{} entries for {} profiles",
            record.entries.len(),
            record.profiles.len()
        );
        if let Some(&profile) = record.profiles.iter().find(|&&p| p >= self.profiles.len()) {
            bail!("no profile {}", profile + 1);
        }
        let mut run = BatchRun::new(record.crystal, record.chaining.into(), record.profiles);
        run.cancelled = record.cancelled;
        for (position, entry) in record.entries.into_iter().enumerate() {
            let Some(entry) = entry else { continue };
            ensure!(
                entry.position == position && run.profiles[position] == entry.profile,
                "entry {} out of place",
                position + 1
            );
            let result = match entry.result {
                EntryResultRecord::Fitted(fit) => Ok(self
                    .fit_session(fit)
                    .with_context(|| format!("profile {} of the series", position + 1))?),
                EntryResultRecord::Failed(message) => Err(message),
            };
            run.insert(BatchEntry {
                position,
                profile: entry.profile,
                start_cell: UnitCell::from_parameters(entry.start_cell).context("start cell")?,
                passes: entry.passes,
                result,
            });
        }
        Ok(run)
    }
}

/// Settings of the Le Bail panel.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
struct LeBailSettingsRecord {
    background_terms: usize,
    weighting: LeBailWeightingRecord,
    initial_fwhm: f64,
    refine_cells: bool,
    refine_widths: bool,
    shared_widths: bool,
    /// 2θ range (degrees); the whole profile when absent.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    range: Option<[f64; 2]>,
    /// Excluded 2θ regions (degrees).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    excluded: Vec<[f64; 2]>,
}

impl From<&LeBailUiSettings> for LeBailSettingsRecord {
    fn from(settings: &LeBailUiSettings) -> Self {
        Self {
            background_terms: settings.background_terms,
            weighting: settings.weighting.into(),
            initial_fwhm: settings.initial_fwhm,
            refine_cells: settings.refine_cells,
            refine_widths: settings.refine_widths,
            shared_widths: settings.shared_widths,
            range: settings.range.map(|(low, high)| [low, high]),
            excluded: settings
                .excluded
                .iter()
                .map(|&(low, high)| [low, high])
                .collect(),
        }
    }
}

/// A 2θ interval of a project: finite, increasing, within 0–180°.
fn interval([low, high]: [f64; 2]) -> anyhow::Result<(f64, f64)> {
    ensure!(
        low.is_finite() && high.is_finite() && 0.0 <= low && low < high && high <= 180.0,
        "invalid 2θ interval {low}–{high}"
    );
    Ok((low, high))
}

impl TryFrom<LeBailSettingsRecord> for LeBailUiSettings {
    type Error = anyhow::Error;

    fn try_from(record: LeBailSettingsRecord) -> anyhow::Result<Self> {
        ensure!(
            (1..=20).contains(&record.background_terms),
            "{} background terms",
            record.background_terms
        );
        ensure!(
            record.initial_fwhm.is_finite() && record.initial_fwhm > 0.0,
            "initial FWHM {}",
            record.initial_fwhm
        );
        let mut settings = Self {
            background_terms: record.background_terms,
            weighting: record.weighting.into(),
            // At most the largest FWHM of the model, as in the panel.
            initial_fwhm: record.initial_fwhm.min(ringo_cryst::DEFAULT_MAX_FWHM),
            refine_cells: record.refine_cells,
            refine_widths: record.refine_widths,
            shared_widths: record.shared_widths,
            range: record.range.map(interval).transpose()?,
            excluded: Vec::new(),
        };
        for region in record.excluded {
            settings.exclude(interval(region)?);
        }
        Ok(settings)
    }
}

/// A Le Bail result: the refined model and indices; the curves are recomputed on opening.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
struct LeBailRecord {
    profile: usize,
    /// Crystal of each phase, its name then, and the Hall symbol of its space group.
    crystals: Vec<usize>,
    names: Vec<String>,
    groups: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    range: Option<[f64; 2]>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    excluded: Vec<[f64; 2]>,
    /// Absent in projects written before it was recorded.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    weighting: Option<LeBailWeightingRecord>,
    result: LeBailResultRecord,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
enum LeBailResultRecord {
    Refined(LeBailOutcomeRecord),
    Failed(String),
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
struct LeBailOutcomeRecord {
    wavelength: f64,
    /// 2θ interval of the Chebyshev polynomial, and its coefficients.
    background_range: [f64; 2],
    background: Vec<Real>,
    peak_window: f64,
    shared_widths: bool,
    max_fwhm: f64,
    phases: Vec<LeBailPhaseRecord>,
    errors: Vec<(LeBailParameterRecord, Real)>,
    statistics: LeBailStatisticsRecord,
    stage_rwp: Vec<(LeBailStageRecord, Real)>,
    stopped: bool,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
struct LeBailPhaseRecord {
    cell: [f64; 6],
    /// U, V, W, η₀, η₁.
    width: [Real; 5],
    reflections: Vec<LeBailReflectionRecord>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
struct LeBailReflectionRecord {
    hkl: [i32; 3],
    multiplicity: usize,
    intensity: Real,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
struct LeBailStatisticsRecord {
    rwp: Real,
    rp: Real,
    rexp: Real,
    reduced_chi2: Real,
    points: usize,
    parameters: usize,
    /// Missing in projects saved before the factor existed: unknown (NaN) until refined again.
    #[serde(default)]
    correlation_factor: Option<Real>,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
enum LeBailParameterRecord {
    Background {
        order: usize,
    },
    Cell {
        phase: usize,
        parameter: ParameterRecord,
    },
    Width {
        phase: usize,
        parameter: WidthRecord,
    },
}

impl From<LeBailParameter> for LeBailParameterRecord {
    fn from(parameter: LeBailParameter) -> Self {
        match parameter {
            LeBailParameter::Background(order) => Self::Background { order },
            LeBailParameter::Cell { phase, parameter } => Self::Cell {
                phase,
                parameter: parameter.into(),
            },
            LeBailParameter::Width { phase, parameter } => Self::Width {
                phase,
                parameter: parameter.into(),
            },
        }
    }
}

impl From<LeBailParameterRecord> for LeBailParameter {
    fn from(record: LeBailParameterRecord) -> Self {
        match record {
            LeBailParameterRecord::Background { order } => Self::Background(order),
            LeBailParameterRecord::Cell { phase, parameter } => Self::Cell {
                phase,
                parameter: parameter.into(),
            },
            LeBailParameterRecord::Width { phase, parameter } => Self::Width {
                phase,
                parameter: parameter.into(),
            },
        }
    }
}

impl LeBailRecord {
    fn new(session: &LeBailSession) -> Self {
        let pair = |(low, high): (f64, f64)| [low, high];
        Self {
            profile: session.profile,
            crystals: session.crystals.clone(),
            names: session.names.clone(),
            groups: session.groups.clone(),
            range: session.range.map(pair),
            excluded: session.excluded.iter().copied().map(pair).collect(),
            weighting: session.weighting.map(Into::into),
            result: match &session.result {
                Ok(outcome) => LeBailResultRecord::Refined(LeBailOutcomeRecord::new(outcome)),
                Err(message) => LeBailResultRecord::Failed(message.clone()),
            },
        }
    }
}

impl LeBailOutcomeRecord {
    fn new(outcome: &LeBailOutcome) -> Self {
        let model = &outcome.model;
        let (low, high) = model.background.range();
        let s = &outcome.statistics;
        Self {
            wavelength: model.wavelength,
            background_range: [low, high],
            background: model
                .background
                .coefficients()
                .iter()
                .copied()
                .map(Real)
                .collect(),
            peak_window: model.peak_window,
            shared_widths: model.shared_widths,
            max_fwhm: model.max_fwhm,
            phases: model
                .phases
                .iter()
                .map(|phase| LeBailPhaseRecord {
                    cell: phase.cell().parameters(),
                    width: [
                        phase.width.u,
                        phase.width.v,
                        phase.width.w,
                        phase.width.eta0,
                        phase.width.eta1,
                    ]
                    .map(Real),
                    reflections: phase
                        .reflections
                        .iter()
                        .map(|r| LeBailReflectionRecord {
                            hkl: r.hkl,
                            multiplicity: r.multiplicity,
                            intensity: Real(r.intensity),
                        })
                        .collect(),
                })
                .collect(),
            errors: outcome
                .errors
                .iter()
                .map(|&(parameter, error)| (parameter.into(), Real(error)))
                .collect(),
            statistics: LeBailStatisticsRecord {
                rwp: Real(s.rwp),
                rp: Real(s.rp),
                rexp: Real(s.rexp),
                reduced_chi2: Real(s.reduced_chi2),
                correlation_factor: Some(Real(s.correlation_factor)),
                points: s.points,
                parameters: s.parameters,
            },
            stage_rwp: outcome
                .stage_rwp
                .iter()
                .map(|&(stage, rwp)| (stage.into(), Real(rwp)))
                .collect(),
            stopped: outcome.stopped,
        }
    }

    /// The outcome again, phases constrained by their space groups (Hall symbols).
    fn into_outcome(self, groups: &[String]) -> anyhow::Result<LeBailOutcome> {
        ensure!(
            self.phases.len() == groups.len(),
            "{} phases for {} space groups",
            self.phases.len(),
            groups.len()
        );
        ensure!(
            self.wavelength.is_finite() && self.wavelength > 0.0,
            "wavelength {}",
            self.wavelength
        );
        let [low, high] = self.background_range;
        let background =
            ChebyshevBackground::new(low, high, self.background.iter().map(|c| c.0).collect())
                .ok_or_else(|| anyhow!("invalid background"))?;
        let mut model = LeBailModel::new(self.wavelength, background);
        ensure!(
            self.peak_window.is_finite() && self.peak_window > 0.0,
            "peak window {}",
            self.peak_window
        );
        model.peak_window = self.peak_window;
        model.shared_widths = self.shared_widths;
        model.max_fwhm = self.max_fwhm;
        for (index, (record, group)) in self.phases.into_iter().zip(groups).enumerate() {
            let constraints = *SpaceGroup::from_hall_symbol(group)
                .with_context(|| format!("phase {}", index + 1))?
                .constraints();
            let cell = UnitCell::from_parameters(record.cell)
                .with_context(|| format!("cell of phase {}", index + 1))?;
            let [u, v, w, eta0, eta1] = record.width.map(|value| value.0);
            let mut phase = LeBailPhase::new(
                constraints,
                &cell,
                PeakWidth {
                    u,
                    v,
                    w,
                    eta0,
                    eta1,
                },
            )
            .with_context(|| format!("phase {}", index + 1))?;
            phase.reflections = record
                .reflections
                .into_iter()
                .map(|r| LeBailReflection {
                    hkl: r.hkl,
                    multiplicity: r.multiplicity,
                    intensity: r.intensity.0,
                })
                .collect();
            model.phases.push(phase);
        }
        let parameters = model.parameters();
        let errors = self
            .errors
            .into_iter()
            .map(|(parameter, error)| {
                let parameter = LeBailParameter::from(parameter);
                ensure!(
                    parameters.contains(&parameter),
                    "no parameter {parameter:?} in the model"
                );
                Ok((parameter, error.0))
            })
            .collect::<anyhow::Result<Vec<_>>>()?;
        let s = self.statistics;
        Ok(LeBailOutcome {
            model,
            errors,
            statistics: LeBailStatistics {
                rwp: s.rwp.0,
                rp: s.rp.0,
                rexp: s.rexp.0,
                reduced_chi2: s.reduced_chi2.0,
                correlation_factor: s.correlation_factor.map_or(f64::NAN, |k| k.0),
                points: s.points,
                parameters: s.parameters,
            },
            stage_rwp: self
                .stage_rwp
                .into_iter()
                .map(|(stage, rwp)| (stage.into(), rwp.0))
                .collect(),
            stopped: self.stopped,
        })
    }
}

fn rgb(color: Color32) -> [u8; 3] {
    [color.r(), color.g(), color.b()]
}

fn color([r, g, b]: [u8; 3]) -> Color32 {
    Color32::from_rgb(r, g, b)
}

/// A number that may be non-finite: written as a JSON number when finite, else as "NaN",
/// "inf" or "-inf".
#[derive(Debug, Clone, Copy)]
struct Real(f64);

/// Equal values, or both NaN (so that a record with an unknown σ equals its copy).
impl PartialEq for Real {
    fn eq(&self, other: &Self) -> bool {
        self.0 == other.0 || (self.0.is_nan() && other.0.is_nan())
    }
}

impl Serialize for Real {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        match self.0 {
            v if v.is_finite() => serializer.serialize_f64(v),
            v if v.is_nan() => serializer.serialize_str("NaN"),
            v if v > 0.0 => serializer.serialize_str("inf"),
            _ => serializer.serialize_str("-inf"),
        }
    }
}

impl<'de> Deserialize<'de> for Real {
    fn deserialize<D: serde::Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        #[derive(Deserialize)]
        #[serde(untagged)]
        enum Repr {
            Number(f64),
            Text(String),
        }
        match Repr::deserialize(deserializer)? {
            Repr::Number(v) => Ok(Self(v)),
            Repr::Text(text) => match text.as_str() {
                "NaN" => Ok(Self(f64::NAN)),
                "inf" => Ok(Self(f64::INFINITY)),
                "-inf" => Ok(Self(f64::NEG_INFINITY)),
                _ => Err(serde::de::Error::custom(format!("not a number: {text}"))),
            },
        }
    }
}

/// Defines a stable on-disk name for each variant of an enumeration of the code, with the
/// conversions both ways (exhaustive, so a new variant cannot be forgotten).
macro_rules! record_enum {
    ($record:ident, $target:ty, { $($variant:ident = $name:literal),+ $(,)? }) => {
        #[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
        enum $record {
            $(#[serde(rename = $name)] $variant,)+
        }

        impl From<$target> for $record {
            fn from(value: $target) -> Self {
                match value {
                    $(<$target>::$variant => Self::$variant,)+
                }
            }
        }

        impl From<$record> for $target {
            fn from(value: $record) -> Self {
                match value {
                    $($record::$variant => Self::$variant,)+
                }
            }
        }
    };
}

record_enum!(ShapeRecord, PeakShape, {
    PseudoVoigt = "pseudo-voigt",
    PearsonVii = "pearson-vii",
    SplitPseudoVoigt = "split-pseudo-voigt",
    SplitPearsonVii = "split-pearson-vii",
});

record_enum!(BackgroundRecord, BackgroundKind, {
    Constant = "constant",
    Linear = "linear",
});

record_enum!(WeightingRecord, RefinementWeighting, {
    PdIndexer = "pdindexer",
    PositionErrors = "position-errors",
    Uniform = "uniform",
});

record_enum!(ChainingRecord, Chaining, {
    Chained = "chained",
    Independent = "independent",
});

record_enum!(LeBailWeightingRecord, LeBailWeighting, {
    Statistical = "statistical",
    Uniform = "uniform",
});

record_enum!(LeBailStageRecord, LeBailStage, {
    Background = "background",
    Cell = "cell",
    Width = "width",
    Shape = "shape",
    All = "all",
});

record_enum!(WidthRecord, WidthParameter, {
    U = "u",
    V = "v",
    W = "w",
    Eta0 = "eta0",
    Eta1 = "eta1",
});

record_enum!(ParameterRecord, CellParameter, {
    A = "a",
    B = "b",
    C = "c",
    Alpha = "alpha",
    Beta = "beta",
    Gamma = "gamma",
});

#[cfg(test)]
mod tests {
    use super::*;

    fn empty_project() -> ProjectFile {
        ProjectFile::from_session(&SessionView {
            profiles: Vec::new(),
            selected: None,
            crystals: &[],
            active_crystal: None,
            axis: Axis::TwoTheta,
            log_scale: false,
            offset: 0.0,
            fit_settings: &FitSettings::default(),
            intensity_options: IntensityOptions::default(),
            show_fit_panel: false,
            fit: None,
            series: None,
            le_bail_mode: false,
            le_bail_settings: &LeBailUiSettings::default(),
            le_bail: None,
        })
    }

    #[test]
    fn plain_and_compressed_json_are_read() {
        let project = empty_project();
        let text = serde_json::to_vec(&project).unwrap();
        assert_eq!(parse(&text).unwrap(), project);
        let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        encoder.write_all(&text).unwrap();
        assert_eq!(parse(&encoder.finish().unwrap()).unwrap(), project);
    }

    #[test]
    fn other_files_and_newer_versions_are_refused() {
        assert!(parse(b"2theta intensity\n1 2\n").is_err());
        assert!(parse(br#"{"format": "something-else", "version": 1}"#).is_err());
        let error =
            parse(br#"{"format": "ringo-project", "version": 99, "written_by": "Ringo 9"}"#)
                .unwrap_err()
                .to_string();
        assert!(error.contains("newer version"), "{error}");
    }

    #[test]
    fn non_finite_numbers_round_trip() {
        for value in [
            1.5,
            -0.0,
            1e-300,
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ] {
            let text = serde_json::to_string(&Real(value)).unwrap();
            let back: Real = serde_json::from_str(&text).unwrap();
            assert_eq!(back, Real(value), "{text}");
        }
        assert!(serde_json::from_str::<Real>("\"many\"").is_err());
    }

    #[test]
    fn floats_round_trip_exactly() {
        // Shortest representation written, correctly rounded reading (float_roundtrip).
        let values: Vec<f64> = (1..2000)
            .map(|i| (f64::from(i) * 0.1).sqrt() / 3.0)
            .collect();
        let text = serde_json::to_string(&values).unwrap();
        let back: Vec<f64> = serde_json::from_str(&text).unwrap();
        assert!(
            values
                .iter()
                .zip(&back)
                .all(|(a, b)| a.to_bits() == b.to_bits())
        );
    }

    #[test]
    fn project_extension_is_recognised() {
        assert!(is_project(Path::new("/data/run 1.ringo")));
        assert!(is_project(Path::new("RUN.RINGO")));
        assert!(!is_project(Path::new("run.xy")));
        assert!(!is_project(Path::new("ringo")));
    }
}
