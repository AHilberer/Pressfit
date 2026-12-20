//! Loading profiles: file dialog, drag and drop, and the dialog asking for the axis or
//! wavelength when a file does not state them.

use std::collections::VecDeque;
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use eframe::egui;
use ringo_core::axis::{energy_from_wavelength, wavelength_from_energy};
use ringo_core::{Axis, Profile};
use ringo_io::{XyData, XyError};

/// Largest relative step Δd/d accepted at the smallest d before warning that the sampling is too
/// coarse to resolve peaks (typical synchrotron peaks are a few 1e-3 wide in Δd/d).
const MAX_RELATIVE_D_STEP: f64 = 0.01;

/// Unit in which the user types the wavelength.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WavelengthUnit {
    Angstrom,
    KiloElectronVolt,
}

impl WavelengthUnit {
    fn label(self) -> &'static str {
        match self {
            WavelengthUnit::Angstrom => "Å",
            WavelengthUnit::KiloElectronVolt => "keV",
        }
    }
}

/// Parses the wavelength field. Empty text means "unknown".
pub fn parse_wavelength(text: &str, unit: WavelengthUnit) -> Result<Option<f64>, String> {
    let text = text.trim().replace(',', ".");
    if text.is_empty() {
        return Ok(None);
    }
    let value: f64 = text
        .parse()
        .map_err(|_| format!("`{text}` is not a number"))?;
    let wavelength = match unit {
        WavelengthUnit::Angstrom => (value.is_finite() && value > 0.0).then_some(value),
        WavelengthUnit::KiloElectronVolt => wavelength_from_energy(value),
    };
    wavelength
        .map(Some)
        .ok_or_else(|| "the wavelength or energy must be positive".to_owned())
}

/// Display name of a profile read from `path`: the file stem.
pub fn profile_name(path: &Path) -> String {
    path.file_stem()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_else(|| path.display().to_string())
}

/// Builds the profile from a parsed file, filling only what the file did not state.
pub fn complete(
    path: &Path,
    mut data: XyData,
    axis: Axis,
    wavelength: Option<f64>,
) -> Result<Profile, XyError> {
    if data.wavelength.is_none() {
        data.wavelength = wavelength;
    }
    Ok(data
        .into_profile(profile_name(path), Some(axis))?
        .with_path(path))
}

/// Remarks about a freshly loaded profile that the user should see.
pub fn sampling_warning(profile: &Profile) -> Option<String> {
    if profile.axis() != Axis::DSpacing {
        return None;
    }
    let x = profile.x();
    let step = (x[1] - x[0]) / x[0];
    (step > MAX_RELATIVE_D_STEP).then(|| {
        format!(
            "{}: d sampling is very coarse (Δd/d = {:.1} % at d = {:.3} Å), peaks cannot be \
             resolved; integrate again over a narrower d range",
            profile.name(),
            step * 100.0,
            x[0]
        )
    })
}

/// A file read successfully but missing its axis and/or wavelength.
pub struct PendingFile {
    pub path: PathBuf,
    pub data: XyData,
}

impl PendingFile {
    fn needs_axis(&self) -> bool {
        self.data.axis.is_none()
    }

    fn needs_wavelength(&self) -> bool {
        self.data.wavelength.is_none()
    }
}

/// Whether a parsed file can be loaded without asking anything.
pub fn is_complete(data: &XyData) -> bool {
    data.axis.is_some() && data.wavelength.is_some()
}

/// What the user decided in the dialog this frame.
pub enum DialogAction {
    /// Load the current file (or every pending file) with these values.
    Load {
        axis: Axis,
        wavelength: Option<f64>,
        all: bool,
    },
    Skip,
    CancelAll,
}

/// Values typed in the "missing information" dialog, kept between files.
pub struct MissingInfoDialog {
    pub axis: Axis,
    pub wavelength_text: String,
    pub unit: WavelengthUnit,
    pub apply_to_all: bool,
    pub error: Option<String>,
    /// Last wavelength used (Å), remembered between sessions.
    pub last_wavelength: Option<f64>,
}

impl Default for MissingInfoDialog {
    fn default() -> Self {
        Self {
            axis: Axis::TwoTheta,
            wavelength_text: String::new(),
            unit: WavelengthUnit::Angstrom,
            apply_to_all: false,
            error: None,
            last_wavelength: None,
        }
    }
}

impl MissingInfoDialog {
    /// Pre-fills the wavelength field with the last value used.
    pub fn remember_wavelength(&mut self, wavelength: f64) {
        self.last_wavelength = Some(wavelength);
        self.wavelength_text = match self.unit {
            WavelengthUnit::Angstrom => format!("{wavelength}"),
            WavelengthUnit::KiloElectronVolt => {
                format!("{:.4}", energy_from_wavelength(wavelength).unwrap_or(0.0))
            }
        };
    }

    /// Rewrites the typed value in the newly selected unit, so that switching between Å and keV
    /// keeps the same wavelength instead of reinterpreting the number.
    fn convert_text(&mut self, previous: WavelengthUnit) {
        if let Ok(Some(wavelength)) = parse_wavelength(&self.wavelength_text, previous) {
            self.remember_wavelength(wavelength);
        }
    }

    /// Shows the dialog for the first file of `queue`. Returns the user's decision, if any.
    pub fn show(
        &mut self,
        ctx: &egui::Context,
        queue: &VecDeque<PendingFile>,
    ) -> Option<DialogAction> {
        let file = queue.front()?;
        let remaining = queue.len() - 1;
        let mut action = None;
        egui::Modal::new(egui::Id::unique("missing_info_dialog")).show(ctx, |ui| {
            ui.set_width(380.0);
            crate::app::panel_heading(ui, "Missing information");
            ui.label(egui::RichText::new(file.path.display().to_string()).weak());
            ui.add_space(6.0);
            egui::Grid::new("missing_info_grid")
                .num_columns(2)
                .spacing([12.0, 8.0])
                .show(ui, |ui| {
                    if file.needs_axis() {
                        ui.label("First column");
                        ui.horizontal(|ui| {
                            for axis in [Axis::TwoTheta, Axis::DSpacing, Axis::Q] {
                                ui.selectable_value(&mut self.axis, axis, axis.label());
                            }
                        });
                        ui.end_row();
                    }
                    if file.needs_wavelength() {
                        ui.label("Wavelength");
                        ui.horizontal(|ui| {
                            ui.add(
                                egui::TextEdit::singleline(&mut self.wavelength_text)
                                    .desired_width(110.0)
                                    .hint_text("unknown"),
                            );
                            let previous = self.unit;
                            for unit in [WavelengthUnit::Angstrom, WavelengthUnit::KiloElectronVolt]
                            {
                                ui.selectable_value(&mut self.unit, unit, unit.label());
                            }
                            if self.unit != previous {
                                self.convert_text(previous);
                            }
                        });
                        ui.end_row();
                    }
                });
            if file.needs_wavelength() {
                ui.weak("Leave empty if unknown: the profile then stays on its own axis.");
            }
            if remaining > 0 {
                ui.checkbox(
                    &mut self.apply_to_all,
                    format!("Use for the {remaining} other file(s) as well"),
                );
            }
            if let Some(error) = &self.error {
                ui.colored_label(ui.visuals().error_fg_color, error);
            }
            ui.add_space(6.0);
            ui.horizontal(|ui| {
                if ui.button("Load").clicked() || ui.input(|i| i.key_pressed(egui::Key::Enter)) {
                    match parse_wavelength(&self.wavelength_text, self.unit) {
                        Ok(wavelength) => {
                            self.error = None;
                            action = Some(DialogAction::Load {
                                axis: self.axis,
                                wavelength,
                                all: self.apply_to_all,
                            });
                        }
                        Err(e) => self.error = Some(e),
                    }
                }
                if ui.button("Skip file").clicked() {
                    action = Some(DialogAction::Skip);
                }
                if ui.button("Cancel").clicked() || ui.input(|i| i.key_pressed(egui::Key::Escape)) {
                    action = Some(DialogAction::CancelAll);
                }
            });
        });
        action
    }
}

/// What a file dialog is for.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FileRequest {
    /// Open `.xy` profiles.
    OpenProfiles,
    /// Import crystal structures from CIF files.
    OpenCif,
    /// Open a project (`.ringo`).
    OpenProject,
    /// Save the session as a project, under a suggested file name.
    SaveProject {
        /// Suggested file name.
        file_name: String,
    },
    /// Save a crystal of the session as CIF, under a suggested file name.
    SaveCif {
        /// The CIF, written when the export was asked for.
        text: String,
        /// Suggested file name.
        file_name: String,
    },
    /// Save the table of the peak fits as CSV.
    SaveFitTable {
        /// Suggested file name.
        file_name: String,
    },
    /// Save the results of the series as CSV.
    SaveSeries {
        /// Suggested file name.
        file_name: String,
    },
    /// Save a Le Bail result as JSON.
    SaveLeBail {
        /// The JSON, written when the export was asked for.
        text: String,
        /// Suggested file name.
        file_name: String,
    },
}

/// Native file dialog run on a background thread so the window keeps repainting.
#[derive(Default)]
pub struct FilePicker {
    receiver: Option<mpsc::Receiver<(FileRequest, Vec<PathBuf>)>>,
}

impl FilePicker {
    pub fn is_open(&self) -> bool {
        self.receiver.is_some()
    }

    /// Opens the dialog unless one is already open.
    pub fn open(&mut self, ctx: &egui::Context, directory: Option<PathBuf>, request: FileRequest) {
        if self.is_open() {
            return;
        }
        let (sender, receiver) = mpsc::channel();
        let ctx = ctx.clone();
        std::thread::spawn(move || {
            let mut dialog = rfd::FileDialog::new();
            if let Some(dir) = directory {
                dialog = dialog.set_directory(dir);
            }
            let files = match &request {
                FileRequest::OpenProfiles => dialog
                    .set_title("Open integrated profiles")
                    .add_filter("Integrated profiles (.xy)", &["xy", "XY"])
                    .add_filter("Ringo project (.ringo)", &["ringo"])
                    .add_filter("All files", &["*"])
                    .pick_files()
                    .unwrap_or_default(),
                FileRequest::OpenProject => dialog
                    .set_title("Open project")
                    .add_filter("Ringo project (.ringo)", &["ringo", "RINGO"])
                    .add_filter("All files", &["*"])
                    .pick_file()
                    .into_iter()
                    .collect(),
                FileRequest::SaveProject { file_name } => dialog
                    .set_title("Save project")
                    .add_filter("Ringo project (.ringo)", &["ringo"])
                    .set_file_name(file_name)
                    .save_file()
                    .into_iter()
                    .collect(),
                FileRequest::OpenCif => dialog
                    .set_title("Import crystal structures")
                    .add_filter("Crystallographic Information File (.cif)", &["cif", "CIF"])
                    .add_filter("All files", &["*"])
                    .pick_files()
                    .unwrap_or_default(),
                FileRequest::SaveFitTable { file_name } => dialog
                    .set_title("Export fit table")
                    .add_filter("Comma-separated values (.csv)", &["csv"])
                    .set_file_name(file_name)
                    .save_file()
                    .into_iter()
                    .collect(),
                FileRequest::SaveSeries { file_name } => dialog
                    .set_title("Export series")
                    .add_filter("Comma-separated values (.csv)", &["csv"])
                    .set_file_name(file_name)
                    .save_file()
                    .into_iter()
                    .collect(),
                FileRequest::SaveLeBail { file_name, .. } => dialog
                    .set_title("Export Le Bail result")
                    .add_filter("JSON (.json)", &["json"])
                    .set_file_name(file_name)
                    .save_file()
                    .into_iter()
                    .collect(),
                FileRequest::SaveCif { file_name, .. } => dialog
                    .set_title("Export crystal structure")
                    .add_filter("Crystallographic Information File (.cif)", &["cif"])
                    .set_file_name(file_name)
                    .save_file()
                    .into_iter()
                    .collect(),
            };
            // The receiver may be gone if the window closed meanwhile: nothing to do then.
            let _ = sender.send((request, files));
            ctx.request_repaint();
        });
        self.receiver = Some(receiver);
    }

    /// The request and the files chosen by the user, once the dialog has closed (no file if it
    /// was cancelled).
    pub fn poll(&mut self) -> Option<(FileRequest, Vec<PathBuf>)> {
        let result = self.receiver.as_ref()?.try_recv();
        match result {
            Ok(answer) => {
                self.receiver = None;
                Some(answer)
            }
            Err(mpsc::TryRecvError::Empty) => None,
            Err(mpsc::TryRecvError::Disconnected) => {
                self.receiver = None;
                None
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;
    use ringo_io::parse_xy;

    #[test]
    fn parses_wavelength_in_both_units() {
        assert_eq!(parse_wavelength("  ", WavelengthUnit::Angstrom), Ok(None));
        assert_eq!(
            parse_wavelength("0,3738", WavelengthUnit::Angstrom),
            Ok(Some(0.3738))
        );
        let w = parse_wavelength("33.1686", WavelengthUnit::KiloElectronVolt)
            .unwrap()
            .unwrap();
        assert_relative_eq!(w, 0.3738, epsilon = 1e-5);
        assert!(parse_wavelength("-1", WavelengthUnit::Angstrom).is_err());
        assert!(parse_wavelength("abc", WavelengthUnit::KiloElectronVolt).is_err());
    }

    #[test]
    fn switching_unit_keeps_the_wavelength() {
        let mut dialog = MissingInfoDialog::default();
        dialog.remember_wavelength(0.3738);
        dialog.unit = WavelengthUnit::KiloElectronVolt;
        dialog.convert_text(WavelengthUnit::Angstrom);
        assert_eq!(dialog.wavelength_text, "33.1686");
        dialog.unit = WavelengthUnit::Angstrom;
        dialog.convert_text(WavelengthUnit::KiloElectronVolt);
        let back = parse_wavelength(&dialog.wavelength_text, WavelengthUnit::Angstrom);
        assert_relative_eq!(back.unwrap().unwrap(), 0.3738, epsilon = 1e-5);
    }

    #[test]
    fn completes_only_missing_fields() {
        let path = Path::new("/data/run_001.xy");
        let data = parse_xy("# wavelength_m: 3.738e-11\n1 2\n3 4\n").unwrap();
        assert!(!is_complete(&data));
        let p = complete(path, data, Axis::DSpacing, Some(1.0)).unwrap();
        assert_eq!(p.name(), "run_001");
        assert_eq!(p.axis(), Axis::DSpacing);
        assert_relative_eq!(p.wavelength().unwrap(), 0.3738, epsilon = 1e-12);
        assert_eq!(p.path(), Some(path));

        let data = parse_xy("#2th_deg I\n1 2\n3 4\n").unwrap();
        let p = complete(path, data, Axis::Q, None).unwrap();
        assert_eq!(p.axis(), Axis::TwoTheta);
        assert_eq!(p.wavelength(), None);
    }

    #[test]
    fn warns_about_coarse_d_sampling() {
        let corpus = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/xy");
        let coarse = ringo_io::read_xy(corpus.join("gold_pyFAI_d.xy")).unwrap();
        assert!(sampling_warning(&coarse).unwrap().contains("coarse"));
        let fine = ringo_io::read_xy(corpus.join("gold_pyFAI.xy")).unwrap();
        assert_eq!(sampling_warning(&fine), None);
        let fine_d = Profile::new(
            "d",
            Axis::DSpacing,
            vec![1.0, 1.001, 1.002],
            vec![0.0; 3],
            None,
        )
        .unwrap();
        assert_eq!(sampling_warning(&fine_d), None);
    }
}
