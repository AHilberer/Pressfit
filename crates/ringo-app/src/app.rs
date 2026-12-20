//! Main window: menu and toolbar, profile and crystal lists, plot area, inspector and status
//! bar.
//!
//! The window only holds interface state and calls the library crates; no science lives here.

use std::collections::VecDeque;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use eframe::egui::{self, Align, Key, KeyboardShortcut, Layout, Modifiers, RichText};
use ringo_core::axis::convert;
use ringo_core::{Axis, Profile};
use ringo_cryst::{CellParameter, Crystal, Hkl, IntensityOptions};

use crate::batch::{BatchInput, BatchJob, BatchProfile, BatchRun};
use crate::crystals::{
    self, COARSE_FACTOR, CRYSTAL_PALETTE, FINE_STEP, LibraryAction, LibraryWindow, SessionCrystal,
    StructureEditor,
};
use crate::fitting::{self, FitAction, FitInput, FitJob, FitSession, FitSettings, PanelState};
use crate::help::{self, HelpWindow, Topic};
use crate::history::{self, CrystalState, History, Shared, Snapshot};
use crate::lebail::{
    LeBailAction, LeBailInput, LeBailJob, LeBailPanelState, LeBailSession, LeBailUiSettings,
    PhaseInput,
};
use crate::loading::WavelengthUnit;
use crate::loading::{self, DialogAction, FilePicker, FileRequest, MissingInfoDialog, PendingFile};
use crate::plot::{
    self, CrystalOverlay, ExclusionEvent, LineDragEvent, LineHit, PALETTE, PlotContext, PlotEntry,
    PlotSettings, Readout,
};
use crate::prefs::{self, Preferences};
use crate::project::{self, ProjectEvent, ProjectFile, ProjectJob, Session, SessionView};
use crate::series::{SeriesAction, SeriesWindow};

pub(crate) const QUIT: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::Q);
pub(crate) const OPEN: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::O);
pub(crate) const LIBRARY: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::L);
pub(crate) const IMPORT_CIF: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::I);
pub(crate) const REMOVE_PROFILE: KeyboardShortcut =
    KeyboardShortcut::new(Modifiers::COMMAND, Key::Backspace);
pub(crate) const OPEN_PROJECT: KeyboardShortcut =
    KeyboardShortcut::new(Modifiers::COMMAND.plus(Modifiers::SHIFT), Key::O);
pub(crate) const SAVE: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::S);
pub(crate) const UNDO: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::Z);
pub(crate) const REDO: KeyboardShortcut =
    KeyboardShortcut::new(Modifiers::COMMAND.plus(Modifiers::SHIFT), Key::Z);
/// Second shortcut for redo, usual on Windows and Linux.
pub(crate) const REDO_ALT: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::Y);
pub(crate) const SAVE_AS: KeyboardShortcut =
    KeyboardShortcut::new(Modifiers::COMMAND.plus(Modifiers::SHIFT), Key::S);

/// Range accepted for the saved interface scale.
const UI_SCALE_MIN: f32 = 0.7;
const UI_SCALE_MAX: f32 = 2.0;

/// Mode of the fit panel.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum FitMode {
    /// Peak-by-peak fits, then refinement of the active crystal's cell (as PDIndexer).
    Peaks,
    /// Le Bail refinement of the whole profile with the visible crystals.
    LeBail,
}

/// A line of the active crystal being dragged on the plot.
#[derive(Debug, Clone, Copy, PartialEq)]
struct LineDrag {
    crystal: usize,
    hkl: Hkl,
}

/// Severity of the message shown in the status bar.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum StatusKind {
    Info,
    Warning,
    Error,
}

/// Outcome of loading a batch of files, summarised in the status bar.
#[derive(Default)]
struct LoadReport {
    loaded: usize,
    /// Crystals imported from CIF files.
    imported: usize,
    warnings: Vec<String>,
    errors: Vec<String>,
}

/// A profile in the session, with how it is drawn. The data are never changed once loaded:
/// they are shared with the undo history and compared by identity.
#[derive(Clone)]
pub(crate) struct LoadedProfile {
    pub(crate) profile: Arc<Profile>,
    pub(crate) color: egui::Color32,
    pub(crate) visible: bool,
}

impl PartialEq for LoadedProfile {
    fn eq(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.profile, &other.profile)
            && self.color == other.color
            && self.visible == other.visible
    }
}

/// The application and all of its interface state.
pub struct RingoApp {
    profiles: Vec<LoadedProfile>,
    selected: Option<usize>,
    plot: PlotSettings,
    /// Axis drawn at the previous frame, to re-fit the view when it changes.
    drawn_axis: Option<Axis>,
    /// Pointer position over the plot at the previous frame: (x on the plot axis, intensity).
    pointer: Option<(f64, f64)>,
    /// x range of the plot view at the last frame (plot axis units).
    view_x: Option<(f64, f64)>,
    /// The left button draws Le Bail excluded regions on the plot.
    exclude_mode: bool,
    /// Visible profiles that could not be drawn at the previous frame, with the reason.
    skipped: Vec<String>,
    show_profiles: bool,
    show_inspector: bool,
    status: Option<(StatusKind, String)>,
    file_picker: FilePicker,
    /// Files waiting for the user to give their axis and/or wavelength.
    pending: VecDeque<PendingFile>,
    missing_info: MissingInfoDialog,
    /// Folder of the last loaded file, where the file dialog opens.
    last_dir: Option<PathBuf>,
    /// Most recently loaded files, most recent first.
    recent_files: Vec<PathBuf>,
    /// Crystals of the session (the working list, distinct from the library).
    crystals: Vec<SessionCrystal>,
    /// The crystal that is adjusted and fitted.
    active_crystal: Option<usize>,
    /// Built-in crystals.
    library: Vec<Crystal>,
    library_window: LibraryWindow,
    structure_editor: StructureEditor,
    intensity_options: IntensityOptions,
    line_drag: Option<LineDrag>,
    /// Crystal line under the pointer at the previous frame.
    hovered_line: Option<LineHit>,
    fit_settings: FitSettings,
    /// Last peak fits and refinement.
    /// Shared with the undo history (copied when changed, `Arc::make_mut`).
    fit_session: Option<Arc<FitSession>>,
    fit_job: FitJob,
    show_fit_panel: bool,
    /// Peak-by-peak fits or Le Bail refinement (switch of the toolbar).
    fit_mode: FitMode,
    le_bail_settings: LeBailUiSettings,
    /// Last Le Bail refinement (not in the undo history nor in projects yet).
    le_bail_session: Option<Arc<LeBailSession>>,
    le_bail_job: LeBailJob,
    /// Fits of the active crystal on every profile (sequential analysis).
    /// Shared with the undo history (copied when changed, `Arc::make_mut`).
    batch: Option<Arc<BatchRun>>,
    batch_job: BatchJob,
    series_window: SeriesWindow,
    help_window: HelpWindow,
    /// File of the project, once opened or saved: where Save writes.
    project_path: Option<PathBuf>,
    project_job: ProjectJob,
    /// Project to open at the next frame (asked where no egui context is at hand).
    project_to_open: Option<PathBuf>,
    /// File chosen in the save dialog, saved at the next frame.
    project_to_save: Option<PathBuf>,
    /// History state being written by the running save.
    saving_id: Option<u64>,
    /// Undo and redo of the session; also knows whether it is saved.
    history: History<Snapshot>,
    /// The session changed this frame only to follow the navigation (not an undo step).
    navigation_change: bool,
    /// The window asked to close with unsaved work: the user is asked what to do.
    confirm_close: bool,
    /// Close the window once the running save succeeds.
    close_after_save: bool,
    /// The user agreed to close without saving.
    allow_close: bool,
    /// Window title last sent.
    title: String,
    /// Project waiting for the user to confirm that it replaces the session.
    confirm_open: Option<PathBuf>,
    /// Scale of the whole interface (egui zoom factor; Ctrl+= and Ctrl+- change it too).
    ui_scale: f32,
    /// The saved scale has been given to egui (done on the first frame).
    ui_scale_applied: bool,
    /// The left button went down over a line of the active crystal and is still held: the
    /// gesture grabs the line even if the pointer leaves it before the drag is recognised.
    pressed_on_line: bool,
}

impl RingoApp {
    /// Creates the application and applies the Ringo look to `ctx`.
    pub fn new(ctx: &egui::Context) -> Self {
        ctx.all_styles_mut(|style| {
            style.spacing.item_spacing = egui::vec2(8.0, 6.0);
            style.spacing.button_padding = egui::vec2(8.0, 4.0);
            // The heading style sizes the title bars of the windows: as large as the body text
            // (egui's 18 px made them stand out). Panel titles keep 18 px (`panel_heading`).
            style.text_styles.insert(
                egui::TextStyle::Heading,
                egui::FontId::proportional(WINDOW_TITLE_SIZE),
            );
        });
        Self {
            profiles: Vec::new(),
            selected: None,
            plot: PlotSettings::default(),
            drawn_axis: None,
            pointer: None,
            view_x: None,
            exclude_mode: false,
            skipped: Vec::new(),
            show_profiles: true,
            show_inspector: true,
            status: None,
            file_picker: FilePicker::default(),
            pending: VecDeque::new(),
            missing_info: MissingInfoDialog::default(),
            last_dir: None,
            recent_files: Vec::new(),
            crystals: Vec::new(),
            active_crystal: None,
            library: ringo_cryst::builtin_crystals().unwrap_or_default(),
            library_window: LibraryWindow::default(),
            structure_editor: StructureEditor::default(),
            intensity_options: IntensityOptions::default(),
            line_drag: None,
            hovered_line: None,
            pressed_on_line: false,
            fit_settings: FitSettings::default(),
            fit_session: None,
            fit_job: FitJob::default(),
            show_fit_panel: false,
            fit_mode: FitMode::Peaks,
            le_bail_settings: LeBailUiSettings::default(),
            le_bail_session: None,
            le_bail_job: LeBailJob::default(),
            batch: None,
            batch_job: BatchJob::default(),
            series_window: SeriesWindow::default(),
            help_window: HelpWindow::default(),
            project_path: None,
            project_job: ProjectJob::default(),
            project_to_open: None,
            project_to_save: None,
            saving_id: None,
            history: History::new(Snapshot {
                profiles: Vec::new(),
                crystals: Vec::new(),
                fit_settings: FitSettings::default(),
                intensity_options: IntensityOptions::default(),
                fit_session: None,
                batch: None,
                le_bail_settings: LeBailUiSettings::default(),
                le_bail_session: None,
            }),
            navigation_change: false,
            confirm_close: false,
            close_after_save: false,
            allow_close: false,
            title: "Ringo".to_owned(),
            confirm_open: None,
            ui_scale: Preferences::default().ui_scale,
            ui_scale_applied: false,
        }
    }

    /// Restores the state saved by [`RingoApp::preferences`] in a previous session.
    pub fn with_preferences(mut self, prefs: Preferences) -> Self {
        self.recent_files = prefs.recent_files;
        self.last_dir = prefs.last_dir;
        self.missing_info.axis = prefs.missing_axis.into();
        self.missing_info.unit = if prefs.wavelength_in_kev {
            WavelengthUnit::KiloElectronVolt
        } else {
            WavelengthUnit::Angstrom
        };
        if let Some(w) = prefs.last_wavelength {
            self.missing_info.remember_wavelength(w);
        }
        self.plot.axis = prefs.plot_axis.into();
        self.plot.log_scale = prefs.log_scale;
        self.plot.line_labels = prefs.line_labels;
        self.plot.line_intensities = prefs.line_intensities;
        self.plot.full_height_lines = prefs.full_height_lines;
        self.show_profiles = prefs.show_profiles;
        self.show_inspector = prefs.show_inspector;
        self.ui_scale = prefs.ui_scale.clamp(UI_SCALE_MIN, UI_SCALE_MAX);
        self
    }

    /// What should be remembered for the next session.
    pub fn preferences(&self) -> Preferences {
        Preferences {
            recent_files: self.recent_files.clone(),
            last_dir: self.last_dir.clone(),
            last_wavelength: self.missing_info.last_wavelength,
            wavelength_in_kev: self.missing_info.unit == WavelengthUnit::KiloElectronVolt,
            missing_axis: self.missing_info.axis.into(),
            plot_axis: self.plot.axis.into(),
            log_scale: self.plot.log_scale,
            line_labels: self.plot.line_labels,
            line_intensities: self.plot.line_intensities,
            full_height_lines: self.plot.full_height_lines,
            show_profiles: self.show_profiles,
            show_inspector: self.show_inspector,
            ui_scale: self.ui_scale,
        }
    }

    /// Opens files of any kind Ringo reads: CIF files become crystals, a project replaces
    /// the session, the others are read as profiles.
    pub fn open_files(&mut self, paths: &[PathBuf]) {
        let (cifs, others): (Vec<PathBuf>, Vec<PathBuf>) =
            paths.iter().cloned().partition(|path| is_cif(path));
        self.load_files(&others);
        self.import_cifs(&cifs);
    }

    /// Reads `.xy` files. Complete files are added at once; files lacking their axis or
    /// wavelength wait for the "missing information" dialog. Results go to the status bar.
    /// A project (`.ringo`) among them is opened instead, at the next frame.
    pub fn load_files(&mut self, paths: &[PathBuf]) {
        let (projects, paths): (Vec<&PathBuf>, Vec<&PathBuf>) =
            paths.iter().partition(|path| project::is_project(path));
        if let Some(&path) = projects.first() {
            self.project_to_open = Some(path.clone());
        }
        if paths.is_empty() {
            return;
        }
        let mut report = LoadReport::default();
        for path in paths {
            match ringo_io::read_xy_data(path) {
                Ok(data) => {
                    report.warnings.extend(
                        data.warnings
                            .iter()
                            .map(|w| format!("{}: {w}", file_name(path))),
                    );
                    if loading::is_complete(&data) {
                        // Axis and wavelength come from the file; the fallbacks are unused.
                        let result = loading::complete(path, data, Axis::TwoTheta, None);
                        self.add_result(path, result, &mut report);
                    } else {
                        self.pending.push_back(PendingFile {
                            path: path.clone(),
                            data,
                        });
                    }
                }
                Err(e) => report.errors.push(format!("{}: {e}", file_name(path))),
            }
        }
        self.report(report);
    }

    fn add_result(
        &mut self,
        path: &Path,
        result: Result<Profile, ringo_io::XyError>,
        report: &mut LoadReport,
    ) {
        match result {
            Ok(profile) => {
                report.warnings.extend(loading::sampling_warning(&profile));
                if let Some(w) = profile.wavelength() {
                    self.missing_info.remember_wavelength(w);
                }
                self.last_dir = path.parent().map(Path::to_path_buf);
                prefs::push_recent(&mut self.recent_files, path);
                let color = self.next_profile_color();
                self.profiles.push(LoadedProfile {
                    profile: Arc::new(profile),
                    color,
                    visible: true,
                });
                self.selected = Some(self.profiles.len() - 1);
                report.loaded += 1;
            }
            Err(e) => report.errors.push(format!("{}: {e}", file_name(path))),
        }
    }

    /// First palette colour not used by a loaded profile, so that removing profiles does not
    /// lead to two profiles of the same colour; cycles once the palette is exhausted.
    fn next_profile_color(&self) -> egui::Color32 {
        PALETTE
            .iter()
            .copied()
            .find(|c| self.profiles.iter().all(|e| e.color != *c))
            .unwrap_or(PALETTE[self.profiles.len() % PALETTE.len()])
    }

    /// Why profiles and crystals cannot be removed right now, if they cannot: a running fit or
    /// series refers to them by their place in the lists.
    fn removal_blocker(&self) -> Option<&'static str> {
        (self.fitting() || self.batch_job.is_running())
            .then_some("Wait for the running fit to finish")
    }

    /// Removes the profile at `index` from the session, with its peak fits.
    fn remove_profile(&mut self, index: usize) {
        if index >= self.profiles.len() {
            return;
        }
        if let Some(reason) = self.removal_blocker() {
            self.status = Some((StatusKind::Warning, reason.to_owned()));
            return;
        }
        let name = self.profiles.remove(index).profile.name().to_owned();
        self.le_bail_session = None;
        match self.fit_session.as_ref().map(|s| s.profile) {
            Some(p) if p == index => self.fit_session = None,
            Some(p) if p > index => {
                if let Some(session) = self.fit_session.as_mut().map(Arc::make_mut) {
                    session.profile -= 1;
                }
            }
            _ => {}
        }
        if let Some(batch) = self.batch.as_mut().map(Arc::make_mut) {
            batch.profile_removed(index);
            if batch.total == 0 {
                self.batch = None;
            }
        }
        self.selected = match self.selected {
            Some(s) if s == index => index
                .checked_sub(1)
                .or((!self.profiles.is_empty()).then_some(0)),
            Some(s) if s > index => Some(s - 1),
            other => other,
        };
        self.status = Some((StatusKind::Info, format!("Removed {name}")));
    }

    /// Removes every profile from the session.
    fn remove_all_profiles(&mut self) {
        if let Some(reason) = self.removal_blocker() {
            self.status = Some((StatusKind::Warning, reason.to_owned()));
            return;
        }
        let count = self.profiles.len();
        self.profiles.clear();
        self.selected = None;
        self.fit_session = None;
        self.le_bail_session = None;
        self.batch = None;
        self.drawn_axis = None;
        self.status = Some((StatusKind::Info, format!("Removed {count} profile(s)")));
    }

    fn report(&mut self, report: LoadReport) {
        let mut parts = Vec::new();
        if report.loaded > 0 {
            parts.push(format!("Loaded {} profile(s)", report.loaded));
        }
        if report.imported > 0 {
            parts.push(format!("Imported {} crystal(s)", report.imported));
        }
        if !self.pending.is_empty() {
            parts.push(format!("{} file(s) need information", self.pending.len()));
        }
        parts.extend(report.errors.iter().cloned());
        parts.extend(report.warnings.iter().cloned());
        let kind = if !report.errors.is_empty() {
            StatusKind::Error
        } else if !report.warnings.is_empty() {
            StatusKind::Warning
        } else {
            StatusKind::Info
        };
        if !parts.is_empty() {
            self.status = Some((kind, parts.join("  ·  ")));
        }
    }

    /// Adds a crystal to the session and makes it active.
    fn add_crystal(&mut self, crystal: Crystal) -> Result<(), ringo_cryst::CrystError> {
        let color = CRYSTAL_PALETTE[self.crystals.len() % CRYSTAL_PALETTE.len()];
        let session = SessionCrystal::new(crystal, color)?;
        self.crystals.push(session);
        self.set_active_crystal(Some(self.crystals.len() - 1));
        Ok(())
    }

    fn set_active_crystal(&mut self, index: Option<usize>) {
        self.active_crystal = index.filter(|&i| i < self.crystals.len());
        self.line_drag = None;
    }

    fn active_mut(&mut self) -> Option<&mut SessionCrystal> {
        self.active_crystal.and_then(|i| self.crystals.get_mut(i))
    }

    fn remove_crystal(&mut self, index: usize) {
        if index >= self.crystals.len() {
            return;
        }
        if let Some(reason) = self.removal_blocker() {
            self.status = Some((StatusKind::Warning, reason.to_owned()));
            return;
        }
        self.crystals.remove(index);
        self.le_bail_session = None;
        match self.batch.as_ref().map(|b| b.crystal) {
            Some(c) if c == index => {
                self.batch_job.cancel();
                self.batch = None;
            }
            Some(c) if c > index => {
                if let Some(batch) = self.batch.as_mut().map(Arc::make_mut) {
                    batch.crystal_removed();
                }
            }
            _ => {}
        }
        match self.fit_session.as_ref().map(|s| s.crystal) {
            Some(c) if c == index => self.fit_session = None,
            Some(c) if c > index => {
                if let Some(session) = self.fit_session.as_mut().map(Arc::make_mut) {
                    session.crystal -= 1;
                }
            }
            _ => {}
        }
        let active = match self.active_crystal {
            Some(a) if a == index => index
                .checked_sub(1)
                .or((!self.crystals.is_empty()).then_some(0)),
            Some(a) if a > index => Some(a - 1),
            other => other,
        };
        self.structure_editor.open = false;
        self.set_active_crystal(active);
    }

    /// Imports CIF files as session crystals; problems go to the status bar.
    pub fn import_cifs(&mut self, paths: &[PathBuf]) {
        if paths.is_empty() {
            return;
        }
        let mut report = LoadReport::default();
        for path in paths {
            let result = ringo_cryst::read_cif(path, None).and_then(|import| {
                report.warnings.extend(
                    import
                        .warnings
                        .iter()
                        .map(|w| format!("{}: {w}", file_name(path))),
                );
                if import.blocks.len() > 1 {
                    report.warnings.push(format!(
                        "{}: {} data blocks, \"{}\" read",
                        file_name(path),
                        import.blocks.len(),
                        import.block
                    ));
                }
                self.add_crystal(import.crystal)
            });
            match result {
                Ok(()) => {
                    report.imported += 1;
                    self.last_dir = path.parent().map(Path::to_path_buf);
                }
                Err(e) => report.errors.push(format!("{}: {e}", file_name(path))),
            }
        }
        self.report(report);
    }

    fn save_text(&mut self, text: &str, path: &Path) {
        self.status = Some(match std::fs::write(path, text) {
            Ok(()) => (StatusKind::Info, format!("Saved {}", path.display())),
            Err(e) => (StatusKind::Error, format!("{}: {e}", path.display())),
        });
    }

    fn request_export(&mut self, ctx: &egui::Context, index: usize) {
        if let Some(request) = self.cif_request(index) {
            self.file_picker.open(ctx, self.last_dir.clone(), request);
        }
    }

    /// The CIF is written when the export is asked for: the list of crystals may change while
    /// the file dialog is open.
    fn cif_request(&self, index: usize) -> Option<FileRequest> {
        let crystal = &self.crystals.get(index)?.crystal;
        let stem: String = crystal
            .name
            .chars()
            .map(|c| {
                if c.is_alphanumeric() || c == '-' {
                    c
                } else {
                    '_'
                }
            })
            .collect();
        Some(FileRequest::SaveCif {
            text: ringo_cryst::write_cif(crystal),
            file_name: format!("{stem}.cif"),
        })
    }

    /// Moves the lines of the active crystal by one keyboard step to the right (`direction` =
    /// 1) or left (−1) on the current axis: an isotropic dilatation.
    fn nudge_active(&mut self, direction: f64, coarse: bool) {
        let step = FINE_STEP * if coarse { COARSE_FACTOR } else { 1.0 };
        // To the right is a smaller d on the 2θ and q axes, a larger d on the d axis.
        let sign = if self.plot.axis == Axis::DSpacing {
            1.0
        } else {
            -1.0
        };
        let factor = 1.0 + sign * direction * step;
        if let Some(active) = self.active_mut()
            && let Ok(cell) = active.crystal.cell().scaled(factor)
        {
            let _ = active.set_cell(cell);
        }
    }

    /// Applies a line drag gesture from the plot.
    fn handle_line_drag(&mut self, event: LineDragEvent, shift: bool) {
        match event {
            LineDragEvent::Start(hit) => {
                if hit.active
                    && let Some(line) = self
                        .crystals
                        .get(hit.crystal)
                        .and_then(|c| c.cached_lines().get(hit.line))
                {
                    self.line_drag = Some(LineDrag {
                        crystal: hit.crystal,
                        hkl: line.hkl,
                    });
                }
            }
            LineDragEvent::Move { target_d } => {
                let Some(drag) = self.line_drag else {
                    return;
                };
                let Some(session) = self.crystals.get_mut(drag.crystal) else {
                    return;
                };
                let parameter = session.drag_parameter;
                let cell = session.crystal.cell();
                let result = match parameter.filter(|_| shift) {
                    Some(parameter) => ringo_cryst::fit_parameter_to_d(
                        session.crystal.group().constraints(),
                        cell,
                        drag.hkl,
                        parameter,
                        target_d,
                    ),
                    None => ringo_cryst::scale_to_d(cell, drag.hkl, target_d),
                };
                match result.and_then(|cell| session.set_cell(cell)) {
                    Ok(()) => {}
                    Err(e) => self.status = Some((StatusKind::Warning, e.to_string())),
                }
            }
            LineDragEvent::Stop => self.line_drag = None,
        }
    }

    /// d-spacing range (Å) covered by the visible profiles, where crystal lines are listed.
    fn visible_d_range(&self) -> Option<(f64, f64)> {
        let mut range: Option<(f64, f64)> = None;
        for entry in self.profiles.iter().filter(|e| e.visible) {
            let profile = &entry.profile;
            let (first, last) = profile.x_range();
            let to_d = |x| convert(x, profile.axis(), Axis::DSpacing, profile.wavelength()).ok();
            if let (Some(a), Some(b)) = (to_d(first), to_d(last)) {
                let (low, high) = (a.min(b), a.max(b));
                range = Some(range.map_or((low, high), |(l, h)| (l.min(low), h.max(high))));
            }
        }
        // Points near 2θ = 0 give huge d; no crystal line is useful beyond 50 Å.
        range.map(|(low, high)| (low, high.min(50.0)))
    }

    /// Applies the decision taken in the "missing information" dialog.
    fn handle_dialog(&mut self, action: DialogAction) {
        let mut report = LoadReport::default();
        match action {
            DialogAction::Load {
                axis,
                wavelength,
                all,
            } => {
                let count = if all { self.pending.len() } else { 1 };
                for file in self.pending.drain(..count).collect::<Vec<_>>() {
                    let result = loading::complete(&file.path, file.data, axis, wavelength);
                    self.add_result(&file.path, result, &mut report);
                }
            }
            DialogAction::Skip => {
                self.pending.pop_front();
            }
            DialogAction::CancelAll => self.pending.clear(),
        }
        self.missing_info.apply_to_all = false;
        self.report(report);
    }

    /// Opens the native file dialog (on a background thread).
    fn open_dialog(&mut self, ctx: &egui::Context) {
        self.file_picker
            .open(ctx, self.last_dir.clone(), FileRequest::OpenProfiles);
    }

    fn open_cif_dialog(&mut self, ctx: &egui::Context) {
        self.file_picker
            .open(ctx, self.last_dir.clone(), FileRequest::OpenCif);
    }

    fn open_project_dialog(&mut self, ctx: &egui::Context) {
        let directory = self.project_directory();
        self.file_picker
            .open(ctx, directory, FileRequest::OpenProject);
    }

    /// Folder of the project, else of the last loaded file.
    fn project_directory(&self) -> Option<PathBuf> {
        self.project_path
            .as_deref()
            .and_then(Path::parent)
            .map(Path::to_path_buf)
            .or_else(|| self.last_dir.clone())
    }

    /// Why a project cannot be opened or saved right now, if it cannot.
    fn project_blocker(&self) -> Option<&'static str> {
        if self.project_job.is_running() {
            Some("A project is being opened or saved")
        } else if self.fitting() || self.batch_job.is_running() {
            Some("Wait for the running fit to finish")
        } else {
            None
        }
    }

    /// Opens a project in the background; asks first if it would replace a session.
    fn open_project(&mut self, ctx: &egui::Context, path: PathBuf, confirmed: bool) {
        if let Some(reason) = self.project_blocker() {
            self.status = Some((StatusKind::Warning, reason.to_owned()));
            return;
        }
        if !confirmed && self.unsaved_work() {
            self.confirm_open = Some(path);
            return;
        }
        self.status = Some((StatusKind::Info, format!("Opening {}…", file_name(&path))));
        self.project_job.open(ctx, path);
    }

    fn confirm_open_dialog(&mut self, ctx: &egui::Context) {
        let Some(path) = self.confirm_open.clone() else {
            return;
        };
        let mut answer = None;
        let response = egui::Modal::new(egui::Id::unique("confirm_open_project")).show(ctx, |ui| {
            ui.set_max_width(380.0);
            ui.label(RichText::new("Open project").strong());
            ui.label(format!(
                "Open {} in place of the current session?",
                file_name(&path)
            ));
            ui.weak("The changes not saved in a project will be lost.");
            ui.add_space(4.0);
            ui.horizontal(|ui| {
                if ui.button("Open").clicked() || ui.input(|i| i.key_pressed(Key::Enter)) {
                    answer = Some(true);
                }
                if ui.button("Cancel").clicked() {
                    answer = Some(false);
                }
            });
        });
        if response.should_close() && answer.is_none() {
            answer = Some(false);
        }
        match answer {
            Some(true) => {
                self.confirm_open = None;
                self.open_project(ctx, path, true);
            }
            Some(false) => self.confirm_open = None,
            None => {}
        }
    }

    /// Saves to the project file, or asks for one.
    fn save_project(&mut self, ctx: &egui::Context) {
        match self.project_path.clone() {
            Some(path) => self.start_save(ctx, path),
            None => self.save_project_as(ctx),
        }
    }

    fn save_project_as(&mut self, ctx: &egui::Context) {
        if let Some(reason) = self.project_blocker() {
            self.status = Some((StatusKind::Warning, reason.to_owned()));
            return;
        }
        let file_name = self
            .project_path
            .as_deref()
            .map_or_else(|| format!("project.{}", project::EXTENSION), file_name);
        let directory = self.project_directory();
        self.file_picker
            .open(ctx, directory, FileRequest::SaveProject { file_name });
    }

    /// Writes the session to `path` (`.ringo` added if missing) in the background.
    fn start_save(&mut self, ctx: &egui::Context, path: PathBuf) {
        if let Some(reason) = self.project_blocker() {
            self.status = Some((StatusKind::Warning, reason.to_owned()));
            return;
        }
        if self.profiles.is_empty() && self.crystals.is_empty() {
            self.status = Some((StatusKind::Warning, "Nothing to save".to_owned()));
            return;
        }
        let path = if project::is_project(&path) {
            path
        } else {
            let mut name = path.into_os_string();
            name.push(format!(".{}", project::EXTENSION));
            PathBuf::from(name)
        };
        let project = ProjectFile::from_session(&self.session_view());
        self.saving_id = Some(self.history.current_id());
        self.status = Some((StatusKind::Info, format!("Saving {}…", file_name(&path))));
        self.project_job.save(ctx, path, project);
    }

    /// The parts of the application a project holds.
    fn session_view(&self) -> SessionView<'_> {
        SessionView {
            profiles: self
                .profiles
                .iter()
                .map(|e| (&*e.profile, e.color, e.visible))
                .collect(),
            selected: self.selected,
            crystals: &self.crystals,
            active_crystal: self.active_crystal,
            axis: self.plot.axis,
            log_scale: self.plot.log_scale,
            offset: self.plot.offset,
            fit_settings: &self.fit_settings,
            intensity_options: self.intensity_options,
            show_fit_panel: self.show_fit_panel,
            fit: self.fit_session.as_deref(),
            series: self.batch.as_deref(),
            le_bail_mode: self.fit_mode == FitMode::LeBail,
            le_bail_settings: &self.le_bail_settings,
            le_bail: self.le_bail_session.as_deref(),
        }
    }

    fn finish_project_job(&mut self, ctx: &egui::Context, event: ProjectEvent) {
        match event {
            ProjectEvent::Saved(path, Ok(())) => {
                self.status = Some((StatusKind::Info, format!("Saved {}", file_name(&path))));
                if let Some(id) = self.saving_id.take() {
                    self.history.mark_saved(id);
                }
                self.set_project_path(path);
                if std::mem::take(&mut self.close_after_save) {
                    self.allow_close = true;
                    ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                }
            }
            ProjectEvent::Opened(path, Ok(file)) => match file.into_session() {
                Ok(session) => {
                    let summary = format!(
                        "Opened {}: {} profile(s), {} crystal(s)",
                        file_name(&path),
                        session.profiles.len(),
                        session.crystals.len()
                    );
                    self.apply_session(session);
                    // A fresh history: the project as opened is the saved state.
                    self.history = History::new(self.snapshot());
                    self.status = Some((StatusKind::Info, summary));
                    self.set_project_path(path);
                }
                Err(e) => {
                    self.status = Some((StatusKind::Error, format!("{}: {e:#}", file_name(&path))));
                }
            },
            ProjectEvent::Saved(_, Err(e)) | ProjectEvent::Opened(_, Err(e)) => {
                self.saving_id = None;
                self.close_after_save = false;
                self.status = Some((StatusKind::Error, format!("{e:#}")));
            }
        }
    }

    /// Remembers the project file: Save writes there, the window title shows it.
    fn set_project_path(&mut self, path: PathBuf) {
        self.last_dir = path.parent().map(Path::to_path_buf);
        prefs::push_recent(&mut self.recent_files, &path);
        self.project_path = Some(path);
    }

    /// "run.ringo — Ringo", with a star while there are unsaved changes.
    fn update_title(&mut self, ctx: &egui::Context) {
        let title = match &self.project_path {
            Some(path) => {
                let star = if self.history.is_modified() { "*" } else { "" };
                format!("{}{star} — Ringo", file_name(path))
            }
            None => "Ringo".to_owned(),
        };
        if title != self.title {
            ctx.send_viewport_cmd(egui::ViewportCommand::Title(title.clone()));
            self.title = title;
        }
    }

    /// Whether closing or opening another project would lose work: unsaved changes to a
    /// project, or crystals (hand-set cells, fits) never saved. Profiles merely loaded are
    /// still in their files.
    fn unsaved_work(&self) -> bool {
        self.history.is_modified() && (self.project_path.is_some() || !self.crystals.is_empty())
    }

    fn confirm_close_dialog(&mut self, ctx: &egui::Context) {
        if !self.confirm_close {
            return;
        }
        enum Answer {
            Save,
            Discard,
            Cancel,
        }
        let mut answer = None;
        let response = egui::Modal::new(egui::Id::unique("confirm_close")).show(ctx, |ui| {
            ui.set_max_width(380.0);
            ui.label(RichText::new("Save changes?").strong());
            ui.label(match &self.project_path {
                Some(path) => format!("{} has unsaved changes.", file_name(path)),
                None => "The session has not been saved in a project.".to_owned(),
            });
            ui.add_space(4.0);
            ui.horizontal(|ui| {
                if ui.button("Save").clicked() {
                    answer = Some(Answer::Save);
                }
                if ui.button("Don't Save").clicked() {
                    answer = Some(Answer::Discard);
                }
                if ui.button("Cancel").clicked() {
                    answer = Some(Answer::Cancel);
                }
            });
        });
        if response.should_close() && answer.is_none() {
            answer = Some(Answer::Cancel);
        }
        match answer {
            Some(Answer::Save) => {
                self.confirm_close = false;
                self.close_after_save = true;
                self.save_project(ctx);
            }
            Some(Answer::Discard) => {
                self.confirm_close = false;
                self.allow_close = true;
                ctx.send_viewport_cmd(egui::ViewportCommand::Close);
            }
            Some(Answer::Cancel) => self.confirm_close = false,
            None => {}
        }
    }

    /// The part of the session undo restores.
    fn snapshot(&self) -> Snapshot {
        Snapshot {
            profiles: self.profiles.clone(),
            crystals: self.crystals.iter().map(CrystalState::new).collect(),
            fit_settings: self.fit_settings,
            intensity_options: self.intensity_options,
            fit_session: self.fit_session.clone().map(Shared),
            batch: self.batch.clone().map(Shared),
            le_bail_settings: self.le_bail_settings.clone(),
            le_bail_session: self.le_bail_session.clone().map(Shared),
        }
    }

    /// Whether the session is in the state `snapshot`, compared without copying it.
    fn matches_snapshot(&self, snapshot: &Snapshot) -> bool {
        self.profiles == snapshot.profiles
            && self.crystals.len() == snapshot.crystals.len()
            && snapshot
                .crystals
                .iter()
                .zip(&self.crystals)
                .all(|(state, session)| state.matches(session))
            && self.fit_settings == snapshot.fit_settings
            && self.intensity_options == snapshot.intensity_options
            && history::same(self.fit_session.as_ref(), snapshot.fit_session.as_ref())
            && history::same(self.batch.as_ref(), snapshot.batch.as_ref())
            && self.le_bail_settings == snapshot.le_bail_settings
            && history::same(
                self.le_bail_session.as_ref(),
                snapshot.le_bail_session.as_ref(),
            )
    }

    /// Records the changes of this frame in the history (`now` in seconds).
    fn track_changes(&mut self, now: f64, continuing: bool) {
        let navigation = std::mem::take(&mut self.navigation_change);
        if self.matches_snapshot(self.history.current()) {
            self.history.idle(continuing);
            return;
        }
        let snapshot = self.snapshot();
        if navigation {
            self.history.absorb(snapshot);
        } else {
            self.history.record(snapshot, now, continuing);
        }
    }

    /// Why undo and redo are unavailable right now, if they are.
    fn undo_blocker(&self) -> Option<&'static str> {
        if self.fitting() || self.batch_job.is_running() {
            Some("Wait for the running fit to finish")
        } else if self.project_job.is_running() {
            Some("A project is being opened or saved")
        } else if self.line_drag.is_some() {
            Some("A line is being dragged")
        } else {
            None
        }
    }

    fn undo(&mut self) {
        self.step_history(true);
    }

    fn redo(&mut self) {
        self.step_history(false);
    }

    fn step_history(&mut self, back: bool) {
        if let Some(reason) = self.undo_blocker() {
            self.status = Some((StatusKind::Warning, reason.to_owned()));
            return;
        }
        let state = if back {
            self.history.undo()
        } else {
            self.history.redo()
        };
        let Some(state) = state.cloned() else {
            return;
        };
        match self.restore(&state) {
            Ok(()) => {
                let text = if back { "Undone" } else { "Redone" };
                self.status = Some((StatusKind::Info, text.to_owned()));
            }
            Err(e) => self.status = Some((StatusKind::Error, e.to_string())),
        }
    }

    /// Puts the session back in the state `snapshot`; the selection and the view stay.
    fn restore(&mut self, snapshot: &Snapshot) -> Result<(), ringo_cryst::CrystError> {
        let crystals = snapshot
            .crystals
            .iter()
            .map(CrystalState::restore)
            .collect::<Result<Vec<_>, _>>()?;
        // Selection kept where it still exists, else on the last item.
        let keep = |index: Option<usize>, len: usize| {
            let last = len.checked_sub(1)?;
            Some(index.map_or(last, |i| i.min(last)))
        };
        self.profiles = snapshot.profiles.clone();
        self.selected = keep(self.selected, self.profiles.len());
        self.crystals = crystals;
        self.set_active_crystal(keep(self.active_crystal, self.crystals.len()));
        self.fit_settings = snapshot.fit_settings;
        self.intensity_options = snapshot.intensity_options;
        self.fit_session = snapshot.fit_session.as_ref().map(|s| Arc::clone(&s.0));
        self.le_bail_settings = snapshot.le_bail_settings.clone();
        self.le_bail_session = snapshot.le_bail_session.as_ref().map(|s| Arc::clone(&s.0));
        self.batch = snapshot.batch.as_ref().map(|s| Arc::clone(&s.0));
        self.hovered_line = None;
        self.pressed_on_line = false;
        self.structure_editor.refresh();
        Ok(())
    }

    /// Replaces the session by the one of a project.
    fn apply_session(&mut self, session: Session) {
        self.profiles = session
            .profiles
            .into_iter()
            .map(|(profile, color, visible)| LoadedProfile {
                profile: Arc::new(profile),
                color,
                visible,
            })
            .collect();
        self.selected = session.selected;
        self.crystals = session.crystals;
        self.set_active_crystal(session.active_crystal);
        self.plot.axis = session.axis;
        self.plot.log_scale = session.log_scale;
        self.plot.offset = session.offset;
        self.drawn_axis = None;
        self.pointer = None;
        self.skipped.clear();
        self.fit_settings = session.fit_settings;
        self.intensity_options = session.intensity_options;
        self.show_fit_panel = session.show_fit_panel;
        self.fit_session = session.fit.map(Arc::new);
        self.fit_mode = if session.le_bail_mode {
            FitMode::LeBail
        } else {
            FitMode::Peaks
        };
        self.le_bail_settings = session.le_bail_settings;
        self.le_bail_session = session.le_bail.map(Arc::new);
        self.exclude_mode = false;
        self.batch = session.series.map(Arc::new);
        self.hovered_line = None;
        self.pressed_on_line = false;
        self.structure_editor = StructureEditor::default();
        let series_open = self.series_window.open && self.batch.is_some();
        self.series_window = SeriesWindow::default();
        self.series_window.open = series_open;
    }

    fn handle_file_answer(&mut self, request: FileRequest, files: Vec<PathBuf>) {
        match request {
            FileRequest::OpenProfiles => self.load_files(&files),
            FileRequest::OpenCif => self.import_cifs(&files),
            FileRequest::OpenProject => {
                if let Some(path) = files.first() {
                    self.project_to_open = Some(path.clone());
                }
            }
            FileRequest::SaveProject { .. } => match files.first() {
                Some(path) => self.project_to_save = Some(path.clone()),
                // Save As cancelled: no longer closing after the save.
                None => self.close_after_save = false,
            },
            FileRequest::SaveCif { text, .. } | FileRequest::SaveLeBail { text, .. } => {
                if let Some(path) = files.first() {
                    self.save_text(&text, path);
                }
            }
            FileRequest::SaveFitTable { .. } => {
                if let Some(path) = files.first() {
                    self.export_fit_table(path);
                }
            }
            FileRequest::SaveSeries { .. } => {
                if let Some(path) = files.first() {
                    self.export_series(path);
                }
            }
        }
    }

    /// Why the active crystal cannot be fitted on the selected profile, if it cannot.
    fn fit_blocker(&self) -> Option<&'static str> {
        // An opened project replaces the session: a fit started meanwhile would refer to
        // profiles and crystals that are gone.
        if self.project_job.is_running() {
            Some("A project is being opened or saved")
        } else if self.selected_profile().is_none() {
            Some("Select a profile")
        } else if self.active_crystal.is_none() {
            Some("Add or select a crystal")
        } else {
            None
        }
    }

    /// A single fit or a Le Bail refinement is running (not a series).
    fn fitting(&self) -> bool {
        self.fit_job.is_running() || self.le_bail_job.is_running()
    }

    /// Why the Le Bail refinement cannot be started, if it cannot.
    fn le_bail_blocker(&self) -> Option<&'static str> {
        if self.project_job.is_running() {
            Some("A project is being opened or saved")
        } else if self.fitting() || self.batch_job.is_running() {
            Some("Wait for the running fit to finish")
        } else if self.selected_profile().is_none() {
            Some("Select a profile")
        } else if self
            .selected_profile()
            .and_then(Profile::wavelength)
            .is_none()
        {
            Some("The profile has no wavelength")
        } else if !self.crystals.iter().any(|c| c.visible) {
            Some("Tick at least one crystal (the visible crystals are the phases)")
        } else {
            None
        }
    }

    /// Le Bail refinement of the selected profile with the visible crystals, in the background.
    fn start_le_bail(&mut self, ctx: &egui::Context) {
        if let Some(reason) = self.le_bail_blocker() {
            self.status = Some((StatusKind::Warning, reason.to_owned()));
            return;
        }
        let Some(profile_index) = self.selected else {
            return;
        };
        let profile = &self.profiles[profile_index].profile;
        let Some(wavelength) = profile.wavelength() else {
            return;
        };
        let phases = self
            .crystals
            .iter()
            .enumerate()
            .filter(|(_, c)| c.visible)
            .map(|(index, c)| PhaseInput {
                crystal: index,
                name: c.crystal.name.clone(),
                crystal_data: c.crystal.clone(),
            })
            .collect();
        let input = LeBailInput {
            profile: profile_index,
            x: profile.x().to_vec(),
            y: profile.y().to_vec(),
            sigma: profile.sigma().map(<[f64]>::to_vec),
            axis: profile.axis(),
            wavelength,
            phases,
            settings: self.le_bail_settings.clone(),
        };
        self.le_bail_job.start(ctx, input);
        self.show_fit_panel = true;
        self.status = Some((StatusKind::Info, "Le Bail refinement…".to_owned()));
    }

    /// Takes the result of a finished Le Bail refinement.
    fn finish_le_bail(&mut self, session: LeBailSession) {
        self.status = Some(match &session.result {
            Ok(outcome) => (
                if outcome.stopped {
                    StatusKind::Warning
                } else {
                    StatusKind::Info
                },
                format!(
                    "Le Bail{}: Rwp = {:.2} %, χ²ᵣ = {:.3}",
                    if outcome.stopped { " (stopped)" } else { "" },
                    outcome.statistics.rwp * 100.0,
                    outcome.statistics.reduced_chi2
                ),
            ),
            Err(error) => (StatusKind::Error, format!("Le Bail: {error}")),
        });
        self.le_bail_session = Some(Arc::new(session));
    }

    fn handle_le_bail_action(&mut self, ctx: &egui::Context, action: LeBailAction) {
        match action {
            LeBailAction::Refine => self.start_le_bail(ctx),
            LeBailAction::Stop => self.le_bail_job.stop(),
            LeBailAction::ApplyCell(phase) => {
                let Some(session) = &self.le_bail_session else {
                    return;
                };
                let (Some(cell), Some(&index)) = (session.cell(phase), session.crystals.get(phase))
                else {
                    return;
                };
                if let Some(crystal) = self.crystals.get_mut(index) {
                    match crystal.set_cell(cell) {
                        Ok(()) => {
                            crystal.last_refined = Some(cell);
                            self.status = Some((
                                StatusKind::Info,
                                format!("Le Bail cell applied to {}", crystal.crystal.name),
                            ));
                        }
                        Err(e) => self.status = Some((StatusKind::Error, e.to_string())),
                    }
                }
            }
            LeBailAction::ToggleExclude => self.exclude_mode = !self.exclude_mode,
            LeBailAction::Copy => {
                if let Some(text) = self.le_bail_session.as_ref().and_then(|s| s.text()) {
                    ctx.copy_text(text);
                    self.status = Some((StatusKind::Info, "Le Bail results copied".to_owned()));
                }
            }
            LeBailAction::Export => match self.le_bail_export_request() {
                Ok(request) => self.file_picker.open(ctx, self.last_dir.clone(), request),
                Err(e) => self.status = Some((StatusKind::Error, format!("Le Bail export: {e}"))),
            },
        }
    }

    /// The JSON is written when the export is asked for: the result may change while the file
    /// dialog is open.
    fn le_bail_export_request(&self) -> Result<FileRequest, String> {
        let session = self.le_bail_session.as_ref().ok_or("no result")?;
        let profile = &self
            .profiles
            .get(session.profile)
            .ok_or("the profile is gone")?
            .profile;
        let export = crate::lebail_export::export(session, profile)?;
        let text = serde_json::to_string_pretty(&export).map_err(|e| e.to_string())?;
        Ok(FileRequest::SaveLeBail {
            text,
            file_name: format!("{}_le_bail.json", file_stem(profile.name())),
        })
    }

    /// Fits the ticked lines of the active crystal on the selected profile, in the background.
    fn start_fit(&mut self, ctx: &egui::Context) {
        if self.fit_blocker().is_some() || self.fitting() || self.batch_job.is_running() {
            return;
        }
        let (Some(profile_index), Some(crystal_index)) = (self.selected, self.active_crystal)
        else {
            return;
        };
        let profile = &self.profiles[profile_index].profile;
        let session = &self.crystals[crystal_index];
        let (first, last) = profile.x_range();
        let to_d = |x| convert(x, profile.axis(), Axis::DSpacing, profile.wavelength()).ok();
        let (Some(a), Some(b)) = (to_d(first), to_d(last)) else {
            self.status = Some((
                StatusKind::Error,
                "The profile range cannot be converted to d-spacings".to_owned(),
            ));
            return;
        };
        let lines = match session.line_list(a.min(b), a.max(b).min(50.0)) {
            Ok(lines) => lines,
            Err(e) => {
                self.status = Some((StatusKind::Error, e.to_string()));
                return;
            }
        };
        let lines: Vec<(String, Hkl, f64)> = lines
            .into_iter()
            .map(|l| (l.label, l.hkl, l.d_spacing))
            .collect();
        let rows = fitting::rows_for_lines(
            &lines,
            &session.excluded,
            (first, last),
            profile.axis(),
            profile.wavelength(),
        );
        if rows.is_empty() {
            self.status = Some((
                StatusKind::Warning,
                format!("No line of {} on this profile", session.crystal.name),
            ));
            return;
        }
        let input = FitInput {
            profile: profile_index,
            crystal: crystal_index,
            x: profile.x().to_vec(),
            y: profile.y().to_vec(),
            axis: profile.axis(),
            wavelength: profile.wavelength(),
            rows,
            settings: self.fit_settings.peak_settings(profile.axis()),
            start_cell: *session.crystal.cell(),
            constraints: *session.crystal.group().constraints(),
            weighting: self.fit_settings.weighting,
        };
        self.fit_job.start(ctx, input);
        self.show_fit_panel = true;
        self.status = Some((StatusKind::Info, "Fitting…".to_owned()));
    }

    /// Takes the result of a finished fit.
    fn finish_fit(&mut self, session: FitSession) {
        let fitted = session.rows.iter().filter(|r| r.fitted().is_some()).count();
        let failed = session
            .rows
            .iter()
            .filter(|r| matches!(r.fit, Some(Err(_))))
            .count();
        let name = self
            .crystals
            .get(session.crystal)
            .map_or_else(String::new, |c| c.crystal.name.clone());
        let mut text = format!("{name}: {fitted} line(s) fitted");
        if failed > 0 {
            text.push_str(&format!(", {failed} failed"));
        }
        let kind = match &session.refinement {
            Some(Ok(refinement)) => {
                text.push_str(&format!(
                    "; V = {:.4} ± {:.4} Å³",
                    refinement.cell.volume(),
                    refinement.volume_error
                ));
                if failed > 0 {
                    StatusKind::Warning
                } else {
                    StatusKind::Info
                }
            }
            Some(Err(e)) => {
                text.push_str(&format!("; refinement: {e}"));
                StatusKind::Warning
            }
            None => StatusKind::Warning,
        };
        self.status = Some((kind, text));
        self.fit_session = Some(Arc::new(session));
        self.store_in_batch();
    }

    /// Why the active crystal cannot be fitted on the series, if it cannot.
    fn series_blocker(&self) -> Option<&'static str> {
        if self.project_job.is_running() {
            Some("A project is being opened or saved")
        } else if self.profiles.iter().filter(|entry| entry.visible).count() < 2 {
            Some("Tick at least two profiles (the series is the ticked profiles)")
        } else if self.active_crystal.is_none() {
            Some("Add or select a crystal")
        } else {
            None
        }
    }

    /// Fits the active crystal on the ticked (visible) profiles, in list order, in the
    /// background: unticking the first profiles starts the series further on.
    fn start_series(&mut self, ctx: &egui::Context) {
        if self.series_blocker().is_some() || self.fitting() || self.batch_job.is_running() {
            return;
        }
        let Some(crystal_index) = self.active_crystal else {
            return;
        };
        let session = &self.crystals[crystal_index];
        let generator = match session.crystal.reflection_generator() {
            Ok(generator) => generator,
            Err(e) => {
                self.status = Some((StatusKind::Error, e.to_string()));
                return;
            }
        };
        let profiles: Vec<BatchProfile> = self
            .profiles
            .iter()
            .enumerate()
            .filter(|(_, entry)| entry.visible)
            .map(|(index, entry)| BatchProfile {
                profile: index,
                x: entry.profile.x().to_vec(),
                y: entry.profile.y().to_vec(),
                axis: entry.profile.axis(),
                wavelength: entry.profile.wavelength(),
            })
            .collect();
        let settings = self.fit_settings;
        self.batch = Some(Arc::new(BatchRun::new(
            crystal_index,
            settings.chaining,
            profiles.iter().map(|profile| profile.profile).collect(),
        )));
        self.batch_job.start(
            ctx,
            BatchInput {
                crystal: crystal_index,
                generator,
                excluded: session.excluded.clone(),
                constraints: *session.crystal.group().constraints(),
                start_cell: *session.crystal.cell(),
                settings,
                weighting: settings.weighting,
                chaining: settings.chaining,
                profiles,
            },
        );
        self.show_fit_panel = true;
        self.status = Some((
            StatusKind::Info,
            format!("Fitting {} on the series…", session.crystal.name),
        ));
    }

    /// Takes the entries finished since the last frame.
    fn poll_series(&mut self) {
        let (entries, finished) = self.batch_job.poll();
        if entries.is_empty() && !finished {
            return;
        }
        let Some(batch) = self.batch.as_mut().map(Arc::make_mut) else {
            return;
        };
        for entry in entries {
            if Some(entry.profile) == self.selected
                && let Ok(session) = &entry.result
            {
                self.fit_session = Some(Arc::new(session.clone()));
            }
            batch.insert(entry);
        }
        if finished {
            let done = batch.done();
            let failed = batch
                .entries
                .iter()
                .flatten()
                .filter(|e| e.refined_cell().is_none())
                .count();
            let mut text = format!("Series: {done} / {} profile(s) fitted", batch.total);
            if failed > 0 {
                text.push_str(&format!(", {failed} without a refined cell"));
            }
            if done < batch.total {
                batch.cancelled = true;
                text.push_str(" (cancelled)");
            }
            let kind = if failed > 0 || done < batch.total {
                StatusKind::Warning
            } else {
                StatusKind::Info
            };
            self.status = Some((kind, text));
        }
    }

    /// Shows the series result of the selected profile in the fit panel, when there is one
    /// and the panel shows another profile.
    fn follow_series_selection(&mut self) {
        let (Some(batch), Some(selected)) = (&self.batch, self.selected) else {
            return;
        };
        if Some(batch.crystal) != self.active_crystal
            || self
                .fit_session
                .as_ref()
                .is_some_and(|s| s.profile == selected && s.crystal == batch.crystal)
        {
            return;
        }
        if let Some(session) = batch.entry_for_profile(selected).and_then(|e| e.session()) {
            self.fit_session = Some(Arc::new(session.clone()));
            // Navigation, not an edit: not an undo step.
            self.navigation_change = true;
        }
    }

    /// Copies the fit panel's session into the series (after a refit or a change of lines),
    /// so the series shows what the panel shows.
    fn store_in_batch(&mut self) {
        let (Some(batch), Some(session)) = (&mut self.batch, &self.fit_session) else {
            return;
        };
        if batch.crystal != session.crystal {
            return;
        }
        let Some(position) = batch
            .entries
            .iter()
            .position(|e| e.as_ref().is_some_and(|e| e.profile == session.profile))
        else {
            return;
        };
        if let Some(entry) = &mut Arc::make_mut(batch).entries[position] {
            entry.result = Ok(FitSession::clone(session));
        }
    }

    fn handle_fit_action(&mut self, ctx: &egui::Context, action: FitAction) {
        match action {
            FitAction::Fit => self.start_fit(ctx),
            FitAction::FitSeries => self.start_series(ctx),
            FitAction::CancelSeries => self.batch_job.cancel(),
            FitAction::ShowSeries => self.series_window.open = true,
            FitAction::Check { row, checked } => {
                let Some(session) = self.fit_session.as_mut().map(Arc::make_mut) else {
                    return;
                };
                session.set_checked(row, checked);
                // Every row is synchronised: the header box ticks or unticks them all at once.
                if let Some(crystal) = self.crystals.get_mut(session.crystal) {
                    for row in &session.rows {
                        if row.checked {
                            crystal.excluded.remove(&row.label);
                        } else {
                            crystal.excluded.insert(row.label.clone());
                        }
                    }
                }
                session.refine();
                self.store_in_batch();
            }
            FitAction::Reweighted => {
                if let Some(session) = self.fit_session.as_mut().map(Arc::make_mut) {
                    session.weighting = self.fit_settings.weighting;
                    session.refine();
                }
                self.store_in_batch();
            }
            FitAction::ApplyCell => {
                let Some(session) = &self.fit_session else {
                    return;
                };
                let Some(cell) = session.refined_cell().map(|r| r.cell) else {
                    return;
                };
                if let Some(crystal) = self.crystals.get_mut(session.crystal) {
                    match crystal.set_cell(cell) {
                        Ok(()) => {
                            crystal.last_refined = Some(cell);
                            self.status = Some((
                                StatusKind::Info,
                                format!("Refined cell applied to {}", crystal.crystal.name),
                            ));
                        }
                        Err(e) => self.status = Some((StatusKind::Error, e.to_string())),
                    }
                }
            }
            FitAction::CopyCell => {
                if let Some(text) = self.fit_session.as_ref().and_then(|s| s.cell_text()) {
                    ctx.copy_text(text);
                    self.status = Some((StatusKind::Info, "Refined cell copied".to_owned()));
                }
            }
            FitAction::Copy => {
                if let Some(text) = self.fit_table_text('\t') {
                    ctx.copy_text(text);
                    self.status = Some((StatusKind::Info, "Fit table copied".to_owned()));
                }
            }
            FitAction::Export => {
                let name = self
                    .fit_session
                    .as_ref()
                    .and_then(|s| self.crystals.get(s.crystal))
                    .map_or("fit".to_owned(), |c| c.crystal.name.clone());
                let stem = file_stem(&name);
                self.file_picker.open(
                    ctx,
                    self.last_dir.clone(),
                    FileRequest::SaveFitTable {
                        file_name: format!("{stem}_fit.csv"),
                    },
                );
            }
        }
    }

    /// Current cell of the crystal of the fit session.
    fn fit_cell(&self) -> Option<ringo_cryst::UnitCell> {
        let session = self.fit_session.as_ref()?;
        self.crystals
            .get(session.crystal)
            .map(|c| *c.crystal.cell())
    }

    fn fit_table_text(&self, separator: char) -> Option<String> {
        let session = self.fit_session.as_ref()?;
        let cell = self.fit_cell().unwrap_or(session.start_cell);
        let table = session.table(&cell, separator);
        let text = table
            .iter()
            .map(|row| row.join(&separator.to_string()))
            .collect::<Vec<_>>()
            .join("\n");
        Some(ringo_io::to_ascii(&text))
    }

    /// Names of the profiles of the series, in series order.
    fn series_names(&self) -> Vec<String> {
        self.batch.as_ref().map_or_else(Vec::new, |batch| {
            batch
                .profiles
                .iter()
                .map(|&i| {
                    self.profiles
                        .get(i)
                        .map_or_else(String::new, |e| e.profile.name().to_owned())
                })
                .collect()
        })
    }

    fn export_series(&mut self, path: &Path) {
        let Some(batch) = &self.batch else {
            return;
        };
        let table = crate::series::series_table(batch, &self.series_names());
        self.write_table(path, &table);
    }

    /// Writes a table (header row first) as CSV; the outcome goes to the status bar.
    fn write_table(&mut self, path: &Path, table: &[Vec<String>]) {
        let Some((header, rows)) = table.split_first() else {
            return;
        };
        let header: Vec<&str> = header.iter().map(String::as_str).collect();
        let result = std::fs::File::create(path).and_then(|file| {
            ringo_io::write_csv(std::io::BufWriter::new(file), &header, rows.iter().cloned())
        });
        self.status = Some(match result {
            Ok(()) => (StatusKind::Info, format!("Saved {}", path.display())),
            Err(e) => (StatusKind::Error, format!("{}: {e}", path.display())),
        });
    }

    fn handle_series_action(&mut self, ctx: &egui::Context, action: SeriesAction) {
        match action {
            SeriesAction::Select(index) => {
                if index < self.profiles.len() {
                    self.selected = Some(index);
                }
            }
            SeriesAction::Export => {
                let name = self
                    .batch
                    .as_ref()
                    .and_then(|b| self.crystals.get(b.crystal))
                    .map_or("series".to_owned(), |c| c.crystal.name.clone());
                self.file_picker.open(
                    ctx,
                    self.last_dir.clone(),
                    FileRequest::SaveSeries {
                        file_name: format!("{}_series.csv", file_stem(&name)),
                    },
                );
            }
        }
    }

    fn export_fit_table(&mut self, path: &Path) {
        let Some(session) = &self.fit_session else {
            return;
        };
        let cell = self.fit_cell().unwrap_or(session.start_cell);
        let table = session.table(&cell, ',');
        self.write_table(path, &table);
    }

    fn fit_area(&mut self, ui: &mut egui::Ui) {
        // Title row with the close button at its right end. The button used to be drawn over
        // the corner of the panel, where the settings row could cover it on a small screen.
        ui.horizontal(|ui| {
            ui.label(
                RichText::new(match self.fit_mode {
                    FitMode::Peaks => "Fit",
                    FitMode::LeBail => "Le Bail",
                })
                .strong(),
            );
            ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                let (close, response) =
                    ui.allocate_exact_size(egui::vec2(20.0, 20.0), egui::Sense::click());
                let response = response.on_hover_text(
                    "Close the fit panel (View ▸ Fit panel or Fit peaks reopens it)",
                );
                response.widget_info(|| {
                    egui::WidgetInfo::labeled(egui::Role::Button, true, "Close the fit panel")
                });
                let visuals = ui.style().interact(&response);
                if response.hovered() {
                    ui.painter().rect_filled(close, 3.0, visuals.bg_fill);
                }
                ui.painter().text(
                    close.center(),
                    egui::Align2::CENTER_CENTER,
                    "×",
                    egui::FontId::proportional(16.0),
                    visuals.fg_stroke.color,
                );
                if response.clicked() {
                    self.show_fit_panel = false;
                }
            });
        });
        if self.fit_mode == FitMode::LeBail {
            let state = LeBailPanelState {
                can_refine: self.le_bail_blocker(),
                running: self.le_bail_job.is_running(),
                progress: self.le_bail_job.progress(),
                phases: self
                    .crystals
                    .iter()
                    .filter(|c| c.visible)
                    .map(|c| c.crystal.name.as_str())
                    .collect(),
                view: self.view_two_theta(),
                profile: self.profile_two_theta(),
                exclude_mode: self.exclude_mode,
            };
            let action = crate::lebail::le_bail_panel(
                ui,
                &mut self.le_bail_settings,
                self.le_bail_session.as_deref(),
                &state,
            );
            if let Some(action) = action {
                self.handle_le_bail_action(ui.ctx(), action);
            }
            return;
        }
        let blocker = self.fit_blocker();
        let axis = self
            .selected_profile()
            .map_or(Axis::TwoTheta, Profile::axis);
        let cell = self.fit_cell();
        let series_progress = self
            .batch_job
            .is_running()
            .then(|| self.batch.as_ref().map(|b| (b.done(), b.total)))
            .flatten();
        let state = PanelState {
            axis,
            running: self.fitting() || self.batch_job.is_running(),
            can_fit: blocker,
            can_fit_series: self.series_blocker(),
            series_progress,
            has_series: self.batch.is_some(),
        };
        let action = fitting::fit_panel(
            ui,
            &mut self.fit_settings,
            self.fit_session.as_deref(),
            cell.as_ref(),
            &state,
        );
        if let Some(action) = action {
            self.handle_fit_action(ui.ctx(), action);
        }
    }

    /// Keys acting on the crystals when no text field has the focus: ↑/↓ change the active
    /// crystal, ←/→ move its lines (Shift: ×10).
    fn crystal_keys(&mut self, ui: &egui::Ui) {
        if ui.ctx().memory(|m| m.focused().is_some()) || self.crystals.is_empty() {
            return;
        }
        let (up, down, left, right, shift) = ui.input(|i| {
            (
                i.key_pressed(Key::ArrowUp),
                i.key_pressed(Key::ArrowDown),
                i.key_pressed(Key::ArrowLeft),
                i.key_pressed(Key::ArrowRight),
                i.modifiers.shift,
            )
        });
        let count = self.crystals.len();
        if up || down {
            let current = self.active_crystal.unwrap_or(0);
            let next = if up {
                (current + count - 1) % count
            } else {
                (current + 1) % count
            };
            self.set_active_crystal(Some(next));
        }
        if left {
            self.nudge_active(-1.0, shift);
        }
        if right {
            self.nudge_active(1.0, shift);
        }
    }

    fn selected_profile(&self) -> Option<&Profile> {
        self.selected
            .and_then(|i| self.profiles.get(i))
            .map(|e| &*e.profile)
    }

    /// Wavelength used to convert the cursor position: the selected profile's, else the first
    /// known one.
    /// Adds or removes a Le Bail excluded region drawn on the plot.
    fn handle_exclusion(&mut self, event: ExclusionEvent) {
        match event {
            ExclusionEvent::Add(a, b) => {
                if let Some(region) = self.plot_to_two_theta((a, b)) {
                    self.le_bail_settings.exclude(region);
                }
            }
            ExclusionEvent::Remove(x) => {
                if let Some((t, _)) = self.plot_to_two_theta((x, x)) {
                    self.le_bail_settings
                        .excluded
                        .retain(|&(low, high)| !(low..=high).contains(&t));
                }
            }
        }
    }

    /// 2θ range (degrees) of the plot view, inside the selected profile, with its wavelength.
    fn view_two_theta(&self) -> Option<(f64, f64)> {
        let (low, high) = self.plot_to_two_theta(self.view_x?)?;
        let (first, last) = self.profile_two_theta()?;
        let (low, high) = (low.max(first), high.min(last));
        (low < high).then_some((low, high))
    }

    /// 2θ range (degrees) of the selected profile.
    fn profile_two_theta(&self) -> Option<(f64, f64)> {
        let profile = self.selected_profile()?;
        let wavelength = profile.wavelength()?;
        let (first, last) = profile.x_range();
        let to = |x| convert(x, profile.axis(), Axis::TwoTheta, Some(wavelength)).ok();
        let (a, b) = (to(first)?, to(last)?);
        Some((a.min(b), a.max(b)))
    }

    /// Plot axis range to 2θ (degrees), with the wavelength of the selected profile.
    fn plot_to_two_theta(&self, (a, b): (f64, f64)) -> Option<(f64, f64)> {
        let wavelength = self.selected_profile()?.wavelength()?;
        // Beyond the physical range (d below λ/2, q above 4π/λ) the view still maps to 180°.
        let to = |x: f64| {
            convert(x, self.plot.axis, Axis::TwoTheta, Some(wavelength))
                .ok()
                .filter(|t| t.is_finite())
        };
        let (a, b) = match self.plot.axis {
            Axis::TwoTheta => (a, b),
            Axis::DSpacing => (a.max(wavelength / 2.0), b.max(wavelength / 2.0)),
            Axis::Q => {
                let top = 4.0 * std::f64::consts::PI / wavelength;
                (a.clamp(0.0, top), b.clamp(0.0, top))
            }
        };
        let (a, b) = (to(a)?, to(b)?);
        Some((a.min(b).max(0.0), a.max(b).min(180.0)))
    }

    /// 2θ range (degrees) to the plot axis, with the wavelength of the selected profile.
    fn two_theta_to_plot(&self, (a, b): (f64, f64)) -> Option<(f64, f64)> {
        let wavelength = self.selected_profile()?.wavelength()?;
        let to = |x| convert(x, Axis::TwoTheta, self.plot.axis, Some(wavelength)).ok();
        let (a, b) = (to(a)?, to(b)?);
        Some((a.min(b), a.max(b)))
    }

    fn readout_wavelength(&self) -> Option<f64> {
        self.selected_profile()
            .and_then(Profile::wavelength)
            .or_else(|| self.profiles.iter().find_map(|e| e.profile.wavelength()))
    }

    /// Draws the whole window inside `ui`.
    fn show(&mut self, ui: &mut egui::Ui) {
        // The saved scale wins over the one egui restores itself; afterwards egui's zoom
        // (keyboard or View menu) is the reference.
        if self.ui_scale_applied {
            self.ui_scale = ui.ctx().zoom_factor();
        } else {
            ui.ctx().set_zoom_factor(self.ui_scale);
            self.ui_scale_applied = true;
        }
        // Read before the series is polled: its last results still belong to its undo step.
        let series_running = self.batch_job.is_running();
        if ui.input(|i| i.viewport().close_requested()) && !self.allow_close && self.unsaved_work()
        {
            ui.send_viewport_cmd(egui::ViewportCommand::CancelClose);
            self.confirm_close = true;
        }
        if ui.input_mut(|i| i.consume_shortcut(&QUIT)) {
            ui.send_viewport_cmd(egui::ViewportCommand::Close);
        }
        // Shift variants first: Ctrl+O also matches Ctrl+Shift+O.
        if ui.input_mut(|i| i.consume_shortcut(&OPEN_PROJECT)) {
            self.open_project_dialog(ui.ctx());
        }
        if ui.input_mut(|i| i.consume_shortcut(&OPEN)) {
            self.open_dialog(ui.ctx());
        }
        if ui.input_mut(|i| i.consume_shortcut(&SAVE_AS)) {
            self.save_project_as(ui.ctx());
        }
        if ui.input_mut(|i| i.consume_shortcut(&SAVE)) {
            self.save_project(ui.ctx());
        }
        // A focused text field keeps Ctrl+Z for its own text.
        if !ui.ctx().egui_wants_keyboard_input() {
            if ui.input_mut(|i| i.consume_shortcut(&REDO) || i.consume_shortcut(&REDO_ALT)) {
                self.redo();
            } else if ui.input_mut(|i| i.consume_shortcut(&UNDO)) {
                self.undo();
            }
        }
        if ui.input_mut(|i| i.consume_shortcut(&IMPORT_CIF)) {
            self.open_cif_dialog(ui.ctx());
        }
        if ui.input_mut(|i| i.consume_shortcut(&LIBRARY)) {
            self.library_window.show_window();
        }
        if ui.input_mut(|i| i.consume_shortcut(&help::HELP)) {
            self.help_window.open = !self.help_window.open;
        }
        if ui.input_mut(|i| i.consume_shortcut(&fitting::FIT)) {
            match self.fit_mode {
                FitMode::Peaks => self.start_fit(ui.ctx()),
                FitMode::LeBail => self.start_le_bail(ui.ctx()),
            }
        }
        // Without this check, Ctrl+Backspace in a text field would also remove the profile.
        if ui.ctx().memory(|m| m.focused().is_none())
            && ui.input_mut(|i| i.consume_shortcut(&REMOVE_PROFILE))
            && let Some(index) = self.selected
        {
            self.remove_profile(index);
        }
        if let Some((request, files)) = self.file_picker.poll() {
            self.handle_file_answer(request, files);
        }
        if let Some(session) = self.fit_job.poll() {
            self.finish_fit(session);
        }
        if let Some(session) = self.le_bail_job.poll() {
            self.finish_le_bail(session);
        }
        if let Some(event) = self.project_job.poll() {
            self.finish_project_job(ui.ctx(), event);
        }
        if let Some(path) = self.project_to_open.take() {
            self.open_project(ui.ctx(), path, false);
        }
        if let Some(path) = self.project_to_save.take() {
            self.start_save(ui.ctx(), path);
        }
        self.poll_series();
        self.follow_series_selection();
        let dropped: Vec<PathBuf> = ui.input(|i| {
            i.raw
                .dropped_files
                .iter()
                .map(|f| f.path().to_path_buf())
                .collect()
        });
        self.open_files(&dropped);
        self.crystal_keys(ui);

        egui::Panel::top("menu_bar").show(ui, |ui| self.menu_bar(ui));
        egui::Panel::top("toolbar").show(ui, |ui| self.toolbar(ui));
        egui::Panel::bottom("status_bar").show(ui, |ui| self.status_bar(ui));
        if self.show_profiles {
            egui::Panel::left("profiles")
                .resizable(true)
                .default_size(220.0)
                .min_size(160.0)
                .show(ui, |ui| self.profiles_panel(ui));
        }
        if self.show_inspector {
            egui::Panel::right("inspector")
                .resizable(true)
                .default_size(260.0)
                .min_size(200.0)
                .show(ui, |ui| self.inspector_panel(ui));
        }
        if self.show_fit_panel {
            egui::Panel::bottom("fit_panel")
                .resizable(true)
                .default_size(250.0)
                .min_size(120.0)
                .show(ui, |ui| self.fit_area(ui));
        }
        egui::CentralPanel::default().show(ui, |ui| self.plot_area(ui));

        if let Some(action) = self.missing_info.show(ui.ctx(), &self.pending) {
            self.handle_dialog(action);
        }
        match self.library_window.show(ui.ctx(), &self.library) {
            Some(LibraryAction::Add(index)) => {
                if let Some(crystal) = self.library.get(index).cloned()
                    && let Err(e) = self.add_crystal(crystal)
                {
                    self.status = Some((StatusKind::Error, e.to_string()));
                }
            }
            Some(LibraryAction::New) => {
                if self.add_crystal(crystals::new_crystal()).is_ok()
                    && let Some(index) = self.active_crystal
                {
                    self.structure_editor
                        .open_for(index, &self.crystals[index].crystal);
                }
            }
            None => {}
        }
        if let Some(index) = self.active_crystal
            && let Some(session) = self.crystals.get_mut(index)
        {
            self.structure_editor.show(ui.ctx(), index, session);
        } else {
            self.structure_editor.open = false;
        }
        let profiles: Vec<&Profile> = self.profiles.iter().map(|e| &*e.profile).collect();
        if let Some(action) = self.series_window.show(
            ui.ctx(),
            self.batch.as_deref(),
            &profiles,
            self.plot.axis,
            self.selected,
        ) {
            self.handle_series_action(ui.ctx(), action);
        }
        self.help_window.show(ui.ctx());
        self.confirm_open_dialog(ui.ctx());
        self.confirm_close_dialog(ui.ctx());
        let continuing = ui.input(|i| i.pointer.any_down())
            || ui.ctx().egui_wants_keyboard_input()
            || series_running;
        let now = ui.input(|i| i.time);
        self.track_changes(now, continuing);
        self.update_title(ui.ctx());
        drop_overlay(ui.ctx());
    }

    fn menu_bar(&mut self, ui: &mut egui::Ui) {
        egui::MenuBar::new().ui(ui, |ui| {
            ui.menu_button("File", |ui| {
                let open =
                    egui::Button::new("Open…").shortcut_text(ui.ctx().format_shortcut(&OPEN));
                if ui.add_enabled(!self.file_picker.is_open(), open).clicked() {
                    self.open_dialog(ui.ctx());
                }
                let open_project = egui::Button::new("Open Project…")
                    .shortcut_text(ui.ctx().format_shortcut(&OPEN_PROJECT));
                if ui
                    .add_enabled(!self.file_picker.is_open(), open_project)
                    .clicked()
                {
                    self.open_project_dialog(ui.ctx());
                }
                self.recent_menu(ui);
                ui.separator();
                let idle = !self.file_picker.is_open() && !self.project_job.is_running();
                let save = egui::Button::new("Save Project")
                    .shortcut_text(ui.ctx().format_shortcut(&SAVE));
                if ui
                    .add_enabled(idle, save)
                    .on_hover_text(
                        "Profiles with their data, crystals, fits and series, in one .ringo file",
                    )
                    .clicked()
                {
                    self.save_project(ui.ctx());
                }
                let save_as = egui::Button::new("Save Project As…")
                    .shortcut_text(ui.ctx().format_shortcut(&SAVE_AS));
                if ui.add_enabled(idle, save_as).clicked() {
                    self.save_project_as(ui.ctx());
                }
                ui.separator();
                let can_remove = self.removal_blocker().is_none();
                let remove = egui::Button::new("Remove Profile")
                    .shortcut_text(ui.ctx().format_shortcut(&REMOVE_PROFILE));
                if ui
                    .add_enabled(can_remove && self.selected.is_some(), remove)
                    .on_hover_text("Remove the selected profile from the session")
                    .clicked()
                    && let Some(index) = self.selected
                {
                    self.remove_profile(index);
                }
                if ui
                    .add_enabled(
                        can_remove && !self.profiles.is_empty(),
                        egui::Button::new("Remove All Profiles"),
                    )
                    .clicked()
                {
                    self.remove_all_profiles();
                }
                ui.separator();
                if ui
                    .add(egui::Button::new("Quit").shortcut_text(ui.ctx().format_shortcut(&QUIT)))
                    .clicked()
                {
                    ui.send_viewport_cmd(egui::ViewportCommand::Close);
                }
            });
            ui.menu_button("Edit", |ui| {
                let blocked = self.undo_blocker().is_some();
                let undo = egui::Button::new("Undo").shortcut_text(ui.ctx().format_shortcut(&UNDO));
                if ui
                    .add_enabled(self.history.can_undo() && !blocked, undo)
                    .on_hover_text(
                        "Cells, crystals, lines used, fits, series and loaded profiles; \
                         not the view",
                    )
                    .clicked()
                {
                    self.undo();
                }
                let redo = egui::Button::new("Redo").shortcut_text(ui.ctx().format_shortcut(&REDO));
                if ui
                    .add_enabled(self.history.can_redo() && !blocked, redo)
                    .clicked()
                {
                    self.redo();
                }
            });
            ui.menu_button("Crystals", |ui| self.crystals_menu(ui));
            ui.menu_button("View", |ui| {
                ui.checkbox(&mut self.show_profiles, "Profiles panel");
                ui.checkbox(&mut self.show_inspector, "Inspector panel");
                ui.checkbox(&mut self.show_fit_panel, "Fit panel");
                ui.checkbox(&mut self.series_window.open, "Series window");
                ui.separator();
                ui.label("Theme");
                egui::widgets::global_theme_preference_buttons(ui);
                ui.separator();
                ui.horizontal(|ui| {
                    ui.label(format!("Interface size {:.0} %", self.ui_scale * 100.0));
                    if ui.button("Reset").clicked() {
                        self.ui_scale = Preferences::default().ui_scale;
                        ui.ctx().set_zoom_factor(self.ui_scale);
                    }
                });
                let shortcut = |s: &KeyboardShortcut| ui.ctx().format_shortcut(s);
                ui.weak(format!(
                    "{} larger, {} smaller, {} 100 %",
                    shortcut(&egui::gui_zoom::kb_shortcuts::ZOOM_IN),
                    shortcut(&egui::gui_zoom::kb_shortcuts::ZOOM_OUT),
                    shortcut(&egui::gui_zoom::kb_shortcuts::ZOOM_RESET),
                ));
            });
            ui.menu_button("Help", |ui| {
                let help = egui::Button::new("Ringo Help")
                    .shortcut_text(ui.ctx().format_shortcut(&help::HELP));
                if ui.add(help).clicked() {
                    self.help_window.open_at(Topic::GettingStarted);
                }
                if ui.button("Keyboard Shortcuts").clicked() {
                    self.help_window.open_at(Topic::Shortcuts);
                }
                ui.separator();
                ui.label(format!("Ringo {}", env!("CARGO_PKG_VERSION")));
                ui.weak("Peak fitting and cell refinement for synchrotron X-ray diffraction.");
            });
        });
    }

    fn crystals_menu(&mut self, ui: &mut egui::Ui) {
        let shortcut = |ui: &egui::Ui, s: &KeyboardShortcut| ui.ctx().format_shortcut(s);
        if ui
            .add(egui::Button::new("Add from library…").shortcut_text(shortcut(ui, &LIBRARY)))
            .clicked()
        {
            self.library_window.show_window();
        }
        let import = egui::Button::new("Import CIF…").shortcut_text(shortcut(ui, &IMPORT_CIF));
        if ui
            .add_enabled(!self.file_picker.is_open(), import)
            .clicked()
        {
            self.open_cif_dialog(ui.ctx());
        }
        if ui.button("New crystal").clicked() {
            self.library_window.open = false;
            if self.add_crystal(crystals::new_crystal()).is_ok()
                && let Some(index) = self.active_crystal
            {
                self.structure_editor
                    .open_for(index, &self.crystals[index].crystal);
            }
        }
        ui.separator();
        let active = self.active_crystal;
        ui.add_enabled_ui(active.is_some(), |ui| {
            if ui.button("Edit structure…").clicked()
                && let Some(index) = active
            {
                self.structure_editor
                    .open_for(index, &self.crystals[index].crystal);
            }
            if ui.button("Export CIF…").clicked()
                && let Some(index) = active
            {
                self.request_export(ui.ctx(), index);
            }
            let can_remove = self.removal_blocker().is_none();
            if ui
                .add_enabled(can_remove, egui::Button::new("Remove"))
                .clicked()
                && let Some(index) = active
            {
                self.remove_crystal(index);
            }
        });
        ui.separator();
        ui.checkbox(
            &mut self.intensity_options.polarisation,
            "Polarisation factor in intensities",
        )
        .on_hover_text("(1 + cos²2θ)/2; usually already corrected by pyFAI or Dioptas");
    }

    fn recent_menu(&mut self, ui: &mut egui::Ui) {
        let enabled = !self.recent_files.is_empty();
        ui.add_enabled_ui(enabled, |ui| {
            ui.menu_button("Open Recent", |ui| {
                let mut chosen = None;
                for path in &self.recent_files {
                    let exists = path.exists();
                    let response = ui
                        .add_enabled(exists, egui::Button::new(file_name(path)))
                        .on_hover_text(path.display().to_string())
                        .on_disabled_hover_text(format!("{} (missing)", path.display()));
                    if response.clicked() {
                        chosen = Some(path.clone());
                    }
                }
                ui.separator();
                if ui.button("Clear list").clicked() {
                    self.recent_files.clear();
                }
                if let Some(path) = chosen {
                    self.load_files(&[path]);
                }
            });
        });
    }

    fn toolbar(&mut self, ui: &mut egui::Ui) {
        ui.horizontal(|ui| {
            ui.label("Axis");
            for axis in [Axis::TwoTheta, Axis::DSpacing, Axis::Q] {
                ui.selectable_value(&mut self.plot.axis, axis, axis.label());
            }
            ui.separator();
            if ui
                .checkbox(&mut self.plot.log_scale, "Log intensity")
                .changed()
            {
                // Offsets are a fraction of the maximum in linear scale, decades in log scale.
                self.plot.offset = 0.0;
                self.drawn_axis = None;
            }
            ui.checkbox(&mut self.plot.line_labels, "hkl labels")
                .on_hover_text("Write the hkl of each crystal line at the foot of its bar");
            ui.checkbox(&mut self.plot.line_intensities, "Calc. intensities")
                .on_hover_text(
                    "Bar heights follow the calculated intensities; otherwise all bars are \
                     the same height",
                );
            ui.checkbox(&mut self.plot.full_height_lines, "Full-height lines")
                .on_hover_text("Extend each crystal line faintly to the top of the plot");
            ui.separator();
            ui.label("Offset");
            let slider = if self.plot.log_scale {
                egui::Slider::new(&mut self.plot.offset, 0.0..=3.0).suffix(" dec")
            } else {
                egui::Slider::new(&mut self.plot.offset, 0.0..=1.0)
                    .custom_formatter(|v, _| format!("{:.0} %", v * 100.0))
                    .custom_parser(|s| {
                        s.trim_end_matches('%')
                            .trim()
                            .parse::<f64>()
                            .ok()
                            .map(|v| v / 100.0)
                    })
            };
            ui.add(slider)
                .on_hover_text("Vertical shift between successive profiles");
            ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                // Right to left: the last mode first.
                let before = self.fit_mode;
                ui.selectable_value(&mut self.fit_mode, FitMode::LeBail, "Le Bail")
                    .on_hover_text(
                        "Le Bail refinement of the whole profile with the visible crystals",
                    );
                ui.selectable_value(&mut self.fit_mode, FitMode::Peaks, "Peaks")
                    .on_hover_text("Peak-by-peak fits, then refinement of the active crystal");
                if self.fit_mode != before {
                    self.show_fit_panel = true;
                }
            });
        });
    }

    fn profiles_panel(&mut self, ui: &mut egui::Ui) {
        let half = ui.available_height() * 0.45;
        ui.horizontal(|ui| {
            if !self.profiles.is_empty() {
                let visible = self.profiles.iter().filter(|e| e.visible).count();
                let mut all = visible == self.profiles.len();
                let partial = visible > 0 && !all;
                if ui
                    .add(egui::Checkbox::without_text(&mut all).indeterminate(partial))
                    .on_hover_text("Show or hide every profile")
                    .clicked()
                {
                    for entry in &mut self.profiles {
                        entry.visible = all;
                    }
                }
            }
            panel_heading(ui, "Profiles");
        });
        ui.separator();
        if self.profiles.is_empty() {
            ui.weak("No profile loaded.");
            ui.weak("File ▸ Open… or drop .xy files on the window.");
        }
        let can_remove = self.removal_blocker().is_none();
        let mut remove = None;
        let mut remove_all = false;
        egui::ScrollArea::vertical()
            .id_salt("profile_list")
            .max_height(half)
            .show(ui, |ui| {
                ui.spacing_mut().item_spacing.y = LIST_ROW_SPACING;
                for (i, entry) in self.profiles.iter_mut().enumerate() {
                    ui.horizontal(|ui| {
                        ui.checkbox(&mut entry.visible, "")
                            .on_hover_text("Show on the plot");
                        color_swatch(ui, &mut entry.color, egui::vec2(14.0, 4.0), &PALETTE);
                        let selected = self.selected == Some(i);
                        let response = ui
                            .selectable_label(selected, entry.profile.name())
                            .on_hover_text("Click: select. Right-click: remove.");
                        if response.clicked() {
                            self.selected = Some(i);
                        }
                        response.context_menu(|ui| {
                            ui.add_enabled_ui(can_remove, |ui| {
                                if ui.button("Remove").clicked() {
                                    remove = Some(i);
                                }
                                if ui.button("Remove All").clicked() {
                                    remove_all = true;
                                }
                            });
                        });
                    });
                }
            });
        if let Some(i) = remove {
            self.remove_profile(i);
        }
        if remove_all {
            self.remove_all_profiles();
        }
        ui.add_space(8.0);
        self.crystals_list(ui);
    }

    fn crystals_list(&mut self, ui: &mut egui::Ui) {
        ui.horizontal(|ui| {
            panel_heading(ui, "Crystals");
            ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                if ui
                    .small_button("Import…")
                    .on_hover_text("Import CIF files (or drop them on the window)")
                    .clicked()
                {
                    self.open_cif_dialog(ui.ctx());
                }
                if ui
                    .small_button("Add…")
                    .on_hover_text("Add a crystal from the library")
                    .clicked()
                {
                    self.library_window.show_window();
                }
            });
        });
        ui.separator();
        if self.crystals.is_empty() {
            ui.weak("No crystal. Add one from the library or drop CIF files.");
            return;
        }
        let mut activate = None;
        let mut edit = None;
        let mut export = None;
        let mut remove = None;
        let can_remove = self.removal_blocker().is_none();
        egui::ScrollArea::vertical()
            .id_salt("crystal_list")
            .show(ui, |ui| {
                ui.spacing_mut().item_spacing.y = LIST_ROW_SPACING;
                for (i, session) in self.crystals.iter_mut().enumerate() {
                    ui.horizontal(|ui| {
                        ui.checkbox(&mut session.visible, "")
                            .on_hover_text("Show the lines on the plot");
                        color_swatch(
                            ui,
                            &mut session.color,
                            egui::vec2(4.0, 14.0),
                            &CRYSTAL_PALETTE,
                        );
                        let active = self.active_crystal == Some(i);
                        let text = format!(
                            "{}   {}",
                            session.crystal.name,
                            session.crystal.group().name()
                        );
                        let response = ui.selectable_label(active, text).on_hover_text(
                            "Click: make active (↑/↓). Double-click: edit. Right-click: more.",
                        );
                        if response.clicked() {
                            activate = Some(i);
                        }
                        if response.double_clicked() {
                            edit = Some(i);
                        }
                        response.context_menu(|ui| {
                            if ui.button("Edit structure…").clicked() {
                                edit = Some(i);
                            }
                            if ui.button("Export CIF…").clicked() {
                                export = Some(i);
                            }
                            if ui
                                .add_enabled(can_remove, egui::Button::new("Remove"))
                                .clicked()
                            {
                                remove = Some(i);
                            }
                        });
                    });
                }
            });
        if let Some(i) = activate.or(edit) {
            self.set_active_crystal(Some(i));
        }
        if let Some(i) = edit {
            self.structure_editor.open_for(i, &self.crystals[i].crystal);
        }
        if let Some(i) = export {
            self.request_export(ui.ctx(), i);
        }
        if let Some(i) = remove {
            self.remove_crystal(i);
        }
    }

    fn inspector_panel(&mut self, ui: &mut egui::Ui) {
        panel_heading(ui, "Inspector");
        ui.separator();
        // Denser than the rest of the window: many short rows.
        crystals::dense_spacing(ui);
        egui::ScrollArea::vertical().show(ui, |ui| {
            if self.active_crystal.is_some() {
                egui::CollapsingHeader::new(RichText::new("Crystal").strong())
                    .default_open(true)
                    .show(ui, |ui| self.crystal_inspector(ui));
                ui.add_space(4.0);
            }
            egui::CollapsingHeader::new(RichText::new("Profile").strong())
                .default_open(true)
                .show(ui, |ui| self.profile_inspector(ui));
        });
    }

    /// Cell of the active crystal: free parameters, compression, references, Shift-drag
    /// parameter.
    fn crystal_inspector(&mut self, ui: &mut egui::Ui) {
        let axis = self.plot.axis;
        let mut export = false;
        let mut edit = false;
        let Some(index) = self.active_crystal else {
            return;
        };
        let Some(session) = self.crystals.get_mut(index) else {
            return;
        };
        let crystal = &session.crystal;
        ui.label(RichText::new(&crystal.name).strong().color(session.color));
        ui.weak(format!(
            "{} · {}",
            crystal.group(),
            crystal.group().crystal_system()
        ));
        if let Some(cell) = crystals::cell_editor(ui, crystal, "active_cell") {
            let _ = session.set_cell(cell);
        }
        let volume = session.crystal.cell().volume();
        ui.label(format!("V = {volume:.4} Å³"));
        ui.horizontal(|ui| {
            ui.label("V/V₀");
            let mut ratio = session.compression();
            let slider = egui::Slider::new(&mut ratio, 0.5..=1.1)
                .fixed_decimals(4)
                .clamping(egui::SliderClamping::Never);
            if ui
                .add(slider)
                .on_hover_text("Isotropic compression relative to the reference cell")
                .changed()
                && ratio > 0.0
            {
                let factor = (ratio / session.compression()).cbrt();
                if let Ok(cell) = session.crystal.cell().scaled(factor) {
                    let _ = session.set_cell(cell);
                }
            }
        });
        ui.horizontal(|ui| {
            if ui
                .button("Reference")
                .on_hover_text("Back to the cell of the CIF or the library")
                .clicked()
            {
                let reference = session.reference;
                let _ = session.set_cell(reference);
            }
            let refined = session.last_refined;
            if ui
                .add_enabled(refined.is_some(), egui::Button::new("Last refined"))
                .on_disabled_hover_text("Available after a cell refinement")
                .clicked()
                && let Some(cell) = refined
            {
                let _ = session.set_cell(cell);
            }
        });
        let free = session.crystal.group().constraints().free_parameters();
        let lengths: Vec<CellParameter> = free.iter().copied().filter(|p| p.is_length()).collect();
        if lengths.len() > 1 {
            ui.horizontal(|ui| {
                ui.label("Shift + drag moves only");
                for parameter in free {
                    ui.selectable_value(
                        &mut session.drag_parameter,
                        Some(parameter),
                        parameter.label(),
                    );
                }
            });
        }
        let direction = if axis == Axis::DSpacing { "d" } else { "angle" };
        ui.weak(format!(
            "Drag a line on the plot, or ←/→ ({direction}; Shift ×10). ↑/↓: other crystal."
        ));
        for problem in [&session.intensity_problem, &session.line_problem]
            .into_iter()
            .flatten()
        {
            ui.colored_label(ui.visuals().warn_fg_color, problem);
        }
        ui.horizontal(|ui| {
            edit = ui.button("Edit structure…").clicked();
            export = ui.button("Export CIF…").clicked();
        });
        if edit {
            self.structure_editor
                .open_for(index, &self.crystals[index].crystal);
        }
        if export {
            self.request_export(ui.ctx(), index);
        }
    }

    fn profile_inspector(&mut self, ui: &mut egui::Ui) {
        let Some(profile) = self.selected_profile() else {
            ui.weak("Select a profile to see its details.");
            return;
        };
        egui::Grid::new("profile_details")
            .num_columns(2)
            .spacing([12.0, crystals::DENSE_ROW_SPACING])
            .striped(true)
            .show(ui, |ui| {
                let (first, last) = profile.x_range();
                let rows = [
                    ("Name", profile.name().to_owned()),
                    ("Axis", profile.axis().label().to_owned()),
                    (
                        "Wavelength",
                        profile
                            .wavelength()
                            .map_or_else(|| "unknown".to_owned(), |w| format!("{w:.6} Å")),
                    ),
                    ("Points", profile.len().to_string()),
                    ("Range", format!("{first:.4} – {last:.4}")),
                    (
                        "Uncertainties",
                        if profile.sigma().is_some() {
                            "yes"
                        } else {
                            "no"
                        }
                        .to_owned(),
                    ),
                ];
                for (key, value) in rows {
                    ui.label(RichText::new(key).strong());
                    ui.label(value);
                    ui.end_row();
                }
            });
        if let Some(path) = profile.path() {
            ui.add_space(2.0);
            ui.weak(path.display().to_string());
        }
    }

    fn plot_area(&mut self, ui: &mut egui::Ui) {
        if self.profiles.is_empty() {
            ui.centered_and_justified(|ui| {
                ui.weak("Open .xy files (Ctrl+O) or drop them here");
            });
            return;
        }
        egui::Panel::bottom("cursor_readout")
            .show_separator_line(false)
            .show(ui, |ui| self.readout_bar(ui));

        let entries: Vec<PlotEntry<'_>> = self
            .profiles
            .iter()
            .enumerate()
            .map(|(i, e)| PlotEntry {
                profile: &e.profile,
                color: e.color,
                visible: e.visible,
                selected: self.selected == Some(i),
                // Fitted curves only with the fit panel open: closing it returns to the plain view.
                fit: match self.fit_mode {
                    FitMode::Peaks => self
                        .fit_session
                        .as_ref()
                        .filter(|s| self.show_fit_panel && s.profile == i)
                        .map(|s| s.curves.as_slice()),
                    FitMode::LeBail => self
                        .le_bail_session
                        .as_ref()
                        .filter(|s| self.show_fit_panel && s.profile == i)
                        .map(|s| s.curves.as_slice()),
                },
            })
            .collect();
        let reset = self.drawn_axis != Some(self.plot.axis);
        let wavelength = self.readout_wavelength();
        let d_range = self.visible_d_range();
        let options = self.intensity_options;
        if let Some((d_min, d_max)) = d_range {
            for session in self.crystals.iter_mut().filter(|c| c.visible) {
                session.lines(d_min, d_max, wavelength, options);
            }
        }
        let overlays: Vec<CrystalOverlay<'_>> = if d_range.is_some() {
            self.crystals
                .iter()
                .enumerate()
                .filter(|(_, c)| c.visible)
                .map(|(i, c)| CrystalOverlay {
                    index: i,
                    name: &c.crystal.name,
                    color: c.color,
                    active: self.active_crystal == Some(i),
                    lines: c.cached_lines(),
                })
                .collect()
        } else {
            Vec::new()
        };
        let over_line = self.hovered_line.as_ref().is_some_and(|hit| hit.active);
        let (pressed, down) = ui.input(|i| (i.pointer.primary_pressed(), i.pointer.primary_down()));
        if pressed {
            self.pressed_on_line = over_line;
        } else if !down {
            self.pressed_on_line = false;
        }
        let le_bail_shown = self.fit_mode == FitMode::LeBail && self.show_fit_panel;
        // The exclusion mode only lives with the Le Bail panel, and not during a refinement.
        if !le_bail_shown
            || self.le_bail_job.is_running()
            || ui.input(|i| i.key_pressed(egui::Key::Escape))
        {
            self.exclude_mode = false;
        }
        let exclude_mode = self.exclude_mode;
        let line_mode =
            !exclude_mode && (self.line_drag.is_some() || self.pressed_on_line || over_line);
        let (fit_range, excluded) = if le_bail_shown {
            (
                self.le_bail_settings
                    .range
                    .and_then(|range| self.two_theta_to_plot(range)),
                self.le_bail_settings
                    .excluded
                    .iter()
                    .filter_map(|&region| self.two_theta_to_plot(region))
                    .collect(),
            )
        } else {
            (None, Vec::new())
        };
        let context = PlotContext {
            settings: &self.plot,
            overlays: &overlays,
            wavelength,
            reset,
            line_mode,
            fit_range,
            excluded: &excluded,
            exclude_mode,
        };
        let outcome = plot::show_plot(ui, &entries, &context);
        drop(overlays);
        self.drawn_axis = Some(self.plot.axis);
        self.hovered_line = outcome.hovered_line.clone();
        if let Some(event) = outcome.line_drag.clone() {
            let shift = ui.input(|i| i.modifiers.shift);
            self.handle_line_drag(event, shift);
        }
        if outcome.reset_requested {
            // Re-fit (with the default d range) at the next frame.
            self.drawn_axis = None;
            ui.ctx().request_repaint();
        }
        self.pointer = outcome.pointer_x.zip(outcome.pointer_y);
        self.view_x = outcome.view_x;
        if let Some(event) = outcome.exclusion {
            self.handle_exclusion(event);
        }
        self.skipped = outcome
            .skipped
            .into_iter()
            .map(|(name, e)| format!("{name}: {e}"))
            .collect();
    }

    /// One line under the plot: the pointer position on the three axes, and warnings.
    fn readout_bar(&self, ui: &mut egui::Ui) {
        ui.horizontal(|ui| {
            let fmt = |v: Option<f64>, digits: usize| {
                v.map_or_else(|| "–".to_owned(), |v| format!("{v:.digits$}"))
            };
            let (readout, intensity) = match self.pointer {
                Some((x, y)) => (
                    plot::cursor_readout(x, self.plot.axis, self.readout_wavelength()),
                    Some(y),
                ),
                None => (Readout::default(), None),
            };
            ui.monospace(format!(
                "2θ {} °   d {} Å   q {} Å⁻¹   I {}",
                fmt(readout.two_theta, 4),
                fmt(readout.d_spacing, 5),
                fmt(readout.q, 4),
                fmt(intensity, 1),
            ));
            if !self.skipped.is_empty() {
                ui.separator();
                ui.colored_label(
                    ui.visuals().warn_fg_color,
                    format!("Not shown: {}", self.skipped.join("; ")),
                );
            }
        });
    }

    fn status_bar(&mut self, ui: &mut egui::Ui) {
        ui.horizontal(|ui| {
            match &self.status {
                Some((StatusKind::Info, text)) => {
                    ui.label(text);
                }
                Some((StatusKind::Warning, text)) => {
                    ui.colored_label(ui.visuals().warn_fg_color, text);
                }
                Some((StatusKind::Error, text)) => {
                    ui.colored_label(ui.visuals().error_fg_color, text);
                }
                None => {
                    ui.weak("Ready");
                }
            }
            ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                ui.weak(format!("Ringo {}", env!("CARGO_PKG_VERSION")));
            });
        });
    }
}

impl eframe::App for RingoApp {
    fn ui(&mut self, ui: &mut egui::Ui, _frame: &mut eframe::Frame) {
        self.show(ui);
    }

    fn save(&mut self, storage: &mut dyn eframe::Storage) {
        eframe::set_value(storage, eframe::APP_KEY, &self.preferences());
    }
}

/// Dims the window and shows a hint while files are dragged over it.
fn drop_overlay(ctx: &egui::Context) {
    if ctx.input(|i| i.raw.hovered_files.is_empty()) {
        return;
    }
    let painter = ctx.layer_painter(egui::LayerId::new(
        egui::Order::Foreground,
        egui::Id::unique("drop_overlay"),
    ));
    let rect = ctx.content_rect();
    painter.rect_filled(rect, 0.0, egui::Color32::from_black_alpha(140));
    painter.text(
        rect.center(),
        egui::Align2::CENTER_CENTER,
        "Drop .xy files to load them",
        egui::FontId::proportional(22.0),
        egui::Color32::WHITE,
    );
}

fn is_cif(path: &Path) -> bool {
    path.extension()
        .is_some_and(|extension| extension.eq_ignore_ascii_case("cif"))
}

fn file_name(path: &Path) -> String {
    path.file_name().map_or_else(
        || path.display().to_string(),
        |n| n.to_string_lossy().into_owned(),
    )
}

/// Vertical gap between the rows of the profile and crystal lists (points).
const LIST_ROW_SPACING: f32 = 0.0;

/// Font size of the window title bars (the heading text style).
const WINDOW_TITLE_SIZE: f32 = 14.0;

/// Font size of the panel titles ("Profiles", "Inspector", help pages…).
const PANEL_HEADING_SIZE: f32 = 18.0;

/// Frame of the window title bars: less vertical margin than egui's, so that the bars are no
/// thicker than the panel headers of the main window.
pub(crate) fn window_title_frame(ctx: &egui::Context) -> egui::Frame {
    egui::Frame::window(&ctx.global_style()).inner_margin(egui::Margin::symmetric(8, 3))
}

/// Title of a panel or page, larger than the window titles.
pub(crate) fn panel_heading(ui: &mut egui::Ui, text: &str) -> egui::Response {
    ui.label(RichText::new(text).size(PANEL_HEADING_SIZE))
}

/// Colour indicator of a list row, drawn as a `bar` of the given size. A click opens a popup
/// to change the colour: the `presets` of the palette, then a full picker.
fn color_swatch(
    ui: &mut egui::Ui,
    color: &mut egui::Color32,
    bar: egui::Vec2,
    presets: &[egui::Color32],
) -> egui::Response {
    // The clickable area is a square around the bar, so that a thin bar is easy to hit.
    let side = bar.x.max(bar.y);
    let (rect, response) = ui.allocate_exact_size(egui::vec2(side, side), egui::Sense::click());
    response
        .widget_info(|| egui::WidgetInfo::labeled(egui::Role::ColorWell, true, "Change colour"));
    let popup_id = response.id.with("color_popup");
    let open = egui::Popup::is_id_open(ui.ctx(), popup_id);
    if response.hovered() || open {
        ui.painter().rect_stroke(
            rect.expand(1.0),
            2.0,
            ui.visuals().widgets.hovered.fg_stroke,
            egui::StrokeKind::Inside,
        );
    }
    ui.painter().rect_filled(
        egui::Rect::from_center_size(rect.center(), bar),
        1.0,
        *color,
    );
    let response = response
        .on_hover_cursor(egui::CursorIcon::PointingHand)
        .on_hover_text("Click: change the colour");
    egui::Popup::menu(&response)
        .id(popup_id)
        .close_behavior(egui::PopupCloseBehavior::CloseOnClickOutside)
        .show(|ui| {
            ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = 4.0;
                for (n, &preset) in presets.iter().enumerate() {
                    let (rect, preset_response) =
                        ui.allocate_exact_size(egui::vec2(18.0, 18.0), egui::Sense::click());
                    preset_response.widget_info(|| {
                        egui::WidgetInfo::labeled(
                            egui::Role::ColorWell,
                            true,
                            format!("Preset colour {}", n + 1),
                        )
                    });
                    let stroke = if preset == *color {
                        ui.visuals().widgets.active.fg_stroke
                    } else if preset_response.hovered() {
                        ui.visuals().widgets.hovered.fg_stroke
                    } else {
                        egui::Stroke::NONE
                    };
                    ui.painter().rect_filled(rect, 3.0, preset);
                    ui.painter()
                        .rect_stroke(rect, 3.0, stroke, egui::StrokeKind::Outside);
                    if preset_response.clicked() {
                        *color = preset;
                    }
                }
            });
            ui.separator();
            ui.spacing_mut().slider_width = 200.0;
            egui::color_picker::color_picker_color32(ui, color, egui::color_picker::Alpha::Opaque);
        });
    response
}

/// `name` with every character other than letters, digits and '-' replaced by '_'.
fn file_stem(name: &str) -> String {
    name.chars()
        .map(|c| {
            if c.is_alphanumeric() || c == '-' {
                c
            } else {
                '_'
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn corpus(name: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../../tests/data/xy")
            .join(name)
    }

    /// Runs a few headless frames to make sure the layout code does not panic.
    fn run_frames(app: &mut RingoApp) {
        let ctx = egui::Context::default();
        for _ in 0..3 {
            let mut output = ctx.run_ui(egui::RawInput::default(), |ui| app.show(ui));
            // No renderer in tests: discard the font texture uploads explicitly.
            output.textures_delta.clear();
        }
    }

    #[test]
    fn empty_window_renders() {
        let mut app = RingoApp::new(&egui::Context::default());
        run_frames(&mut app);
        assert!(app.status.is_none());
    }

    #[test]
    fn loads_corpus_files_and_reports_errors() {
        let mut app = RingoApp::new(&egui::Context::default());
        app.load_files(&[corpus("gold_dioptas.xy"), corpus("gold_pyFAI.xy")]);
        assert_eq!(app.profiles.len(), 2);
        assert_eq!(app.selected, Some(1));
        assert_eq!(app.status.as_ref().unwrap().0, StatusKind::Info);
        run_frames(&mut app);
        for axis in [Axis::DSpacing, Axis::Q] {
            app.plot.axis = axis;
            app.plot.log_scale = axis == Axis::Q;
            app.plot.offset = 0.5;
            run_frames(&mut app);
        }
        assert!(app.skipped.is_empty());

        app.load_files(&[corpus("missing.xy")]);
        assert_eq!(app.profiles.len(), 2);
        let (kind, text) = app.status.as_ref().unwrap();
        assert_eq!(*kind, StatusKind::Error);
        assert!(text.starts_with("missing.xy"));
    }

    #[test]
    fn removing_profiles() {
        let mut app = RingoApp::new(&egui::Context::default());
        app.load_files(&[
            corpus("gold_dioptas.xy"),
            corpus("gold_pyFAI.xy"),
            corpus("gold_pyFAI_d.xy"),
        ]);
        assert_eq!(app.profiles.len(), 3);
        let colors: Vec<_> = app.profiles.iter().map(|e| e.color).collect();
        // Removing the selected (last) profile selects the previous one.
        app.remove_profile(2);
        assert_eq!((app.profiles.len(), app.selected), (2, Some(1)));
        // Removing a profile before the selected one keeps the same profile selected.
        app.remove_profile(0);
        assert_eq!((app.profiles.len(), app.selected), (1, Some(0)));
        assert_eq!(app.profiles[0].color, colors[1]);
        run_frames(&mut app);
        // A new profile takes a free colour, not the one still in use.
        app.load_files(&[corpus("gold_dioptas.xy")]);
        assert_eq!(app.profiles[1].color, colors[0]);
        app.remove_profile(5);
        assert_eq!(app.profiles.len(), 2);
        app.remove_all_profiles();
        assert!(app.profiles.is_empty());
        assert_eq!(app.selected, None);
        run_frames(&mut app);
    }

    #[test]
    fn profiles_without_wavelength_are_reported_on_other_axes() {
        let mut app = RingoApp::new(&egui::Context::default());
        app.load_files(&[corpus("gold_dioptas.xy")]);
        Arc::make_mut(&mut app.profiles[0].profile)
            .set_wavelength(None)
            .unwrap();
        app.plot.axis = Axis::DSpacing;
        run_frames(&mut app);
        assert_eq!(app.skipped.len(), 1);
        assert!(app.skipped[0].starts_with("gold_dioptas"));
        assert_eq!(app.readout_wavelength(), None);
    }

    /// Writes bare two-column files (no axis, no wavelength) in a fresh temporary folder.
    fn bare_files(tag: &str, count: usize) -> Vec<PathBuf> {
        let dir = std::env::temp_dir().join(format!("ringo-test-{tag}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        (0..count)
            .map(|i| {
                let path = dir.join(format!("bare_{i}.xy"));
                std::fs::write(&path, "10 1\n10.01 2\n10.02 1\n").unwrap();
                path
            })
            .collect()
    }

    #[test]
    fn incomplete_files_wait_for_the_dialog() {
        let mut app = RingoApp::new(&egui::Context::default());
        let files = bare_files("dialog", 3);
        app.load_files(&files);
        std::fs::remove_dir_all(files[0].parent().unwrap()).unwrap();
        assert!(app.profiles.is_empty());
        assert_eq!(app.pending.len(), 3);
        assert!(
            app.status
                .as_ref()
                .unwrap()
                .1
                .contains("3 file(s) need information")
        );
        run_frames(&mut app);

        app.handle_dialog(DialogAction::Skip);
        assert_eq!(app.pending.len(), 2);
        app.handle_dialog(DialogAction::Load {
            axis: Axis::TwoTheta,
            wavelength: Some(0.3738),
            all: true,
        });
        assert!(app.pending.is_empty());
        assert_eq!(app.profiles.len(), 2);
        assert_eq!(app.profiles[1].profile.wavelength(), Some(0.3738));
        assert_eq!(app.missing_info.wavelength_text, "0.3738");

        let files = bare_files("cancel", 2);
        app.load_files(&files);
        std::fs::remove_dir_all(files[0].parent().unwrap()).unwrap();
        app.handle_dialog(DialogAction::CancelAll);
        assert!(app.pending.is_empty());
        assert_eq!(app.profiles.len(), 2);
    }

    /// In-memory stand-in for eframe's on-disk storage.
    #[derive(Default)]
    struct MemoryStorage(std::collections::HashMap<String, String>);

    impl eframe::Storage for MemoryStorage {
        fn get_string(&self, key: &str) -> Option<String> {
            self.0.get(key).cloned()
        }
        fn set_string(&mut self, key: &str, value: String) {
            self.0.insert(key.to_owned(), value);
        }
        fn remove_string(&mut self, key: &str) {
            self.0.remove(key);
        }
        fn flush(&mut self) {}
    }

    #[test]
    fn preferences_survive_a_restart() {
        let ctx = egui::Context::default();
        let mut app = RingoApp::new(&ctx);
        app.load_files(&[corpus("gold_pyFAI.xy"), corpus("gold_dioptas.xy")]);
        app.plot.axis = Axis::Q;
        app.plot.log_scale = true;
        app.show_inspector = false;
        app.missing_info.unit = WavelengthUnit::KiloElectronVolt;

        let mut storage = MemoryStorage::default();
        eframe::App::save(&mut app, &mut storage);
        let saved: Preferences = eframe::get_value(&storage, eframe::APP_KEY).unwrap();
        let restored = RingoApp::new(&ctx).with_preferences(saved.clone());

        assert_eq!(restored.preferences(), saved);
        assert_eq!(restored.recent_files[0], corpus("gold_dioptas.xy"));
        assert_eq!(restored.recent_files.len(), 2);
        assert_eq!(
            restored.last_dir,
            corpus("gold_dioptas.xy").parent().map(Path::to_path_buf)
        );
        approx::assert_relative_eq!(
            restored.missing_info.last_wavelength.unwrap(),
            0.3738,
            epsilon = 1e-12
        );
        assert_eq!(restored.missing_info.wavelength_text, "33.1686");
        assert_eq!(restored.plot.axis, Axis::Q);
        assert!(restored.plot.log_scale && !restored.show_inspector);
        // Profiles themselves are not restored: that is the job of project files.
        assert!(restored.profiles.is_empty());
    }

    #[test]
    fn unreadable_preferences_fall_back_to_defaults() {
        let mut storage = MemoryStorage::default();
        eframe::Storage::set_string(&mut storage, eframe::APP_KEY, "not ron".to_owned());
        assert_eq!(
            eframe::get_value::<Preferences>(&storage, eframe::APP_KEY),
            None
        );
        eframe::Storage::set_string(
            &mut storage,
            eframe::APP_KEY,
            "(log_scale: true)".to_owned(),
        );
        let partial: Preferences = eframe::get_value(&storage, eframe::APP_KEY).unwrap();
        assert!(partial.log_scale && partial.show_profiles);
    }

    #[test]
    fn coarse_d_file_loads_with_a_warning() {
        let mut app = RingoApp::new(&egui::Context::default());
        app.load_files(&[corpus("gold_pyFAI_d.xy")]);
        assert_eq!(app.profiles.len(), 1);
        let (kind, text) = app.status.as_ref().unwrap();
        assert_eq!(*kind, StatusKind::Warning);
        assert!(text.contains("coarse"));
    }

    fn add_from_library(app: &mut RingoApp, name: &str) {
        let crystal = app
            .library
            .iter()
            .find(|c| c.name == name)
            .cloned()
            .unwrap();
        app.add_crystal(crystal).unwrap();
    }

    #[test]
    fn crystal_list_and_active_crystal() {
        let mut app = RingoApp::new(&egui::Context::default());
        app.load_files(&[corpus("gold_dioptas.xy")]);
        add_from_library(&mut app, "Au");
        add_from_library(&mut app, "Re");
        let cif = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/cif/Au.cif");
        app.import_cifs(&[cif, corpus("missing.cif")]);
        assert_eq!(app.crystals.len(), 3);
        assert_eq!(app.active_crystal, Some(2));
        assert_eq!(app.status.as_ref().unwrap().0, StatusKind::Error);
        // Shift-drag moves c by default in a hexagonal cell, a in a cubic one.
        assert_eq!(app.crystals[1].drag_parameter, Some(CellParameter::C));
        assert_eq!(app.crystals[0].drag_parameter, Some(CellParameter::A));
        app.set_active_crystal(Some(0));
        for axis in [Axis::TwoTheta, Axis::DSpacing, Axis::Q] {
            app.plot.axis = axis;
            run_frames(&mut app);
        }
        assert!(app.skipped.is_empty());
        // Lines cover the profile: Au 111 to beyond 20°.
        let lines = app.crystals[0].cached_lines();
        assert_eq!(lines[0].label, "111");
        assert!(lines.len() >= 10);

        app.remove_crystal(0);
        assert_eq!((app.crystals.len(), app.active_crystal), (2, Some(0)));
        assert_eq!(app.crystals[0].crystal.name, "Re");
        app.remove_crystal(1);
        app.remove_crystal(0);
        assert_eq!(app.active_crystal, None);
        run_frames(&mut app);
    }

    /// T3.6 validation: bring Au from its ambient cell onto the peaks of `gold_dioptas.xy`
    /// (PDIndexer: a = 3.976715 Å) by dragging line 111, then fine-tune with the keys.
    #[test]
    fn manual_cell_adjustment() {
        let mut app = RingoApp::new(&egui::Context::default());
        app.load_files(&[corpus("gold_dioptas.xy")]);
        add_from_library(&mut app, "Au");
        run_frames(&mut app);
        let line = app.crystals[0].cached_lines()[0].clone();
        assert_eq!(line.label, "111");

        // Drag 111 to the observed peak (2θ from the PDIndexer cell, λ = 0.3738 Å).
        let target_d = 3.976715 / 3f64.sqrt();
        app.handle_line_drag(
            LineDragEvent::Start(LineHit {
                crystal: 0,
                line: 0,
                active: true,
            }),
            false,
        );
        app.handle_line_drag(LineDragEvent::Move { target_d }, false);
        app.handle_line_drag(LineDragEvent::Stop, false);
        let cell = *app.crystals[0].crystal.cell();
        approx::assert_relative_eq!(cell.a(), 3.976715, max_relative = 1e-12);
        approx::assert_relative_eq!(
            app.crystals[0].compression(),
            (3.976715f64 / 4.0782).powi(3),
            max_relative = 1e-12
        );
        assert!(app.line_drag.is_none());

        // →: lines to higher 2θ, i.e. smaller cell, by 1e-4 (Shift: 1e-3).
        app.nudge_active(1.0, false);
        approx::assert_relative_eq!(
            app.crystals[0].crystal.cell().a(),
            3.976715 * (1.0 - 1e-4),
            max_relative = 1e-12
        );
        app.nudge_active(-1.0, true);
        approx::assert_relative_eq!(
            app.crystals[0].crystal.cell().a(),
            3.976715 * (1.0 - 1e-4) * (1.0 + 1e-3),
            max_relative = 1e-12
        );
        // On the d axis → means larger d.
        app.plot.axis = Axis::DSpacing;
        let before = app.crystals[0].crystal.cell().a();
        app.nudge_active(1.0, false);
        assert!(app.crystals[0].crystal.cell().a() > before);

        // Shift-drag of a hexagonal line moves c only.
        add_from_library(&mut app, "Re");
        run_frames(&mut app);
        let lines = app.crystals[1].cached_lines().to_vec();
        let index = lines.iter().position(|l| l.label == "002").unwrap();
        let a = app.crystals[1].crystal.cell().a();
        app.handle_line_drag(
            LineDragEvent::Start(LineHit {
                crystal: 1,
                line: index,
                active: true,
            }),
            true,
        );
        app.handle_line_drag(LineDragEvent::Move { target_d: 2.2 }, true);
        let cell = *app.crystals[1].crystal.cell();
        approx::assert_relative_eq!(cell.c(), 4.4, max_relative = 1e-10);
        assert_eq!(cell.a(), a);

        // Inactive lines are not grabbed.
        app.handle_line_drag(LineDragEvent::Stop, true);
        app.handle_line_drag(
            LineDragEvent::Start(LineHit {
                crystal: 0,
                line: 0,
                active: false,
            }),
            false,
        );
        assert!(app.line_drag.is_none());
    }

    /// With every panel and window open (fit panel, series, structure editor, library), idle
    /// frames record nothing, and the selection following the series is not an undo step.
    #[test]
    fn idle_frames_record_nothing() {
        let ctx = egui::Context::default();
        let mut app = RingoApp::new(&ctx);
        load_compression_series(&mut app, 2, 0.003);
        add_from_library(&mut app, "Au");
        app.crystals[0]
            .set_cell(ringo_cryst::UnitCell::cubic(3.977).unwrap())
            .unwrap();
        app.start_series(&ctx);
        wait_for_series(&mut app);
        app.series_window.open = true;
        app.library_window.show_window();
        let au = app.crystals[0].crystal.clone();
        app.structure_editor.open_for(0, &au);
        let mut harness = egui_kittest::Harness::builder()
            .with_size([1280.0, 800.0])
            .build_ui_state(
                |ui, app: &mut RingoApp| {
                    ui.ctx()
                        .set_missing_glyph_policy(egui::MissingGlyphPolicy::Tofu);
                    app.show(ui);
                },
                app,
            );
        harness.run();
        let steps = harness.state().history.undo_steps();
        harness.state_mut().selected = Some(0);
        for _ in 0..5 {
            harness.step();
        }
        let app = harness.state();
        assert_eq!(app.fit_session.as_ref().unwrap().profile, 0);
        assert_eq!(app.history.undo_steps(), steps);
    }

    /// Clicking the colour indicator of a profile and of a crystal opens a popup; a preset
    /// changes the colour, and each change is one undo step.
    #[test]
    fn changing_colours_from_the_lists() {
        use egui_kittest::kittest::Queryable;
        let mut app = RingoApp::new(&egui::Context::default());
        app.load_files(&[corpus("gold_dioptas.xy")]);
        add_from_library(&mut app, "Au");
        assert_ne!(app.profiles[0].color, PALETTE[3]);
        assert_ne!(app.crystals[0].color, CRYSTAL_PALETTE[5]);
        let mut harness = egui_kittest::Harness::builder()
            .with_size([1280.0, 800.0])
            .build_ui_state(
                |ui, app: &mut RingoApp| {
                    ui.ctx()
                        .set_missing_glyph_policy(egui::MissingGlyphPolicy::Tofu);
                    app.show(ui);
                },
                app,
            );
        harness.run();
        let steps = harness.state().history.undo_steps();

        // The profile list comes first.
        harness
            .get_all_by_label("Change colour")
            .next()
            .unwrap()
            .click();
        harness.run();
        harness.get_by_label("Preset colour 4").click();
        harness.run();
        assert_eq!(harness.state().profiles[0].color, PALETTE[3]);
        harness.key_press(egui::Key::Escape);
        harness.run();

        harness
            .get_all_by_label("Change colour")
            .nth(1)
            .unwrap()
            .click();
        harness.run();
        harness.get_by_label("Preset colour 6").click();
        harness.run();
        assert_eq!(harness.state().crystals[0].color, CRYSTAL_PALETTE[5]);
        harness.key_press(egui::Key::Escape);
        harness.run();

        let app = harness.state();
        assert_eq!(app.history.undo_steps(), steps + 2);
    }

    /// On a small screen the settings row of the fit panel used to run under its close button,
    /// which then could not be clicked.
    #[test]
    fn fit_panel_closes_on_a_small_screen() {
        use egui_kittest::kittest::Queryable;
        // Widths where the row used to end under the button (it wraps at different places).
        let mut stuck = Vec::new();
        for width in [810, 990, 1150, 1250, 1430, 1530] {
            let mut app = RingoApp::new(&egui::Context::default());
            app.load_files(&[corpus("gold_dioptas.xy")]);
            add_from_library(&mut app, "Au");
            app.show_fit_panel = true;
            app.fit_settings.use_initial_fwhm = true;
            let mut harness = egui_kittest::Harness::builder()
                .with_size([width as f32, 700.0])
                .build_ui_state(
                    |ui, app: &mut RingoApp| {
                        ui.ctx()
                            .set_missing_glyph_policy(egui::MissingGlyphPolicy::Tofu);
                        app.show(ui);
                    },
                    app,
                );
            harness.run();
            harness.get_by_label("Close the fit panel").click();
            harness.run();
            if harness.state().show_fit_panel {
                stuck.push(width);
            }
        }
        assert!(stuck.is_empty(), "close button hidden at widths {stuck:?}");
    }

    /// Le Bail mode from the interface: switch, refine the gold profile, apply the cell.
    #[test]
    fn le_bail_workflow() {
        use egui_kittest::kittest::Queryable;
        let mut app = RingoApp::new(&egui::Context::default());
        app.load_files(&[corpus("gold_dioptas.xy")]);
        add_from_library(&mut app, "Au");
        app.crystals[0]
            .set_cell(ringo_cryst::UnitCell::cubic(3.977).unwrap())
            .unwrap();
        let mut harness = egui_kittest::Harness::builder()
            .with_size([1400.0, 900.0])
            .build_ui_state(
                |ui, app: &mut RingoApp| {
                    ui.ctx()
                        .set_missing_glyph_policy(egui::MissingGlyphPolicy::Tofu);
                    app.show(ui);
                },
                app,
            );
        harness.run();
        harness.get_by_label("Le Bail").click();
        harness.run();
        assert!(harness.state().fit_mode == FitMode::LeBail && harness.state().show_fit_panel);
        // The 2θ range starts from the view (the whole profile here), and can be cleared.
        assert_eq!(harness.state().le_bail_settings.range, None);
        harness.get_by_label("2θ range").click();
        harness.run();
        let profile = harness.state().profile_two_theta().unwrap();
        let range = harness.state().le_bail_settings.range.unwrap();
        assert!(range.0 >= profile.0 && range.1 <= profile.1 && range.0 < range.1);
        assert!((range.0 - profile.0).abs() < 1e-9 && (range.1 - profile.1).abs() < 1e-9);
        harness.get_by_label("2θ range").click();
        harness.run();
        assert_eq!(harness.state().le_bail_settings.range, None);
        // The button's label ends with its shortcut.
        let refine = format!("Refine {}", harness.ctx.format_shortcut(&fitting::FIT));
        harness
            .get_by_role_and_label(egui::Role::Button, &refine)
            .click();
        // While it runs the spinner keeps repainting: step, do not wait for the UI to settle.
        harness.step();
        assert!(harness.state().le_bail_job.is_running());
        // Nothing that would shift the indices of the running refinement.
        harness.state_mut().remove_crystal(0);
        assert_eq!(harness.state().crystals.len(), 1);
        for _ in 0..3000 {
            harness.step();
            if !harness.state().le_bail_job.is_running() {
                break;
            }
            std::thread::sleep(std::time::Duration::from_millis(10));
        }
        harness.run();
        let session = harness.state().le_bail_session.clone().unwrap();
        let outcome = session.result.as_ref().unwrap();
        let a = outcome.model.phases[0].cell().a();
        assert!((3.9742..3.9817).contains(&a), "a = {a}");
        assert_eq!(session.curves.len(), 1);
        assert!(
            harness
                .state()
                .status
                .as_ref()
                .unwrap()
                .1
                .starts_with("Le Bail: Rwp")
        );

        harness.get_by_label("Apply").click();
        harness.run();
        assert_eq!(harness.state().crystals[0].crystal.cell().a(), a);
        assert_eq!(harness.state().crystals[0].last_refined.unwrap().a(), a);

        // Back to the peak fits: their panel, and the Le Bail curves are no longer drawn.
        harness.get_by_label("Peaks").click();
        harness.run();
        assert!(harness.state().fit_mode == FitMode::Peaks);
        assert!(
            harness
                .query_by_role_and_label(egui::Role::Button, &refine)
                .is_none()
        );
    }

    /// The real gesture: hover a line of the active crystal, drag it with the left button. The
    /// cell follows and the view does not zoom.
    #[test]
    fn excluding_regions_with_the_mouse() {
        use egui_kittest::kittest::Queryable;
        let mut app = RingoApp::new(&egui::Context::default());
        app.load_files(&[corpus("gold_dioptas.xy")]);
        let mut harness = egui_kittest::Harness::builder()
            .with_size([1280.0, 800.0])
            .build_ui_state(
                |ui, app: &mut RingoApp| {
                    ui.ctx()
                        .set_missing_glyph_policy(egui::MissingGlyphPolicy::Tofu);
                    app.show(ui);
                },
                app,
            );
        harness.run();
        harness.get_by_label("Le Bail").click();
        harness.run();
        harness.get_by_label("Exclude regions").click();
        harness.run();
        assert!(harness.state().exclude_mode);

        // A drag across the plot: one region, in 2θ, where the pointer went.
        let (start, end) = (egui::pos2(520.0, 250.0), egui::pos2(580.0, 250.0));
        harness.drag_at(start);
        harness.step();
        for x in [530.0, 550.0, 580.0] {
            harness.hover_at(egui::pos2(x, 250.0));
            harness.step();
        }
        harness.drop_at(end);
        harness.run();
        let excluded = harness.state().le_bail_settings.excluded.clone();
        assert_eq!(excluded.len(), 1);
        let (low, high) = excluded[0];
        let view = harness.state().view_x.unwrap();
        assert!(
            view.0 < low && low < high && high < view.1,
            "{excluded:?} in {view:?}"
        );
        // No zoom meanwhile.
        assert_eq!(harness.state().view_x.unwrap(), view);
        // Listed in the panel.
        harness.get_by_label(&format!("{low:.3}–{high:.3}°"));

        // A click inside removes it; Esc ends the mode.
        harness.drag_at(egui::pos2(550.0, 250.0));
        harness.drop_at(egui::pos2(550.0, 250.0));
        harness.run();
        assert!(harness.state().le_bail_settings.excluded.is_empty());
        harness.key_press(egui::Key::Escape);
        harness.run();
        assert!(!harness.state().exclude_mode);
    }

    #[test]
    fn dragging_a_line_with_the_mouse() {
        let mut app = RingoApp::new(&egui::Context::default());
        app.load_files(&[corpus("gold_dioptas.xy")]);
        add_from_library(&mut app, "Au");
        let mut harness = egui_kittest::Harness::builder()
            .with_size([1280.0, 800.0])
            .build_ui_state(
                |ui, app: &mut RingoApp| {
                    // No system fonts in this test (the harness panics on missing glyphs such
                    // as ⁻¹): draw a box instead.
                    ui.ctx()
                        .set_missing_glyph_policy(egui::MissingGlyphPolicy::Tofu);
                    app.show(ui);
                },
                app,
            );
        harness.run();
        // Idle frames record nothing (no widget rewrites the session on its own).
        let steps = harness.state().history.undo_steps();
        for _ in 0..5 {
            harness.step();
        }
        assert_eq!(harness.state().history.undo_steps(), steps);

        // Find the 111 bar along the bottom of the plot.
        let mut grip = None;
        'search: for y in (560..780).rev().step_by(20) {
            for x in (240..1010).step_by(3) {
                let position = egui::pos2(x as f32, y as f32);
                harness.hover_at(position);
                harness.step();
                if harness
                    .state()
                    .hovered_line
                    .as_ref()
                    .is_some_and(|hit| hit.active && hit.line == 0)
                {
                    grip = Some(position);
                    break 'search;
                }
            }
        }
        let grip = grip.expect("the 111 line of Au is drawn and can be hovered");
        let a = harness.state().crystals[0].crystal.cell().a();

        harness.drag_at(grip);
        harness.step();
        for shift in [-4.0, -12.0, -20.0] {
            harness.hover_at(grip + egui::vec2(shift, 0.0));
            harness.step();
        }
        assert!(harness.state().line_drag.is_some());
        harness.drop_at(grip + egui::vec2(-20.0, 0.0));
        harness.run();
        // The whole drag is one undo step.
        assert_eq!(harness.state().history.undo_steps(), steps + 1);
        let dragged = harness.state().crystals[0].crystal.cell().a();
        harness.state_mut().undo();
        harness.run();
        approx::assert_relative_eq!(harness.state().crystals[0].crystal.cell().a(), a);
        harness.state_mut().redo();
        harness.run();
        assert_eq!(harness.state().crystals[0].crystal.cell().a(), dragged);
        let app = harness.state();
        assert!(app.line_drag.is_none());
        // Dragged to lower 2θ: larger d, larger cell.
        assert!(app.crystals[0].crystal.cell().a() > a);
        // 20 px is about 0.9° at 2θ ≈ 9°: roughly 10 % on d.
        let dragged = app.crystals[0].crystal.cell().a();
        assert!(dragged < a * 1.2);

        // Keyboard, with no text field focused: → shrinks the cell (lines to higher 2θ).
        harness.key_press(egui::Key::ArrowRight);
        harness.run();
        approx::assert_relative_eq!(
            harness.state().crystals[0].crystal.cell().a(),
            dragged * (1.0 - FINE_STEP),
            max_relative = 1e-12
        );
        // ↓ goes to the next crystal.
        add_from_library(harness.state_mut(), "NaCl (B1)");
        harness.run();
        assert_eq!(harness.state().active_crystal, Some(1));
        harness.key_press(egui::Key::ArrowDown);
        harness.run();
        assert_eq!(harness.state().active_crystal, Some(0));

        // The library and the structure editor open without trouble.
        harness.state_mut().library_window.show_window();
        let crystal = harness.state().crystals[0].crystal.clone();
        harness.state_mut().structure_editor.open_for(0, &crystal);
        harness.run();
        assert!(harness.state().library_window.open && harness.state().structure_editor.open);
    }

    /// Waits for the background fit and takes its result.
    fn wait_for_fit(app: &mut RingoApp) {
        for _ in 0..2000 {
            if let Some(session) = app.fit_job.poll() {
                app.finish_fit(session);
                return;
            }
            std::thread::sleep(std::time::Duration::from_millis(5));
        }
        panic!("the fit did not finish");
    }

    fn wait_for_le_bail(app: &mut RingoApp) {
        for _ in 0..3000 {
            if let Some(session) = app.le_bail_job.poll() {
                app.finish_le_bail(session);
                return;
            }
            std::thread::sleep(std::time::Duration::from_millis(5));
        }
        panic!("the Le Bail refinement did not finish");
    }

    /// T10.4: the Le Bail settings (range, excluded regions) and result are undo steps, and a
    /// project gives them back as saved, curves recomputed.
    #[test]
    fn le_bail_in_projects_and_undo() {
        let ctx = egui::Context::default();
        let mut app = RingoApp::new(&ctx);
        let mut now = 0.0;
        app.load_files(&[corpus("gold_dioptas.xy")]);
        add_from_library(&mut app, "Au");
        app.crystals[0]
            .set_cell(ringo_cryst::UnitCell::cubic(3.977).unwrap())
            .unwrap();
        tick(&mut app, &mut now);
        app.le_bail_settings.range = Some((8.0, 19.0));
        tick(&mut app, &mut now);
        app.le_bail_settings.exclude((10.6, 11.0));
        tick(&mut app, &mut now);
        app.fit_mode = FitMode::LeBail;
        app.start_le_bail(&ctx);
        wait_for_le_bail(&mut app);
        tick(&mut app, &mut now);
        let refined = Arc::clone(app.le_bail_session.as_ref().unwrap());
        assert!(refined.result.is_ok());
        assert_eq!(refined.unobserved, ["Au 200"]);

        let saved = ProjectFile::from_session(&app.session_view());
        let path =
            std::env::temp_dir().join(format!("ringo-test-le-bail-{}.ringo", std::process::id()));
        project::write(&path, &saved).unwrap();
        let read = project::read(&path).unwrap();
        std::fs::remove_file(&path).unwrap();
        assert_eq!(read, saved);
        let mut reopened = RingoApp::new(&ctx);
        reopened.apply_session(read.into_session().unwrap());
        assert_eq!(ProjectFile::from_session(&reopened.session_view()), saved);
        assert!(reopened.fit_mode == FitMode::LeBail);
        assert_eq!(reopened.le_bail_settings, app.le_bail_settings);
        let after = reopened.le_bail_session.as_ref().unwrap();
        assert_eq!(after.cell(0), refined.cell(0));
        // The same curves (NaN residuals over the excluded region on both sides).
        let (a, b) = (&after.curves[0], &refined.curves[0]);
        assert_eq!((&a.x, &a.model), (&b.x, &b.model));
        assert!(
            a.residual
                .iter()
                .zip(&b.residual)
                .all(|(p, q)| p == q || (p.is_nan() && q.is_nan()))
        );
        assert!(a.residual.iter().any(|r| r.is_nan()));
        assert_eq!(after.unobserved, refined.unobserved);
        assert_eq!(after.excluded_points, refined.excluded_points);
        assert_eq!(after.text(), refined.text());

        // Undo walks back through the result, the region and the range.
        app.undo();
        assert!(app.le_bail_session.is_none());
        assert_eq!(app.le_bail_settings.excluded.len(), 1);
        app.undo();
        assert!(app.le_bail_settings.excluded.is_empty());
        assert!(app.le_bail_settings.range.is_some());
        app.undo();
        assert_eq!(app.le_bail_settings.range, None);
        for _ in 0..3 {
            app.redo();
        }
        assert!(Arc::ptr_eq(app.le_bail_session.as_ref().unwrap(), &refined));
        assert_eq!(app.le_bail_settings.excluded, [(10.6, 11.0)]);
    }

    /// Projects written before the Le Bail mode open with its default settings.
    #[test]
    fn projects_without_le_bail_open() {
        let ctx = egui::Context::default();
        let app = RingoApp::new(&ctx);
        let mut json =
            serde_json::to_value(ProjectFile::from_session(&app.session_view())).unwrap();
        let object = json.as_object_mut().unwrap();
        for key in ["le_bail_mode", "le_bail_settings", "le_bail"] {
            object.remove(key);
        }
        let project: ProjectFile = serde_json::from_value(json).unwrap();
        let mut reopened = RingoApp::new(&ctx);
        reopened.apply_session(project.into_session().unwrap());
        assert!(reopened.fit_mode == FitMode::Peaks);
        assert_eq!(reopened.le_bail_settings, LeBailUiSettings::default());
        assert!(reopened.le_bail_session.is_none());
    }

    /// A running fit refers to its crystal by its place in the list: no crystal may be removed
    /// until it is over, or the result would land on another crystal.
    #[test]
    fn crystals_stay_while_a_fit_runs() {
        let ctx = egui::Context::default();
        let mut app = RingoApp::new(&ctx);
        app.load_files(&[corpus("gold_dioptas.xy")]);
        add_from_library(&mut app, "NaCl (B1)");
        add_from_library(&mut app, "Au");
        app.selected = Some(0);
        app.start_fit(&ctx);
        app.remove_crystal(0);
        assert_eq!(app.crystals.len(), 2);
        assert!(matches!(app.status, Some((StatusKind::Warning, _))));
        wait_for_fit(&mut app);
        let session = app.fit_session.as_ref().unwrap();
        assert_eq!(app.crystals[session.crystal].crystal.name, "Au");
        app.remove_crystal(0);
        assert_eq!(app.crystals.len(), 1);
        assert_eq!(app.fit_session.as_ref().unwrap().crystal, 0);
    }

    /// `profile` (2θ) with every d-spacing multiplied by `scale`: the pattern of a cell
    /// compressed by `scale`.
    fn compressed(profile: &Profile, scale: f64, name: &str) -> Profile {
        let wavelength = profile.wavelength();
        let x = profile
            .x()
            .iter()
            .map(|&t| {
                let d = convert(t, Axis::TwoTheta, Axis::DSpacing, wavelength).unwrap();
                convert(d * scale, Axis::DSpacing, Axis::TwoTheta, wavelength).unwrap()
            })
            .collect();
        Profile::new(name, Axis::TwoTheta, x, profile.y().to_vec(), None)
            .unwrap()
            .with_wavelength(wavelength.unwrap())
            .unwrap()
    }

    /// Adds the gold pattern compressed in `steps` steps of `step` (relative) to the session.
    fn load_compression_series(app: &mut RingoApp, steps: usize, step: f64) -> Vec<f64> {
        let gold = ringo_io::read_xy(corpus("gold_dioptas.xy")).unwrap();
        (0..steps)
            .map(|i| {
                let scale = 1.0 - step * i as f64;
                let profile = compressed(&gold, scale, &format!("gold_{:02}", i + 1));
                let color = app.next_profile_color();
                app.profiles.push(LoadedProfile {
                    profile: Arc::new(profile),
                    color,
                    visible: true,
                });
                scale
            })
            .collect()
    }

    fn wait_for_series(app: &mut RingoApp) {
        // Up to two minutes: debug builds fit slowly.
        for _ in 0..24000 {
            app.poll_series();
            if !app.batch_job.is_running() {
                return;
            }
            std::thread::sleep(std::time::Duration::from_millis(5));
        }
        panic!("the series did not finish");
    }

    /// T6.1: profiles, crystals, settings, a fit and a series survive a save and a reopen. The
    /// fits are read back, not run again; the refinements recomputed from them are identical.
    #[test]
    fn project_round_trip() {
        let ctx = egui::Context::default();
        let mut app = RingoApp::new(&ctx);
        load_compression_series(&mut app, 2, 0.003);
        app.load_files(&[corpus("gold_pyFAI.xy")]);
        add_from_library(&mut app, "NaCl (B1)");
        add_from_library(&mut app, "Au");
        app.crystals[1]
            .set_cell(ringo_cryst::UnitCell::cubic(3.977).unwrap())
            .unwrap();
        app.crystals[1].excluded.insert("511 + 333".to_owned());
        app.crystals[0].visible = false;
        app.profiles[1].visible = false;
        app.fit_settings.shape = ringo_core::PeakShape::SplitPseudoVoigt;
        app.start_series(&ctx);
        wait_for_series(&mut app);
        app.selected = Some(2);
        app.start_fit(&ctx);
        wait_for_fit(&mut app);
        app.plot.axis = Axis::DSpacing;
        app.plot.offset = 0.2;
        let saved = ProjectFile::from_session(&app.session_view());

        let path = std::env::temp_dir().join(format!("ringo-test-{}.ringo", std::process::id()));
        project::write(&path, &saved).unwrap();
        let read = project::read(&path).unwrap();
        std::fs::remove_file(&path).unwrap();
        assert_eq!(read, saved);

        let mut reopened = RingoApp::new(&ctx);
        reopened.apply_session(read.into_session().unwrap());
        assert_eq!(ProjectFile::from_session(&reopened.session_view()), saved);
        assert_eq!(reopened.profiles[2].profile, app.profiles[2].profile);
        assert_eq!(reopened.crystals[1].crystal, app.crystals[1].crystal);
        assert_eq!(reopened.active_crystal, Some(1));
        let (before, after) = (
            app.fit_session.as_ref().unwrap(),
            reopened.fit_session.as_ref().unwrap(),
        );
        assert!(after.refined_cell().is_some());
        assert_eq!(after.refinement, before.refinement);
        assert_eq!(after.curves, before.curves);
        let (before, after) = (
            app.batch.as_ref().unwrap(),
            reopened.batch.as_ref().unwrap(),
        );
        // Profile 1 is hidden: the series is profiles 0 and 2, and stays so when reopened.
        assert_eq!(after.done(), 2);
        assert_eq!(after.profiles, vec![0, 2]);
        for (a, b) in before.entries.iter().zip(&after.entries) {
            let (a, b) = (a.as_ref().unwrap(), b.as_ref().unwrap());
            assert!(b.refined_cell().is_some());
            assert_eq!(a.refined_cell(), b.refined_cell());
        }
    }

    /// Records the changes made since the last call as one undo step, a second later.
    fn tick(app: &mut RingoApp, now: &mut f64) {
        *now += 1.0;
        app.track_changes(*now, false);
    }

    /// T6.3: each edit is an undo step; undo walks back through them, redo forward again, to
    /// the very same fits.
    #[test]
    fn undo_and_redo_the_session() {
        let ctx = egui::Context::default();
        let mut app = RingoApp::new(&ctx);
        let mut now = 0.0;
        app.load_files(&[corpus("gold_dioptas.xy")]);
        tick(&mut app, &mut now);
        add_from_library(&mut app, "Au");
        tick(&mut app, &mut now);
        let library_cell = *app.crystals[0].crystal.cell();
        app.crystals[0]
            .set_cell(ringo_cryst::UnitCell::cubic(3.977).unwrap())
            .unwrap();
        tick(&mut app, &mut now);
        app.start_fit(&ctx);
        wait_for_fit(&mut app);
        tick(&mut app, &mut now);
        app.handle_fit_action(
            &ctx,
            FitAction::Check {
                row: Some(9),
                checked: false,
            },
        );
        tick(&mut app, &mut now);
        let fitted = Arc::clone(app.fit_session.as_ref().unwrap());
        // A frame without change records nothing.
        tick(&mut app, &mut now);

        app.undo();
        assert!(app.crystals[0].excluded.is_empty());
        assert!(app.fit_session.as_ref().unwrap().rows[9].checked);
        app.undo();
        assert!(app.fit_session.is_none());
        app.undo();
        assert_eq!(*app.crystals[0].crystal.cell(), library_cell);
        app.undo();
        assert!(app.crystals.is_empty() && app.active_crystal.is_none());
        app.undo();
        assert!(app.profiles.is_empty() && app.selected.is_none());
        assert!(!app.history.can_undo());
        // Restoring is not itself a change.
        tick(&mut app, &mut now);
        assert!(app.history.can_redo());

        for _ in 0..5 {
            app.redo();
            tick(&mut app, &mut now);
        }
        assert!(!app.history.can_redo());
        assert_eq!(app.selected, Some(0));
        assert_eq!(app.active_crystal, Some(0));
        assert!(Arc::ptr_eq(app.fit_session.as_ref().unwrap(), &fitted));
        assert!(app.crystals[0].excluded.contains("511 + 333"));
        approx::assert_relative_eq!(app.crystals[0].crystal.cell().a(), 3.977);
    }

    /// Unsaved work: crystals or a project changed since saved; profiles merely loaded are not.
    #[test]
    fn unsaved_work_is_tracked() {
        let ctx = egui::Context::default();
        let mut app = RingoApp::new(&ctx);
        let mut now = 0.0;
        app.load_files(&[corpus("gold_dioptas.xy")]);
        tick(&mut app, &mut now);
        assert!(app.history.is_modified() && !app.unsaved_work());
        add_from_library(&mut app, "Au");
        tick(&mut app, &mut now);
        assert!(app.unsaved_work());
        // Saved: nothing to lose until the next change.
        app.history.mark_saved(app.history.current_id());
        app.project_path = Some(PathBuf::from("/data/run.ringo"));
        assert!(!app.unsaved_work());
        app.update_title(&ctx);
        assert_eq!(app.title, "run.ringo — Ringo");
        app.nudge_active(1.0, false);
        tick(&mut app, &mut now);
        assert!(app.unsaved_work());
        app.update_title(&ctx);
        assert_eq!(app.title, "run.ringo* — Ringo");
        app.undo();
        tick(&mut app, &mut now);
        assert!(!app.unsaved_work());
    }

    /// A project is opened at once over a session without unsaved work (here, profiles only);
    /// over unsaved work, only once confirmed.
    #[test]
    fn opening_a_project_over_unsaved_work_asks_first() {
        let ctx = egui::Context::default();
        let mut app = RingoApp::new(&ctx);
        let mut now = 0.0;
        let path = PathBuf::from("/nowhere/run.ringo");
        app.load_files(&[corpus("gold_pyFAI.xy"), path.clone()]);
        tick(&mut app, &mut now);
        assert_eq!(app.profiles.len(), 1);
        assert_eq!(app.project_to_open.as_ref(), Some(&path));
        app.open_project(&ctx, path.clone(), false);
        assert!(app.confirm_open.is_none() && app.project_job.is_running());
        // No fit or series while the project replaces the session: their results would land
        // on the new one.
        add_from_library(&mut app, "Au");
        app.load_files(&[corpus("gold_dioptas.xy")]);
        app.start_fit(&ctx);
        app.start_series(&ctx);
        assert!(!app.fit_job.is_running() && !app.batch_job.is_running());
        assert!(app.fit_blocker().is_some() && app.series_blocker().is_some());

        let mut app = RingoApp::new(&ctx);
        app.load_files(&[corpus("gold_pyFAI.xy")]);
        add_from_library(&mut app, "Au");
        tick(&mut app, &mut now);
        app.open_project(&ctx, path.clone(), false);
        assert_eq!(app.confirm_open.as_ref(), Some(&path));
        assert!(!app.project_job.is_running());
    }

    /// T5.1: fit Au on the three gold profiles, chained; the fit panel follows
    /// the selected profile and edits made there go back into the series.
    #[test]
    fn series_workflow() {
        let ctx = egui::Context::default();
        let mut app = RingoApp::new(&ctx);
        app.load_files(&[corpus("gold_dioptas.xy")]);
        add_from_library(&mut app, "Au");
        assert!(app.series_blocker().is_some());
        app.load_files(&[corpus("gold_pyFAI.xy"), corpus("gold_pyFAI_d.xy")]);
        assert_eq!(app.profiles.len(), 3);
        app.crystals[0]
            .set_cell(ringo_cryst::UnitCell::cubic(3.977).unwrap())
            .unwrap();
        app.selected = Some(1);
        app.start_series(&ctx);
        assert!(app.batch_job.is_running());
        // No single fit and no removal while the series runs.
        app.start_fit(&ctx);
        assert!(!app.fit_job.is_running());
        app.remove_profile(0);
        assert_eq!(app.profiles.len(), 3);
        wait_for_series(&mut app);
        let batch = app.batch.as_ref().unwrap();
        assert_eq!((batch.done(), batch.total), (3, 3));
        // The two 2θ files are the same gold pattern (a = 3.9764 Å in T4.4); the d file has a
        // 2.7 Å step, unusable for a fit (REFERENCE.md): it fails without breaking the chain.
        for position in [0, 1] {
            let entry = batch.entries[position].as_ref().unwrap();
            let a = entry.refined_cell().unwrap().a();
            approx::assert_relative_eq!(a, 3.9764, epsilon = 2e-3);
        }
        assert!(batch.entries[2].as_ref().unwrap().refined_cell().is_none());
        let status = &app.status.as_ref().unwrap().1;
        assert!(status.contains("3 / 3") && status.contains("1 without a refined cell"));
        assert_eq!(app.fit_session.as_ref().unwrap().profile, 1);

        // Selecting another profile shows its series result.
        app.selected = Some(0);
        app.follow_series_selection();
        assert_eq!(app.fit_session.as_ref().unwrap().profile, 0);
        // Unticking a line in the panel updates the series.
        let last = app.fit_session.as_ref().unwrap().rows.len() - 1;
        app.handle_fit_action(
            &ctx,
            FitAction::Check {
                row: Some(last),
                checked: false,
            },
        );
        let entry = app.batch.as_ref().unwrap().entry_for_profile(0).unwrap();
        assert!(!entry.session().unwrap().rows[last].checked);

        // Removing a profile keeps the series in step.
        app.remove_profile(0);
        let batch = app.batch.as_ref().unwrap();
        assert_eq!(batch.total, 2);
        assert_eq!(batch.entries[1].as_ref().unwrap().profile, 1);
        app.remove_crystal(0);
        assert!(app.batch.is_none());
    }

    /// T5.1 / T5.2: the real gold pattern compressed by 0.3 % per profile over 10 profiles (2.7 %
    /// in all, far beyond the search range): the chained series follows the cell, the table and
    /// the CSV give every profile.
    /// A series covers the ticked profiles only, in list order: unticking the first ones
    /// starts it further down the list.
    #[test]
    fn series_runs_on_the_ticked_profiles() {
        let mut app = RingoApp::new(&egui::Context::default());
        load_compression_series(&mut app, 8, 0.0025);
        add_from_library(&mut app, "Au");
        for index in [0, 1, 5] {
            app.profiles[index].visible = false;
        }
        // Set on the first ticked profile.
        let start = ringo_cryst::UnitCell::cubic(3.977 * (1.0 - 2.0 * 0.0025)).unwrap();
        app.crystals[0].set_cell(start).unwrap();
        app.start_series(&egui::Context::default());
        wait_for_series(&mut app);
        let batch = app.batch.as_ref().unwrap();
        assert_eq!(batch.profiles, vec![2, 3, 4, 6, 7]);
        assert_eq!(batch.done(), 5);
        assert!(batch.entry_for_profile(0).is_none() && batch.entry_for_profile(5).is_none());
        // Fewer than two ticked profiles: no series.
        for entry in &mut app.profiles {
            entry.visible = false;
        }
        app.profiles[3].visible = true;
        assert!(app.series_blocker().is_some());
    }

    #[test]
    fn series_on_a_compressed_gold_pattern() {
        let ctx = egui::Context::default();
        let mut app = RingoApp::new(&ctx);
        let scales = load_compression_series(&mut app, 10, 0.003);
        add_from_library(&mut app, "Au");
        app.crystals[0]
            .set_cell(ringo_cryst::UnitCell::cubic(3.977).unwrap())
            .unwrap();
        app.crystals[0].excluded.insert("511 + 333".to_owned());
        app.start_series(&ctx);
        wait_for_series(&mut app);
        let batch = app.batch.as_ref().unwrap();
        // Compressing every d by s compresses the refined cell by s (to the fit precision).
        let reference = batch.entries[0]
            .as_ref()
            .unwrap()
            .refined_cell()
            .unwrap()
            .a();
        // Windows re-centred on the refined cell: 3.97632 Å here against 3.97636 Å for the
        // single fit from 3.977 Å (T4.5), both well within σ(a) = 0.0006 Å.
        approx::assert_relative_eq!(reference, 3.976359, epsilon = 1e-4);
        for (entry, scale) in batch.entries.iter().zip(&scales) {
            let a = entry.as_ref().unwrap().refined_cell().unwrap().a();
            approx::assert_relative_eq!(a, reference * scale, max_relative = 2e-5);
        }

        let names = app.series_names();
        let table = crate::series::series_table(batch, &names);
        assert_eq!(table.len(), 11);
        assert_eq!(
            &table[0][..6],
            ["#", "Profile", "Status", "Axis", "a (Å)", "σ a"]
        );
        assert_eq!(&table[10][..4], ["10", "gold_10", "ok", "2θ (°)"]);
        // Nine lines fitted (511 + 333 left out): 3 columns each.
        assert_eq!(table[0].len(), 4 + 2 + 6 + 9 * 3);
        assert!(table[0].contains(&"111 FWHM".to_owned()));
        let path = std::env::temp_dir().join(format!("ringo_series_{}.csv", std::process::id()));
        app.export_series(&path);
        let text = std::fs::read_to_string(&path).unwrap();
        std::fs::remove_file(&path).unwrap();
        assert_eq!(text.lines().count(), 11);

        // Clicking a profile of the series selects it and shows its fits.
        app.handle_series_action(&ctx, SeriesAction::Select(4));
        app.follow_series_selection();
        assert_eq!(app.fit_session.as_ref().unwrap().profile, 4);
    }

    /// The header box of the fit table ticks or unticks every line at once.
    #[test]
    fn all_lines_ticked_or_unticked() {
        let ctx = egui::Context::default();
        let mut app = RingoApp::new(&ctx);
        app.load_files(&[corpus("gold_dioptas.xy")]);
        add_from_library(&mut app, "Au");
        app.crystals[0]
            .set_cell(ringo_cryst::UnitCell::cubic(3.977).unwrap())
            .unwrap();
        app.start_fit(&ctx);
        wait_for_fit(&mut app);
        app.handle_fit_action(
            &ctx,
            FitAction::Check {
                row: None,
                checked: false,
            },
        );
        assert_eq!(app.crystals[0].excluded.len(), 10);
        assert!(app.fit_session.as_ref().unwrap().refinement.is_none());
        app.handle_fit_action(
            &ctx,
            FitAction::Check {
                row: None,
                checked: true,
            },
        );
        assert!(app.crystals[0].excluded.is_empty());
        assert!(app.fit_session.as_ref().unwrap().refined_cell().is_some());
    }

    /// T4.5: fit Au on `gold_dioptas.xy` from the hand-adjusted cell, leave 511 + 333 out as in
    /// the PDIndexer reference, apply the refined cell.
    #[test]
    fn fit_panel_workflow() {
        let ctx = egui::Context::default();
        let mut app = RingoApp::new(&ctx);
        app.load_files(&[corpus("gold_dioptas.xy")]);
        assert!(app.fit_blocker().is_some());
        add_from_library(&mut app, "Au");
        app.crystals[0]
            .set_cell(ringo_cryst::UnitCell::cubic(3.977).unwrap())
            .unwrap();
        app.start_fit(&ctx);
        assert!(app.show_fit_panel && app.fit_job.is_running());
        // Profiles cannot be removed while a fit holds an index into the list.
        app.remove_profile(0);
        assert_eq!(app.profiles.len(), 1);
        wait_for_fit(&mut app);
        let session = app.fit_session.as_ref().unwrap();
        assert_eq!(session.rows.len(), 10);
        assert_eq!(session.rows[9].label, "511 + 333");
        assert!(session.rows.iter().all(|r| r.fitted().is_some()));
        assert_eq!(session.curves.len(), 10);

        // Untick 511 + 333: refinement on the 9 lines of the PDIndexer reference.
        app.handle_fit_action(
            &ctx,
            FitAction::Check {
                row: Some(9),
                checked: false,
            },
        );
        assert!(app.crystals[0].excluded.contains("511 + 333"));
        let refined = app
            .fit_session
            .as_ref()
            .unwrap()
            .refined_cell()
            .unwrap()
            .cell;
        approx::assert_relative_eq!(refined.a(), 3.976359, epsilon = 2e-6);
        assert!(app.status.as_ref().unwrap().1.contains("10 line(s) fitted"));

        app.handle_fit_action(&ctx, FitAction::ApplyCell);
        assert_eq!(*app.crystals[0].crystal.cell(), refined);
        assert_eq!(app.crystals[0].last_refined, Some(refined));
        // Fitted then unticked, 511 + 333 stays in the table; the text is plain ASCII.
        let text = app.fit_table_text('\t').unwrap();
        assert!(text.is_ascii());
        assert!(text.starts_with("Checked\thkl\tCalculated 2theta (deg)\t"));
        assert_eq!(text.lines().count(), 11);
        assert!(
            text.lines()
                .nth(10)
                .unwrap()
                .starts_with("false\t511 + 333")
        );

        // The next fit keeps 511 + 333 out.
        app.start_fit(&ctx);
        wait_for_fit(&mut app);
        let session = app.fit_session.as_ref().unwrap();
        assert!(!session.rows[9].checked && session.rows[9].fit.is_none());
        run_frames(&mut app);
        for log_scale in [true, false] {
            app.plot.log_scale = log_scale;
            run_frames(&mut app);
        }

        // Fits of a profile go with it; those of another profile stay, re-indexed.
        app.load_files(&[corpus("gold_pyFAI.xy")]);
        app.remove_profile(1);
        assert_eq!(app.fit_session.as_ref().unwrap().profile, 0);
        app.load_files(&[corpus("gold_pyFAI.xy")]);
        app.remove_profile(0);
        assert!(app.fit_session.is_none());
        run_frames(&mut app);
    }

    #[test]
    fn cif_export_round_trip() {
        let mut app = RingoApp::new(&egui::Context::default());
        add_from_library(&mut app, "Re");
        let dir = std::env::temp_dir().join(format!("ringo-test-cif-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("Re.cif");
        add_from_library(&mut app, "Au");
        // The crystal exported is the one asked for, even if the list changes meanwhile.
        let request = app.cif_request(0).unwrap();
        app.remove_crystal(0);
        app.handle_file_answer(request, vec![path.clone()]);
        assert_eq!(app.crystals.len(), 1);
        app.remove_crystal(0);
        add_from_library(&mut app, "Re");
        app.import_cifs(std::slice::from_ref(&path));
        std::fs::remove_dir_all(&dir).unwrap();
        assert_eq!(app.crystals.len(), 2);
        assert_eq!(app.crystals[1].crystal.group().number(), 194);
        assert_eq!(
            app.crystals[1].crystal.cell(),
            app.crystals[0].crystal.cell()
        );
    }

    /// Renders the window with the gold corpus loaded, in light and dark themes, to PNG files.
    ///
    /// Needs a GPU (or a software Vulkan/GL driver), so it is not part of the normal test run:
    /// `cargo test -p ringo-app -- --ignored render_preview`. Images go to
    /// `$RINGO_PREVIEW_DIR`, or `target/preview` by default.
    /// The divider between the plots and the table of the series window stays where it is
    /// dropped (it used to creep back a few pixels per frame: the plots were smaller than the
    /// panel, which keeps the size of its contents).
    #[test]
    fn series_divider_stays_where_dropped() {
        use egui_kittest::kittest::Queryable;
        let mut app = RingoApp::new(&egui::Context::default());
        load_compression_series(&mut app, 12, 0.0025);
        app.selected = Some(5);
        add_from_library(&mut app, "Au");
        if let Some(au) = app.active_mut() {
            au.set_cell(ringo_cryst::UnitCell::cubic(3.977).unwrap())
                .unwrap();
        }
        let mut harness = egui_kittest::Harness::builder()
            .with_size([1280.0, 800.0])
            .build_ui_state(
                |ui, app: &mut RingoApp| {
                    ui.ctx()
                        .set_missing_glyph_policy(egui::MissingGlyphPolicy::Tofu);
                    app.show(ui);
                },
                app,
            );
        harness.run();
        let ctx = harness.ctx.clone();
        harness.state_mut().start_series(&ctx);
        wait_for_series(harness.state_mut());
        harness.state_mut().series_window.open = true;
        harness.run();
        // The table header sits just below the divider.
        let table_top = |h: &egui_kittest::Harness<RingoApp>| h.get_by_label("Lines").rect().top();
        let before = table_top(&harness);
        let x = harness.get_by_label("Lines").rect().center().x + 200.0;
        let start = before - 2.0;
        harness.drag_at(egui::pos2(x, start));
        harness.step();
        for k in 1..=4 {
            harness.hover_at(egui::pos2(x, start + 10.0 * k as f32));
            harness.step();
        }
        harness.drop_at(egui::pos2(x, start + 40.0));
        harness.step();
        let dropped = table_top(&harness);
        assert!(dropped - before > 20.0, "{before} → {dropped}");
        for _ in 0..10 {
            harness.step();
        }
        harness.run();
        assert_eq!(table_top(&harness), dropped);
    }

    #[test]
    #[ignore = "needs a GPU; run by hand to look at the interface"]
    fn render_preview() {
        let dir = std::env::var_os("RINGO_PREVIEW_DIR").map_or_else(
            || PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../target/preview"),
            PathBuf::from,
        );
        std::fs::create_dir_all(&dir).unwrap();
        // Light theme: default view. Dark theme: d axis, log scale, offset, full-height lines,
        // pointer over a peak.
        let bare = bare_files("preview", 2);
        for (theme, name) in [
            (egui::Theme::Light, "light"),
            (egui::Theme::Dark, "dark"),
            (egui::Theme::Light, "dialog"),
            (egui::Theme::Dark, "crystals"),
            (egui::Theme::Light, "browser"),
            (egui::Theme::Dark, "series"),
            (egui::Theme::Light, "help"),
            (egui::Theme::Dark, "lebail"),
        ] {
            let dialog = name == "dialog";
            let windows = name == "crystals";
            let browser = name == "browser";
            let series = name == "series";
            let dark = name == "dark";
            let bare = bare.clone();
            let mut app = None;
            let mut harness = egui_kittest::Harness::builder()
                .with_size([1280.0, 800.0])
                .with_theme(theme)
                // Same system font fallback as the real window (eframe's `system_fonts`).
                .with_context_setup(|ctx| {
                    ctx.add_font_provider(std::sync::Arc::new(
                        egui_system_font_provider::SystemFontProvider::new(),
                    ));
                })
                .wgpu()
                .build_ui(move |ui| {
                    let app = app.get_or_insert_with(|| {
                        let mut app = RingoApp::new(ui.ctx());
                        app.load_files(&[corpus("gold_dioptas.xy"), corpus("gold_pyFAI.xy")]);
                        if dialog {
                            app.load_files(&bare);
                        }
                        for name in ["NaCl (B1)", "Au"] {
                            add_from_library(&mut app, name);
                        }
                        if let Some(au) = app.active_mut() {
                            let cell = au.crystal.cell().scaled(0.9751).unwrap();
                            au.set_cell(cell).unwrap();
                        }
                        if name == "light" {
                            // Fit panel with the results of a fit of the selected profile.
                            app.selected = Some(0);
                            app.start_fit(ui.ctx());
                            wait_for_fit(&mut app);
                        }
                        if windows {
                            // Re active, with its structure editor and the library open.
                            add_from_library(&mut app, "Re");
                            app.library_window.show_window();
                            app.library_window.query = "standard".to_owned();
                            let re = app.crystals[2].crystal.clone();
                            app.structure_editor.open_for(2, &re);
                        }
                        if browser {
                            // Space-group browser opened from the structure editor of Au.
                            let au = app.crystals[1].crystal.clone();
                            app.structure_editor.open_for(1, &au);
                            app.structure_editor.browser.open_at(au.group());
                        }
                        if series {
                            // Chained series on the compressed gold pattern, window open.
                            app.remove_all_profiles();
                            load_compression_series(&mut app, 12, 0.0025);
                            app.selected = Some(5);
                            if let Some(au) = app.active_mut() {
                                au.set_cell(ringo_cryst::UnitCell::cubic(3.977).unwrap())
                                    .unwrap();
                            }
                            app.start_series(ui.ctx());
                            wait_for_series(&mut app);
                            app.series_window.open = true;
                        }
                        if name == "help" {
                            app.help_window.open_at(Topic::Cell);
                        }
                        if name == "lebail" {
                            // Le Bail results on scan 15 of the gold, tungsten and neon series.
                            app.remove_all_profiles();
                            app.crystals.clear();
                            app.load_files(&[corpus("au_w_neon_scan_015.xy")]);
                            app.selected = Some(0);
                            for (crystal, a) in [("Au", 3.937), ("W", 3.092), ("Ne", 3.33)] {
                                add_from_library(&mut app, crystal);
                                let index = app.crystals.len() - 1;
                                app.crystals[index]
                                    .set_cell(ringo_cryst::UnitCell::cubic(a).unwrap())
                                    .unwrap();
                            }
                            app.fit_mode = FitMode::LeBail;
                            app.show_fit_panel = true;
                            app.le_bail_settings.range = Some((5.0, 31.5));
                            app.start_le_bail(ui.ctx());
                            wait_for_le_bail(&mut app);
                        }
                        if dark {
                            app.plot = PlotSettings {
                                axis: Axis::DSpacing,
                                log_scale: true,
                                offset: 0.5,
                                full_height_lines: true,
                                ..PlotSettings::default()
                            };
                        }
                        app
                    });
                    app.show(ui);
                });
            harness.run();
            if dark {
                harness.hover_at(egui::pos2(620.0, 400.0));
                harness.run();
            } else if name == "light" {
                // Over the 111 line of Au: hover label and grab cursor.
                harness.hover_at(egui::pos2(520.0, 690.0));
                harness.run();
                harness.run();
            }
            let image = harness.render().unwrap();
            image
                .save(dir.join(format!("main_window_{name}.png")))
                .unwrap();
        }
    }
}
