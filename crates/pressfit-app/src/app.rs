//! Main window: menu and toolbar, profile list, plot area, inspector and status bar.
//!
//! The window only holds interface state and calls the library crates; no science lives here.

use std::collections::VecDeque;
use std::path::{Path, PathBuf};

use eframe::egui::{self, Align, Key, KeyboardShortcut, Layout, Modifiers, RichText};
use pressfit_core::{Axis, Profile};

use crate::loading::WavelengthUnit;
use crate::loading::{self, DialogAction, FilePicker, MissingInfoDialog, PendingFile};
use crate::plot::{self, PALETTE, PlotEntry, PlotSettings, Readout};
use crate::prefs::{self, Preferences};

const QUIT: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::Q);
const OPEN: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::O);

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
    warnings: Vec<String>,
    errors: Vec<String>,
}

/// A profile in the session, with how it is drawn.
struct LoadedProfile {
    profile: Profile,
    color: egui::Color32,
    visible: bool,
}

/// The application and all of its interface state.
pub struct PressfitApp {
    profiles: Vec<LoadedProfile>,
    selected: Option<usize>,
    plot: PlotSettings,
    /// Axis drawn at the previous frame, to re-fit the view when it changes.
    drawn_axis: Option<Axis>,
    /// Pointer position over the plot at the previous frame: (x on the plot axis, intensity).
    pointer: Option<(f64, f64)>,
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
}

impl PressfitApp {
    /// Creates the application and applies the Pressfit look to `ctx`.
    pub fn new(ctx: &egui::Context) -> Self {
        ctx.all_styles_mut(|style| {
            style.spacing.item_spacing = egui::vec2(8.0, 6.0);
            style.spacing.button_padding = egui::vec2(8.0, 4.0);
        });
        Self {
            profiles: Vec::new(),
            selected: None,
            plot: PlotSettings::default(),
            drawn_axis: None,
            pointer: None,
            skipped: Vec::new(),
            show_profiles: true,
            show_inspector: true,
            status: None,
            file_picker: FilePicker::default(),
            pending: VecDeque::new(),
            missing_info: MissingInfoDialog::default(),
            last_dir: None,
            recent_files: Vec::new(),
        }
    }

    /// Restores the state saved by [`PressfitApp::preferences`] in a previous session.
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
        self.show_profiles = prefs.show_profiles;
        self.show_inspector = prefs.show_inspector;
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
            show_profiles: self.show_profiles,
            show_inspector: self.show_inspector,
        }
    }

    /// Reads `.xy` files. Complete files are added at once; files lacking their axis or
    /// wavelength wait for the "missing information" dialog. Results go to the status bar.
    pub fn load_files(&mut self, paths: &[PathBuf]) {
        if paths.is_empty() {
            return;
        }
        let mut report = LoadReport::default();
        for path in paths {
            match pressfit_io::read_xy_data(path) {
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
        result: Result<Profile, pressfit_io::XyError>,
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
                let color = PALETTE[self.profiles.len() % PALETTE.len()];
                self.profiles.push(LoadedProfile {
                    profile,
                    color,
                    visible: true,
                });
                self.selected = Some(self.profiles.len() - 1);
                report.loaded += 1;
            }
            Err(e) => report.errors.push(format!("{}: {e}", file_name(path))),
        }
    }

    fn report(&mut self, report: LoadReport) {
        let mut parts = Vec::new();
        if report.loaded > 0 {
            parts.push(format!("Loaded {} profile(s)", report.loaded));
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
        self.file_picker.open(ctx, self.last_dir.clone());
    }

    fn selected_profile(&self) -> Option<&Profile> {
        self.selected
            .and_then(|i| self.profiles.get(i))
            .map(|e| &e.profile)
    }

    /// Wavelength used to convert the cursor position: the selected profile's, else the first
    /// known one.
    fn readout_wavelength(&self) -> Option<f64> {
        self.selected_profile()
            .and_then(Profile::wavelength)
            .or_else(|| self.profiles.iter().find_map(|e| e.profile.wavelength()))
    }

    /// Draws the whole window inside `ui`.
    fn show(&mut self, ui: &mut egui::Ui) {
        if ui.input_mut(|i| i.consume_shortcut(&QUIT)) {
            ui.send_viewport_cmd(egui::ViewportCommand::Close);
        }
        if ui.input_mut(|i| i.consume_shortcut(&OPEN)) {
            self.open_dialog(ui.ctx());
        }
        if let Some(files) = self.file_picker.poll() {
            self.load_files(&files);
        }
        let dropped: Vec<PathBuf> = ui.input(|i| {
            i.raw
                .dropped_files
                .iter()
                .map(|f| f.path().to_path_buf())
                .collect()
        });
        self.load_files(&dropped);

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
        egui::CentralPanel::default().show(ui, |ui| self.plot_area(ui));

        if let Some(action) = self.missing_info.show(ui.ctx(), &self.pending) {
            self.handle_dialog(action);
        }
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
                self.recent_menu(ui);
                ui.separator();
                if ui
                    .add(egui::Button::new("Quit").shortcut_text(ui.ctx().format_shortcut(&QUIT)))
                    .clicked()
                {
                    ui.send_viewport_cmd(egui::ViewportCommand::Close);
                }
            });
            ui.menu_button("View", |ui| {
                ui.checkbox(&mut self.show_profiles, "Profiles panel");
                ui.checkbox(&mut self.show_inspector, "Inspector panel");
                ui.separator();
                ui.label("Theme");
                egui::widgets::global_theme_preference_buttons(ui);
            });
            ui.menu_button("Help", |ui| {
                ui.label(format!("Pressfit {}", env!("CARGO_PKG_VERSION")));
                ui.label("Peak fitting and cell refinement for synchrotron X-ray diffraction.");
            });
        });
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
        });
    }

    fn profiles_panel(&mut self, ui: &mut egui::Ui) {
        ui.heading("Profiles");
        ui.separator();
        if self.profiles.is_empty() {
            ui.weak("No profile loaded.");
            ui.weak("File ▸ Open… or drop .xy files on the window.");
            return;
        }
        egui::ScrollArea::vertical().show(ui, |ui| {
            for (i, entry) in self.profiles.iter_mut().enumerate() {
                ui.horizontal(|ui| {
                    ui.checkbox(&mut entry.visible, "")
                        .on_hover_text("Show on the plot");
                    let (rect, _) =
                        ui.allocate_exact_size(egui::vec2(14.0, 4.0), egui::Sense::hover());
                    ui.painter().rect_filled(rect, 1.0, entry.color);
                    let selected = self.selected == Some(i);
                    if ui
                        .selectable_label(selected, entry.profile.name())
                        .clicked()
                    {
                        self.selected = Some(i);
                    }
                });
            }
        });
    }

    fn inspector_panel(&mut self, ui: &mut egui::Ui) {
        ui.heading("Inspector");
        ui.separator();
        let Some(profile) = self.selected_profile() else {
            ui.weak("Select a profile to see its details.");
            return;
        };
        egui::Grid::new("profile_details")
            .num_columns(2)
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
            ui.add_space(6.0);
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
            })
            .collect();
        let reset = self.drawn_axis != Some(self.plot.axis);
        let outcome = plot::show_plot(ui, &entries, &self.plot, reset);
        self.drawn_axis = Some(self.plot.axis);
        if outcome.reset_requested {
            // Re-fit (with the default d range) at the next frame.
            self.drawn_axis = None;
            ui.ctx().request_repaint();
        }
        self.pointer = outcome.pointer_x.zip(outcome.pointer_y);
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
                ui.weak(format!("Pressfit {}", env!("CARGO_PKG_VERSION")));
            });
        });
    }
}

impl eframe::App for PressfitApp {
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

fn file_name(path: &Path) -> String {
    path.file_name().map_or_else(
        || path.display().to_string(),
        |n| n.to_string_lossy().into_owned(),
    )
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
    fn run_frames(app: &mut PressfitApp) {
        let ctx = egui::Context::default();
        for _ in 0..3 {
            let mut output = ctx.run_ui(egui::RawInput::default(), |ui| app.show(ui));
            // No renderer in tests: discard the font texture uploads explicitly.
            output.textures_delta.clear();
        }
    }

    #[test]
    fn empty_window_renders() {
        let mut app = PressfitApp::new(&egui::Context::default());
        run_frames(&mut app);
        assert!(app.status.is_none());
    }

    #[test]
    fn loads_corpus_files_and_reports_errors() {
        let mut app = PressfitApp::new(&egui::Context::default());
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
    fn profiles_without_wavelength_are_reported_on_other_axes() {
        let mut app = PressfitApp::new(&egui::Context::default());
        app.load_files(&[corpus("gold_dioptas.xy")]);
        app.profiles[0].profile.set_wavelength(None).unwrap();
        app.plot.axis = Axis::DSpacing;
        run_frames(&mut app);
        assert_eq!(app.skipped.len(), 1);
        assert!(app.skipped[0].starts_with("gold_dioptas"));
        assert_eq!(app.readout_wavelength(), None);
    }

    /// Writes bare two-column files (no axis, no wavelength) in a fresh temporary folder.
    fn bare_files(tag: &str, count: usize) -> Vec<PathBuf> {
        let dir = std::env::temp_dir().join(format!("pressfit-test-{tag}-{}", std::process::id()));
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
        let mut app = PressfitApp::new(&egui::Context::default());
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
        let mut app = PressfitApp::new(&ctx);
        app.load_files(&[corpus("gold_pyFAI.xy"), corpus("gold_dioptas.xy")]);
        app.plot.axis = Axis::Q;
        app.plot.log_scale = true;
        app.show_inspector = false;
        app.missing_info.unit = WavelengthUnit::KiloElectronVolt;

        let mut storage = MemoryStorage::default();
        eframe::App::save(&mut app, &mut storage);
        let saved: Preferences = eframe::get_value(&storage, eframe::APP_KEY).unwrap();
        let restored = PressfitApp::new(&ctx).with_preferences(saved.clone());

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
        // Profiles themselves are not restored: that is the job of project files (phase 6).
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
        let mut app = PressfitApp::new(&egui::Context::default());
        app.load_files(&[corpus("gold_pyFAI_d.xy")]);
        assert_eq!(app.profiles.len(), 1);
        let (kind, text) = app.status.as_ref().unwrap();
        assert_eq!(*kind, StatusKind::Warning);
        assert!(text.contains("coarse"));
    }

    /// Renders the window with the gold corpus loaded, in light and dark themes, to PNG files.
    ///
    /// Needs a GPU (or a software Vulkan/GL driver), so it is not part of the normal test run:
    /// `cargo test -p pressfit-app -- --ignored render_preview`. Images go to
    /// `$PRESSFIT_PREVIEW_DIR`, or `target/preview` by default.
    #[test]
    #[ignore = "needs a GPU; run by hand to look at the interface"]
    fn render_preview() {
        let dir = std::env::var_os("PRESSFIT_PREVIEW_DIR").map_or_else(
            || PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../target/preview"),
            PathBuf::from,
        );
        std::fs::create_dir_all(&dir).unwrap();
        // Light theme: default view. Dark theme: d axis, log scale, offset, pointer over a peak.
        let bare = bare_files("preview", 2);
        for (theme, name) in [
            (egui::Theme::Light, "light"),
            (egui::Theme::Dark, "dark"),
            (egui::Theme::Light, "dialog"),
        ] {
            let dark = theme == egui::Theme::Dark;
            let dialog = name == "dialog";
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
                        let mut app = PressfitApp::new(ui.ctx());
                        app.load_files(&[corpus("gold_dioptas.xy"), corpus("gold_pyFAI.xy")]);
                        if dialog {
                            app.load_files(&bare);
                        }
                        if dark {
                            app.plot = PlotSettings {
                                axis: Axis::DSpacing,
                                log_scale: true,
                                offset: 0.5,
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
            }
            let image = harness.render().unwrap();
            image
                .save(dir.join(format!("main_window_{name}.png")))
                .unwrap();
        }
    }
}
