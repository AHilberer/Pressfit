//! Main window: menu and toolbar, profile list, plot area, inspector and status bar.
//!
//! The window only holds interface state and calls the library crates; no science lives here.

use std::path::{Path, PathBuf};

use eframe::egui::{self, Align, Key, KeyboardShortcut, Layout, Modifiers, RichText};
use pressfit_core::{Axis, Profile};

const QUIT: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::Q);

/// Severity of the message shown in the status bar.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum StatusKind {
    Info,
    Error,
}

/// The application and all of its interface state.
pub struct PressfitApp {
    profiles: Vec<Profile>,
    selected: Option<usize>,
    /// Axis used to display every profile.
    display_axis: Axis,
    show_profiles: bool,
    show_inspector: bool,
    status: Option<(StatusKind, String)>,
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
            display_axis: Axis::TwoTheta,
            show_profiles: true,
            show_inspector: true,
            status: None,
        }
    }

    /// Reads `.xy` files and adds them to the profile list. Failures go to the status bar.
    pub fn load_files(&mut self, paths: &[PathBuf]) {
        let mut errors = Vec::new();
        for path in paths {
            match pressfit_io::read_xy(path) {
                Ok(profile) => {
                    self.profiles.push(profile);
                    self.selected = Some(self.profiles.len() - 1);
                }
                Err(e) => errors.push(format!("{}: {e}", file_name(path))),
            }
        }
        self.status = match (errors.is_empty(), paths.len()) {
            (_, 0) => self.status.take(),
            (true, n) => Some((StatusKind::Info, format!("Loaded {n} profile(s)"))),
            (false, _) => Some((StatusKind::Error, errors.join("; "))),
        };
    }

    fn selected_profile(&self) -> Option<&Profile> {
        self.selected.and_then(|i| self.profiles.get(i))
    }

    /// Draws the whole window inside `ui`.
    fn show(&mut self, ui: &mut egui::Ui) {
        if ui.input_mut(|i| i.consume_shortcut(&QUIT)) {
            ui.send_viewport_cmd(egui::ViewportCommand::Close);
        }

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
    }

    fn menu_bar(&mut self, ui: &mut egui::Ui) {
        egui::MenuBar::new().ui(ui, |ui| {
            ui.menu_button("File", |ui| {
                ui.add_enabled(false, egui::Button::new("Open…"))
                    .on_disabled_hover_text("File dialog arrives in a later version");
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

    fn toolbar(&mut self, ui: &mut egui::Ui) {
        ui.horizontal(|ui| {
            ui.label("Axis");
            for axis in [Axis::TwoTheta, Axis::DSpacing, Axis::Q] {
                ui.selectable_value(&mut self.display_axis, axis, axis.label());
            }
        });
    }

    fn profiles_panel(&mut self, ui: &mut egui::Ui) {
        ui.heading("Profiles");
        ui.separator();
        if self.profiles.is_empty() {
            ui.weak("No profile loaded.");
            ui.weak("Start Pressfit with .xy files on the command line for now.");
            return;
        }
        egui::ScrollArea::vertical().show(ui, |ui| {
            for (i, profile) in self.profiles.iter().enumerate() {
                let selected = self.selected == Some(i);
                if ui.selectable_label(selected, profile.name()).clicked() {
                    self.selected = Some(i);
                }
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
        ui.centered_and_justified(|ui| {
            ui.weak(format!(
                "Plot area ({}): profiles will be drawn here",
                self.display_axis.label()
            ));
        });
    }

    fn status_bar(&mut self, ui: &mut egui::Ui) {
        ui.horizontal(|ui| {
            match &self.status {
                Some((StatusKind::Info, text)) => {
                    ui.label(text);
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

        app.load_files(&[corpus("missing.xy")]);
        assert_eq!(app.profiles.len(), 2);
        let (kind, text) = app.status.as_ref().unwrap();
        assert_eq!(*kind, StatusKind::Error);
        assert!(text.starts_with("missing.xy"));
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
        for (theme, name) in [(egui::Theme::Light, "light"), (egui::Theme::Dark, "dark")] {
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
                        app
                    });
                    app.show(ui);
                });
            harness.run();
            let image = harness.render().unwrap();
            image
                .save(dir.join(format!("main_window_{name}.png")))
                .unwrap();
        }
    }
}
