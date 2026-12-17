//! Main window: menu and toolbar, profile list, plot area, inspector and status bar.
//!
//! The window only holds interface state and calls the library crates; no science lives here.

use std::path::{Path, PathBuf};

use eframe::egui::{self, Align, Key, KeyboardShortcut, Layout, Modifiers, RichText};
use pressfit_core::{Axis, Profile};

use crate::plot::{self, PALETTE, PlotEntry, PlotSettings, Readout};

const QUIT: KeyboardShortcut = KeyboardShortcut::new(Modifiers::COMMAND, Key::Q);

/// Severity of the message shown in the status bar.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum StatusKind {
    Info,
    Error,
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
        }
    }

    /// Reads `.xy` files and adds them to the profile list. Failures go to the status bar.
    pub fn load_files(&mut self, paths: &[PathBuf]) {
        let mut errors = Vec::new();
        for path in paths {
            match pressfit_io::read_xy(path) {
                Ok(profile) => {
                    let color = PALETTE[self.profiles.len() % PALETTE.len()];
                    self.profiles.push(LoadedProfile {
                        profile,
                        color,
                        visible: true,
                    });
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
            ui.weak("Start Pressfit with .xy files on the command line for now.");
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
                ui.weak("No profile loaded");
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
        for (theme, name) in [(egui::Theme::Light, "light"), (egui::Theme::Dark, "dark")] {
            let dark = theme == egui::Theme::Dark;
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
