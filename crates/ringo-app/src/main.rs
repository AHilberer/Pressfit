//! Ringo desktop application entry point.
//!
//! Usage: `ringo [FILE ...]`. Files given on the command line are opened at start-up:
//! profiles (`.xy`), crystal structures (`.cif`) or a project (`.ringo`, or `.pfit` from the
//! former name, Pressfit).
//!
//! On Linux the window goes through X11 (XWayland on Wayland desktops) because winit 0.30 does
//! not support dropping files on native Wayland windows. Set `RINGO_WAYLAND=1` to use native
//! Wayland anyway (sharper with fractional scaling, but no drag and drop).

// Release builds on Windows open no console window next to the application.
#![cfg_attr(all(windows, not(debug_assertions)), windows_subsystem = "windows")]

mod app;
mod batch;
mod crystals;
mod fitting;
mod help;
mod history;
mod loading;
mod plot;
mod prefs;
mod project;
mod series;
mod space_group_browser;

use app::RingoApp;

fn main() -> anyhow::Result<()> {
    migrate_preferences();
    let files: Vec<std::path::PathBuf> = std::env::args_os().skip(1).map(Into::into).collect();

    #[cfg_attr(not(target_os = "linux"), allow(unused_mut))]
    let mut options = eframe::NativeOptions {
        viewport: eframe::egui::ViewportBuilder::default()
            .with_title("Ringo")
            .with_app_id("ringo")
            .with_inner_size([1280.0, 800.0])
            .with_min_inner_size([800.0, 500.0])
            .with_icon(
                eframe::icon_data::from_png_bytes(include_bytes!("../assets/ringo.png"))
                    .unwrap_or_default(),
            ),
        ..Default::default()
    };
    #[cfg(target_os = "linux")]
    if std::env::var_os("DISPLAY").is_some() && std::env::var_os("RINGO_WAYLAND").is_none() {
        options.event_loop_builder = Some(Box::new(|builder| {
            use winit::platform::x11::EventLoopBuilderExtX11;
            builder.with_x11();
        }));
    }
    eframe::run_native(
        "Ringo",
        options,
        Box::new(move |cc| {
            let preferences = cc
                .storage
                .and_then(|s| eframe::get_value(s, eframe::APP_KEY))
                .unwrap_or_default();
            let mut app = RingoApp::new(&cc.egui_ctx).with_preferences(preferences);
            app.open_files(&files);
            Ok(Box::new(app))
        }),
    )
    .map_err(|e| anyhow::anyhow!("cannot start the user interface: {e}"))
}

/// The application was called Pressfit before 1.0: its preferences (recent files, last folder,
/// plot settings) are copied once to the folder of the new name. Best effort: on failure Ringo
/// starts with default preferences.
fn migrate_preferences() {
    let (Some(old), Some(new)) = (
        eframe::storage_dir("pressfit"),
        eframe::storage_dir("ringo"),
    ) else {
        return;
    };
    let file = "app.ron";
    if new.join(file).exists() || !old.join(file).exists() {
        return;
    }
    if std::fs::create_dir_all(&new).is_ok() {
        let _ = std::fs::copy(old.join(file), new.join(file));
    }
}
