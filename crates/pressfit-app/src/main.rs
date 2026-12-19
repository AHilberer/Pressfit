//! Pressfit desktop application entry point.
//!
//! Usage: `pressfit [FILE ...]`. Files given on the command line are opened at start-up:
//! profiles (`.xy`), crystal structures (`.cif`) or a project (`.pfit`).
//!
//! On Linux the window goes through X11 (XWayland on Wayland desktops) because winit 0.30 does
//! not support dropping files on native Wayland windows. Set `PRESSFIT_WAYLAND=1` to use native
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

use app::PressfitApp;

fn main() -> anyhow::Result<()> {
    let files: Vec<std::path::PathBuf> = std::env::args_os().skip(1).map(Into::into).collect();

    #[cfg_attr(not(target_os = "linux"), allow(unused_mut))]
    let mut options = eframe::NativeOptions {
        viewport: eframe::egui::ViewportBuilder::default()
            .with_title("Pressfit")
            .with_app_id("pressfit")
            .with_inner_size([1280.0, 800.0])
            .with_min_inner_size([800.0, 500.0])
            .with_icon(
                eframe::icon_data::from_png_bytes(include_bytes!("../assets/pressfit.png"))
                    .unwrap_or_default(),
            ),
        ..Default::default()
    };
    #[cfg(target_os = "linux")]
    if std::env::var_os("DISPLAY").is_some() && std::env::var_os("PRESSFIT_WAYLAND").is_none() {
        options.event_loop_builder = Some(Box::new(|builder| {
            use winit::platform::x11::EventLoopBuilderExtX11;
            builder.with_x11();
        }));
    }
    eframe::run_native(
        "Pressfit",
        options,
        Box::new(move |cc| {
            let preferences = cc
                .storage
                .and_then(|s| eframe::get_value(s, eframe::APP_KEY))
                .unwrap_or_default();
            let mut app = PressfitApp::new(&cc.egui_ctx).with_preferences(preferences);
            app.open_files(&files);
            Ok(Box::new(app))
        }),
    )
    .map_err(|e| anyhow::anyhow!("cannot start the user interface: {e}"))
}
