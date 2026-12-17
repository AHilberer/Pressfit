//! Pressfit desktop application entry point.
//!
//! Usage: `pressfit [FILE.xy ...]`. Files given on the command line are loaded at start-up.

mod app;
mod loading;
mod plot;
mod prefs;

use app::PressfitApp;

fn main() -> anyhow::Result<()> {
    let files: Vec<std::path::PathBuf> = std::env::args_os().skip(1).map(Into::into).collect();

    let options = eframe::NativeOptions {
        viewport: eframe::egui::ViewportBuilder::default()
            .with_title("Pressfit")
            .with_app_id("pressfit")
            .with_inner_size([1280.0, 800.0])
            .with_min_inner_size([800.0, 500.0]),
        ..Default::default()
    };
    eframe::run_native(
        "Pressfit",
        options,
        Box::new(move |cc| {
            let preferences = cc
                .storage
                .and_then(|s| eframe::get_value(s, eframe::APP_KEY))
                .unwrap_or_default();
            let mut app = PressfitApp::new(&cc.egui_ctx).with_preferences(preferences);
            app.load_files(&files);
            Ok(Box::new(app))
        }),
    )
    .map_err(|e| anyhow::anyhow!("cannot start the user interface: {e}"))
}
