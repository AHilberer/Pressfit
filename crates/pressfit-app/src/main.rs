//! Pressfit desktop application entry point.
//!
//! The egui/eframe window arrives in task T2.1 of `PLAN.md`.

fn main() {
    println!(
        "Pressfit {} (core {}, cryst {}, io {})",
        env!("CARGO_PKG_VERSION"),
        pressfit_core::VERSION,
        pressfit_cryst::VERSION,
        pressfit_io::VERSION,
    );
}
