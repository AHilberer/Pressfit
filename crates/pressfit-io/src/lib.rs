//! Pressfit file input/output.
//!
//! Reads integrated synchrotron diffraction profiles (`.xy` files written by pyFAI or
//! Dioptas) into [`pressfit_core`] types, and writes analysis results (CSV).

pub mod csv;
pub mod xy;

pub use csv::{CsvError, to_ascii, write_csv, write_profile_csv};
pub use xy::{XyData, XyError, parse_xy, read_xy, read_xy_data};

/// Crate version, as declared in `Cargo.toml`.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn workspace_versions_match() {
        assert_eq!(VERSION, pressfit_core::VERSION);
    }
}
