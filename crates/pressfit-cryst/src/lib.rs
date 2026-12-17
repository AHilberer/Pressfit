//! Pressfit crystallography.
//!
//! Unit cells, space groups, reflection lists with multiplicities and relative X-ray
//! intensities, and crystal structure import (CIF). The space-group backend is chosen in
//! task T3.0 of `PLAN.md`.

/// Crate version, as declared in `Cargo.toml`.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn version_is_set() {
        assert!(!VERSION.is_empty());
    }
}
