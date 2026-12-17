//! Pressfit scientific core.
//!
//! Holds everything that does not depend on the user interface: diffraction profiles,
//! axis conversions (2θ, d, q), peak profile functions and fitting, cell refinement and
//! isothermal equations of state. Must stay free of any GUI dependency.

pub mod axis;
pub mod dual;
pub mod fit;
pub mod peak;
pub mod peakfit;
pub mod profile;

pub use axis::AxisError;
pub use fit::{FitError, FitOptions, FitOutcome, LeastSquares, levenberg_marquardt};
pub use peak::{Background, BackgroundKind, Peak, PeakParameter, PeakShape};
pub use peakfit::{FittedPeak, PeakFitError, PeakFitSettings, fit_peaks};
pub use profile::{Axis, Profile, ProfileError};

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
