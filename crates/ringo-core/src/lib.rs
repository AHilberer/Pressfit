//! Ringo scientific core.
//!
//! Holds the numerical core that does not depend on the user interface: diffraction profiles,
//! axis conversions (2θ, d, q), peak profile functions, the Chebyshev background of whole-pattern fits, peak fitting and the least-squares
//! solver (also used by the cell refinement of `ringo-cryst`). Must stay free of any GUI
//! dependency.

pub mod axis;
pub mod chebyshev;
pub mod dual;
pub mod fit;
pub mod peak;
pub mod peakfit;
pub mod profile;

pub use axis::AxisError;
pub use chebyshev::ChebyshevBackground;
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
