//! Pressfit crystallography.
//!
//! Unit cells, space groups and the cell-parameter constraints they impose, reflection lists and
//! relative X-ray intensities. CIF import comes next (task T3.4 of `PLAN.md`).
//!
//! The space-group tables and the symmetry arithmetic come from PhaseSmith
//! (`phasesmith-crystallography` and `phasesmith-io`, MIT licence, by Clemens Prescher), which
//! itself uses the `moyo` space-group database. Only this crate talks to PhaseSmith: the rest of
//! Pressfit uses the types defined here, so a change in PhaseSmith stays local.
//!
//! Units: lengths in Å, angles in degrees, volumes in Å³.

mod cell;
mod constraints;
mod error;
mod intensity;
mod reflections;
mod space_group;

pub use cell::{Hkl, UnitCell};
pub use constraints::{CellConstraints, CellParameter, ParameterRule};
pub use error::CrystError;
pub use intensity::{AtomSite, IntensityCalculator, IntensityOptions};
pub use reflections::{
    Reflection, ReflectionGenerator, ReflectionLine, ReflectionRange, format_hkl,
};
pub use space_group::{CrystalSystem, SpaceGroup};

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
