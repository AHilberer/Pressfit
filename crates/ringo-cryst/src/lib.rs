//! Ringo crystallography.
//!
//! Unit cells, space groups and the cell-parameter constraints they impose, reflection lists and
//! relative X-ray intensities, the whole-pattern model of Le Bail fits, crystals with CIF import/export and the built-in crystal database.
//!
//! The space-group tables and the symmetry arithmetic come from PhaseSmith
//! (`phasesmith-crystallography` and `phasesmith-io`, MIT licence, by Clemens Prescher), which
//! itself uses the `moyo` space-group database. Only this crate talks to PhaseSmith: the rest of
//! Ringo uses the types defined here, so a change in PhaseSmith stays local.
//!
//! Units: lengths in Å, angles in degrees, volumes in Å³.

mod adjust;
mod catalog;
mod cell;
mod cif;
mod constraints;
mod crystal;
mod database;
mod error;
mod intensity;
mod lebail;
mod record;
mod refine;
mod reflections;
mod space_group;

pub use adjust::{fit_parameter_to_d, scale_to_d};
pub use catalog::{
    CrystalClass, SpaceGroupSetting, SpaceGroupType, SystemEntry, space_group_catalog,
};
pub use cell::{Hkl, UnitCell};
pub use cif::{CifImport, parse_cif, read_cif, write_cif};
pub use constraints::{CellConstraints, CellParameter, ParameterRule};
pub use crystal::Crystal;
pub use database::{builtin_crystals, parse_crystal_list};
pub use error::CrystError;
pub use intensity::{AtomSite, IntensityCalculator, IntensityOptions};
pub use lebail::{
    CORE_POINTS, DEFAULT_MAX_FWHM, DEFAULT_PEAK_WINDOW, INTENSITY_FLOOR, LeBailData, LeBailModel,
    LeBailOutcome, LeBailParameter, LeBailPhase, LeBailProgress, LeBailReflection, LeBailSettings,
    LeBailStage, LeBailStatistics, LeBailWeighting, PeakWidth, WidthParameter, correlation_factor,
    estimate_background, refine_le_bail,
};
pub use record::{AtomRecord, CrystalRecord};
pub use refine::{CellRefinement, ObservedLine, RefinedLine, RefinementWeighting, refine_cell};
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
