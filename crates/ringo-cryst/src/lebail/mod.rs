//! Le Bail fits: whole-pattern model ([`model`]) and its refinement ([`refine`]).

mod model;
mod refine;

pub use model::{
    CORE_POINTS, DEFAULT_MAX_FWHM, DEFAULT_PEAK_WINDOW, INTENSITY_FLOOR, LeBailModel,
    LeBailParameter, LeBailPhase, LeBailReflection, PeakWidth, WidthParameter,
};
pub use refine::{
    LeBailData, LeBailOutcome, LeBailProgress, LeBailSettings, LeBailStage, LeBailStatistics,
    LeBailWeighting, correlation_factor, estimate_background, refine_le_bail,
};
