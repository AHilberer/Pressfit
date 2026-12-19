//! Error type of the crystallography crate.

use crate::constraints::CellParameter;

/// Failure of a crystallographic calculation or lookup.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum CrystError {
    /// The six cell parameters do not define a valid cell.
    #[error("invalid unit cell: {0}")]
    InvalidCell(String),
    /// hkl = (0, 0, 0) has no d-spacing.
    #[error("hkl = (0 0 0) has no d-spacing")]
    ZeroReflection,
    /// No space group has this international number.
    #[error("space-group number {0} is outside 1 to 230")]
    InvalidSpaceGroupNumber(i32),
    /// The symbol matches no space group or setting.
    #[error("unknown space-group symbol \"{0}\"")]
    UnknownSpaceGroup(String),
    /// The cell constraints of this setting are not of a supported form.
    #[error("unsupported cell constraints for space group {0}")]
    UnsupportedMetric(String),
    /// The parameter is fixed or tied to another one by symmetry.
    #[error("{0} is not a free parameter of this cell")]
    NotFree(CellParameter),
    /// The cell breaks the symmetry of the space group (e.g. b ≠ a for a cubic group).
    #[error("the cell does not have the symmetry of space group {0}")]
    CellSymmetryMismatch(String),
    /// The reflection range is empty, reversed or not finite.
    #[error("invalid reflection range: {0}")]
    InvalidRange(String),
    /// Too many reflections to enumerate (huge cell or tiny d-spacing).
    #[error("too many reflections: enlarge the minimum d-spacing or reduce the 2θ range")]
    TooManyReflections,
    /// The structure has no atomic site.
    #[error("the structure has no atoms")]
    NoAtoms,
    /// A site has an invalid coordinate, occupancy or displacement parameter.
    #[error("site {label}: {message}")]
    InvalidSite {
        /// Site label.
        label: String,
        /// What is wrong.
        message: String,
    },
    /// No X-ray form factor for this species.
    #[error("unknown chemical species \"{0}\"")]
    UnknownSpecies(String),
    /// A CIF file could not be read as a structure.
    #[error("CIF: {0}")]
    Cif(String),
    /// A file could not be read or written.
    #[error("{0}")]
    Io(String),
    /// The crystal database is malformed.
    #[error("crystal database: {0}")]
    Database(String),
    /// Fewer observed lines than free cell parameters.
    #[error("{lines} line(s) for {parameters} free cell parameter(s)")]
    NotEnoughLines { lines: usize, parameters: usize },
    /// The cell refinement could not be done.
    #[error("cell refinement: {0}")]
    Refinement(String),
    /// A Le Bail model has no such parameter (phase or term out of range, tied cell parameter).
    #[error("Le Bail model: no parameter {0}")]
    NoSuchParameter(String),
    /// Unexpected failure inside the symmetry backend.
    #[error("symmetry backend error: {0}")]
    Backend(String),
}
