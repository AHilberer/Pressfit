//! A crystal phase: space group, cell and atoms.

use crate::cell::UnitCell;
use crate::constraints::CellParameter;
use crate::error::CrystError;
use crate::intensity::{AtomSite, IntensityCalculator};
use crate::reflections::ReflectionGenerator;
use crate::space_group::SpaceGroup;

/// Largest deviation (Å or degrees) between a given cell and the symmetry of its group that is
/// silently corrected: values rounded in a CIF (a = 4.0782, b = 4.0782…) or γ = 119.9999.
const SYMMETRY_TOLERANCE: f64 = 1e-3;

/// A crystal phase. The cell always has the symmetry of the space group.
#[derive(Debug, Clone, PartialEq)]
pub struct Crystal {
    /// Name shown to the user, e.g. "Au", "NaCl (B1)".
    pub name: String,
    /// Chemical formula, if known.
    pub formula: Option<String>,
    /// Role of the phase, e.g. "pressure standard", "pressure medium", "calibrant".
    pub category: Option<String>,
    /// Where the data come from (reference, database entry, file).
    pub reference: Option<String>,
    group: SpaceGroup,
    cell: UnitCell,
    sites: Vec<AtomSite>,
}

impl Crystal {
    /// Build a crystal. Rounding errors in the cell are corrected to the exact symmetry of the
    /// group (b = a, γ = 120°…).
    ///
    /// # Errors
    /// [`CrystError::CellSymmetryMismatch`] if the cell is far from the symmetry of the group.
    pub fn new(
        name: &str,
        group: SpaceGroup,
        cell: UnitCell,
        sites: Vec<AtomSite>,
    ) -> Result<Self, CrystError> {
        let cell = symmetrized(&group, &cell)?;
        Ok(Self {
            name: name.to_owned(),
            formula: None,
            category: None,
            reference: None,
            group,
            cell,
            sites,
        })
    }

    /// Space group.
    #[must_use]
    pub fn group(&self) -> &SpaceGroup {
        &self.group
    }

    /// Unit cell.
    #[must_use]
    pub fn cell(&self) -> &UnitCell {
        &self.cell
    }

    /// Atomic sites of the asymmetric unit (may be empty: then only line positions are known).
    #[must_use]
    pub fn sites(&self) -> &[AtomSite] {
        &self.sites
    }

    /// Atomic sites, for editing.
    pub fn sites_mut(&mut self) -> &mut Vec<AtomSite> {
        &mut self.sites
    }

    /// Replace the cell, corrected to the symmetry of the group.
    ///
    /// # Errors
    /// [`CrystError::CellSymmetryMismatch`] if the cell is far from the symmetry of the group.
    pub fn set_cell(&mut self, cell: UnitCell) -> Result<(), CrystError> {
        self.cell = symmetrized(&self.group, &cell)?;
        Ok(())
    }

    /// Change one free cell parameter; the parameters tied to it follow (b and c with a for a
    /// cubic cell). This is the manual adjustment of the first guess.
    ///
    /// # Errors
    /// [`CrystError::NotFree`] for a fixed or tied parameter;
    /// [`CrystError::InvalidCell`] if the value gives no valid cell.
    pub fn set_parameter(
        &mut self,
        parameter: CellParameter,
        value: f64,
    ) -> Result<(), CrystError> {
        self.cell = self.group.constraints().set(&self.cell, parameter, value)?;
        Ok(())
    }

    /// Reflection generator for this crystal's space group.
    ///
    /// # Errors
    /// [`CrystError::Backend`] on an internal failure of the symmetry backend.
    pub fn reflection_generator(&self) -> Result<ReflectionGenerator, CrystError> {
        ReflectionGenerator::new(&self.group)
    }

    /// Intensity calculator for this crystal's atoms.
    ///
    /// # Errors
    /// [`CrystError::NoAtoms`] for a crystal without sites, or an invalid site.
    pub fn intensity_calculator(&self) -> Result<IntensityCalculator, CrystError> {
        IntensityCalculator::new(&self.group, &self.sites)
    }
}

fn symmetrized(group: &SpaceGroup, cell: &UnitCell) -> Result<UnitCell, CrystError> {
    let constraints = group.constraints();
    if constraints.is_satisfied(cell, SYMMETRY_TOLERANCE) {
        constraints.apply(cell)
    } else {
        Err(CrystError::CellSymmetryMismatch(group.name()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rounded_cells_are_symmetrized() {
        let group = SpaceGroup::from_symbol("P63/mmc").unwrap();
        let rough = UnitCell::new(2.761, 2.7609, 4.456, 90.0, 90.0, 119.9999).unwrap();
        let re = Crystal::new("Re", group, rough, Vec::new()).unwrap();
        assert_eq!(
            re.cell().parameters(),
            [2.761, 2.761, 4.456, 90.0, 90.0, 120.0]
        );
    }

    #[test]
    fn wrong_symmetry_is_refused() {
        let group = SpaceGroup::from_symbol("Fm-3m").unwrap();
        let tetragonal = UnitCell::new(4.0, 4.0, 4.2, 90.0, 90.0, 90.0).unwrap();
        assert_eq!(
            Crystal::new("x", group, tetragonal, Vec::new()),
            Err(CrystError::CellSymmetryMismatch("Fm-3m".to_owned()))
        );
    }

    #[test]
    fn manual_adjustment_moves_tied_parameters() {
        let group = SpaceGroup::from_symbol("Fm-3m").unwrap();
        let mut gold = Crystal::new(
            "Au",
            group,
            UnitCell::cubic(4.0782).unwrap(),
            vec![AtomSite::new("Au1", "Au", [0.0; 3])],
        )
        .unwrap();
        gold.set_parameter(CellParameter::A, 3.9767).unwrap();
        assert_eq!(
            gold.cell().parameters(),
            [3.9767, 3.9767, 3.9767, 90.0, 90.0, 90.0]
        );
        assert_eq!(
            gold.set_parameter(CellParameter::C, 4.0),
            Err(CrystError::NotFree(CellParameter::C))
        );
        assert!(gold.intensity_calculator().is_ok());
    }
}
