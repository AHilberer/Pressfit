//! Plain, serialisable form of a crystal, for project files.
//!
//! The space group is stored by its Hall symbol, which names the setting exactly (origin
//! choice, unique axis, hexagonal or rhombohedral axes); the cell by its six parameters. A
//! record is turned back into a [`Crystal`] with every check of [`Crystal::new`].

use serde::{Deserialize, Serialize};

use crate::cell::UnitCell;
use crate::crystal::Crystal;
use crate::error::CrystError;
use crate::intensity::AtomSite;
use crate::space_group::SpaceGroup;

/// A crystal as stored in a project file.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CrystalRecord {
    pub name: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub formula: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub category: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reference: Option<String>,
    /// Hall symbol of the space-group setting, e.g. "-F 4 2 3".
    pub space_group: String,
    /// a, b, c (Å), α, β, γ (degrees).
    pub cell: [f64; 6],
    #[serde(default)]
    pub atoms: Vec<AtomRecord>,
}

/// One site of the asymmetric unit.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AtomRecord {
    pub label: String,
    pub species: String,
    /// Fractional coordinates.
    pub xyz: [f64; 3],
    pub occupancy: f64,
    /// Isotropic U (Å²).
    pub u_iso: f64,
    /// Anisotropic U (Å², order 11 22 33 23 13 12).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub u_aniso: Option<[f64; 6]>,
}

impl From<&Crystal> for CrystalRecord {
    fn from(crystal: &Crystal) -> Self {
        Self {
            name: crystal.name.clone(),
            formula: crystal.formula.clone(),
            category: crystal.category.clone(),
            reference: crystal.reference.clone(),
            space_group: crystal.group().hall_symbol().to_owned(),
            cell: crystal.cell().parameters(),
            atoms: crystal
                .sites()
                .iter()
                .map(|site| AtomRecord {
                    label: site.label.clone(),
                    species: site.species.clone(),
                    xyz: site.position,
                    occupancy: site.occupancy,
                    u_iso: site.u_iso,
                    u_aniso: site.u_aniso,
                })
                .collect(),
        }
    }
}

impl TryFrom<CrystalRecord> for Crystal {
    type Error = CrystError;

    /// # Errors
    /// [`CrystError::UnknownSpaceGroup`] for a Hall symbol outside the table,
    /// [`CrystError::InvalidCell`] or [`CrystError::CellSymmetryMismatch`] for a bad cell.
    fn try_from(record: CrystalRecord) -> Result<Self, CrystError> {
        let group = SpaceGroup::from_hall_symbol(&record.space_group)?;
        let cell = UnitCell::from_parameters(record.cell)?;
        let sites = record
            .atoms
            .into_iter()
            .map(|atom| AtomSite {
                label: atom.label,
                species: atom.species,
                position: atom.xyz,
                occupancy: atom.occupancy,
                u_iso: atom.u_iso,
                u_aniso: atom.u_aniso,
            })
            .collect();
        let mut crystal = Crystal::new(&record.name, group, cell, sites)?;
        crystal.formula = record.formula;
        crystal.category = record.category;
        crystal.reference = record.reference;
        Ok(crystal)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::database::builtin_crystals;
    use crate::space_group::TABLE_SIZE;
    use moyo::data::hall_symbol_entry;

    #[test]
    fn builtin_crystals_round_trip() {
        for crystal in builtin_crystals().unwrap() {
            let record = CrystalRecord::from(&crystal);
            let text = toml::to_string(&record).unwrap();
            let back: CrystalRecord = toml::from_str(&text).unwrap();
            assert_eq!(
                Crystal::try_from(back).unwrap(),
                crystal,
                "{}",
                crystal.name
            );
        }
    }

    #[test]
    fn every_setting_is_found_again_by_its_hall_symbol() {
        for hall_number in 1..=TABLE_SIZE {
            let entry = hall_symbol_entry(hall_number).unwrap();
            let group = SpaceGroup::from_hall_symbol(&entry.hall_symbol.replace('=', "\""))
                .unwrap_or_else(|e| panic!("{}: {e}", entry.hall_symbol));
            let again = SpaceGroup::from_hall_symbol(group.hall_symbol()).unwrap();
            assert_eq!(again, group, "{}", entry.hall_symbol);
        }
    }

    #[test]
    fn bad_records_are_errors() {
        let crystal = builtin_crystals().unwrap().remove(0);
        let mut record = CrystalRecord::from(&crystal);
        record.space_group = "not a group".to_owned();
        assert!(Crystal::try_from(record.clone()).is_err());
        let mut record = CrystalRecord::from(&crystal);
        record.cell[0] = -1.0;
        assert!(Crystal::try_from(record).is_err());
    }
}
