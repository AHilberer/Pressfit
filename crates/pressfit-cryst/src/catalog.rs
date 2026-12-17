//! Catalogue of the 530 tabulated settings of the 230 space groups, classified by crystal
//! system and crystal class (point group), to browse them in an interface.

use std::sync::OnceLock;

use moyo::data::{
    GeometricCrystalClass, Setting, arithmetic_crystal_class_entry, hall_symbol_entry,
};

use crate::error::CrystError;
use crate::space_group::{CrystalSystem, SpaceGroup, TABLE_SIZE};

/// One setting of one space group, as listed in the tables.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SpaceGroupSetting {
    /// International number, 1 to 230.
    pub number: i32,
    /// Name as [`SpaceGroup::name`] gives it, e.g. "Fm-3m", "Fd-3m:2", "P 1 1 21/b", "Pbnm".
    pub name: String,
    /// Full Hermann-Mauguin symbol of the setting, e.g. "P 1 21/c 1".
    pub full_symbol: String,
    /// Hall symbol, which defines the setting exactly, e.g. "-P 2ybc".
    pub hall_symbol: String,
    /// Setting qualifier of the tables ("", "1", "2", "H", "R", "b1", "cab"…).
    pub setting: String,
    /// Whether this is the setting [`SpaceGroup::from_number`] returns.
    pub standard: bool,
}

impl SpaceGroupSetting {
    /// Plain-English description of the setting, e.g. "unique axis b, cell choice 1",
    /// "origin choice 2", "rhombohedral axes", "axes cab"; empty when the group has one setting.
    #[must_use]
    pub fn description(&self) -> String {
        let s = self.setting.as_str();
        let (origin, axes) = match s.strip_prefix(['1', '2']) {
            Some(rest) => (Some(&s[..1]), rest),
            None => (None, s),
        };
        let unsigned = axes.strip_prefix('-').unwrap_or(axes);
        let mut chars = unsigned.chars();
        let axes = match (chars.next(), chars.next(), chars.next()) {
            (None, ..) => String::new(),
            (Some('H'), None, _) => "hexagonal axes".to_owned(),
            (Some('R'), None, _) => "rhombohedral axes".to_owned(),
            // Monoclinic: unique axis, then the cell choice if any ("b", "c2", "-a3").
            (Some(axis @ ('a' | 'b' | 'c')), choice, None) => {
                let sign = if axes.starts_with('-') { "−" } else { "" };
                match choice {
                    Some(choice) => format!("unique axis {sign}{axis}, cell choice {choice}"),
                    None => format!("unique axis {sign}{axis}"),
                }
            }
            // Orthorhombic: permutation of the axes ("cab", "ba-c").
            _ => format!("axes {axes}"),
        };
        match (origin, axes.is_empty()) {
            (Some(origin), true) => format!("origin choice {origin}"),
            (Some(origin), false) => format!("origin choice {origin}, {axes}"),
            (None, _) => axes,
        }
    }

    /// The space group of this setting.
    ///
    /// # Errors
    /// Errors of [`SpaceGroup::from_hall_symbol`] (none for the tabulated settings).
    pub fn space_group(&self) -> Result<SpaceGroup, CrystError> {
        SpaceGroup::from_hall_symbol(&self.hall_symbol)
    }
}

/// A space group type with its settings; the first setting is the standard one.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SpaceGroupType {
    /// International number, 1 to 230.
    pub number: i32,
    pub settings: Vec<SpaceGroupSetting>,
}

impl SpaceGroupType {
    /// The standard setting.
    #[must_use]
    pub fn standard(&self) -> &SpaceGroupSetting {
        // Non-empty by construction, standard first.
        &self.settings[0]
    }
}

/// A crystal class (geometric class, point group) with its space groups.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CrystalClass {
    /// Hermann-Mauguin symbol of the point group, e.g. "m-3m", "6/mmm", "2/m".
    pub symbol: &'static str,
    /// Schoenflies symbol, e.g. "Oh", "D6h", "C2h".
    pub schoenflies: &'static str,
    pub groups: Vec<SpaceGroupType>,
}

/// A crystal system with its classes.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SystemEntry {
    pub system: CrystalSystem,
    pub classes: Vec<CrystalClass>,
}

impl SystemEntry {
    /// Number range of the system's groups, e.g. (195, 230) for cubic.
    #[must_use]
    pub fn number_range(&self) -> (i32, i32) {
        let numbers = self
            .classes
            .iter()
            .flat_map(|c| c.groups.iter().map(|g| g.number));
        let (mut low, mut high) = (i32::MAX, i32::MIN);
        for n in numbers {
            low = low.min(n);
            high = high.max(n);
        }
        (low, high)
    }
}

/// All the tabulated settings, as a tree: 7 systems, 32 classes, 230 groups, 530 settings,
/// in the order of the International Tables.
#[must_use]
pub fn space_group_catalog() -> &'static [SystemEntry] {
    static CATALOG: OnceLock<Vec<SystemEntry>> = OnceLock::new();
    CATALOG.get_or_init(build_catalog)
}

fn build_catalog() -> Vec<SystemEntry> {
    let mut systems: Vec<SystemEntry> = Vec::new();
    for hall_number in 1..=TABLE_SIZE {
        let Some(entry) = hall_symbol_entry(hall_number) else {
            continue;
        };
        let Some(class) = arithmetic_crystal_class_entry(entry.arithmetic_number) else {
            continue;
        };
        let geometric = class.geometric_crystal_class;
        let (symbol, schoenflies, system) = class_info(geometric);
        let standard = Setting::Standard.hall_number(entry.number) == Some(entry.hall_number);
        let hm_short = entry.hm_short.replace(['_', ' '], "");
        let full_symbol = entry.hm_full.replace('_', "");
        let name = match entry.setting {
            "1" | "2" | "R" => format!("{hm_short}:{}", entry.setting),
            _ if !standard && system == CrystalSystem::Monoclinic => full_symbol.clone(),
            _ => hm_short,
        };
        let setting = SpaceGroupSetting {
            number: entry.number,
            name,
            full_symbol,
            hall_symbol: entry.hall_symbol.replace('=', "\""),
            setting: entry.setting.to_owned(),
            standard,
        };

        if systems.last().is_none_or(|s| s.system != system) {
            systems.push(SystemEntry {
                system,
                classes: Vec::new(),
            });
        }
        let classes = &mut systems.last_mut().expect("pushed above").classes;
        if classes.last().is_none_or(|c| c.symbol != symbol) {
            classes.push(CrystalClass {
                symbol,
                schoenflies,
                groups: Vec::new(),
            });
        }
        let groups = &mut classes.last_mut().expect("pushed above").groups;
        if groups.last().is_none_or(|g| g.number != entry.number) {
            groups.push(SpaceGroupType {
                number: entry.number,
                settings: Vec::new(),
            });
        }
        let settings = &mut groups.last_mut().expect("pushed above").settings;
        if setting.standard {
            settings.insert(0, setting);
        } else {
            settings.push(setting);
        }
    }
    systems
}

/// Hermann-Mauguin and Schoenflies symbols and system of a geometric crystal class.
fn class_info(class: GeometricCrystalClass) -> (&'static str, &'static str, CrystalSystem) {
    use CrystalSystem as S;
    use GeometricCrystalClass as G;
    match class {
        G::C1 => ("1", "C1", S::Triclinic),
        G::Ci => ("-1", "Ci", S::Triclinic),
        G::C2 => ("2", "C2", S::Monoclinic),
        G::C1h => ("m", "Cs", S::Monoclinic),
        G::C2h => ("2/m", "C2h", S::Monoclinic),
        G::D2 => ("222", "D2", S::Orthorhombic),
        G::C2v => ("mm2", "C2v", S::Orthorhombic),
        G::D2h => ("mmm", "D2h", S::Orthorhombic),
        G::C4 => ("4", "C4", S::Tetragonal),
        G::S4 => ("-4", "S4", S::Tetragonal),
        G::C4h => ("4/m", "C4h", S::Tetragonal),
        G::D4 => ("422", "D4", S::Tetragonal),
        G::C4v => ("4mm", "C4v", S::Tetragonal),
        G::D2d => ("-42m", "D2d", S::Tetragonal),
        G::D4h => ("4/mmm", "D4h", S::Tetragonal),
        G::C3 => ("3", "C3", S::Trigonal),
        G::C3i => ("-3", "C3i", S::Trigonal),
        G::D3 => ("32", "D3", S::Trigonal),
        G::C3v => ("3m", "C3v", S::Trigonal),
        G::D3d => ("-3m", "D3d", S::Trigonal),
        G::C6 => ("6", "C6", S::Hexagonal),
        G::C3h => ("-6", "C3h", S::Hexagonal),
        G::C6h => ("6/m", "C6h", S::Hexagonal),
        G::D6 => ("622", "D6", S::Hexagonal),
        G::C6v => ("6mm", "C6v", S::Hexagonal),
        G::D3h => ("-6m2", "D3h", S::Hexagonal),
        G::D6h => ("6/mmm", "D6h", S::Hexagonal),
        G::T => ("23", "T", S::Cubic),
        G::Th => ("m-3", "Th", S::Cubic),
        G::O => ("432", "O", S::Cubic),
        G::Td => ("-43m", "Td", S::Cubic),
        G::Oh => ("m-3m", "Oh", S::Cubic),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn all_settings() -> impl Iterator<Item = &'static SpaceGroupSetting> {
        space_group_catalog()
            .iter()
            .flat_map(|s| &s.classes)
            .flat_map(|c| &c.groups)
            .flat_map(|g| &g.settings)
    }

    #[test]
    fn catalog_has_the_classical_counts() {
        let catalog = space_group_catalog();
        assert_eq!(catalog.len(), 7);
        let classes: usize = catalog.iter().map(|s| s.classes.len()).sum();
        assert_eq!(classes, 32);
        let groups: Vec<i32> = catalog
            .iter()
            .flat_map(|s| &s.classes)
            .flat_map(|c| &c.groups)
            .map(|g| g.number)
            .collect();
        assert_eq!(groups, (1..=230).collect::<Vec<_>>());
        assert_eq!(all_settings().count(), 530);
        let ranges: Vec<_> = catalog.iter().map(SystemEntry::number_range).collect();
        assert_eq!(
            ranges,
            [
                (1, 2),
                (3, 15),
                (16, 74),
                (75, 142),
                (143, 167),
                (168, 194),
                (195, 230)
            ]
        );
        let cubic = &catalog[6];
        assert_eq!(cubic.system, CrystalSystem::Cubic);
        assert_eq!(cubic.classes.last().unwrap().symbol, "m-3m");
        assert_eq!(cubic.classes.last().unwrap().groups.len(), 10);
    }

    /// Every setting of the catalogue builds a group with the same number, system, name and
    /// standard flag; the first setting of each group is the standard one.
    #[test]
    fn settings_build_their_space_group() {
        for system in space_group_catalog() {
            for class in &system.classes {
                for group in &class.groups {
                    assert!(group.standard().standard);
                    let built = SpaceGroup::from_number(group.number).unwrap();
                    assert_eq!(built.name(), group.standard().name);
                    for setting in &group.settings {
                        let built = setting.space_group().unwrap();
                        assert_eq!(built.number(), group.number);
                        assert_eq!(built.crystal_system(), system.system);
                        assert_eq!(built.hall_symbol(), setting.hall_symbol);
                    }
                }
            }
        }
    }

    #[test]
    fn names_and_descriptions() {
        let find = |number: i32, setting: &str| {
            all_settings()
                .find(|s| s.number == number && s.setting == setting)
                .unwrap()
        };
        assert_eq!(find(225, "").name, "Fm-3m");
        assert_eq!(find(225, "").description(), "");
        assert_eq!(find(227, "2").name, "Fd-3m:2");
        assert_eq!(find(227, "1").description(), "origin choice 1");
        assert_eq!(find(166, "R").name, "R-3m:R");
        assert_eq!(find(166, "H").description(), "hexagonal axes");
        assert_eq!(find(14, "b1").name, "P21/c");
        assert_eq!(find(14, "b1").description(), "unique axis b, cell choice 1");
        assert_eq!(find(14, "c1").name, "P 1 1 21/a");
        assert_eq!(find(4, "c").description(), "unique axis c");
        assert_eq!(find(62, "cab").name, "Pbnm");
        assert_eq!(find(62, "cab").description(), "axes cab");
        assert_eq!(find(62, "-cba").description(), "axes -cba");
        assert_eq!(find(50, "1bca").description(), "origin choice 1, axes bca");
        assert_eq!(
            find(15, "-c3").description(),
            "unique axis −c, cell choice 3"
        );
    }
}
