//! Space groups: lookup by number or symbol, systematic absences, cell constraints.

use std::fmt;

use phasesmith_crystallography::symmetry as ps;

use moyo::data::{HallSymbolEntry, Setting, hall_symbol_entry};

use crate::cell::Hkl;
use crate::constraints::CellConstraints;
use crate::error::CrystError;

/// Crystal system, inferred from the group's rotations.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum CrystalSystem {
    /// No rotational symmetry beyond inversion.
    Triclinic,
    /// One two-fold axis or mirror.
    Monoclinic,
    /// Three perpendicular two-fold axes.
    Orthorhombic,
    /// One four-fold axis.
    Tetragonal,
    /// One three-fold axis (hexagonal or rhombohedral axes).
    Trigonal,
    /// One six-fold axis.
    Hexagonal,
    /// Four three-fold axes.
    Cubic,
}

impl CrystalSystem {
    /// English name, lower case.
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Self::Triclinic => "triclinic",
            Self::Monoclinic => "monoclinic",
            Self::Orthorhombic => "orthorhombic",
            Self::Tetragonal => "tetragonal",
            Self::Trigonal => "trigonal",
            Self::Hexagonal => "hexagonal",
            Self::Cubic => "cubic",
        }
    }
}

impl From<ps::CrystalSystem> for CrystalSystem {
    fn from(system: ps::CrystalSystem) -> Self {
        match system {
            ps::CrystalSystem::Triclinic => Self::Triclinic,
            ps::CrystalSystem::Monoclinic => Self::Monoclinic,
            ps::CrystalSystem::Orthorhombic => Self::Orthorhombic,
            ps::CrystalSystem::Tetragonal => Self::Tetragonal,
            ps::CrystalSystem::Trigonal => Self::Trigonal,
            ps::CrystalSystem::Hexagonal => Self::Hexagonal,
            ps::CrystalSystem::Cubic => Self::Cubic,
        }
    }
}

impl fmt::Display for CrystalSystem {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// One setting of one of the 230 space groups.
#[derive(Debug, Clone, PartialEq)]
pub struct SpaceGroup {
    number: i32,
    hm_symbol: String,
    full_symbol: String,
    hall_symbol: String,
    setting: String,
    standard: bool,
    crystal_system: CrystalSystem,
    constraints: CellConstraints,
    group: ps::SpaceGroup,
}

impl SpaceGroup {
    /// Standard setting of the group with this international number (1 to 230).
    ///
    /// Standard setting, as in spglib: unique axis b (cell choice 1) for monoclinic groups,
    /// origin choice 2 (centre of symmetry at the origin) when there are two, hexagonal axes for
    /// rhombohedral groups.
    ///
    /// # Errors
    /// [`CrystError::InvalidSpaceGroupNumber`] outside 1 to 230.
    pub fn from_number(number: i32) -> Result<Self, CrystError> {
        if !(1..=230).contains(&number) {
            return Err(CrystError::InvalidSpaceGroupNumber(number));
        }
        let info = phasesmith_io::space_group_by_number(number)
            .map_err(|error| CrystError::Backend(error.to_string()))?;
        Self::from_info(info)
    }

    /// Group from a symbol, as typed by a user or found in a CIF:
    /// - a number, "225";
    /// - a short or full Hermann-Mauguin symbol, with or without spaces: "Fm-3m", "F m -3 m",
    ///   "P21/c", "P 1 21/c 1";
    /// - with a setting qualifier: origin choice "Fd-3m:1" / "Fd-3m:2", axes "R-3m:H" / "R-3m:R";
    /// - a Hall symbol: "-F 4 2 3".
    ///
    /// A few strings are both a Hermann-Mauguin and a Hall symbol ("P 4 2" is P42, No. 77, in
    /// Hermann-Mauguin notation and P422, No. 89, in Hall notation): the Hermann-Mauguin reading
    /// wins. Use [`Self::from_hall_symbol`] when the symbol is known to be a Hall symbol.
    ///
    /// # Errors
    /// [`CrystError::UnknownSpaceGroup`] if nothing matches;
    /// [`CrystError::InvalidSpaceGroupNumber`] for a number outside 1 to 230.
    pub fn from_symbol(symbol: &str) -> Result<Self, CrystError> {
        let symbol = symbol.trim();
        if let Ok(number) = symbol.parse::<i32>() {
            return Self::from_number(number);
        }
        match phasesmith_io::space_group_by_symbol(symbol) {
            Ok(info) => Self::from_info(info),
            Err(phasesmith_io::SpaceGroupLookupError::UnknownSymbol { .. }) => {
                Err(CrystError::UnknownSpaceGroup(symbol.to_owned()))
            }
            Err(error) => Err(CrystError::Backend(error.to_string())),
        }
    }

    /// Group from a Hall symbol of the table, e.g. "-F 4 2 3", "P 4 2".
    ///
    /// # Errors
    /// [`CrystError::UnknownSpaceGroup`] if the table has no such Hall symbol.
    pub fn from_hall_symbol(symbol: &str) -> Result<Self, CrystError> {
        match phasesmith_io::space_group_by_hall_symbol(symbol.trim()) {
            Ok(info) => Self::from_info(info),
            Err(phasesmith_io::SpaceGroupLookupError::UnknownSymbol { .. }) => {
                Err(CrystError::UnknownSpaceGroup(symbol.trim().to_owned()))
            }
            Err(error) => Err(CrystError::Backend(error.to_string())),
        }
    }

    /// Table setting whose operations are exactly `group` (e.g. the symmetry read from a CIF).
    ///
    /// The symbols the file gave (`hints`: Hall, Hermann-Mauguin or number) are tried first,
    /// then the whole table. `None` when the operations match no tabulated setting (unusual
    /// origin or axes).
    pub(crate) fn matching(group: &ps::SpaceGroup, hints: &[&str]) -> Option<Self> {
        let candidates = hints.iter().flat_map(|hint| {
            [Self::from_hall_symbol(hint), Self::from_symbol(hint)]
                .into_iter()
                .flatten()
        });
        let table = (1..=TABLE_SIZE).filter_map(|hall_number| {
            let entry = hall_symbol_entry(hall_number)?;
            Self::from_hall_symbol(&entry.hall_symbol.replace('=', "\"")).ok()
        });
        candidates
            .chain(table)
            .find(|candidate| candidate.group == *group)
    }

    fn from_info(info: phasesmith_io::SpaceGroupInfo) -> Result<Self, CrystError> {
        // PhaseSmith gives the symbol of the group type ("P 21/c" even for the "P 1 1 21/b"
        // setting): take the setting's own symbols from the table entry.
        let entry = table_entry(&info.hall_symbol).ok_or_else(|| {
            CrystError::Backend(format!(
                "no table entry for Hall symbol {}",
                info.hall_symbol
            ))
        })?;
        let standard = Setting::Standard.hall_number(info.number) == Some(entry.hall_number);
        let constraints =
            CellConstraints::from_metric(info.space_group.metric_constraints(), &info.hall_symbol)?;
        Ok(Self {
            number: info.number,
            hm_symbol: entry.hm_short.replace(['_', ' '], ""),
            full_symbol: entry.hm_full.replace('_', ""),
            hall_symbol: info.hall_symbol,
            setting: info.setting,
            standard,
            crystal_system: info.space_group.crystal_system().into(),
            constraints,
            group: info.space_group,
        })
    }

    /// International number, 1 to 230.
    #[must_use]
    pub fn number(&self) -> i32 {
        self.number
    }

    /// Short Hermann-Mauguin symbol without spaces, e.g. "Fm-3m", "P63/mmc", "Pbnm". For
    /// monoclinic groups it is the symbol of the type ("P21/c") whatever the setting; see
    /// [`Self::full_symbol`].
    #[must_use]
    pub fn hm_symbol(&self) -> &str {
        &self.hm_symbol
    }

    /// Full Hermann-Mauguin symbol of this setting, with spaces, e.g. "P 1 1 21/b",
    /// "F 41/d -3 2/m".
    #[must_use]
    pub fn full_symbol(&self) -> &str {
        &self.full_symbol
    }

    /// Whether this is the standard setting of its group (see [`Self::from_number`]).
    #[must_use]
    pub fn is_standard_setting(&self) -> bool {
        self.standard
    }

    /// Hall symbol, which defines the exact setting and origin, e.g. "-F 4 2 3".
    #[must_use]
    pub fn hall_symbol(&self) -> &str {
        &self.hall_symbol
    }

    /// Setting qualifier of the tables ("1", "2", "H", "R", "b1", "c1"…), empty when the group
    /// has a single setting.
    #[must_use]
    pub fn setting(&self) -> &str {
        &self.setting
    }

    /// Name for display that identifies the setting: the short symbol ("Fm-3m", "Pbnm"), with
    /// the origin choice or rhombohedral axes when there is a choice ("Fd-3m:2", "R-3m:R"), or
    /// the full symbol for a non-standard monoclinic setting ("P 1 1 21/b").
    #[must_use]
    pub fn name(&self) -> String {
        setting_name(
            &self.hm_symbol,
            &self.full_symbol,
            &self.setting,
            self.standard,
            self.crystal_system,
        )
    }

    /// Crystal system.
    #[must_use]
    pub fn crystal_system(&self) -> CrystalSystem {
        self.crystal_system
    }

    /// Constraints on the cell parameters: which ones are free, tied or fixed.
    #[must_use]
    pub fn constraints(&self) -> &CellConstraints {
        &self.constraints
    }

    /// Number of symmetry operations of the conventional cell (centring included).
    #[must_use]
    pub fn operation_count(&self) -> usize {
        self.group.operations().len()
    }

    /// Whether the reflection is systematically absent (lattice centring, screw axes, glide
    /// planes). Absences that depend on atomic positions are not included.
    ///
    /// # Errors
    /// [`CrystError::Backend`] on arithmetic overflow for absurdly large indices.
    pub fn is_absent(&self, hkl: Hkl) -> Result<bool, CrystError> {
        self.group
            .is_systematically_absent(hkl)
            .map_err(|error| CrystError::Backend(error.to_string()))
    }

    /// PhaseSmith's representation, for the reflection and structure-factor code.
    pub(crate) fn backend(&self) -> &ps::SpaceGroup {
        &self.group
    }
}

/// Number of entries of the space-group table (settings of the 230 groups).
pub(crate) const TABLE_SIZE: i32 = 530;

/// Short name of a setting: the short symbol, with ":1", ":2" or ":R" for an origin choice or
/// rhombohedral axes, and the full symbol for a monoclinic group outside its standard setting
/// (where the short symbol does not tell the unique axis).
pub(crate) fn setting_name(
    hm_short: &str,
    full_symbol: &str,
    setting: &str,
    standard: bool,
    system: CrystalSystem,
) -> String {
    match setting {
        "1" | "2" | "R" => format!("{hm_short}:{setting}"),
        _ if !standard && system == CrystalSystem::Monoclinic => full_symbol.to_owned(),
        _ => hm_short.to_owned(),
    }
}

/// Table entry of a Hall symbol as PhaseSmith spells it (`"` where the table has `=`).
fn table_entry(hall_symbol: &str) -> Option<HallSymbolEntry> {
    (1..=TABLE_SIZE)
        .filter_map(hall_symbol_entry)
        .find(|entry| entry.hall_symbol.replace('=', "\"") == hall_symbol)
}

impl fmt::Display for SpaceGroup {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} (No. {})", self.name(), self.number)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn symbols_resolve_to_the_right_group() {
        let cases = [
            ("F m -3 m", 225),
            ("Fm-3m", 225),
            ("225", 225),
            ("-F 4 2 3", 225),
            ("P 63/m m c", 194),
            ("P63/mmc", 194),
            ("P 1 21/c 1", 14),
            ("P21/c", 14),
            ("P 21/c", 14),
            ("Pnma", 62),
            ("Ia-3d", 230),
            ("R -3 m", 166),
            ("R-3m:H", 166),
            ("R-3m:R", 166),
            ("I 41/a m d", 141),
            ("C 2/m", 12),
            ("P 1", 1),
            ("  Fd-3m:2 ", 227),
        ];
        for (symbol, number) in cases {
            let group = SpaceGroup::from_symbol(symbol).unwrap();
            assert_eq!(group.number(), number, "{symbol}");
        }
    }

    #[test]
    fn settings_are_distinguished() {
        let origin_1 = SpaceGroup::from_symbol("Fd-3m:1").unwrap();
        let origin_2 = SpaceGroup::from_symbol("Fd-3m:2").unwrap();
        assert_ne!(origin_1.hall_symbol(), origin_2.hall_symbol());
        assert_eq!(origin_1.name(), "Fd-3m:1");
        assert_eq!(origin_2.name(), "Fd-3m:2");
        assert!(origin_2.is_standard_setting());
        assert_eq!(origin_2.full_symbol(), "F 41/d -3 2/m");

        let hexagonal_axes = SpaceGroup::from_symbol("R-3m").unwrap();
        let rhombohedral_axes = SpaceGroup::from_symbol("R-3m:R").unwrap();
        assert_eq!(hexagonal_axes.setting(), "H");
        assert_eq!(rhombohedral_axes.setting(), "R");
        assert_eq!(hexagonal_axes.operation_count(), 36); // 12 rotations × 3 centring vectors
        assert_eq!(rhombohedral_axes.operation_count(), 12);
        assert_eq!(hexagonal_axes.crystal_system(), CrystalSystem::Trigonal);
        assert_eq!(hexagonal_axes.name(), "R-3m");
        assert_eq!(rhombohedral_axes.name(), "R-3m:R");

        let unique_c = SpaceGroup::from_symbol("P 1 1 21/b").unwrap();
        assert_eq!(unique_c.number(), 14);
        assert!(!unique_c.is_standard_setting());
        assert_eq!(unique_c.hm_symbol(), "P21/c");
        assert_eq!(unique_c.name(), "P 1 1 21/b");
        assert_eq!(SpaceGroup::from_symbol("P21/c").unwrap().name(), "P21/c");

        let pbnm = SpaceGroup::from_symbol("Pbnm").unwrap();
        assert_eq!((pbnm.number(), pbnm.name().as_str()), (62, "Pbnm"));
        assert!(!pbnm.is_standard_setting());
    }

    #[test]
    fn standard_settings_by_number() {
        let gold = SpaceGroup::from_number(225).unwrap();
        assert_eq!(gold.hm_symbol(), "Fm-3m");
        assert_eq!(gold.crystal_system(), CrystalSystem::Cubic);
        assert_eq!(gold.operation_count(), 192);
        assert_eq!(gold.to_string(), "Fm-3m (No. 225)");
        assert_eq!(gold.full_symbol(), "F 4/m -3 2/m");
        assert_eq!(
            SpaceGroup::from_number(194).unwrap().crystal_system(),
            CrystalSystem::Hexagonal
        );
        assert_eq!(
            SpaceGroup::from_number(14).unwrap().crystal_system(),
            CrystalSystem::Monoclinic
        );
        // Every number resolves.
        for number in 1..=230 {
            assert_eq!(SpaceGroup::from_number(number).unwrap().number(), number);
        }
    }

    #[test]
    fn bad_input_is_reported() {
        assert_eq!(
            SpaceGroup::from_number(0),
            Err(CrystError::InvalidSpaceGroupNumber(0))
        );
        assert_eq!(
            SpaceGroup::from_symbol("231"),
            Err(CrystError::InvalidSpaceGroupNumber(231))
        );
        assert_eq!(
            SpaceGroup::from_symbol("Xyz"),
            Err(CrystError::UnknownSpaceGroup("Xyz".to_owned()))
        );
        assert!(SpaceGroup::from_symbol("").is_err());
        assert_eq!(
            SpaceGroup::from_hall_symbol("Fm-3m"),
            Err(CrystError::UnknownSpaceGroup("Fm-3m".to_owned()))
        );
    }

    #[test]
    fn hermann_mauguin_reading_wins_over_hall() {
        assert_eq!(SpaceGroup::from_symbol("P 4 2").unwrap().number(), 77);
        assert_eq!(SpaceGroup::from_hall_symbol("P 4 2").unwrap().number(), 89);
    }

    fn absences(symbol: &str, cases: &[(Hkl, bool)]) {
        let group = SpaceGroup::from_symbol(symbol).unwrap();
        for &(hkl, absent) in cases {
            assert_eq!(group.is_absent(hkl).unwrap(), absent, "{symbol} {hkl:?}");
        }
    }

    #[test]
    fn systematic_absences() {
        // F centring: h, k, l all even or all odd.
        absences(
            "Fm-3m",
            &[
                ([1, 0, 0], true),
                ([1, 1, 0], true),
                ([2, 1, 0], true),
                ([1, 1, 1], false),
                ([2, 0, 0], false),
                ([2, 2, 0], false),
            ],
        );
        // 63 screw axis along c: 00l with l odd; c glide: hh(-2h)l with l odd.
        absences(
            "P63/mmc",
            &[
                ([0, 0, 1], true),
                ([0, 0, 3], true),
                ([0, 0, 2], false),
                ([1, 0, 0], false),
                ([1, 0, 1], false),
                ([1, 1, 1], true),
                ([1, 1, 2], false),
            ],
        );
        // 21 along b: 0k0 with k odd; c glide ⊥ b: h0l with l odd.
        absences(
            "P21/c",
            &[
                ([0, 1, 0], true),
                ([0, 2, 0], false),
                ([1, 0, 1], true),
                ([1, 0, 2], false),
                ([1, 1, 1], false),
            ],
        );
        // Ia-3d: hkl h+k+l=2n; 0kl k,l=2n; hhl 2h+l=4n; h00 h=4n.
        absences(
            "Ia-3d",
            &[
                ([2, 1, 1], false),
                ([2, 2, 0], false),
                ([3, 1, 0], true),
                ([2, 0, 0], true),
                ([4, 0, 0], false),
                ([3, 2, 1], false),
                ([1, 1, 0], true),
            ],
        );
    }
}
