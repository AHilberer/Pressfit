//! Crystal lists in TOML: the built-in database (`data/crystals.toml`) and user files.
//!
//! ```toml
//! [[crystal]]
//! name = "Re"
//! category = "pressure standard"        # optional
//! formula = "Re"                        # optional
//! space_group = "P63/mmc"               # number, symbol or Hall symbol
//! cell = { a = 2.761, c = 4.458 }       # free parameters; the others follow the symmetry
//! atoms = [{ label = "Re1", species = "Re", xyz = [0.3333, 0.6667, 0.25] }]
//! reference = "ambient; ICDD 05-0702"   # optional
//! ```
//!
//! Atoms also accept `occupancy` (default 1) and `b_iso` or `u_iso` (Å², default 0).

use serde::Deserialize;

use crate::cell::UnitCell;
use crate::crystal::Crystal;
use crate::error::CrystError;
use crate::intensity::AtomSite;
use crate::space_group::SpaceGroup;

const BUILTIN: &str = include_str!("../../../data/crystals.toml");

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct File {
    #[serde(default)]
    crystal: Vec<Entry>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Entry {
    name: String,
    space_group: GroupId,
    cell: CellEntry,
    #[serde(default)]
    atoms: Vec<AtomEntry>,
    formula: Option<String>,
    category: Option<String>,
    reference: Option<String>,
}

#[derive(Deserialize)]
#[serde(untagged)]
enum GroupId {
    Number(i32),
    Symbol(String),
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct CellEntry {
    a: f64,
    b: Option<f64>,
    c: Option<f64>,
    alpha: Option<f64>,
    beta: Option<f64>,
    gamma: Option<f64>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct AtomEntry {
    label: String,
    species: String,
    xyz: [f64; 3],
    occupancy: Option<f64>,
    b_iso: Option<f64>,
    u_iso: Option<f64>,
}

/// The crystals shipped with Pressfit: pressure standards, pressure media and calibrants.
///
/// # Errors
/// [`CrystError::Database`] if the built-in file is malformed (checked by the tests).
pub fn builtin_crystals() -> Result<Vec<Crystal>, CrystError> {
    parse_crystal_list(BUILTIN)
}

/// Crystals of a TOML list (format in the module documentation).
///
/// # Errors
/// [`CrystError::Database`] naming the entry at fault.
pub fn parse_crystal_list(text: &str) -> Result<Vec<Crystal>, CrystError> {
    let file: File =
        toml::from_str(text).map_err(|error| CrystError::Database(error.to_string()))?;
    file.crystal
        .into_iter()
        .map(|entry| {
            let name = entry.name.clone();
            convert(entry).map_err(|error| CrystError::Database(format!("{name}: {error}")))
        })
        .collect()
}

fn convert(entry: Entry) -> Result<Crystal, CrystError> {
    let group = match &entry.space_group {
        GroupId::Number(number) => SpaceGroup::from_number(*number)?,
        GroupId::Symbol(symbol) => SpaceGroup::from_symbol(symbol)?,
    };
    // Unspecified parameters: lengths equal to a, right angles; the constraints of the group
    // then fix what remains (γ = 120° for a hexagonal cell, b and c tied to a…).
    let cell = &entry.cell;
    let rough = UnitCell::new(
        cell.a,
        cell.b.unwrap_or(cell.a),
        cell.c.unwrap_or(cell.a),
        cell.alpha.unwrap_or(90.0),
        cell.beta.unwrap_or(90.0),
        cell.gamma.unwrap_or(90.0),
    )?;
    let cell = group.constraints().apply(&rough)?;
    let mut sites = Vec::with_capacity(entry.atoms.len());
    for atom in entry.atoms {
        let mut site = AtomSite::new(&atom.label, &atom.species, atom.xyz)
            .with_occupancy(atom.occupancy.unwrap_or(1.0));
        site = match (atom.b_iso, atom.u_iso) {
            (Some(_), Some(_)) => {
                return Err(CrystError::InvalidSite {
                    label: atom.label,
                    message: "give b_iso or u_iso, not both".to_owned(),
                });
            }
            (Some(b_iso), None) => site.with_b_iso(b_iso),
            (None, Some(u_iso)) => site.with_u_iso(u_iso),
            (None, None) => site,
        };
        sites.push(site);
    }
    let mut crystal = Crystal::new(&entry.name, group, cell, sites)?;
    crystal.formula = entry.formula;
    crystal.category = entry.category;
    crystal.reference = entry.reference;
    // Check the atoms now rather than when the pattern is drawn.
    if !crystal.sites().is_empty() {
        crystal.intensity_calculator()?;
    }
    Ok(crystal)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reflections::{ReflectionLine, ReflectionRange};
    use approx::assert_relative_eq;

    fn find<'a>(crystals: &'a [Crystal], name: &str) -> &'a Crystal {
        crystals.iter().find(|c| c.name == name).unwrap()
    }

    #[test]
    fn builtin_database_loads() {
        let crystals = builtin_crystals().unwrap();
        assert!(crystals.len() >= 15);
        let mut names: Vec<&str> = crystals.iter().map(|c| c.name.as_str()).collect();
        names.sort_unstable();
        names.dedup();
        assert_eq!(names.len(), crystals.len(), "duplicate names");
        for crystal in &crystals {
            assert!(crystal.category.is_some(), "{}", crystal.name);
            assert!(crystal.reference.is_some(), "{}", crystal.name);
            assert!(!crystal.sites().is_empty(), "{}", crystal.name);
            let calculator = crystal.intensity_calculator().unwrap();
            assert!(
                calculator.warnings().is_empty(),
                "{}: {:?}",
                crystal.name,
                calculator.warnings()
            );
        }
    }

    #[test]
    fn builtin_cells_follow_the_symmetry() {
        let crystals = builtin_crystals().unwrap();
        let re = find(&crystals, "Re");
        assert_eq!(
            re.cell().parameters(),
            [2.761, 2.761, 4.458, 90.0, 90.0, 120.0]
        );
        let gold = find(&crystals, "Au");
        assert_eq!(
            gold.cell().parameters(),
            [4.0782, 4.0782, 4.0782, 90.0, 90.0, 90.0]
        );
        assert_relative_eq!(
            find(&crystals, "Ne").cell().volume() / 4.0,
            22.234,
            epsilon = 1e-3
        );
    }

    #[test]
    fn calibrant_lines_are_right() {
        let crystals = builtin_crystals().unwrap();
        let labels = |name: &str, count: usize| -> Vec<String> {
            let crystal = find(&crystals, name);
            crystal
                .reflection_generator()
                .unwrap()
                .generate(
                    crystal.cell(),
                    ReflectionRange::DSpacing {
                        min: 0.5,
                        max: 20.0,
                    },
                )
                .unwrap()
                .iter()
                .take(count)
                .map(ReflectionLine::label)
                .collect()
        };
        // Si (diamond): 200 and 222 forbidden by the structure (d glide + 8a site); 222 is not
        // a systematic absence of Fd-3m, so it is listed and must have zero intensity.
        assert_eq!(labels("Si", 4), ["111", "220", "311", "222"]);
        assert_eq!(labels("LaB6", 4), ["100", "110", "111", "200"]);
        assert_eq!(labels("CeO2", 4), ["111", "200", "220", "311"]);

        let si = find(&crystals, "Si");
        let f2 = si
            .intensity_calculator()
            .unwrap()
            .structure_factors_squared(si.cell(), &[[2, 2, 2], [1, 1, 1]])
            .unwrap();
        assert!(f2[0] < 1e-12 * f2[1]);
    }

    #[test]
    fn user_lists_are_checked() {
        let text = r#"
            [[crystal]]
            name = "mono"
            space_group = 14
            cell = { a = 5.1, b = 6.2, c = 7.3, beta = 103.5 }
            atoms = [{ label = "Fe1", species = "Fe", xyz = [0.1, 0.2, 0.3], occupancy = 0.5, u_iso = 0.01 }]
        "#;
        let crystals = parse_crystal_list(text).unwrap();
        assert_eq!(
            crystals[0].cell().parameters(),
            [5.1, 6.2, 7.3, 90.0, 103.5, 90.0]
        );
        assert_eq!(crystals[0].sites()[0].occupancy, 0.5);

        let bad_group = "[[crystal]]\nname = \"x\"\nspace_group = \"Xyz\"\ncell = { a = 4 }\n";
        let error = parse_crystal_list(bad_group).unwrap_err().to_string();
        assert!(error.contains("x:") && error.contains("Xyz"), "{error}");
        let typo = "[[crystal]]\nname = \"x\"\nspace_group = 225\ncell = { a = 4, bb = 3 }\n";
        assert!(matches!(
            parse_crystal_list(typo),
            Err(CrystError::Database(_))
        ));
        let both = "[[crystal]]\nname = \"x\"\nspace_group = 225\ncell = { a = 4 }\n\
                    atoms = [{ label = \"A\", species = \"Au\", xyz = [0,0,0], b_iso = 1, u_iso = 0.1 }]\n";
        assert!(matches!(
            parse_crystal_list(both),
            Err(CrystError::Database(_))
        ));
    }
}
