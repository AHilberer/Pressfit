//! CIF import (through `phasesmith-io`) and export.
//!
//! Import is permissive: recoverable problems of the file (missing occupancy, rounded special
//! positions, conflicting symmetry records…) become warnings to show to the user, not errors.

use std::fmt::Write as _;
use std::path::Path;

use phasesmith_crystallography::symmetry::{Rational, SymmetryOperation};
use phasesmith_io::{CifDiagnostic, CifDiagnosticSeverity, CifReadLimits, CifStructure};

use crate::cell::UnitCell;
use crate::crystal::Crystal;
use crate::error::CrystError;
use crate::intensity::AtomSite;
use crate::space_group::SpaceGroup;

/// Result of a CIF import.
#[derive(Debug, Clone, PartialEq)]
pub struct CifImport {
    /// The crystal of the selected data block.
    pub crystal: Crystal,
    /// Problems found and corrected while reading, for the user.
    pub warnings: Vec<String>,
    /// Name of the data block read (without `data_`).
    pub block: String,
    /// All data blocks of the file, so that another one can be chosen.
    pub blocks: Vec<String>,
}

/// Read a CIF file. Without `block`, the first block holding a structure is read.
///
/// # Errors
/// [`CrystError::Io`] if the file cannot be read; [`CrystError::Cif`] if it holds no usable
/// structure.
pub fn read_cif(path: &Path, block: Option<&str>) -> Result<CifImport, CrystError> {
    let text = std::fs::read_to_string(path)
        .map_err(|error| CrystError::Io(format!("{}: {error}", path.display())))?;
    let mut import = parse_cif(&text, block)?;
    if import.crystal.reference.is_none() {
        import.crystal.reference = path
            .file_name()
            .map(|name| name.to_string_lossy().into_owned());
    }
    Ok(import)
}

/// Read CIF text. Without `block`, the first block holding a structure is read.
///
/// # Errors
/// [`CrystError::Cif`] if the text holds no usable structure.
pub fn parse_cif(text: &str, block: Option<&str>) -> Result<CifImport, CrystError> {
    let result = phasesmith_io::parse_cif_text(text, block, false, CifReadLimits::default())
        .map_err(|error| CrystError::Cif(error.to_string()))?;
    let mut warnings: Vec<String> = result.diagnostics.iter().map(describe).collect();
    let crystal = convert(result.structure, &mut warnings)?;
    Ok(CifImport {
        crystal,
        warnings,
        block: result.selected_block,
        blocks: result.available_blocks,
    })
}

fn describe(diagnostic: &CifDiagnostic) -> String {
    let severity = match diagnostic.severity {
        CifDiagnosticSeverity::Warning => "",
        CifDiagnosticSeverity::Error => "error: ",
    };
    match (&diagnostic.tag, diagnostic.row) {
        (Some(tag), Some(row)) => {
            format!("{severity}{} ({tag}, row {})", diagnostic.message, row + 1)
        }
        (Some(tag), None) => format!("{severity}{} ({tag})", diagnostic.message),
        _ => format!("{severity}{}", diagnostic.message),
    }
}

fn convert(structure: CifStructure, warnings: &mut Vec<String>) -> Result<Crystal, CrystError> {
    let hints: Vec<&str> = ["space_group_hall", "space_group_hm", "space_group_number"]
        .iter()
        .filter_map(|key| structure.metadata.get(*key).map(String::as_str))
        .collect();
    let group = SpaceGroup::matching(&structure.space_group, &hints).ok_or_else(|| {
        CrystError::Cif("the symmetry operations match no tabulated space-group setting".to_owned())
    })?;
    let cell = structure.cell;
    let cell = UnitCell::new(
        cell.a_angstrom,
        cell.b_angstrom,
        cell.c_angstrom,
        cell.alpha_deg,
        cell.beta_deg,
        cell.gamma_deg,
    )?;
    let sites = structure
        .sites
        .into_iter()
        .map(|site| {
            let species = if site.type_symbol.trim().is_empty() {
                site.element_symbol
            } else {
                site.type_symbol
            };
            AtomSite {
                label: site.source_label,
                species,
                position: site.fractional_xyz,
                occupancy: site.occupancy,
                u_iso: site.u_iso_angstrom2.unwrap_or(0.0),
                u_aniso: site.anisotropic_displacement.map(|u| u.u_cif_angstrom2),
            }
        })
        .collect::<Vec<_>>();
    if sites.is_empty() {
        warnings.push("no atoms: line positions only, no intensities".to_owned());
    }
    let name = if structure.name.trim().is_empty() {
        structure.structure_id
    } else {
        structure.name
    };
    let mut crystal = Crystal::new(name.trim(), group, cell, sites)?;
    crystal.formula = structure
        .metadata
        .get("chemical_formula_sum")
        .or_else(|| structure.metadata.get("chemical_formula_structural"))
        .map(|formula| formula.trim().to_owned());
    Ok(crystal)
}

/// CIF text of a crystal. The symmetry operations are written out, so that any reader gets the
/// exact setting.
#[must_use]
pub fn write_cif(crystal: &Crystal) -> String {
    let mut text = String::new();
    let block: String = crystal
        .name
        .chars()
        .map(|c| if c.is_ascii_alphanumeric() { c } else { '_' })
        .collect();
    let group = crystal.group();
    let [a, b, c, alpha, beta, gamma] = crystal.cell().parameters();
    let _ = writeln!(text, "# Written by Pressfit {}", env!("CARGO_PKG_VERSION"));
    let _ = writeln!(
        text,
        "data_{}",
        if block.is_empty() { "crystal" } else { &block }
    );
    let _ = writeln!(text, "_chemical_name_common {}", quoted(&crystal.name));
    if let Some(formula) = &crystal.formula {
        let _ = writeln!(text, "_chemical_formula_sum {}", quoted(formula));
    }
    for (tag, value) in [
        ("_cell_length_a", a),
        ("_cell_length_b", b),
        ("_cell_length_c", c),
        ("_cell_angle_alpha", alpha),
        ("_cell_angle_beta", beta),
        ("_cell_angle_gamma", gamma),
    ] {
        let _ = writeln!(text, "{tag} {value}");
    }
    let _ = writeln!(text, "_cell_volume {:.4}", crystal.cell().volume());
    let _ = writeln!(text, "_space_group_IT_number {}", group.number());
    let _ = writeln!(
        text,
        "_space_group_name_H-M_alt {}",
        quoted(group.full_symbol())
    );
    let _ = writeln!(
        text,
        "_space_group_name_Hall {}",
        quoted(group.hall_symbol())
    );
    let _ = writeln!(text, "\nloop_\n_space_group_symop_operation_xyz");
    for operation in group.backend().operations() {
        let _ = writeln!(text, "'{}'", operation_xyz(*operation));
    }
    if !crystal.sites().is_empty() {
        let _ = writeln!(
            text,
            "\nloop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
             _atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n\
             _atom_site_U_iso_or_equiv"
        );
        for site in crystal.sites() {
            let [x, y, z] = site.position;
            let _ = writeln!(
                text,
                "{} {} {x} {y} {z} {} {}",
                quoted(&site.label),
                quoted(&site.species),
                site.occupancy,
                site.u_iso
            );
        }
        let anisotropic: Vec<&AtomSite> = crystal
            .sites()
            .iter()
            .filter(|site| site.u_aniso.is_some())
            .collect();
        if !anisotropic.is_empty() {
            let _ = writeln!(
                text,
                "\nloop_\n_atom_site_aniso_label\n_atom_site_aniso_U_11\n_atom_site_aniso_U_22\n\
                 _atom_site_aniso_U_33\n_atom_site_aniso_U_23\n_atom_site_aniso_U_13\n\
                 _atom_site_aniso_U_12"
            );
            for site in anisotropic {
                let [u11, u22, u33, u23, u13, u12] = site.u_aniso.unwrap_or_default();
                let _ = writeln!(
                    text,
                    "{} {u11} {u22} {u33} {u23} {u13} {u12}",
                    quoted(&site.label)
                );
            }
        }
    }
    text
}

/// CIF value, quoted when it holds spaces or starts like a CIF keyword.
fn quoted(value: &str) -> String {
    let plain = !value.is_empty()
        && !value.contains(char::is_whitespace)
        && !value.starts_with(['_', '#', '$', '\'', '"', '[', ']', ';'])
        && !value.to_ascii_lowercase().starts_with("data_");
    if plain {
        value.to_owned()
    } else if value.contains('\'') {
        format!("\"{value}\"")
    } else {
        format!("'{value}'")
    }
}

/// Operation as "x+1/2,-y,z".
fn operation_xyz(operation: SymmetryOperation) -> String {
    let rotation = operation.rotation();
    let translation = operation.translation();
    (0..3)
        .map(|row| {
            let mut term = String::new();
            for (column, axis) in ["x", "y", "z"].iter().enumerate() {
                match rotation[row][column] {
                    0 => {}
                    1 => term.push_str(if term.is_empty() { "" } else { "+" }),
                    -1 => term.push('-'),
                    k if k > 0 => {
                        let _ = write!(term, "{}{k}*", if term.is_empty() { "" } else { "+" });
                    }
                    k => {
                        let _ = write!(term, "{k}*");
                    }
                }
                if rotation[row][column] != 0 {
                    term.push_str(axis);
                }
            }
            push_fraction(&mut term, translation[row]);
            term
        })
        .collect::<Vec<_>>()
        .join(",")
}

fn push_fraction(term: &mut String, fraction: Rational) {
    let (numerator, denominator) = (fraction.numerator(), fraction.denominator());
    if numerator == 0 {
        return;
    }
    let sign = if numerator < 0 { "-" } else { "+" };
    if denominator == 1 {
        let _ = write!(term, "{sign}{}", numerator.abs());
    } else {
        let _ = write!(term, "{sign}{}/{denominator}", numerator.abs());
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reflections::ReflectionRange;
    use approx::assert_relative_eq;

    fn corpus(name: &str) -> std::path::PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../tests/data/cif")
            .join(name)
    }

    #[test]
    fn reads_the_gold_cif_of_the_corpus() {
        let import = read_cif(&corpus("Au.cif"), None).unwrap();
        let gold = &import.crystal;
        assert_eq!(gold.name, "Au");
        assert_eq!(import.block, "Au");
        assert_eq!(gold.group().number(), 225);
        assert_eq!(gold.group().name(), "Fm-3m");
        assert_eq!(
            gold.cell().parameters(),
            [4.0782, 4.0782, 4.0782, 90.0, 90.0, 90.0]
        );
        assert_eq!(gold.sites().len(), 1);
        assert_eq!(gold.sites()[0].species, "Au");
        assert_eq!(gold.reference.as_deref(), Some("Au.cif"));
    }

    const QUARTZ_LIKE: &str = "data_test
_chemical_formula_sum 'Si O2'
_cell_length_a 4.9134(2)
_cell_length_b 4.9134(2)
_cell_length_c 5.4052(3)
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 120
_symmetry_space_group_name_H-M 'P 32 2 1'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_B_iso_or_equiv
Si1 Si4+ 0.4697 0 0.3333 0.5
O1 O2- 0.4135 0.2669 0.2191 0.8
";

    #[test]
    fn reads_uncertainties_ions_and_b_values() {
        let import = parse_cif(QUARTZ_LIKE, None).unwrap();
        let quartz = &import.crystal;
        assert_eq!(quartz.group().number(), 154);
        assert_eq!(
            quartz.cell().parameters(),
            [4.9134, 4.9134, 5.4052, 90.0, 90.0, 120.0]
        );
        assert_eq!(quartz.formula.as_deref(), Some("Si O2"));
        assert_eq!(quartz.sites()[1].species, "O2-");
        assert_relative_eq!(
            quartz.sites()[1].u_iso,
            0.8 / (8.0 * std::f64::consts::PI.powi(2)),
            max_relative = 1e-12
        );
        // Intensities can be computed straight away.
        let lines = quartz
            .reflection_generator()
            .unwrap()
            .generate(
                quartz.cell(),
                ReflectionRange::DSpacing {
                    min: 2.0,
                    max: 10.0,
                },
            )
            .unwrap();
        let intensities = quartz
            .intensity_calculator()
            .unwrap()
            .line_intensities(quartz.cell(), &lines, Some(1.5406), Default::default())
            .unwrap();
        // α-quartz: 101 is the strongest line, 100 (d = 4.26 Å) about a fifth of it.
        let strongest = intensities.iter().copied().fold(0.0, f64::max);
        let index_101 = lines
            .iter()
            .position(|l| l.label().starts_with("101"))
            .unwrap();
        assert_relative_eq!(intensities[index_101], strongest);
    }

    #[test]
    fn symmetry_from_operations_finds_the_setting() {
        // Only operations, no symbol: P 1 1 21/b written as xyz triplets.
        let text = "data_mono
_cell_length_a 5.1
_cell_length_b 6.2
_cell_length_c 7.3
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 103.5
loop_
_symmetry_equiv_pos_as_xyz
'x,y,z'
'-x,-y+1/2,z+1/2'
'-x,-y,-z'
'x,y+1/2,-z+1/2'
";
        let import = parse_cif(text, None).unwrap();
        let group = import.crystal.group();
        assert_eq!(group.number(), 14);
        assert_eq!(group.name(), "P 1 1 21/b");
        assert!(import.warnings.iter().any(|w| w.contains("no atoms")));
    }

    #[test]
    fn export_round_trip() {
        let mut original = parse_cif(QUARTZ_LIKE, None).unwrap().crystal;
        original.name = "alpha quartz".to_owned();
        original.sites_mut()[0].occupancy = 0.97;
        let text = write_cif(&original);
        let reread = parse_cif(&text, None).unwrap();
        let crystal = reread.crystal;
        assert_eq!(crystal.name, "alpha quartz");
        assert_eq!(
            crystal.group().hall_symbol(),
            original.group().hall_symbol()
        );
        assert_eq!(crystal.cell(), original.cell());
        assert_eq!(crystal.sites(), original.sites());
        assert_eq!(crystal.formula, original.formula);
    }

    #[test]
    fn export_round_trip_for_every_setting_kind() {
        for symbol in [
            "Fd-3m:1",
            "Fd-3m:2",
            "R-3m:R",
            "R-3m",
            "Pbnm",
            "P 1 1 21/b",
            "Ia-3d",
        ] {
            let group = SpaceGroup::from_symbol(symbol).unwrap();
            let free = group.constraints().free_parameters();
            let orthogonal = UnitCell::new(5.0, 6.0, 7.0, 90.0, 90.0, 90.0).unwrap();
            let mut cell = group.constraints().apply(&orthogonal).unwrap();
            for parameter in free {
                if parameter.is_length() {
                    continue;
                }
                cell = group.constraints().set(&cell, parameter, 75.0).unwrap();
            }
            let crystal = Crystal::new(
                "x",
                group.clone(),
                cell,
                vec![AtomSite::new("A1", "Fe", [0.1, 0.2, 0.3])],
            )
            .unwrap();
            let reread = parse_cif(&write_cif(&crystal), None).unwrap().crystal;
            assert_eq!(reread.group(), &group, "{symbol}");
            assert_eq!(reread.cell(), crystal.cell(), "{symbol}");
        }
    }

    #[test]
    fn operations_are_written_like_cif() {
        let group = SpaceGroup::from_symbol("P21/c").unwrap();
        let mut written: Vec<String> = group
            .backend()
            .operations()
            .iter()
            .map(|operation| operation_xyz(*operation))
            .collect();
        written.sort();
        assert_eq!(
            written,
            ["-x,-y,-z", "-x,y+1/2,-z+1/2", "x,-y+1/2,z+1/2", "x,y,z"]
        );
    }

    #[test]
    fn garbage_is_an_error() {
        assert!(matches!(
            parse_cif("not a cif", None),
            Err(CrystError::Cif(_))
        ));
        assert!(matches!(
            read_cif(Path::new("/nonexistent/file.cif"), None),
            Err(CrystError::Io(_))
        ));
    }
}
