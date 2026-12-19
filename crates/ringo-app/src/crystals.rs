//! Crystals of the session: their lines on the plot, the library of built-in crystals, the
//! manual cell adjustment and the structure editor.
//!
//! The science (reflections, intensities, cell constraints, line dragging) lives in
//! `ringo-cryst`; this module keeps the interface state and caches the line lists so that
//! the plot follows a cell change without recomputing anything else.

use eframe::egui::{self, Color32, RichText};

use crate::space_group_browser::{BrowserAction, SpaceGroupBrowser};
use ringo_cryst::{
    AtomSite, CellParameter, CrystError, Crystal, Hkl, IntensityCalculator, IntensityOptions,
    ParameterRule, ReflectionGenerator, ReflectionRange, SpaceGroup, UnitCell,
};

/// Colours of the crystals, in order of addition. Their hues avoid the first colours of the
/// profile palette (blue, red, green, orange), so that lines and profiles are told apart.
pub const CRYSTAL_PALETTE: [Color32; 8] = [
    Color32::from_rgb(0x8e, 0x44, 0xad),
    Color32::from_rgb(0xd8, 0x1b, 0x60),
    Color32::from_rgb(0x00, 0x89, 0x7b),
    Color32::from_rgb(0x9e, 0x9d, 0x24),
    Color32::from_rgb(0x39, 0x49, 0xab),
    Color32::from_rgb(0xbf, 0x36, 0x0c),
    Color32::from_rgb(0x00, 0xac, 0xc1),
    Color32::from_rgb(0x6d, 0x4c, 0x41),
];

/// Relative step of the keyboard and mouse-wheel adjustment of the cell (fine; ×10 with Shift).
pub const FINE_STEP: f64 = 1e-4;
/// Factor between the fine and the coarse step.
pub const COARSE_FACTOR: f64 = 10.0;

/// One line of a crystal, ready to draw.
#[derive(Debug, Clone, PartialEq)]
pub struct CrystalLine {
    /// d-spacing (Å).
    pub d_spacing: f64,
    /// Label, e.g. "111" or "511 + 333".
    pub label: String,
    /// Indices of the first family of the line (the one dragged).
    pub hkl: Hkl,
    /// Relative intensity 0–100, `None` for a crystal without atoms.
    pub intensity: Option<f64>,
}

/// What the cached line list was computed for.
#[derive(Debug, Clone, Copy, PartialEq)]
struct LinesKey {
    cell: [f64; 6],
    d_min: f64,
    d_max: f64,
    wavelength: Option<f64>,
    options: IntensityOptions,
}

/// A crystal in the session list.
pub struct SessionCrystal {
    pub crystal: Crystal,
    /// Cell of the CIF or of the database, to come back to.
    pub reference: UnitCell,
    /// Last refined cell applied to the crystal.
    pub last_refined: Option<UnitCell>,
    pub color: Color32,
    pub visible: bool,
    /// Parameter moved alone when a line is dragged with Shift held.
    pub drag_parameter: Option<CellParameter>,
    /// Labels of the lines left out of the fits (unticked in the fit table).
    pub excluded: std::collections::HashSet<String>,
    generator: ReflectionGenerator,
    intensities: Option<IntensityCalculator>,
    /// Why the intensities are unavailable, if they are.
    pub intensity_problem: Option<String>,
    lines: Vec<CrystalLine>,
    key: Option<LinesKey>,
    /// Why the last line list failed, if it did.
    pub line_problem: Option<String>,
}

impl SessionCrystal {
    /// Adds a crystal to the session.
    pub fn new(crystal: Crystal, color: Color32) -> Result<Self, CrystError> {
        let generator = crystal.reflection_generator()?;
        let mut session = Self {
            reference: *crystal.cell(),
            crystal,
            last_refined: None,
            color,
            visible: true,
            drag_parameter: None,
            excluded: std::collections::HashSet::new(),
            generator,
            intensities: None,
            intensity_problem: None,
            lines: Vec::new(),
            key: None,
            line_problem: None,
        };
        session.prepare_intensities();
        session.check_drag_parameter();
        Ok(session)
    }

    /// Keeps the Shift-drag parameter if it is still free, else takes the last free length
    /// (c of a hexagonal or tetragonal cell, a of a cubic one).
    fn check_drag_parameter(&mut self) {
        let free = self.crystal.group().constraints().free_parameters();
        if !self.drag_parameter.is_some_and(|p| free.contains(&p)) {
            self.drag_parameter = free.iter().copied().rfind(|p| p.is_length());
        }
    }

    fn prepare_intensities(&mut self) {
        (self.intensities, self.intensity_problem) = if self.crystal.sites().is_empty() {
            (None, Some("no atoms: line positions only".to_owned()))
        } else {
            match self.crystal.intensity_calculator() {
                Ok(calculator) => {
                    let warning = (!calculator.warnings().is_empty())
                        .then(|| calculator.warnings().join("; "));
                    (Some(calculator), warning)
                }
                Err(error) => (None, Some(error.to_string())),
            }
        };
        self.key = None;
    }

    /// To call after the space group or the atoms were edited.
    pub fn rebuild(&mut self) -> Result<(), CrystError> {
        self.generator = self.crystal.reflection_generator()?;
        self.prepare_intensities();
        self.check_drag_parameter();
        Ok(())
    }

    /// Replaces the cell (it must have the symmetry of the group).
    pub fn set_cell(&mut self, cell: UnitCell) -> Result<(), CrystError> {
        self.crystal.set_cell(cell)
    }

    /// Changes the space group, keeping the cell made to obey it. The reference and last
    /// refined cells had the symmetry of the former group: the reference becomes the new cell
    /// and the last refined cell is forgotten, so that both buttons give a valid cell.
    pub fn change_group(&mut self, group: SpaceGroup) -> Result<(), CrystError> {
        change_group(&mut self.crystal, group)?;
        self.reference = *self.crystal.cell();
        self.last_refined = None;
        // A failure here would come from the backend; keep the previous generator then.
        let _ = self.rebuild();
        Ok(())
    }

    /// V / V0, V0 being the volume of the reference cell.
    pub fn compression(&self) -> f64 {
        self.crystal.cell().volume() / self.reference.volume()
    }

    /// Lines between `d_min` and `d_max` (Å), without cache and without intensities.
    pub fn line_list(&self, d_min: f64, d_max: f64) -> Result<Vec<CrystalLine>, CrystError> {
        let mut lines = self.compute_lines(d_min, d_max, None, IntensityOptions::default())?;
        for line in &mut lines {
            line.intensity = None;
        }
        Ok(lines)
    }

    /// Lines of the last call to [`Self::lines`].
    pub fn cached_lines(&self) -> &[CrystalLine] {
        &self.lines
    }

    /// Lines between `d_min` and `d_max` (Å), recomputed only when something changed.
    /// `wavelength` enables the Lorentz (and polarisation) factor of the intensities.
    pub fn lines(
        &mut self,
        d_min: f64,
        d_max: f64,
        wavelength: Option<f64>,
        options: IntensityOptions,
    ) -> &[CrystalLine] {
        let key = LinesKey {
            cell: self.crystal.cell().parameters(),
            d_min,
            d_max,
            wavelength,
            options,
        };
        if self.key != Some(key) {
            self.key = Some(key);
            match self.compute_lines(d_min, d_max, wavelength, options) {
                Ok(lines) => {
                    self.lines = lines;
                    self.line_problem = None;
                }
                Err(error) => {
                    self.lines.clear();
                    self.line_problem = Some(error.to_string());
                }
            }
        }
        &self.lines
    }

    fn compute_lines(
        &self,
        d_min: f64,
        d_max: f64,
        wavelength: Option<f64>,
        options: IntensityOptions,
    ) -> Result<Vec<CrystalLine>, CrystError> {
        let cell = self.crystal.cell();
        let lines = self.generator.generate(
            cell,
            ReflectionRange::DSpacing {
                min: d_min,
                max: d_max,
            },
        )?;
        let intensities = match &self.intensities {
            Some(calculator) => {
                Some(calculator.line_intensities(cell, &lines, wavelength, options)?)
            }
            None => None,
        };
        Ok(lines
            .iter()
            .enumerate()
            .map(|(index, line)| CrystalLine {
                d_spacing: line.d_spacing,
                label: line.label(),
                hkl: line.reflections[0].hkl,
                intensity: intensities.as_ref().map(|values| values[index]),
            })
            .collect())
    }
}

/// Text that a library entry is searched in: name, formula, category and space group.
fn search_text(crystal: &Crystal) -> String {
    format!(
        "{} {} {} {}",
        crystal.name,
        crystal.formula.as_deref().unwrap_or(""),
        crystal.category.as_deref().unwrap_or(""),
        crystal.group().name()
    )
    .to_lowercase()
}

/// Whether a library entry matches the search: every word of the query must appear (case and
/// spaces ignored, so "nacl" finds "Na Cl" and "NaCl (B1)").
pub fn matches_search(crystal: &Crystal, query: &str) -> bool {
    let text = search_text(crystal);
    let compact: String = text.chars().filter(|c| !c.is_whitespace()).collect();
    query
        .split_whitespace()
        .map(str::to_lowercase)
        .all(|word| text.contains(&word) || compact.contains(&word))
}

/// Window listing the built-in crystals, with a search field.
#[derive(Default)]
pub struct LibraryWindow {
    pub open: bool,
    pub query: String,
    focus_search: bool,
}

/// What the user asked for in the library window.
pub enum LibraryAction {
    Add(usize),
    New,
}

impl LibraryWindow {
    pub fn show_window(&mut self) {
        self.open = true;
        self.focus_search = true;
    }

    pub fn show(&mut self, ctx: &egui::Context, library: &[Crystal]) -> Option<LibraryAction> {
        if !self.open {
            return None;
        }
        let mut action = None;
        let mut open = self.open;
        egui::Window::new("Crystal library")
            .title_frame(crate::app::window_title_frame(ctx))
            .open(&mut open)
            .default_pos([260.0, 90.0])
            .default_size([360.0, 420.0])
            .collapsible(false)
            .show(ctx, |ui| {
                let search = ui
                    .horizontal(|ui| {
                        let label = ui.label("Search").id;
                        ui.add(
                            egui::TextEdit::singleline(&mut self.query)
                                .hint_text("name, formula, category, space group")
                                .desired_width(f32::INFINITY),
                        )
                        .labelled_by(label)
                    })
                    .inner;
                if std::mem::take(&mut self.focus_search) {
                    search.request_focus();
                }
                let hits: Vec<usize> = (0..library.len())
                    .filter(|&i| matches_search(&library[i], &self.query))
                    .collect();
                if search.lost_focus()
                    && ui.input(|i| i.key_pressed(egui::Key::Enter))
                    && let Some(&first) = hits.first()
                {
                    action = Some(LibraryAction::Add(first));
                }
                ui.separator();
                egui::ScrollArea::vertical()
                    .max_height(320.0)
                    .show(ui, |ui| {
                        let mut category = None;
                        for &index in &hits {
                            let crystal = &library[index];
                            if crystal.category != category {
                                category.clone_from(&crystal.category);
                                ui.add_space(4.0);
                                ui.label(
                                    RichText::new(category.as_deref().unwrap_or("other"))
                                        .small()
                                        .strong(),
                                );
                            }
                            let text = format!("{}   {}", crystal.name, crystal.group().name());
                            let response = ui
                                .selectable_label(false, text)
                                .on_hover_text(crystal.reference.as_deref().unwrap_or(""));
                            if response.clicked() {
                                action = Some(LibraryAction::Add(index));
                            }
                        }
                        if hits.is_empty() {
                            ui.weak("No match.");
                        }
                    });
                ui.separator();
                ui.horizontal(|ui| {
                    if ui.button("New empty crystal").clicked() {
                        action = Some(LibraryAction::New);
                    }
                    ui.weak("Click a crystal to add it to the session.");
                });
            });
        self.open = open && action.is_none();
        if ctx.input(|i| i.key_pressed(egui::Key::Escape)) {
            self.open = false;
        }
        action
    }
}

/// A blank crystal for the structure editor.
pub fn new_crystal() -> Crystal {
    let group = SpaceGroup::from_number(225).expect("Fm-3m is tabulated");
    Crystal::new(
        "New crystal",
        group,
        UnitCell::cubic(4.0).expect("valid cell"),
        Vec::new(),
    )
    .expect("cubic cell has cubic symmetry")
}

/// How a cell parameter is shown in the cell editor.
pub enum ParameterDisplay {
    Free,
    Tied(CellParameter),
    Fixed(f64),
}

pub fn parameter_display(crystal: &Crystal, parameter: CellParameter) -> ParameterDisplay {
    match crystal.group().constraints().rule(parameter) {
        ParameterRule::Free => ParameterDisplay::Free,
        ParameterRule::SameAs(other) => ParameterDisplay::Tied(other),
        ParameterRule::Fixed(value) => ParameterDisplay::Fixed(value),
    }
}

/// Step of one cell parameter for the keyboard, the wheel and dragging the field.
pub fn parameter_step(cell: &UnitCell, parameter: CellParameter, coarse: bool) -> f64 {
    let factor = if coarse { COARSE_FACTOR } else { 1.0 };
    if parameter.is_length() {
        cell.get(parameter) * FINE_STEP * factor
    } else {
        0.01 * factor
    }
}

/// Vertical space between the rows of the dense panels (Inspector, structure editor).
pub const DENSE_ROW_SPACING: f32 = 3.0;

/// Spacing of the dense panels, which have many short rows: less space between rows and lower
/// fields and buttons than in the rest of the window.
pub fn dense_spacing(ui: &mut egui::Ui) {
    let spacing = ui.spacing_mut();
    spacing.item_spacing.y = DENSE_ROW_SPACING;
    spacing.button_padding.y = 2.0;
    spacing.interact_size.y = 17.0;
}

/// Editable cell parameters (only the free ones; tied and fixed ones are shown greyed).
/// Returns the new cell when the user changed something. Fields take the keyboard, a drag, the
/// mouse wheel (fine, coarse with Shift) and ↑/↓ when focused.
pub fn cell_editor(ui: &mut egui::Ui, crystal: &Crystal, id: &str) -> Option<UnitCell> {
    let mut changed = None;
    let cell = *crystal.cell();
    egui::Grid::new(id)
        .num_columns(2)
        .spacing([12.0, DENSE_ROW_SPACING])
        .show(ui, |ui| {
            for parameter in CellParameter::ALL {
                let name = ui.label(parameter.label()).id;
                match parameter_display(crystal, parameter) {
                    ParameterDisplay::Free => {
                        let mut value = cell.get(parameter);
                        let coarse = ui.input(|i| i.modifiers.shift);
                        let step = parameter_step(&cell, parameter, coarse);
                        let decimals = if parameter.is_length() { 5 } else { 3 };
                        let response = ui
                            .add(
                                egui::DragValue::new(&mut value)
                                    .speed(step)
                                    .fixed_decimals(decimals)
                                    .suffix(format!(" {}", parameter.unit())),
                            )
                            .labelled_by(name);
                        let mut delta = 0.0;
                        if response.hovered() {
                            delta += wheel_notches(ui);
                        }
                        if response.has_focus() {
                            ui.input(|i| {
                                if i.key_pressed(egui::Key::ArrowUp) {
                                    delta += 1.0;
                                }
                                if i.key_pressed(egui::Key::ArrowDown) {
                                    delta -= 1.0;
                                }
                            });
                        }
                        value += delta * step;
                        if (response.changed() || delta != 0.0)
                            && let Ok(cell) =
                                crystal.group().constraints().set(&cell, parameter, value)
                        {
                            changed = Some(cell);
                        }
                    }
                    ParameterDisplay::Tied(other) => {
                        ui.weak(format!("= {other}   ({:.5})", cell.get(parameter)));
                    }
                    ParameterDisplay::Fixed(value) => {
                        ui.weak(format!("{value} {}", parameter.unit()));
                    }
                }
                ui.end_row();
            }
        });
    changed
}

/// Mouse-wheel notches of this frame: +1 per notch up, −1 per notch down (horizontal wheel
/// too, as Shift turns the wheel horizontal on some systems).
fn wheel_notches(ui: &egui::Ui) -> f64 {
    ui.input(|i| {
        i.raw
            .events
            .iter()
            .filter_map(|event| match event {
                egui::Event::MouseWheel { delta, .. } => {
                    let value = delta.y + delta.x;
                    (value != 0.0).then(|| f64::from(value.signum()))
                }
                _ => None,
            })
            .sum()
    })
}

/// State of the structure editor window.
#[derive(Default)]
pub struct StructureEditor {
    pub open: bool,
    group_text: String,
    group_error: Option<String>,
    /// Crystal edited, to refresh the group field when another one becomes active.
    editing: Option<usize>,
    pub browser: SpaceGroupBrowser,
}

impl StructureEditor {
    /// Reads the crystal again at the next frame (after an undo).
    pub fn refresh(&mut self) {
        self.editing = None;
    }

    pub fn open_for(&mut self, index: usize, crystal: &Crystal) {
        self.open = true;
        self.editing = Some(index);
        self.group_text = crystal.group().name();
        self.group_error = None;
        self.browser.open = false;
    }

    /// Shows the editor of `session` (crystal number `index`). Returns true when the crystal
    /// changed.
    pub fn show(
        &mut self,
        ctx: &egui::Context,
        index: usize,
        session: &mut SessionCrystal,
    ) -> bool {
        if !self.open {
            return false;
        }
        if self.editing != Some(index) {
            self.open_for(index, &session.crystal);
        }
        let mut changed = false;
        let mut structure_changed = false;
        let mut group_choice: Option<SpaceGroup> = None;
        let mut open = self.open;
        egui::Window::new("Structure")
            .title_frame(crate::app::window_title_frame(ctx))
            .open(&mut open)
            .default_pos([300.0, 120.0])
            .default_size([460.0, 420.0])
            .show(ctx, |ui| {
                dense_spacing(ui);
                let crystal = &mut session.crystal;
                egui::Grid::new("structure_header")
                    .num_columns(2)
                    .show(ui, |ui| {
                        let label = ui.label("Name").id;
                        changed |= ui
                            .text_edit_singleline(&mut crystal.name)
                            .labelled_by(label)
                            .changed();
                        ui.end_row();
                        let label = ui.label("Formula").id;
                        let mut formula = crystal.formula.clone().unwrap_or_default();
                        if ui
                            .text_edit_singleline(&mut formula)
                            .labelled_by(label)
                            .changed()
                        {
                            crystal.formula = (!formula.trim().is_empty()).then_some(formula);
                        }
                        ui.end_row();
                        let label = ui.label("Space group").id;
                        ui.horizontal(|ui| {
                            let response = ui
                                .add(
                                    egui::TextEdit::singleline(&mut self.group_text)
                                        .hint_text("number, Fm-3m, P 1 21/c 1, R-3m:R…"),
                                )
                                .labelled_by(label);
                            if response.lost_focus()
                                && ui.input(|i| i.key_pressed(egui::Key::Enter))
                            {
                                match SpaceGroup::from_symbol(&self.group_text) {
                                    Ok(group) => group_choice = Some(group),
                                    Err(error) => self.group_error = Some(error.to_string()),
                                }
                            }
                            if ui
                                .button("Browse…")
                                .on_hover_text(
                                    "Choose among the 230 space groups by crystal system and class",
                                )
                                .clicked()
                            {
                                self.browser.open_at(crystal.group());
                            }
                        });
                        ui.end_row();
                        ui.label("");
                        match &self.group_error {
                            Some(error) => {
                                ui.colored_label(ui.visuals().error_fg_color, error);
                            }
                            None => {
                                ui.weak(format!(
                                    "{} · {} · Enter to apply",
                                    crystal.group(),
                                    crystal.group().crystal_system()
                                ));
                            }
                        }
                        ui.end_row();
                    });
                ui.separator();
                ui.label(RichText::new("Cell").strong());
                if let Some(cell) = cell_editor(ui, crystal, "structure_cell")
                    && crystal.set_cell(cell).is_ok()
                {
                    changed = true;
                }
                ui.separator();
                ui.label(RichText::new("Atoms (asymmetric unit)").strong());
                structure_changed |= atoms_editor(ui, crystal.sites_mut());
                if let Some(problem) = &session.intensity_problem {
                    ui.colored_label(ui.visuals().warn_fg_color, problem);
                }
            });
        self.open = open;
        if !self.open {
            self.browser.open = false;
        }
        if let Some(BrowserAction::Apply(group)) = self.browser.show(ctx) {
            group_choice = Some(*group);
        }
        if let Some(group) = group_choice {
            match session.change_group(group) {
                Ok(()) => {
                    self.group_error = None;
                    self.group_text = session.crystal.group().name();
                    changed = true;
                }
                Err(error) => self.group_error = Some(error.to_string()),
            }
        }
        if structure_changed {
            // A failure here would come from the backend; keep the previous generator then.
            let _ = session.rebuild();
            changed = true;
        }
        changed
    }
}

/// Puts the crystal in another space group; the cell is forced to the new symmetry.
fn change_group(crystal: &mut Crystal, group: SpaceGroup) -> Result<(), CrystError> {
    let cell = group.constraints().apply(crystal.cell())?;
    let mut changed = Crystal::new(&crystal.name, group, cell, crystal.sites().to_vec())?;
    changed.formula = crystal.formula.take();
    changed.category = crystal.category.take();
    changed.reference = crystal.reference.take();
    *crystal = changed;
    Ok(())
}

/// Editable table of the atoms. Returns true when something changed.
fn atoms_editor(ui: &mut egui::Ui, sites: &mut Vec<AtomSite>) -> bool {
    let mut changed = false;
    let mut remove = None;
    let eight_pi2 = 8.0 * std::f64::consts::PI * std::f64::consts::PI;
    egui::ScrollArea::vertical()
        .max_height(200.0)
        .show(ui, |ui| {
            egui::Grid::new("atoms").striped(true).show(ui, |ui| {
                // Column headers also name the fields below them (accessibility).
                let headers: Vec<egui::Id> = ["Label", "Species", "x", "y", "z", "Occ.", "B (Å²)"]
                    .into_iter()
                    .map(|header| ui.label(RichText::new(header).small()).id)
                    .collect();
                ui.end_row();
                for (index, site) in sites.iter_mut().enumerate() {
                    changed |= ui
                        .add(egui::TextEdit::singleline(&mut site.label).desired_width(48.0))
                        .labelled_by(headers[0])
                        .changed();
                    changed |= ui
                        .add(egui::TextEdit::singleline(&mut site.species).desired_width(40.0))
                        .labelled_by(headers[1])
                        .changed();
                    for (axis, coordinate) in site.position.iter_mut().enumerate() {
                        changed |= ui
                            .add(
                                egui::DragValue::new(coordinate)
                                    .speed(0.001)
                                    .fixed_decimals(4),
                            )
                            .labelled_by(headers[2 + axis])
                            .changed();
                    }
                    changed |= ui
                        .add(
                            egui::DragValue::new(&mut site.occupancy)
                                .speed(0.01)
                                .range(0.0..=1.0)
                                .fixed_decimals(3),
                        )
                        .labelled_by(headers[5])
                        .changed();
                    let mut b_iso = site.u_iso * eight_pi2;
                    if ui
                        .add(
                            egui::DragValue::new(&mut b_iso)
                                .speed(0.01)
                                .range(0.0..=20.0)
                                .fixed_decimals(2),
                        )
                        .labelled_by(headers[6])
                        .changed()
                    {
                        site.u_iso = b_iso / eight_pi2;
                        site.u_aniso = None;
                        changed = true;
                    }
                    if ui
                        .small_button("×")
                        .on_hover_text("Remove this atom")
                        .clicked()
                    {
                        remove = Some(index);
                    }
                    ui.end_row();
                }
            });
        });
    if let Some(index) = remove {
        sites.remove(index);
        changed = true;
    }
    if ui.button("Add atom").clicked() {
        sites.push(AtomSite::new(
            &format!("X{}", sites.len() + 1),
            "C",
            [0.0; 3],
        ));
        changed = true;
    }
    changed
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    fn gold() -> SessionCrystal {
        let library = ringo_cryst::builtin_crystals().unwrap();
        let au = library.into_iter().find(|c| c.name == "Au").unwrap();
        SessionCrystal::new(au, CRYSTAL_PALETTE[0]).unwrap()
    }

    /// After a change of space group, "Reference" and "Last refined" give cells of the new
    /// group: they used to keep cells of the former one, which the crystal then refused.
    #[test]
    fn changing_the_group_resets_the_reference_cells() {
        let mut au = gold();
        au.last_refined = Some(UnitCell::cubic(3.98).unwrap());
        au.change_group(SpaceGroup::from_number(194).unwrap())
            .unwrap();
        assert_eq!(au.crystal.group().number(), 194);
        assert_eq!(au.reference, *au.crystal.cell());
        assert_eq!(au.last_refined, None);
        assert!(au.set_cell(au.reference).is_ok());
        assert_relative_eq!(au.compression(), 1.0);
        assert!(
            au.change_group(SpaceGroup::from_number(225).unwrap())
                .is_ok()
        );
    }

    #[test]
    fn lines_are_cached_and_follow_the_cell() {
        let mut au = gold();
        let first = au
            .lines(1.0, 5.0, Some(0.3738), IntensityOptions::default())
            .to_vec();
        assert_eq!(first[0].label, "111");
        assert_relative_eq!(first[0].intensity.unwrap(), 100.0);
        assert_relative_eq!(
            first[0].d_spacing,
            4.0782 / 3f64.sqrt(),
            max_relative = 1e-12
        );

        au.set_cell(UnitCell::cubic(3.976715).unwrap()).unwrap();
        let moved = au.lines(1.0, 5.0, Some(0.3738), IntensityOptions::default());
        assert_relative_eq!(
            moved[0].d_spacing,
            3.976715 / 3f64.sqrt(),
            max_relative = 1e-12
        );
        assert_relative_eq!(
            au.compression(),
            (3.976715f64 / 4.0782).powi(3),
            max_relative = 1e-12
        );
    }

    #[test]
    fn crystal_without_atoms_has_positions_only() {
        let mut blank = SessionCrystal::new(new_crystal(), CRYSTAL_PALETTE[1]).unwrap();
        assert!(blank.intensity_problem.is_some());
        let lines = blank.lines(1.0, 5.0, None, IntensityOptions::default());
        assert!(!lines.is_empty());
        assert!(lines.iter().all(|line| line.intensity.is_none()));
    }

    #[test]
    fn library_search() {
        let library = ringo_cryst::builtin_crystals().unwrap();
        let names = |query: &str| -> Vec<String> {
            library
                .iter()
                .filter(|c| matches_search(c, query))
                .map(|c| c.name.clone())
                .collect()
        };
        assert_eq!(names("nacl"), ["NaCl (B1)"]);
        assert_eq!(names("Na Cl"), ["NaCl (B1)"]);
        assert!(names("calibrant").contains(&"LaB6".to_owned()));
        assert_eq!(names("p63"), ["Re"]);
        assert_eq!(names("").len(), library.len());
        assert!(names("zzz").is_empty());
    }

    #[test]
    fn group_change_forces_the_symmetry() {
        let mut crystal = new_crystal();
        change_group(&mut crystal, SpaceGroup::from_symbol("P63/mmc").unwrap()).unwrap();
        assert_eq!(crystal.cell().gamma(), 120.0);
        assert!(SpaceGroup::from_symbol("Xyz").is_err());
        assert_eq!(crystal.group().number(), 194);
    }
}
