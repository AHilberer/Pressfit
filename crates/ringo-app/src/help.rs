//! The help window (Help ▸ Ringo Help, F1): how to use Ringo, one page per topic.
//!
//! Keyboard shortcuts are written from the same constants as the menus, so the page shows the
//! keys of the platform (Ctrl or ⌘) and cannot drift from what the application does.

use eframe::egui::{self, Key, KeyboardShortcut, Modifiers, RichText};

use crate::app::{
    IMPORT_CIF, LIBRARY, OPEN, OPEN_PROJECT, QUIT, REDO, REDO_ALT, REMOVE_PROFILE, SAVE, SAVE_AS,
    UNDO,
};
use crate::fitting::FIT;

/// Opens and closes the help window.
pub const HELP: KeyboardShortcut = KeyboardShortcut::new(Modifiers::NONE, Key::F1);

/// One page of the help window.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum Topic {
    #[default]
    GettingStarted,
    Plot,
    Cell,
    Fitting,
    LeBail,
    Series,
    Projects,
    Shortcuts,
}

impl Topic {
    pub const ALL: [Self; 8] = [
        Self::GettingStarted,
        Self::Plot,
        Self::Cell,
        Self::Fitting,
        Self::LeBail,
        Self::Series,
        Self::Projects,
        Self::Shortcuts,
    ];

    pub fn title(self) -> &'static str {
        match self {
            Self::GettingStarted => "Getting started",
            Self::Plot => "Plot and mouse",
            Self::Cell => "Setting the cell by hand",
            Self::Fitting => "Fitting peaks",
            Self::LeBail => "Le Bail fit",
            Self::Series => "Series",
            Self::Projects => "Projects and undo",
            Self::Shortcuts => "Keyboard shortcuts",
        }
    }
}

/// The help window and the page it shows.
#[derive(Debug, Default)]
pub struct HelpWindow {
    pub open: bool,
    pub topic: Topic,
}

impl HelpWindow {
    /// Opens the window at `topic`.
    pub fn open_at(&mut self, topic: Topic) {
        self.open = true;
        self.topic = topic;
    }

    pub fn show(&mut self, ctx: &egui::Context) {
        if !self.open {
            return;
        }
        let mut open = self.open;
        egui::Window::new("Ringo Help")
            .title_frame(crate::app::window_title_frame(ctx))
            .open(&mut open)
            .default_size([760.0, 520.0])
            .max_width(1000.0)
            .pivot(egui::Align2::CENTER_CENTER)
            .default_pos(ctx.content_rect().center())
            .resizable(true)
            .collapsible(false)
            .show(ctx, |ui| {
                egui::Panel::left("help_topics")
                    .resizable(false)
                    .exact_size(190.0)
                    .show(ui, |ui| {
                        for topic in Topic::ALL {
                            ui.selectable_value(&mut self.topic, topic, topic.title());
                        }
                    });
                egui::CentralPanel::default().show(ui, |ui| {
                    egui::ScrollArea::vertical()
                        .id_salt(self.topic)
                        .auto_shrink(false)
                        .show(ui, |ui| {
                            crate::app::panel_heading(ui, self.topic.title());
                            ui.add_space(6.0);
                            page(ui, self.topic);
                        });
                });
            });
        self.open = open;
        if ctx.input(|i| i.key_pressed(Key::Escape)) {
            self.open = false;
        }
    }
}

/// Writes the page of `topic`.
fn page(ui: &mut egui::Ui, topic: Topic) {
    let ctx = ui.ctx().clone();
    let key = |s: &KeyboardShortcut| ctx.format_shortcut(s);
    match topic {
        Topic::GettingStarted => {
            text(
                ui,
                "Ringo fits the peaks of integrated X-ray diffraction profiles one by one, \
                 then refines the cell of a crystal from the fitted positions. The usual work:",
            );
            steps(
                ui,
                &[
                    &format!(
                        "Load profiles: File ▸ Open… ({}) or drop .xy files on the window. \
                         Files written by pyFAI or Dioptas carry their axis and wavelength; for \
                         the others, Ringo asks.",
                        key(&OPEN)
                    ),
                    "Pick the profile to work on in the Profiles panel. The tick box next to \
                     each one shows or hides it on the plot.",
                    &format!(
                        "Add a crystal: Crystals ▸ Add from library… ({}), Import CIF… ({}) or \
                         New crystal. Its lines appear as bars under the profiles.",
                        key(&LIBRARY),
                        key(&IMPORT_CIF)
                    ),
                    "Bring the lines onto the peaks by hand: drag a line, or use ←/→ (see \
                     Setting the cell by hand). The fit only searches near the calculated \
                     positions, so this first guess matters.",
                    &format!(
                        "In the Fit panel, tick the lines to use and press Fit peaks ({}). Each \
                         line is fitted, then the cell is refined; Apply to crystal makes the \
                         refined cell the cell of the crystal.",
                        key(&FIT)
                    ),
                    "For a pressure series, set the cell on the first ticked profile, then press \
                     Fit series and look at the results with Series….",
                    "To fit the whole profile at once, with several phases, switch to Le Bail \
                     at the right of the toolbar (see Le Bail fit).",
                    &format!(
                        "Save everything in a project: File ▸ Save Project ({}).",
                        key(&SAVE)
                    ),
                ],
            );
            text(
                ui,
                "Most controls explain themselves when the mouse rests on them. The \
                 interface size is in the View menu.",
            );
        }
        Topic::Plot => {
            text(ui, "The mouse follows Dioptas:");
            table(
                ui,
                "plot_mouse",
                &[
                    ("Left drag", "Zoom on a rectangle"),
                    ("Middle drag", "Pan"),
                    ("Wheel", "Zoom in or out around the pointer"),
                    ("Right click", "Zoom out by 2 around the pointer"),
                    ("Double-click", "Full view"),
                    (
                        "Left drag on a line",
                        "Move the lines of the active crystal (see Setting the cell by hand)",
                    ),
                    (
                        "Pointer on a line",
                        "Its crystal, hkl, d and calculated intensity",
                    ),
                ],
            );
            text(
                ui,
                "The line under the plot gives the pointer position in 2θ, d and q, with the \
                 wavelength of the selected profile.",
            );
            text(ui, "In the toolbar:");
            table(
                ui,
                "plot_toolbar",
                &[
                    ("Axis", "2θ, d or q"),
                    ("Log intensity", "Logarithmic intensity scale"),
                    ("Offset", "Vertical shift between successive profiles"),
                    ("hkl labels", "Write the hkl at the foot of each line"),
                    (
                        "Calc. intensities",
                        "Bar heights follow the calculated intensities; otherwise all bars \
                         have the same height",
                    ),
                    (
                        "Full-height lines",
                        "Extend each line faintly to the top of the plot",
                    ),
                ],
            );
        }
        Topic::Cell => {
            text(
                ui,
                "The active crystal is the one highlighted in the crystal list (click to make \
                 another one active, ↑/↓ from the keyboard). Only its lines can be moved.",
            );
            table(
                ui,
                "cell_gestures",
                &[
                    (
                        "Drag a line",
                        "Scale the whole cell so that this line follows the pointer",
                    ),
                    (
                        "Shift + drag",
                        "Change only the parameter chosen in the Inspector (\"Shift + drag \
                         moves only\"), for crystals with several free lengths",
                    ),
                    ("← / →", "Scale the cell by 10⁻⁴ (×10 with Shift)"),
                    ("↑ / ↓", "Make the previous or next crystal active"),
                    (
                        "V/V₀ slider",
                        "Isotropic compression relative to the reference cell",
                    ),
                    ("Reference", "Back to the cell of the CIF or the library"),
                    (
                        "Cell fields",
                        "Type a value, drag the field, or use the wheel (Shift: coarser)",
                    ),
                ],
            );
            text(
                ui,
                "The arrow keys act on the crystals only when no text field is being edited. \
                 Double-click a crystal in the list to edit its structure (space group, atoms); \
                 right-click it to export a CIF or remove it.",
            );
        }
        Topic::Fitting => {
            text(
                ui,
                "Fit peaks fits the ticked lines of the active crystal on the selected profile, \
                 each in a window around its calculated position, then refines the cell on \
                 1/d². The settings:",
            );
            table(
                ui,
                "fit_settings",
                &[
                    (
                        "Profile",
                        "Peak shape: pseudo-Voigt or Pearson VII; the split variants have a \
                         different width and shape on each side of the peak",
                    ),
                    (
                        "Background",
                        "Constant or linear, local to each fit window. The profile itself is \
                         never corrected",
                    ),
                    (
                        "Search range ±",
                        "Half-width of the fit window around each calculated position, in the \
                         unit of the current axis",
                    ),
                    (
                        "Initial FWHM",
                        "Starting width of the peaks; unticked, half the search range",
                    ),
                    (
                        "Decomposition",
                        "Lines whose windows overlap are fitted together, as one model with \
                         several peaks",
                    ),
                    (
                        "Cell weights",
                        "Weights of the lines in the refinement: 1/sin²2θ as in PDIndexer \
                         (default), 1/σ² of the fitted positions, or uniform",
                    ),
                ],
            );
            text(
                ui,
                "The table lists each line with its fitted position, width and error. Untick \
                 a line to leave it out of the fit and the refinement; the box in the header \
                 ticks or unticks them all. Copy puts the fitted lines on the clipboard \
                 (tab-separated, for a spreadsheet); Export CSV… writes them to a file.",
            );
            text(
                ui,
                "There is no 2θ zero offset, on purpose: on high-pressure data it is \
                 correlated with the cell and biases the pressure. The 2θ scale is the one of \
                 the integration.",
            );
        }
        Topic::LeBail => {
            text(
                ui,
                "The Le Bail switch at the right of the toolbar fits the whole profile at \
                 once instead of line by line: a Chebyshev background, and for each phase its \
                 cell, its peak widths and one free intensity per line (no structure is \
                 needed). Several phases are fitted together, overlapping lines included.",
            );
            steps(
                ui,
                &[
                    "Select the profile; it needs a wavelength.",
                    "Tick the crystals to include in the Crystals list: the visible crystals \
                     are the phases.",
                    "Set each cell by hand close to the peaks first: the Le Bail fit refines \
                     from there and does not find a cell that is far off.",
                    "If the background is hard to follow, tick 2θ range and fit a window only; \
                     exclude the peaks that belong to no phase (diamond, gasket…).",
                    &format!(
                        "Press Refine ({}). The fit frees the parameters in stages: \
                         background, cells, widths, peak shapes, then everything. Stop keeps \
                         the result of the current cycle.",
                        key(&FIT)
                    ),
                    "Apply sets the refined cell of a phase on its crystal.",
                ],
            );
            table(
                ui,
                "le_bail_settings",
                &[
                    (
                        "Range",
                        "2θ range: fit only a window (From view takes the plot view). Exclude \
                         regions: drag on the plot to leave a region out, click it to put it \
                         back, Esc to finish",
                    ),
                    (
                        "Background",
                        "Number of terms of the Chebyshev polynomial over the fit range",
                    ),
                    ("Initial FWHM", "Width of every peak at the start, in 2θ"),
                    (
                        "Weights",
                        "1/y (counting statistics), or 1/σ² when the file gives \
                         uncertainties; or uniform",
                    ),
                    (
                        "Free",
                        "Cells and widths to refine; shared by all phases uses one set of \
                         widths for every phase (instrumental widths)",
                    ),
                ],
            );
            text(
                ui,
                "The results give Rwp, Rp, Rexp, the reduced χ² and the correlation factor k, \
                 then one row per phase: cell, volume, range of FWHM and mean η of its lines. \
                 Values carry k·σ on their last digits: 3.88148(26) is 3.88148 ± 0.00026. \
                 Rest the mouse on a value or an index for its meaning.",
            );
            text(
                ui,
                "Export… saves the whole result as JSON: model with errors, indices, \
                 reflections, and the observed, calculated, background and difference curves. \
                 scripts/plot_le_bail.py in the source draws a publication-style figure from \
                 it.",
            );
            text(
                ui,
                "These errors are statistical: they assume the model is exact. With \
                 non-hydrostatic stress the lines do not share one cell and the free widths \
                 hide the misfit, so the real uncertainty is larger. Compare with the \
                 peak-by-peak refinement, whose line-to-line scatter shows it.",
            );
            text(
                ui,
                "As for peak fits, there is no 2θ zero offset and no sample displacement.",
            );
        }
        Topic::Series => {
            text(
                ui,
                "Fit series fits the active crystal on the ticked profiles, in the order of the \
                 Profiles panel, with the current fit settings. It starts from the current \
                 cell of the crystal, so set that cell on the first ticked profile. Untick \
                 profiles to leave them out, or the first ones to start further down the \
                 list.",
            );
            table(
                ui,
                "series_chaining",
                &[
                    (
                        "chained",
                        "Each profile starts from the cell refined on the previous one: \
                         follows a compression step by step",
                    ),
                    (
                        "independent",
                        "Every profile starts from the crystal's cell; profiles are fitted \
                         in parallel",
                    ),
                ],
            );
            text(
                ui,
                "Series… opens the results: a map of all the profiles, a plot of the cell, \
                 volume, positions or widths against the profile number, and a table. Click \
                 a profile on the map, the plot or the table to select it in the main window \
                 and see its fit. Export CSV… writes the cell, volume, positions and widths of \
                 every profile.",
            );
        }
        Topic::Projects => {
            text(
                ui,
                "A project (.ringo) holds the whole session: the profiles with their data, so \
                 that it opens without the .xy files, the crystals and their cells, the fit \
                 settings, the last fit, the Le Bail settings and result, and the series.",
            );
            let (save, save_as, open) = (key(&SAVE), key(&SAVE_AS), key(&OPEN_PROJECT));
            table(
                ui,
                "project_commands",
                &[
                    ("Save Project", &save),
                    ("Save Project As…", &save_as),
                    ("Open Project…", &open),
                ],
            );
            text(
                ui,
                "A project also opens with Open…, from Open Recent, by dropping it on the \
                 window or from the command line. A star in the window title marks unsaved \
                 changes; Ringo asks before closing or opening another project if work \
                 would be lost.",
            );
            text(
                ui,
                &format!(
                    "Edit ▸ Undo ({}) and Redo ({} or {}) go back through cells, crystals, \
                     ticked lines, fit settings, fits, Le Bail settings and results, series \
                     and loaded profiles. A drag or a \
                     run of arrow keys is one step, a whole series too. The view (axis, zoom, \
                     offset) and the selection are not part of the history. While a text field \
                     is being edited, the shortcut undoes the typing instead.",
                    key(&UNDO),
                    key(&REDO),
                    key(&REDO_ALT)
                ),
            );
        }
        Topic::Shortcuts => {
            let zoom = egui::gui_zoom::kb_shortcuts::ZOOM_IN;
            let zoom_out = egui::gui_zoom::kb_shortcuts::ZOOM_OUT;
            let zoom_reset = egui::gui_zoom::kb_shortcuts::ZOOM_RESET;
            let rows = [
                (key(&OPEN), "Open profiles or a project"),
                (key(&OPEN_PROJECT), "Open a project"),
                (key(&SAVE), "Save the project"),
                (key(&SAVE_AS), "Save the project under another name"),
                (key(&UNDO), "Undo"),
                (format!("{} or {}", key(&REDO), key(&REDO_ALT)), "Redo"),
                (key(&LIBRARY), "Add a crystal from the library"),
                (key(&IMPORT_CIF), "Import a CIF"),
                (key(&FIT), "Fit peaks, or Refine in Le Bail mode"),
                (key(&REMOVE_PROFILE), "Remove the selected profile"),
                ("← / →".to_owned(), "Move the lines of the active crystal"),
                ("Shift + ← / →".to_owned(), "Same, ten times faster"),
                ("↑ / ↓".to_owned(), "Previous or next crystal"),
                (key(&zoom), "Larger interface"),
                (key(&zoom_out), "Smaller interface"),
                (key(&zoom_reset), "Interface at 100 %"),
                (key(&HELP), "This help"),
                (
                    "Esc".to_owned(),
                    "Close the help, the library or the space-group browser; finish drawing \
                     excluded regions",
                ),
                (key(&QUIT), "Quit"),
            ];
            let rows: Vec<(&str, &str)> = rows.iter().map(|(k, v)| (k.as_str(), *v)).collect();
            table(ui, "shortcuts", &rows);
        }
    }
}

fn text(ui: &mut egui::Ui, text: &str) {
    ui.label(text);
    ui.add_space(6.0);
}

fn steps(ui: &mut egui::Ui, steps: &[&str]) {
    for (i, step) in steps.iter().enumerate() {
        ui.horizontal_wrapped(|ui| {
            ui.label(RichText::new(format!("{}.", i + 1)).strong());
            ui.label(*step);
        });
    }
    ui.add_space(6.0);
}

/// Two columns: a gesture, key or setting, and what it does.
fn table(ui: &mut egui::Ui, id: &str, rows: &[(&str, &str)]) {
    egui::Grid::new(id)
        .num_columns(2)
        .spacing([16.0, 6.0])
        .striped(true)
        .show(ui, |ui| {
            for (what, effect) in rows {
                ui.label(RichText::new(*what).strong());
                ui.add(egui::Label::new(*effect).wrap());
                ui.end_row();
            }
        });
    ui.add_space(8.0);
}

#[cfg(test)]
mod tests {
    use super::*;
    use egui_kittest::kittest::Queryable;

    /// Every page draws without panicking, and the window closes with Esc.
    #[test]
    fn every_page_draws() {
        let mut window = HelpWindow::default();
        for topic in Topic::ALL {
            window.open_at(topic);
            let mut harness = egui_kittest::Harness::builder()
                .with_size([900.0, 700.0])
                .build_ui_state(
                    |ui, window: &mut HelpWindow| {
                        // Arrows and ⌘ are not in egui's default fonts (the real window adds
                        // the system fonts).
                        ui.ctx()
                            .set_missing_glyph_policy(egui::MissingGlyphPolicy::Tofu);
                        window.show(ui.ctx());
                    },
                    window,
                );
            harness.run();
            assert!(harness.state().open);
            // In the topic list and as the heading of the page.
            assert_eq!(harness.query_all_by_label(topic.title()).count(), 2);
            harness.key_press(Key::Escape);
            harness.run();
            assert!(!harness.state().open);
            window = std::mem::take(harness.state_mut());
        }
    }
}
