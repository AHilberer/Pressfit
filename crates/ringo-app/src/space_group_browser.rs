//! Space-group browser: the 230 groups by crystal system, crystal class, group and setting,
//! with a search box, opened from the structure editor.

use eframe::egui::{self, RichText};
use ringo_cryst::{
    CellParameter, ParameterRule, SpaceGroup, SpaceGroupSetting, SystemEntry, space_group_catalog,
};

/// Position of a setting in the catalogue: system, class, group, setting.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Selection {
    pub system: usize,
    pub class: usize,
    pub group: usize,
    pub setting: usize,
}

impl Selection {
    /// Position of the setting with this Hall symbol, else of the standard setting of `number`.
    pub fn of(hall_symbol: &str, number: i32) -> Option<Self> {
        let mut by_number = None;
        for (system, s) in space_group_catalog().iter().enumerate() {
            for (class, c) in s.classes.iter().enumerate() {
                for (group, g) in c.groups.iter().enumerate() {
                    for (setting, entry) in g.settings.iter().enumerate() {
                        let here = Self {
                            system,
                            class,
                            group,
                            setting,
                        };
                        if entry.hall_symbol == hall_symbol {
                            return Some(here);
                        }
                        if g.number == number && setting == 0 {
                            by_number = Some(here);
                        }
                    }
                }
            }
        }
        by_number
    }

    /// The selected setting.
    pub fn setting(self) -> &'static SpaceGroupSetting {
        let class = &space_group_catalog()[self.system].classes[self.class];
        &class.groups[self.group].settings[self.setting]
    }
}

/// What the user asked for.
#[derive(Debug, Clone, PartialEq)]
pub enum BrowserAction {
    /// Put the crystal in this group.
    Apply(Box<SpaceGroup>),
}

/// State of the browser window.
#[derive(Default)]
pub struct SpaceGroupBrowser {
    pub open: bool,
    pub selection: Selection,
    pub search: String,
    /// Scroll the lists to the selection at the next frame (on opening).
    scroll_to_selection: bool,
    /// Group of the selected setting, built when the selection changes.
    built: Option<(Selection, Result<SpaceGroup, String>)>,
}

impl SpaceGroupBrowser {
    /// Opens the browser on the crystal's current group.
    pub fn open_at(&mut self, group: &SpaceGroup) {
        self.open = true;
        self.search.clear();
        self.selection = Selection::of(group.hall_symbol(), group.number()).unwrap_or_default();
        self.scroll_to_selection = true;
    }

    /// Shows the window; returns the group to apply, if the user chose one.
    pub fn show(&mut self, ctx: &egui::Context) -> Option<BrowserAction> {
        if !self.open {
            return None;
        }
        let mut apply = false;
        let mut open = self.open;
        egui::Window::new("Space Group Browser")
            .title_frame(crate::app::window_title_frame(ctx))
            .open(&mut open)
            .default_size([780.0, 540.0])
            .resizable(true)
            .collapsible(false)
            .show(ctx, |ui| {
                apply = self.contents(ui);
            });
        self.open = open;
        if ctx.input(|i| i.key_pressed(egui::Key::Escape)) {
            self.open = false;
        }
        self.scroll_to_selection = false;
        if !apply {
            return None;
        }
        let group = self.built_group().as_ref().ok().cloned()?;
        self.open = false;
        Some(BrowserAction::Apply(Box::new(group)))
    }

    /// The group of the selected setting (built once per selection).
    fn built_group(&mut self) -> &Result<SpaceGroup, String> {
        if self
            .built
            .as_ref()
            .is_none_or(|(s, _)| *s != self.selection)
        {
            let group = self
                .selection
                .setting()
                .space_group()
                .map_err(|e| e.to_string());
            self.built = Some((self.selection, group));
        }
        &self.built.as_ref().expect("set above").1
    }

    /// Draws the window's contents; returns true when the user asked to apply.
    fn contents(&mut self, ui: &mut egui::Ui) -> bool {
        let mut apply = false;
        ui.horizontal(|ui| {
            let label = ui.label("Search").id;
            let response = ui
                .add(
                    egui::TextEdit::singleline(&mut self.search)
                        .hint_text("number or symbol: 62, Pnma, R-3m, P21/c…")
                        .desired_width(260.0),
                )
                .labelled_by(label);
            if self.scroll_to_selection {
                response.request_focus();
            }
            if !self.search.is_empty() && ui.small_button("Clear").clicked() {
                self.search.clear();
            }
        });
        ui.separator();

        // Details and buttons at the bottom, lists in the remaining height.
        egui::Panel::bottom("browser_details")
            .resizable(false)
            .show(ui, |ui| {
                apply |= self.details(ui);
            });
        egui::CentralPanel::default().show(ui, |ui| {
            if self.search.trim().is_empty() {
                apply |= self.columns(ui);
            } else {
                apply |= self.search_results(ui);
            }
        });
        // Enter applies, unless the search box is being edited.
        let typing = ui.ctx().memory(|m| m.focused().is_some()) && !self.search.is_empty();
        if !typing && ui.input(|i| i.key_pressed(egui::Key::Enter)) {
            apply = true;
        }
        apply
    }

    /// The four lists: system, class, group, setting. Returns true on a double click.
    fn columns(&mut self, ui: &mut egui::Ui) -> bool {
        let catalog = space_group_catalog();
        let mut apply = false;
        let sel = self.selection;
        let scroll = self.scroll_to_selection;
        let height = ui.available_height();
        ui.horizontal_top(|ui| {
            // Crystal system.
            column(ui, "Crystal system", 150.0, height, |ui| {
                for (i, system) in catalog.iter().enumerate() {
                    let (low, high) = system.number_range();
                    let text = format!("{}   {low}–{high}", capitalised(system.system.name()));
                    let response = ui.selectable_label(sel.system == i, text);
                    if scroll && sel.system == i {
                        response.scroll_to_me(Some(egui::Align::Center));
                    }
                    if response.clicked() && sel.system != i {
                        self.selection = Selection {
                            system: i,
                            ..Selection::default()
                        };
                    }
                }
            });
            ui.separator();
            // Crystal class.
            let system = &catalog[self.selection.system];
            column(ui, "Crystal class", 130.0, height, |ui| {
                for (i, class) in system.classes.iter().enumerate() {
                    let selected = self.selection.class == i;
                    let text = RichText::new(class.symbol);
                    let response = ui.selectable_label(selected, text).on_hover_text(format!(
                        "Point group {} ({}), {} space groups",
                        class.symbol,
                        class.schoenflies,
                        class.groups.len()
                    ));
                    let response = with_note(ui, response, class.schoenflies);
                    if scroll && selected {
                        response.scroll_to_me(Some(egui::Align::Center));
                    }
                    if response.clicked() && !selected {
                        self.selection = Selection {
                            system: self.selection.system,
                            class: i,
                            ..Selection::default()
                        };
                    }
                }
            });
            ui.separator();
            // Space group.
            let class = &system.classes[self.selection.class];
            column(ui, "Space group", 170.0, height, |ui| {
                for (i, group) in class.groups.iter().enumerate() {
                    let selected = self.selection.group == i;
                    let standard = group.standard();
                    let text = format!("{:>3}   {}", group.number, standard.name);
                    let response = ui.selectable_label(selected, RichText::new(text).monospace());
                    let response = if group.settings.len() > 1 {
                        response.on_hover_text(format!("{} settings", group.settings.len()))
                    } else {
                        response
                    };
                    if scroll && selected {
                        response.scroll_to_me(Some(egui::Align::Center));
                    }
                    if response.clicked() && !selected {
                        self.selection.group = i;
                        self.selection.setting = 0;
                    }
                    if response.double_clicked() {
                        self.selection.group = i;
                        self.selection.setting = 0;
                        apply = true;
                    }
                }
            });
            ui.separator();
            // Setting.
            let group = &class.groups[self.selection.group];
            column(ui, "Setting", ui.available_width(), height, |ui| {
                if group.settings.len() == 1 {
                    ui.weak("Single setting.");
                }
                for (i, setting) in group.settings.iter().enumerate() {
                    let selected = self.selection.setting == i;
                    let mut text = setting.name.clone();
                    let description = setting.description();
                    if !description.is_empty() {
                        text.push_str(&format!("   ({description})"));
                    }
                    if setting.standard && group.settings.len() > 1 {
                        text.push_str("   standard");
                    }
                    let response = ui.selectable_label(selected, text);
                    if scroll && selected {
                        response.scroll_to_me(Some(egui::Align::Center));
                    }
                    if response.clicked() {
                        self.selection.setting = i;
                    }
                    if response.double_clicked() {
                        self.selection.setting = i;
                        apply = true;
                    }
                }
            });
        });
        apply
    }

    /// Settings matching the search, in table order. Returns true on a double click.
    fn search_results(&mut self, ui: &mut egui::Ui) -> bool {
        let matches = search(space_group_catalog(), &self.search);
        let mut apply = false;
        if matches.is_empty() {
            ui.weak("No space group matches.");
            return false;
        }
        egui::ScrollArea::vertical()
            .auto_shrink(false)
            .show(ui, |ui| {
                egui::Grid::new("search_results")
                    .striped(true)
                    .num_columns(4)
                    .show(ui, |ui| {
                        for found in matches {
                            let setting = found.setting();
                            let catalog = space_group_catalog();
                            let system = &catalog[found.system];
                            let class = &system.classes[found.class];
                            let text = format!("{:>3}   {}", setting.number, setting.name);
                            let response = ui.selectable_label(
                                self.selection == found,
                                RichText::new(text).monospace(),
                            );
                            ui.weak(setting.description());
                            ui.label(capitalised(system.system.name()));
                            ui.label(class.symbol);
                            ui.end_row();
                            if response.clicked() {
                                self.selection = found;
                            }
                            if response.double_clicked() {
                                self.selection = found;
                                apply = true;
                            }
                        }
                    });
            });
        apply
    }

    /// Summary of the selected setting and the Apply / Cancel buttons. Returns true on Apply.
    fn details(&mut self, ui: &mut egui::Ui) -> bool {
        let selection = self.selection;
        let setting = selection.setting();
        let catalog = space_group_catalog();
        let system = &catalog[selection.system];
        let class = &system.classes[selection.class];
        let mut apply = false;
        ui.add_space(4.0);
        ui.horizontal(|ui| {
            ui.label(RichText::new(format!("No. {}   {}", setting.number, setting.name)).strong());
            ui.weak(format!(
                "{} · class {} ({}) · full symbol {} · Hall {}",
                system.system,
                class.symbol,
                class.schoenflies,
                setting.full_symbol,
                setting.hall_symbol
            ));
        });
        let cell = match self.built_group() {
            Ok(group) => cell_rules(group),
            Err(e) => e.clone(),
        };
        ui.horizontal(|ui| {
            ui.label("Cell:");
            ui.label(cell);
        });
        ui.horizontal(|ui| {
            ui.weak("Double-click or Enter to apply. The cell is adjusted to the new symmetry.");
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if ui.button("Cancel").clicked() {
                    self.open = false;
                }
                let can_apply = self.built_group().is_ok();
                if ui
                    .add_enabled(can_apply, egui::Button::new("Apply"))
                    .clicked()
                {
                    apply = true;
                }
            });
        });
        apply
    }
}

/// A titled, independently scrolled list of fixed width.
fn column(
    ui: &mut egui::Ui,
    title: &str,
    width: f32,
    height: f32,
    add_contents: impl FnOnce(&mut egui::Ui),
) {
    ui.allocate_ui_with_layout(
        egui::vec2(width, height),
        egui::Layout::top_down(egui::Align::Min),
        |ui| {
            ui.set_width(width);
            ui.label(RichText::new(title).strong());
            egui::ScrollArea::vertical()
                .id_salt(title)
                .auto_shrink([false, false])
                .show(ui, |ui| {
                    ui.style_mut().wrap_mode = Some(egui::TextWrapMode::Extend);
                    add_contents(ui);
                });
        },
    );
}

/// Draws a weak note to the right of an item, on the same line.
fn with_note(ui: &egui::Ui, response: egui::Response, note: &str) -> egui::Response {
    let painter = ui.painter();
    let position = response.rect.right_center() + egui::vec2(8.0, 0.0);
    painter.text(
        position,
        egui::Align2::LEFT_CENTER,
        note,
        egui::TextStyle::Small.resolve(ui.style()),
        ui.visuals().weak_text_color(),
    );
    response
}

/// "a = b ≠ c, α = β = 90°, γ = 120°"-like summary of the cell rules.
pub fn cell_rules(group: &SpaceGroup) -> String {
    let constraints = group.constraints();
    let mut free = Vec::new();
    let mut parts = Vec::new();
    for parameter in CellParameter::ALL {
        match constraints.rule(parameter) {
            ParameterRule::Free => free.push(parameter.label()),
            ParameterRule::SameAs(other) => {
                parts.push(format!("{} = {}", parameter.label(), other.label()));
            }
            ParameterRule::Fixed(value) => {
                parts.push(format!(
                    "{} = {value}{}",
                    parameter.label(),
                    parameter.unit()
                ));
            }
        }
    }
    let mut text = format!("free {}", free.join(", "));
    if !parts.is_empty() {
        text.push_str(&format!("; {}", parts.join(", ")));
    }
    text
}

fn capitalised(name: &str) -> String {
    let mut chars = name.chars();
    chars
        .next()
        .map(|first| first.to_uppercase().chain(chars).collect())
        .unwrap_or_default()
}

/// Symbol without spaces, underscores, parentheses or case, for searching.
fn normalise(text: &str) -> String {
    text.chars()
        .filter(|c| !matches!(c, ' ' | '_' | '(' | ')'))
        .flat_map(char::to_lowercase)
        .collect()
}

/// Settings matching `query`: the group of that number, or settings whose name or full symbol
/// contain it (spaces and case ignored). Exact matches come first.
pub fn search(catalog: &[SystemEntry], query: &str) -> Vec<Selection> {
    let query = query.trim();
    let number: Option<i32> = query.parse().ok();
    let needle = normalise(query);
    let mut exact = Vec::new();
    let mut partial = Vec::new();
    for (system, s) in catalog.iter().enumerate() {
        for (class, c) in s.classes.iter().enumerate() {
            for (group, g) in c.groups.iter().enumerate() {
                for (setting, entry) in g.settings.iter().enumerate() {
                    let here = Selection {
                        system,
                        class,
                        group,
                        setting,
                    };
                    if let Some(number) = number {
                        if g.number == number {
                            exact.push(here);
                        }
                        continue;
                    }
                    let name = normalise(&entry.name);
                    let full = normalise(&entry.full_symbol);
                    if name == needle || full == needle {
                        exact.push(here);
                    } else if name.contains(&needle) || full.contains(&needle) {
                        partial.push(here);
                    }
                }
            }
        }
    }
    exact.extend(partial);
    exact
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn selection_of_a_group_finds_its_setting() {
        let group = SpaceGroup::from_symbol("Fd-3m:1").unwrap();
        let selection = Selection::of(group.hall_symbol(), group.number()).unwrap();
        let setting = selection.setting();
        assert_eq!((setting.number, setting.name.as_str()), (227, "Fd-3m:1"));
        let catalog = space_group_catalog();
        assert_eq!(
            catalog[selection.system].classes[selection.class].symbol,
            "m-3m"
        );

        let group = SpaceGroup::from_symbol("P 1 1 21/b").unwrap();
        let setting = Selection::of(group.hall_symbol(), 14).unwrap().setting();
        assert_eq!(setting.space_group().unwrap(), group);
    }

    #[test]
    fn search_by_number_and_symbol() {
        let catalog = space_group_catalog();
        let names = |query: &str| -> Vec<String> {
            search(catalog, query)
                .into_iter()
                .map(|s| s.setting().name.clone())
                .collect()
        };
        assert_eq!(names("225"), ["Fm-3m"]);
        assert_eq!(names("227"), ["Fd-3m:2", "Fd-3m:1"]);
        assert_eq!(names("pnma")[0], "Pnma");
        assert_eq!(names("P 21/c")[0], "P21/c");
        // "R-3m" matches the hexagonal and rhombohedral settings first, then R-3m-containing
        // symbols of other groups, if any.
        let r3m = names("R-3m");
        assert_eq!(&r3m[..2], ["R-3m", "R-3m:R"]);
        assert!(names("xyz").is_empty());
    }

    #[test]
    fn cell_rules_summary() {
        let cubic = SpaceGroup::from_number(225).unwrap();
        assert_eq!(
            cell_rules(&cubic),
            "free a; b = a, c = a, α = 90°, β = 90°, γ = 90°"
        );
        let hexagonal = SpaceGroup::from_number(194).unwrap();
        assert_eq!(
            cell_rules(&hexagonal),
            "free a, c; b = a, α = 90°, β = 90°, γ = 120°"
        );
    }

    #[test]
    fn browser_renders_and_applies() {
        let ctx = egui::Context::default();
        let mut browser = SpaceGroupBrowser::default();
        browser.open_at(&SpaceGroup::from_number(194).unwrap());
        for search in ["", "62", "zzz"] {
            browser.search = search.to_owned();
            let mut output = ctx.run_ui(egui::RawInput::default(), |ui| {
                assert!(browser.show(ui.ctx()).is_none());
            });
            // No renderer in tests: discard the font texture uploads explicitly.
            output.textures_delta.clear();
        }
        assert_eq!(browser.selection.setting().name, "P63/mmc");
        assert!(browser.open);
    }
}
