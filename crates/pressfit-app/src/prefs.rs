//! User preferences kept between sessions through eframe's storage.
//!
//! eframe itself already restores the window size and position, and egui's options (theme).
//! This holds what is specific to Pressfit. Unknown or missing fields fall back to defaults, so
//! older preference files keep loading after an upgrade.

use std::path::{Path, PathBuf};

use pressfit_core::Axis;
use serde::{Deserialize, Serialize};

/// How many files "Open Recent" remembers.
pub const MAX_RECENT_FILES: usize = 10;

/// Axis as stored on disk (kept separate from `pressfit_core::Axis` so the core stays free of
/// serialisation concerns).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum SavedAxis {
    #[default]
    TwoTheta,
    DSpacing,
    Q,
}

impl From<Axis> for SavedAxis {
    fn from(axis: Axis) -> Self {
        match axis {
            Axis::TwoTheta => SavedAxis::TwoTheta,
            Axis::DSpacing => SavedAxis::DSpacing,
            Axis::Q => SavedAxis::Q,
        }
    }
}

impl From<SavedAxis> for Axis {
    fn from(axis: SavedAxis) -> Self {
        match axis {
            SavedAxis::TwoTheta => Axis::TwoTheta,
            SavedAxis::DSpacing => Axis::DSpacing,
            SavedAxis::Q => Axis::Q,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Preferences {
    /// Most recent first, at most [`MAX_RECENT_FILES`].
    pub recent_files: Vec<PathBuf>,
    /// Folder where the file dialog opens.
    pub last_dir: Option<PathBuf>,
    /// Last wavelength used (Å), pre-filled in the "missing information" dialog.
    pub last_wavelength: Option<f64>,
    /// Whether the dialog asks for an energy in keV rather than a wavelength in Å.
    pub wavelength_in_kev: bool,
    /// Axis last chosen in the dialog for files without one.
    pub missing_axis: SavedAxis,
    pub plot_axis: SavedAxis,
    pub log_scale: bool,
    pub line_labels: bool,
    pub line_intensities: bool,
    pub full_height_lines: bool,
    pub show_profiles: bool,
    pub show_inspector: bool,
    /// Scale of the whole interface (egui zoom factor).
    pub ui_scale: f32,
}

impl Default for Preferences {
    fn default() -> Self {
        Self {
            recent_files: Vec::new(),
            last_dir: None,
            last_wavelength: None,
            wavelength_in_kev: false,
            missing_axis: SavedAxis::TwoTheta,
            plot_axis: SavedAxis::TwoTheta,
            log_scale: false,
            line_labels: true,
            line_intensities: true,
            full_height_lines: false,
            show_profiles: true,
            show_inspector: true,
            ui_scale: 1.15,
        }
    }
}

/// Puts `path` at the top of `recent`, without duplicates, keeping at most
/// [`MAX_RECENT_FILES`] entries.
pub fn push_recent(recent: &mut Vec<PathBuf>, path: &Path) {
    recent.retain(|p| p != path);
    recent.insert(0, path.to_path_buf());
    recent.truncate(MAX_RECENT_FILES);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn recent_files_are_unique_ordered_and_bounded() {
        let mut recent = Vec::new();
        for i in 0..12 {
            push_recent(&mut recent, Path::new(&format!("/data/{i}.xy")));
        }
        assert_eq!(recent.len(), MAX_RECENT_FILES);
        assert_eq!(recent[0], Path::new("/data/11.xy"));
        push_recent(&mut recent, Path::new("/data/5.xy"));
        assert_eq!(recent[0], Path::new("/data/5.xy"));
        assert_eq!(recent.iter().filter(|p| p.ends_with("5.xy")).count(), 1);
    }

    #[test]
    fn axis_round_trips() {
        for axis in [Axis::TwoTheta, Axis::DSpacing, Axis::Q] {
            assert_eq!(Axis::from(SavedAxis::from(axis)), axis);
        }
    }
}
