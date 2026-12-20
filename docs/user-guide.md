# Ringo user guide

Ringo fits the peaks of integrated synchrotron X-ray powder diffraction profiles, one line
at a time, and refines the unit cell of a crystal from the fitted positions. It can also fit
the whole profile at once with several phases (Le Bail fit). It works on profiles that are
already integrated (pyFAI, Dioptas) and never modifies them.

Inside the application, **Help ▸ Ringo Help** (F1) gives the same information in short
form, with the keyboard shortcuts of your platform.

- [Typical session](#typical-session)
- [Profiles](#profiles)
- [Crystals](#crystals)
- [Setting the cell by hand](#setting-the-cell-by-hand)
- [Fitting peaks and refining the cell](#fitting-peaks-and-refining-the-cell)
- [Le Bail fit](#le-bail-fit)
- [Series](#series)
- [Projects and undo](#projects-and-undo)
- [Exported files](#exported-files)
- [Mouse and keyboard](#mouse-and-keyboard)
- [Conventions and limits](#conventions-and-limits)
- [Troubleshooting](#troubleshooting)

## Typical session

1. Open the profiles: **File ▸ Open…** (Ctrl+O), or drop `.xy` files on the window.
2. Add a crystal: **Crystals ▸ Add from library…** (Ctrl+L) or **Import CIF…** (Ctrl+I).
3. Drag one of its lines onto the matching peak, so that the calculated lines sit close to the
   observed ones.
4. In the **Fit panel**, tick the lines to use, then **Fit peaks** (Ctrl+F).
5. Read the refined cell under the table; **Apply to crystal** makes it the crystal's cell.
6. For a pressure series: set the cell on the first ticked profile, then **Fit series**.
7. Save everything: **File ▸ Save Project** (Ctrl+S).

To fit the whole profile with several phases instead, switch to **Le Bail** at the right of the
toolbar (see [Le Bail fit](#le-bail-fit)).

## Profiles

### Files

Ringo reads text files with two or three columns (position, intensity, optional
uncertainty), separated by spaces, tabs, commas or semicolons. Lines starting with `#` are
header lines. From the header it takes:

- **the axis**, from the column names written by pyFAI and Dioptas: `2th_deg`, `2th_rad`,
  `d_A`, `d_nm`, `q_A^-1`, `q_nm^-1`. Positions are converted to degrees, Å or Å⁻¹;
- **the wavelength**, from `wavelength_m:` (Dioptas), the PONI block written by pyFAI, or a
  line such as `Wavelength: 0.3738 A` (units m, nm or Å; a bare value below 10⁻⁶ is read in
  metres).

When the axis or the wavelength is missing, a dialog asks for them. The wavelength can be typed
in Å or as an energy in keV; leave it empty if it is unknown: the profile then stays on its own
axis and cannot be shown on the others. With several such files, **Use for the other file(s) as
well** answers once for all.

Rows with a NaN or infinite value are skipped, with a warning in the status bar. Nothing else is
changed: no background subtraction, smoothing or resampling.

### Profiles panel

The selected profile is the one that is fitted. The tick box next to each profile shows or hides
it; the box in the header acts on all of them. Click the colour bar to pick another colour. Right-click a profile to remove it.

The toolbar sets the **axis** (2θ, d or q), the **log intensity** scale and the vertical
**offset** between successive profiles.

## Crystals

### Adding a crystal

- **Library**: 17 common phases (pressure standards such as Au, Pt, MgO, Re;
  pressure media such as NaCl, Ne, Ar; calibrants such as CeO₂, LaB₆, Si). Type in the search
  field to filter by name, formula, category or space group; Enter adds the first match.
- **CIF**: **Crystals ▸ Import CIF…**, or drop `.cif` files on the window. Problems that can be
  corrected (rounded coordinates, missing occupancies…) are reported in the status bar. For a
  file with several data blocks, the first structure is read.
- **New crystal**: an empty cubic crystal, to be completed in the structure editor.

### Crystal list and structure editor

Click a crystal to make it **active**: its lines are drawn thicker, and it is the one that is
moved and fitted. ↑/↓ change the active crystal. Double-click opens the **structure editor**:
name, formula, space group (number or symbol, or **Browse…** among the 230 groups and their
settings), cell and atoms. Click the colour bar to pick another colour. Right-click a crystal to export it as CIF or remove it.

### Calculated intensities

Bar heights follow the relative intensities calculated from the structure: |F|² with X-ray
form factors and the displacement parameters of the sites, the multiplicity, and the Lorentz
factor of a powder ring. The polarisation factor is off by default, since pyFAI and Dioptas
usually correct it (**Crystals ▸ Polarisation factor in intensities**). Anomalous scattering,
absorption and preferred orientation are not modelled: the intensities help recognise a phase,
they are not refined. A crystal without atoms has bars of equal height.

In the toolbar, **Calc. intensities** can be unticked to draw every bar at the same height,
**hkl labels** writes the indices at the foot of the bars, and **Full-height lines** extends
each line faintly to the top of the plot.

## Setting the cell by hand

The fits look for each peak near its calculated position, so the cell must first be close.

| Gesture | Effect |
|---|---|
| Drag a line of the active crystal | Scales the whole cell so that this line follows the pointer |
| Shift + drag | Changes only the parameter chosen in the Inspector ("Shift + drag moves only"), e.g. c of a hexagonal cell |
| ← / → | Scales the cell by 10⁻⁴ (×10 with Shift) |
| Cell fields of the Inspector | Type a value, drag the field or use the wheel (Shift: coarser) |
| V/V₀ slider | Isotropic compression relative to the reference cell |
| **Reference** / **Last refined** | Back to the cell of the CIF or library, or to the last refined cell applied |

Only the free parameters of the space group can change; tied and fixed ones follow.

## Fitting peaks and refining the cell

**Fit peaks** fits the ticked lines of the active crystal that fall on the selected profile.
Each line is fitted in its own window, centred on its calculated position, with a peak shape
and a local background. The cell is then refined from the fitted positions.

### Settings

| Setting | Meaning | Default |
|---|---|---|
| Profile | Pseudo-Voigt or Pearson VII; the split variants have a different width and shape on each side of the maximum | Pseudo-Voigt |
| Background | Constant or linear, local to the fit window | Linear |
| Search range ± | Half-width of the fit window, in the unit of the profile axis | 0.1° (2θ), 0.0015 Å (d), 0.0075 Å⁻¹ (q) |
| Initial FWHM | Starting width; unticked, half the search range | unticked |
| Decomposition | Lines whose windows overlap are fitted together, with one shared background | off |
| Cell weights | Weights of the lines in the refinement (see below) | 1/sin²2θ |

The peak position stays inside its window, and the width below four search ranges. Each fit is
started from several initial guesses and the best one is kept.

### Results

The table gives, for each line, the calculated and observed positions, the error (1σ), their
difference, the FWHM, the integrated area, the weight in the refinement and **R**, the mean
squared relative residual of the window, in %. Untick a line to leave it out of the next fit
and of the refinement; the refinement is updated at once. **Copy** puts the fitted lines on
the clipboard (tab-separated), **Export CSV…** writes them to a file.

Errors come from the covariance of the least-squares fit, scaled by the reduced χ² of the
window: profile intensities are normalised values, not counts, so the error scale is estimated
from the residuals.

### Cell refinement

The free cell parameters are refined by least squares on 1/d² of the fitted lines. Weights:

- **1/sin²2θ** (default): the same angular uncertainty for every line, propagated to 1/d²;
- **1/σ² of the fitted positions**: each line weighted by its own fit error;
- **uniform**.

The refined parameters, the volume and their errors are shown under the table. A parameter the
lines cannot determine (c from hk0 lines only) is reported. **Apply to crystal** sets the
refined cell as the crystal's cell; **Copy fitted cell** puts the refined parameters and volume
with their errors on the clipboard, as two tab-separated lines (names, then values).

## Le Bail fit

The **Peaks | Le Bail** switch at the right of the toolbar chooses what the bottom panel does.
In Le Bail mode, the whole profile is fitted at once: a Chebyshev background, and for each
phase its cell, its peak widths and one free intensity per line. No atomic structure is
needed, and overlapping lines of several phases are fitted together. Peak fits and Le Bail
results live side by side: each mode shows its own.

### Running a fit

1. Select the profile. It needs a wavelength.
2. Tick the crystals to include in the **Crystals** list: the visible crystals are the phases.
3. Set each cell by hand close to the peaks (see [Setting the cell by
   hand](#setting-the-cell-by-hand)). The fit refines from there; it does not find a cell
   that is far off (on a crowded profile, a cell 1 % off may already be too far).
4. If needed, restrict the range and exclude regions (below).
5. **Refine** (Ctrl+F). The fit frees the parameters in stages — background, cells, widths,
   peak shapes, then everything — and moves to the next stage when Rwp stops improving. The
   status line shows the stage, the cycle and Rwp; **Stop** keeps the result of the current
   cycle.
6. **Apply** on a phase's row sets its refined cell on the crystal (undoable).

The calculated profile is drawn over the data, with the difference below it.

### Settings

| Row | Setting | Effect |
|---|---|---|
| Range | **2θ range** | Fit only a window: ticking takes the plot view; set the bounds by hand or with **From view**. The background is a polynomial over the window only, which follows it much better than over the whole profile |
| Range | **Exclude regions** | While on, drag on the plot to leave a 2θ region out (diamond, gasket, unknown phase…); click a region to put it back; Esc or the button to finish. The regions are listed with a × each, and **Clear** removes them all |
| Model | **Background** | Terms of the Chebyshev polynomial |
| Model | **Initial FWHM** | Width of every peak at the start (2θ) |
| Model | **Weights** | 1/y (counting statistics), 1/σ² when the file gives uncertainties, or uniform |
| Free | **cells**, **widths** | What is refined; unticked, the cells stay as set by hand, or every peak keeps the initial FWHM |
| Free | **shared by all phases** | One set of widths for every phase (instrumental widths); steadier with several strong phases, but a weak phase may need its own |

The widths follow Caglioti, FWHM² = U tan²θ + V tanθ + W, and the shape is a pseudo-Voigt
whose Lorentzian fraction is η = η₀ + η₁·2θ. No width goes above 1°. There is **no 2θ zero
offset** and no sample displacement, as for the peak fits.

Excluded regions only remove points. A line whose centre falls in one cannot be measured: its
intensity is left at zero and the results list it under "Not fitted (excluded)".

### Results

The first line gives the agreement indices (rest the mouse on each for its formula):

- **Rwp**, weighted profile R: the main index, lower is better;
- **Rp**, the same without weights;
- **Rexp**, the Rwp a perfect model would reach given the counting noise;
- **χ²ᵣ** = (Rwp / Rexp)², about 1 when the model fits within the noise;
- **k**, the correlation factor of the residuals (below);
- the numbers of points (and excluded points) and of refined parameters.

Then one row per phase: its free cell parameters, its volume, the range of FWHM and the mean η
of its lines in the fit range (U, V, W, η₀, η₁ in the tooltip), and **Apply**. **Copy** puts
everything on the clipboard, tab-separated, with σ and k·σ in separate columns.

**Export…** saves the whole result as a JSON file: the profile (name, file, wavelength), the
settings of the refinement, the agreement indices (R in percent), the background coefficients,
and for each phase its space group, its cell and volume, its widths (each value with σ and k·σ),
and its reflections (hkl, multiplicity, d, 2θ, FWHM, η, extracted intensity). It also holds the
curves of the plot point by point on 2θ: observed, calculated, background, each phase alone, and
the difference (`null` in the excluded regions). Undefined values are `null`.

`scripts/plot_le_bail.py` draws a figure from that file in the usual style of publications
(observed points, calculated profile, one row of reflection ticks per phase, difference below;
needs Python with numpy and matplotlib):

```sh
python scripts/plot_le_bail.py run_le_bail.json                  # opens a window
python scripts/plot_le_bail.py run_le_bail.json -o figure.pdf    # pdf, svg, png…
python scripts/plot_le_bail.py run_le_bail.json --axis q --range 1.5 6 --phases
```

`--axis` chooses 2θ, d or q, `--range` the window shown, `--phases` adds each phase's
contribution, `--no-background` and `--no-stats` hide the background and the indices; `--help`
lists the rest.

The settings, the excluded regions and the result are saved in the project and are part of the
undo history.

### Reading the errors

The errors on the cells are **statistical**: they say how precisely the counting noise
determines a parameter *if the model were exact*. On real high-pressure data they are too small,
often by a factor of ten or more:

- neighbouring points share the misfit of the same peaks, so a profile holds far fewer
  independent observations than points;
- systematic errors do not show in χ²: with non-hydrostatic stress the lines do not share one
  cell, and the free widths and intensities absorb most of the misfit instead of leaving it in
  the residuals.

The results give a **correlation factor k** (after Bérar & Lelann, *J. Appl. Cryst.* 24, 1–5,
1991), computed from the autocorrelation of the weighted residuals. The cells are shown with
k·σ on their last digits: 3.88148(26) means 3.88148 ± 0.00026 Å; the tooltip of each value gives
σ and k·σ, and Copy gives both. k is about 1 when the residuals are pure noise and grows when
they are structured. k·σ is a better estimate than σ, but still a lower bound. For a realistic
uncertainty, compare with the peak-by-peak refinement: the scatter of the cells given by the
individual lines shows the distortions directly.

## Series

**Fit series** fits the active crystal on the **ticked** profiles, in the order of the Profiles
panel, with the current settings. It starts from the current cell of the crystal: set it on the
first ticked profile beforehand. Untick profiles to leave them out of the series; unticking the
first ones starts the series from a chosen profile.

- **chained** (default): each profile starts from the cell refined on the previous one, so the
  lines are followed along a compression. Profiles are fitted one after the other. A failed
  profile does not break the chain.
- **independent**: every profile starts from the crystal's cell; profiles are fitted in
  parallel.

Within a series, each profile is fitted again in windows re-centred on its refined cell until
the lines move by less than 2 % of the search range (at most four passes), so that a peak far
from the starting position is not cut by its window.

**Series…** opens the results: a map of the intensity of all profiles, the cell, volume,
position or FWHM of a line against the profile number, and a table. Click a profile on the
map, the plot or the table to select it and see its fit in the Fit panel. Unticking a line or
refitting the selected profile updates the series.

## Projects and undo

A project (`.ringo`) keeps the whole session: the profiles **with their data** (it opens even if
the `.xy` files have moved), the crystals and their cells, the fit settings, the last fit and
the series, and the Le Bail settings and result. Fits are stored as results: reopening shows the values that were saved, without
refitting.

**File ▸ Save Project** (Ctrl+S), **Save Project As…** (Ctrl+Shift+S) and **Open Project…**
(Ctrl+Shift+O). A project also opens with **Open…**, **Open Recent**, by dropping it on the
window, or from the command line. A star in the window title marks unsaved changes; Ringo
asks before closing or opening another project when work would be lost. A project written by
a newer version of Ringo is refused rather than read wrongly.

**Edit ▸ Undo** (Ctrl+Z) and **Redo** (Ctrl+Shift+Z or Ctrl+Y) cover cells, crystals, ticked
lines, fit settings, fits, Le Bail settings and results, series and loaded profiles. A drag, a
run of arrow keys, a whole series, an excluded region or a Le Bail refinement is one step. The view (axis, zoom, offset) and the selection are not part of the
history. Undo is unavailable while a fit, a series or a Le Bail refinement runs.

## Exported files

All exports are plain ASCII text: symbols are spelled out (`sigma`, `2theta (deg)`, `A^3`) so
that any program reads them. Numbers are written with full precision.

- **Fit table** (Fit panel ▸ Export CSV…): one row per fitted line (lines that were not
  fitted are left out): ticked, hkl, calculated and
  observed position, error, difference, FWHM, area, weight, relative residual. Positions are in
  the unit of the profile axis.
- **Series** (Series ▸ Export CSV…): one row per profile: status, free cell parameters and
  their errors, volume and its error, number of lines, reduced χ², starting volume, number of
  fit passes, then position, error and FWHM of every line.
- **CIF** (crystal list, right-click ▸ Export CIF…): the structure with its symmetry
  operations written out, so that any program reads the same setting.

## Mouse and keyboard

On the plot:

| Gesture | Effect |
|---|---|
| Left drag | Zoom on a rectangle (Le Bail, while drawing excluded regions: exclude a region) |
| Middle drag | Pan |
| Wheel | Zoom around the pointer |
| Right click | Zoom out by 2 |
| Double-click | Full view |
| Pointer on a line | Crystal, hkl, d and calculated intensity |

The line under the plot gives the pointer position in 2θ, d and q.

| Shortcut | Action |
|---|---|
| Ctrl+O | Open profiles or a project |
| Ctrl+Shift+O | Open a project |
| Ctrl+S / Ctrl+Shift+S | Save the project / under another name |
| Ctrl+Z / Ctrl+Shift+Z or Ctrl+Y | Undo / redo |
| Ctrl+L | Add a crystal from the library |
| Ctrl+I | Import a CIF |
| Ctrl+F | Fit peaks, or Refine in Le Bail mode |
| Ctrl+Backspace | Remove the selected profile |
| ← / → (Shift: ×10) | Move the lines of the active crystal |
| ↑ / ↓ | Previous or next crystal |
| Ctrl++ / Ctrl+- / Ctrl+0 | Larger, smaller, 100 % interface |
| F1 | Help |

On macOS, ⌘ replaces Ctrl. The arrow keys act on the crystals only when no text field is being
edited. The interface size is also in **View ▸ Interface size**.

## Conventions and limits

- Units: lengths in Å, angles in degrees, volumes in Å³, q = 2π/d in Å⁻¹.
- **No 2θ zero offset**, neither refined nor as an option: on high-pressure data it is
  correlated with the cell. The 2θ scale is the one of the integration; correct the calibration
  there if needed.
- No processing of the profiles. The background exists only inside each fit window.
- Peaks are fitted line by line, or the whole profile in Le Bail mode; there is no Rietveld
  refinement.
- Equations of state and pressure are not part of this version.

## Troubleshooting

- **Dropping files does nothing (Linux, Wayland).** Ringo runs through X11 (XWayland) by
  default because native Wayland windows do not accept dropped files yet. Setting
  `RINGO_WAYLAND=1` gives a native Wayland window (sharper with fractional scaling) without
  drag and drop; use **File ▸ Open…** then.
- **"d sampling is very coarse".** A profile integrated on the d axis over a very wide range
  has too few points per peak at small d. Integrate again over a narrower d range, or on 2θ.
- **No file dialog opens (Linux).** Ringo asks the desktop for its file dialogs through
  xdg-desktop-portal. On a minimal desktop, install `xdg-desktop-portal` and
  `xdg-desktop-portal-gtk`, or drop the files on the window.
- **Ringo does not start and reports a graphics problem.** It draws with the graphics card
  (Vulkan, DirectX 12 or Metal): update the graphics driver, or run Ringo on the computer itself
  rather than through a remote desktop.
- **A line cannot be fitted.** Its window may hold too few points for the parameters, or no
  intensity above the background: check the search range and the cell. Hover "failed" in the
  table to read the reason.
- **Preferences** (recent files, last folder and wavelength, plot options, panels, interface
  size) are kept between sessions, with the window size and position.
