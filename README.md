<p align="center">
  <img src="crates/ringo-app/assets/ringo.svg" alt="Ringo icon" width="128">
</p>

<h1 align="center">Ringo</h1>

Desktop application for synchrotron X-ray powder diffraction: fits the peaks of integrated
profiles line by line and refines the unit cell of the phases, with errors, or fits the whole
profile with several phases (Le Bail). Written in Rust
with egui; tested on Linux and Windows.

- Reads `.xy` profiles from pyFAI and Dioptas (2θ, d or q, wavelength from the header).
- Crystals from a built-in library or CIF files, with calculated line intensities; cell set by
  hand by dragging lines on the plot.
- Peak fits (pseudo-Voigt, Pearson VII, symmetric or split) with a local background and
  optional decomposition of overlapping lines; cell refinement on the fitted positions.
- Le Bail fits of the whole profile, several phases at once: Chebyshev background, Caglioti
  widths, free intensities, staged refinement, 2θ range and excluded regions; JSON export of
  the whole result, with a script for publication-style plots (`scripts/plot_le_bail.py`).
- Series of profiles fitted in one go, with maps and plots of the results.
- Projects that keep the whole session, undo and redo, CSV and CIF export.

**Documentation:** [user guide](docs/user-guide.md); in the application, Help ▸ Ringo Help
(F1).

## Download

Each new minor version (1.0, 1.1, …) is published on the
[Releases](https://github.com/AHilberer/Ringo/releases) page with two files:

- **Linux**: `Ringo-<version>-x86_64.AppImage`. Make it executable
  (`chmod +x Ringo-*.AppImage`) and run it. Needs glibc 2.28 or newer (RHEL/AlmaLinux 8,
  Ubuntu 20.04, Debian 10 and later).
- **Windows**: `Ringo-<version>-windows-x86_64.exe`, a single executable with nothing to
  install. Windows SmartScreen may warn on first start, as the file is not signed: "More info" ▸
  "Run anyway".

## Build and run

Requires a Rust toolchain from [rustup](https://rustup.rs); `rust-toolchain.toml` selects
stable with `rustfmt` and `clippy`.

```sh
cargo run --release -p ringo-app              # build and start the application
cargo build --release -p ringo-app            # binary in target/release/ringo
target/release/ringo run.ringo                 # files given on the command line are opened
```

## Development

```sh
cargo fmt --all
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace
```

| Crate | Role |
|---|---|
| `crates/ringo-core` | Profiles, axis conversions, peak shapes, peak fitting, least squares |
| `crates/ringo-cryst` | Unit cells, space groups, reflections, intensities, cell refinement, CIF |
| `crates/ringo-io` | `.xy` reader, CSV export |
| `crates/ringo-app` | Desktop application (binary `ringo`) |

Only `ringo-app` depends on the user interface. Reference values used by the tests are in
`tests/data/`. The roadmap, design decisions and work log are in [PLAN.md](PLAN.md) (in
French).

## Licence

MIT, see [LICENSE](LICENSE).
