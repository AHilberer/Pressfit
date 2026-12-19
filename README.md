# Pressfit

Desktop application for synchrotron X-ray powder diffraction: fits the peaks of integrated
profiles line by line and refines the unit cell of the phases, with errors. Written in Rust
with egui; tested on Linux and Windows.

- Reads `.xy` profiles from pyFAI and Dioptas (2θ, d or q, wavelength from the header).
- Crystals from a built-in library or CIF files, with calculated line intensities; cell set by
  hand by dragging lines on the plot.
- Peak fits (pseudo-Voigt, Pearson VII, symmetric or split) with a local background and
  optional decomposition of overlapping lines; cell refinement on the fitted positions.
- Series of profiles fitted in one go, with maps and plots of the results.
- Projects that keep the whole session, undo and redo, CSV and CIF export.

**Documentation:** [user guide](docs/user-guide.md); in the application, Help ▸ Pressfit Help
(F1).

## Download

Each new minor version (1.0, 1.1, …) is published on the
[Releases](https://github.com/AHilberer/Pressfit/releases) page with two files:

- **Linux**: `Pressfit-<version>-x86_64.AppImage`. Make it executable
  (`chmod +x Pressfit-*.AppImage`) and run it. Needs glibc 2.35 or newer (Ubuntu 22.04, Debian 12,
  Fedora 36 and later).
- **Windows**: `Pressfit-<version>-windows-x86_64.exe`, a single executable with nothing to
  install. Windows SmartScreen may warn on first start, as the file is not signed: "More info" ▸
  "Run anyway".

## Build and run

Requires a Rust toolchain from [rustup](https://rustup.rs); `rust-toolchain.toml` selects
stable with `rustfmt` and `clippy`.

```sh
cargo run --release -p pressfit-app              # build and start the application
cargo build --release -p pressfit-app            # binary in target/release/pressfit
target/release/pressfit run.pfit                 # files given on the command line are opened
```

## Development

```sh
cargo fmt --all
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace
```

| Crate | Role |
|---|---|
| `crates/pressfit-core` | Profiles, axis conversions, peak shapes, peak fitting, least squares |
| `crates/pressfit-cryst` | Unit cells, space groups, reflections, intensities, cell refinement, CIF |
| `crates/pressfit-io` | `.xy` reader, CSV export |
| `crates/pressfit-app` | Desktop application (binary `pressfit`) |

Only `pressfit-app` depends on the user interface. Reference values used by the tests are in
`tests/data/`. The roadmap, design decisions and work log are in [PLAN.md](PLAN.md) (in
French).

## Licence

MIT, see [LICENSE](LICENSE).
