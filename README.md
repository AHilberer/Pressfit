# Pressfit

Desktop application for fitting synchrotron X-ray powder diffraction peaks, refining unit
cells and determining pressure from isothermal equations of state. A modern, cross-platform
replacement for [PDIndexer](https://github.com/seto77/PDIndexer), written in Rust with egui.

The roadmap, scope decisions and session log are in [PLAN.md](PLAN.md) (in French).

## Layout

| Crate | Role |
|---|---|
| `crates/pressfit-core` | Profiles, axis conversions, peak fitting, equations of state (no GUI) |
| `crates/pressfit-cryst` | Unit cells, space groups, reflections, CIF |
| `crates/pressfit-io` | `.xy` reader, result export |
| `crates/pressfit-app` | Desktop application (binary `pressfit`) |

## Build

Requires a Rust toolchain from [rustup](https://rustup.rs); `rust-toolchain.toml` selects stable
with `rustfmt` and `clippy`.

```sh
cargo run -p pressfit-app        # run the application
cargo test --workspace           # run all tests
cargo clippy --workspace --all-targets -- -D warnings
cargo fmt --all
```

## Licence

MIT, see [LICENSE](LICENSE).
