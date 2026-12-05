# Installing

lindhard is pre-release (0.0.x): expect breaking changes between versions.
It is pure Rust with no C or Fortran dependencies in the default build.

## Install a release

- Prebuilt binaries for Linux (x86_64, aarch64), macOS (Intel, Apple
  Silicon) and Windows (x86_64) are attached to each
  [GitHub release](https://github.com/2AMLogic/lindhard/releases), with a
  `SHA256SUMS` file.
- With a Rust toolchain, install the command from crates.io:

  ```sh
  cargo install --locked lindhard-cli    # puts `lindhard` on your PATH
  ```

  The library is the [`lindhard`](https://crates.io/crates/lindhard) crate.

To work on lindhard itself, or to run unreleased changes, build from source
as below.

## Prerequisites

- A stable Rust toolchain. The repository's `rust-toolchain.toml` selects
  the stable channel, so [rustup](https://rustup.rs) installs the right one
  on first use.
- git.

## Build

```sh
git clone https://github.com/2AMLogic/lindhard.git
cd lindhard
cargo build --release -p lindhard-cli
```

The binary is `target/release/lindhard`. Build in release mode for real
runs; a debug build is many times slower. You can run it in place, through
cargo, or install it into cargo's binary directory:

```sh
target/release/lindhard --version
cargo run --release -p lindhard-cli -- --version
cargo install --path lindhard-cli      # puts `lindhard` on your PATH
```

`--version` prints the crate version and the `git describe` of the source it
was built from, for example `lindhard 0.0.1 (c2da637)`. The same two values
are written into every `summary.json`, so a result can be traced to the
binary that produced it.

## Commands

```text
lindhard check input.toml                  # parse and validate, no transport
lindhard run input.toml --out dir/         # run, write dir/summary.json and CSVs
lindhard run input.toml --out dir/ --ions 200 --seed 7 --threads 4
lindhard exposure --shots shots.csv --psf-parameters psf.csv \
    --x0-m=-5e-7 --y0-m=-5e-7 --dx-m 1e-8 --dy-m 1e-8 --nx 100 --ny 100 \
    --out dir/                             # dose of a shot list from a PSF
lindhard stopping-table input.toml --out dir/  # stopping powers and CSDA range
lindhard --version
```

`--ions` and `--seed` override `run.ions` and `run.seed`, and the output
records the override. `--threads` overrides `run.threads` and never changes
the results. The [first run](first-run.md) walks through `check` and `run`.
`exposure` and `stopping-table` are described in
[`docs/cli.md`](https://github.com/2AMLogic/lindhard/blob/main/docs/cli.md),
in the sections "Exposure: `lindhard exposure`" and "Stopping tables:
`lindhard stopping-table`".

## The library

The physics is in the `lindhard` library crate; the command line is a thin
front end on it. To browse the library API:

```sh
cargo doc -p lindhard --open
```
