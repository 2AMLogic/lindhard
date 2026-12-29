# lindhard

**A clean-room, MIT-licensed Rust engine for Monte Carlo transport of ions and
electrons in matter.** It computes implantation range profiles, damage,
sputtering and backscatter for ions, and energy deposition for low-energy
electrons. SRIM/TRIM covers the same problem class, and lindhard aims to be a
complete open replacement for it: it shares none of SRIM's code, and it uses
SRIM's published data (cited) alongside the primary literature.

> **Current release: [v0.1.0](https://github.com/2AMLogic/lindhard/releases/tag/v0.1.0).** The amorphous ion core (milestone
> M0) is the most mature part, with the electron engine (M1), crystalline
> targets (M2) and dynamic composition and geometry (M3) under active
> development. Milestones and their state are tracked in
> [`WORK_PLAN.md`](WORK_PLAN.md), the design in
> [`docs/architecture.md`](docs/architecture.md). Known deviations from
> published data and from other codes are reported, not hidden, in
> [`docs/validation.md`](docs/validation.md).

## Quick start

```sh
cargo run -p lindhard-cli -- check examples/b_5keV_si.toml
cargo run --release -p lindhard-cli -- run examples/b_5keV_si.toml --out out/b_5keV_si
```

`run` writes `summary.json` and CSV profiles into the output directory. The
input schema and output layout are in [`docs/cli.md`](docs/cli.md); more
inputs are in [`examples/`](examples/README.md).

## Why another code

Some open codes already handle parts of this problem well. The gaps are in
license and scope:

- **SRIM/TRIM** is closed source, Windows-only and non-commercial. It treats
  every target as amorphous and as fixed, so the target never changes with
  dose.
- **Crystalline implant simulation** is not available in any open, maintained
  code. That covers channeling under tilt and twist, screen oxides, and damage
  that builds up to amorphization. Today it means IMSIL, Crystal-TRIM, MARLOWE
  or commercial TCAD.
- **Ion codes that are open** are mostly copyleft (RustBCA, iradina, IM3D);
  OpenTRIM (MIT) is the permissive exception.
- **Low-energy electron transport** (eV–50 keV, for e-beam lithography
  proximity functions, SEM and EBIC) has one permissive open code, Nebula, and
  it has stalled. The reference physics lives inside Geant4 or AGPL codes.

lindhard aims to be **permissive, embeddable, fast, reproducible and
validated**:

- MIT license, with no copyleft dependency anywhere in the build.
- A library first; the CLI, the Python bindings and the WebAssembly build sit on
  top of it.
- Every ion runs on its own seeded random stream, so results do not depend on
  the thread count.
- Every model is checked against analytic limits, independent codes and
  published measurements ([`docs/validation.md`](docs/validation.md)).

[`docs/prior-art.md`](docs/prior-art.md) is the survey this project starts
from. [`docs/history.md`](docs/history.md) traces the method back to the
1947 Los Alamos neutron histories.

The name honours Jens Lindhard. His LSS theory is the standard theory of ion
range, he did the foundational work on channeling, and his dielectric function
is the starting point for inelastic electron scattering. Between them those
cover both halves of this project.

## Layout

| Path | What |
|---|---|
| [`lindhard/`](lindhard/README.md) | The library: materials, potentials, stopping, transport, tallies |
| [`lindhard-cli/`](lindhard-cli/README.md) | `lindhard` binary: TOML in, JSON/CSV out |
| [`lindhard-py/`](lindhard-py/README.md) | `lindhard` Python package (pyo3 + maturin): NumPy arrays out, same TOML schema |
| [`lindhard-wasm/`](lindhard-wasm/README.md) | WebAssembly build and the static simulator page, with its quick range calculator (wasm-bindgen) |
| [`examples/`](examples/README.md) | Example CLI inputs |
| [`book/`](book/README.md) | Source of the lindhard book (physics manual and user guide), built with mdBook |
| [`tools/`](tools/README.md) | Developer tools: profiling helpers |
| [`validation/`](validation/README.md) | Validation harness: oracle runner, experimental datasets, results |
| [`docs/`](docs/README.md) | Design, physics and project documentation (index below) |

## Documentation

- [The lindhard site](https://2amlogic.github.io/lindhard/) (landing page in
  [`site/`](site/); the book is in [`book/`](book/)): the physics manual, one page per model, and the user
  guide, including a [first run](book/src/guide/first-run.md) from start to
  finish.
- [`docs/architecture.md`](docs/architecture.md): design and module plan.
- [`docs/cli.md`](docs/cli.md): the `lindhard` command, input schema and outputs.
- [`docs/stopping-models.md`](docs/stopping-models.md): electronic stopping
  models, their validity ranges and sources.
- [`docs/validation.md`](docs/validation.md): validation plan and current results.
- [`docs/benchmarks.md`](docs/benchmarks.md): how performance is measured, and
  first numbers.
- [`docs/data-provenance.md`](docs/data-provenance.md): where every dataset
  comes from.
- [`docs/python.md`](docs/python.md): the Python bindings.
- [`docs/README.md`](docs/README.md): the full documentation index.
- [`docs/prior-art.md`](docs/prior-art.md) and
  [`docs/history.md`](docs/history.md): the survey and the lineage.

## Contributing

Read [`CONTRIBUTING.md`](CONTRIBUTING.md) first. It sets out the **clean-room
rule**: what may be learned from other codes, what may be ported, and what may
never enter this tree.

## License

MIT. See [`LICENSE`](LICENSE).
