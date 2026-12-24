# Documentation

The physics manual (one page per model: equations, assumptions, validity,
references) and the user guide (install, a first run, the input and output
reference) are an mdBook under [`../book/`](../book/), published at
<https://2amlogic.github.io/lindhard/>. Build it locally with
`mdbook build book`. The book includes `cli.md` and `stopping-models.md`
from this directory rather than copying them, so edit them here.

| Document | What |
|---|---|
| [`architecture.md`](architecture.md) | Design intent: crate shape, module plan, and which milestone delivers each part |
| [`cli.md`](cli.md) | The `lindhard` command: subcommands, TOML input schema, output files, reproducibility |
| [`python.md`](python.md) | The `lindhard` Python package: classes, NumPy outputs, TOML round trip, error mapping |
| [`damage-export-format.md`](damage-export-format.md) | The versioned damage-map exchange file: header keys, columns, per-column units |
| [`srim-export-format.md`](srim-export-format.md) | The SRIM-style files of `lindhard export-srim`: the line-by-line layout, the page of the SRIM book behind each, and what a run must hold for a file to be written |
| [`stopping-models.md`](stopping-models.md) | Electronic stopping models, their validity ranges, sources, and the terms declined or deferred |
| [`stopping-data-format.md`](stopping-data-format.md) | The CSV format for measured stopping points (per-point citation and uncertainty), its validation rules, and the model comparison |
| [`crystal-orientation.md`](crystal-orientation.md) | Crystal targets: the cubic lattice model, the tilt/twist/wafer-rotation conventions (with a figure) and beam divergence sampling |
| [`structure-file.md`](structure-file.md) | What a reader of a shared layer-structure file needs to build a `Stack`: entry face, open layer, lateral extent, and the material's density, formula and phase. lindhard's answers to four questions (#1073), not a reader |
| [`muffin-tin-deferral.md`](muffin-tin-deferral.md) | Why the muffin-tin potential for condensed targets is deferred, and what lifts the deferral |
| [`screen-oxide.md`](screen-oxide.md) | Screen-oxide characterization of the substrate channeling tail: command, setup, measured baselines, what is and is not supported |
| [`validation.md`](validation.md) | The three validation levels (analytic, oracle, experiment), current results and known deviations |
| [`benchmarks.md`](benchmarks.md) | How to run the benches, what they measure, and first numbers |
| [`gpu-feasibility.md`](gpu-feasibility.md) | The GPU decision (defer): wgpu / CubeCL / CUDA on determinism, licence and a prototype kernel benchmark |
| [`data-provenance.md`](data-provenance.md) | One row per dataset in the tree: origin, citation and terms |
| [`prior-art.md`](prior-art.md) | Survey of open and closed ion and electron transport codes |
| [`history.md`](history.md) | A historical note, from the 1947 neutron histories to lindhard |

The project rules are in [`../CONTRIBUTING.md`](../CONTRIBUTING.md) and the
roadmap in [`../WORK_PLAN.md`](../WORK_PLAN.md).
