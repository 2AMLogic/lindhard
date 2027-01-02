# tools

Developer tools and version pins.

| Path | What |
|---|---|
| `klayout-tools.pin` | Link to the [pin compiled into the CLI](../lindhard-cli/src/import_layout/klayout-tools.pin). Bump it in its own change and rerun `cargo test -p lindhard-cli --test import_layout -- --ignored` (the book's [Layout cross-section import](../book/src/guide/layout-import.md) page) |
| `profile/` | Profiling helpers (`sigprof_sampler.rs`, `perf_to_svg.py`); how they are used is in [`docs/benchmarks.md`](../docs/benchmarks.md) |
