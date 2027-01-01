# tools

Developer tools that are not part of any crate.

| Path | What |
|---|---|
| `klayout-tools.pin` | The one pinned version of the `klayout-tools` package, which reads layouts for `lindhard import-layout`. Bump it in its own change and rerun `cargo test -p lindhard-cli --test import_layout -- --ignored` (the book's [Layout cross-section import](../book/src/guide/layout-import.md) page) |
| `profile/` | Profiling helpers (`sigprof_sampler.rs`, `perf_to_svg.py`); how they are used is in [`docs/benchmarks.md`](../docs/benchmarks.md) |
