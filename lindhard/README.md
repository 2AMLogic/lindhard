# lindhard (library)

The library crate. All the physics lives here; the
[`lindhard` command](https://github.com/2AMLogic/lindhard/blob/main/lindhard-cli/README.md) and the Python bindings sit on
top of it. See the "Modules" table in
[`docs/architecture.md`](https://github.com/2AMLogic/lindhard/blob/main/docs/architecture.md) for an overview
of module responsibilities.

## Tests and benches

- `tests/`: integration tests, including determinism across thread counts.
- `tests/validation/`: the level-1 validation harness, a `cargo test` target
  ([`docs/validation.md`](https://github.com/2AMLogic/lindhard/blob/main/docs/validation.md)).
- `examples/`: small example programs (`cargo run -p lindhard --example <name>`).
- `benches/`: criterion benches, local only
  ([`docs/benchmarks.md`](https://github.com/2AMLogic/lindhard/blob/main/docs/benchmarks.md)).
