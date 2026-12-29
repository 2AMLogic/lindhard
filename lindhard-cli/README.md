# lindhard-cli

The `lindhard` binary: one TOML input in, `summary.json` and CSV profiles out.
It is a thin front end over the [`lindhard`](https://github.com/2AMLogic/lindhard/blob/main/lindhard/README.md) library.
`lindhard --help` lists the subcommands.

From the repository root:

```sh
cargo run --release -p lindhard-cli -- run examples/b_5keV_si.toml --out out/b_5keV_si
```

The subcommands, the input schema, the output files and the reproducibility
guarantees are documented in
[`docs/cli.md`](https://github.com/2AMLogic/lindhard/blob/main/docs/cli.md). Example inputs are in
[`examples/`](https://github.com/2AMLogic/lindhard/blob/main/examples/README.md).
