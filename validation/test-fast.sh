#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/.."
python3 validation/experiments/test_run.py
python3 validation/experiments/test_se_yield.py
python3 validation/experiments/test_se_yield_candidates.py
python3 validation/experiments/test_backscatter.py
python3 validation/experiments/test_bremsstrahlung.py
python3 validation/oracles/test_run_electron.py
python3 validation/oracles/test_bench_electron.py
python3 validation/lib/test_lindhard_cli.py
python3 validation/lib/test_dataset_checks.py
python3 validation/lib/test_oracle.py
