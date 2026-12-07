#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/.."
for suite in validation/experiments/test_*.py validation/oracles/test_*.py validation/lib/test_*.py; do
  python3 "$suite"
done
