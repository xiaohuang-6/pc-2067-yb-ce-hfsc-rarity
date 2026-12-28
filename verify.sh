#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TMPDIR_BIN="$(mktemp -d)"
trap 'rm -rf "$TMPDIR_BIN"' EXIT

g++ -std=c++17 -O3 -Wall -Wextra -Wpedantic "$ROOT/yb_ce_engine.cpp" -o "$TMPDIR_BIN/yb_ce_engine"
"$TMPDIR_BIN/yb_ce_engine" --out "$TMPDIR_BIN/production_summary_repro.json"

python3 -B "$ROOT/verify.py" --repro-json "$TMPDIR_BIN/production_summary_repro.json" --check-manifest
