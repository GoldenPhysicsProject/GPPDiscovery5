#!/usr/bin/env bash
# Usage: bench/smoke/run_smoke.sh /path/to/GPPVerify
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
gv="${1:?path to a GPPVerify clone}"
echo "== date: $(date -u +%FT%TZ)"
echo "== python-flint"; python3 "$here/smoke_arb.py"
echo "== lean ($(cat "$gv/lean-toolchain"))"; (cd "$gv" && lake env lean "$here/Smoke.lean")
echo "== ALL OK"
