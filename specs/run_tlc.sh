#!/usr/bin/env bash
# Model-check the TLA+ specs with TLC.
# Usage: specs/run_tlc.sh
set -euo pipefail
cd "$(dirname "$0")/.."

if [ ! -f tools/tla2tools.jar ]; then
  echo "Downloading tla2tools.jar..."
  mkdir -p tools
  curl -sSL -o tools/tla2tools.jar \
    https://github.com/tlaplus/tlaplus/releases/latest/download/tla2tools.jar
fi

for panel in CoveragePanel CoveragePanel2; do
  echo "== TLC: $panel =="
  java -XX:+UseParallelGC -cp tools/tla2tools.jar tlc2.TLC \
    -config "specs/${panel}.cfg" -workers 1 -nowarning "specs/${panel}.tla" \
    | sed 's/\x1b\[[0-9;]*m//g' | grep -E "Model checking|Error|error|distinct states"
done
