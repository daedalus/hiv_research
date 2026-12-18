#!/usr/bin/env bash
# Model-check the TLA+ specs with TLC.
# Usage: formal/run_tlc.sh
# The jar version is pinned so a model-check is reproducible; override with
# TLA_VERSION=... when a newer TLC is needed.
set -euo pipefail
cd "$(dirname "$0")"

TLA_VERSION="${TLA_VERSION:-1.8.0}"
TLA_URL="https://github.com/tlaplus/tlaplus/releases/download/v${TLA_VERSION}/tla2tools.jar"

if [ ! -f tla2tools.jar ]; then
  echo "Downloading tla2tools.jar ${TLA_VERSION}..."
  curl -fsSL -o tla2tools.jar "$TLA_URL"
fi

<<<<<<< HEAD
for panel in CoveragePanel CoveragePanel2 CoveragePanel3 EscapeSelectionPanel NestedCVPanel StratifiedRankPanel EnvRobustPanel DmsQuartilePanel DmsQuartilePanel2 EnvMapPanel CigarWalkPanel FairUniversePanel DesignOrthPanel; do
=======
for panel in CoveragePanel CoveragePanel2 CoveragePanel3 EscapeSelectionPanel NestedCVPanel StratifiedRankPanel EnvRobustPanel DmsQuartilePanel DmsQuartilePanel2 EnvMapPanel EpitopeContactsPanel; do
>>>>>>> master
  echo "== TLC: $panel =="
  java -XX:+UseParallelGC -cp tla2tools.jar tlc2.TLC \
    -config "${panel}.cfg" -workers 1 -nowarning "${panel}.tla" \
    | sed 's/\x1b\[[0-9;]*m//g' | grep -E "Model checking|Error|error|distinct states"
done
