#!/bin/bash
# Reproduce the HIV-host fusion detection demo.
#   ./demo_hiv_fusion.sh [output_dir]
# Requires the HIV-aware reference (JAFFA-version-2.5/ref_hiv).
set -euo pipefail
J=/home/dclavijo/my_code/hiv_research/JAFFA-version-2.5
CHIMERAS=/media/nfs_op/backup/dclavijo/jaffa_ref_build/hiv/chimeras.fasta
OUT=${1:-/tmp/opencode/jaffa_hiv_demo}

if [ ! -f "$CHIMERAS" ]; then
    echo "missing $CHIMERAS - regenerate with scripts/build_hiv_reference.py --ref-dir <build dir>" >&2
    exit 1
fi

rm -rf "$OUT" && mkdir -p "$OUT" && cd "$OUT"
"$J/run_jaffa.sh" -n 4 "$J/JAFFA_direct_hiv.groovy" "$CHIMERAS"

echo
echo "================= per-sample summary ================="
cut -f1,11,13,15,16,24 "$OUT/chimeras/chimeras.summary" 2>/dev/null || cat "$OUT/chimeras/chimeras.summary"
echo
echo "================= compiled results ================="
cat "$OUT/jaffa_results.csv"
