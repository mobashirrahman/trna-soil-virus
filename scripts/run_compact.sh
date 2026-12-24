#!/usr/bin/env bash
# Recalculate the principal and supplementary results from compact observations.
# No calls to the network. The script runs in the current repository copy.
set -euo pipefail
export LC_ALL=C.UTF-8
export PYTHONHASHSEED=0
py="${PYTHON:-python3}"
d=work/reassessment
mkdir -p "$d/hom"
g++ -O3 -Wall -Wextra -pedantic -std=c++17 scripts/codon_compare.cpp -o "$d/codon_compare"
for task in summarize_bodies read_tables check_flanks compare_frames neighborhoods phase_compare linked_phase linked_counts marker_audit capsid_first close_reads close_alignment marine_compare marine_pairs; do
    echo "Recomputing $task"
    "$py" "scripts/$task.py"
done
"$py" scripts/check_alignment.py --only controls
if [[ -n "${LASTAL:-}" ]] || { command -v lastal >/dev/null && command -v lastdb >/dev/null; } || [[ -x "$d/thirdparty/usr/lib/last-align/lastal-avx2" ]]; then
    "$py" scripts/check_alignment.py --only last
    "$py" scripts/phase_compare.py
else
    echo "Retained LAST alignment results used. LAST binaries were not found."
fi
"$py" scripts/verify_study.py
"$py" -m unittest discover -s tests -v
