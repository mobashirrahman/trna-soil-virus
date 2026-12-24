#!/usr/bin/env bash
set -euo pipefail
export PATH="$PWD/env/bin:$PATH"
d=work/reassessment/close
mkdir -p "$d"
if [[ $# == 0 ]];then
    python3 scripts/close_reads.py --prepare-only
    g++ -O3 -std=c++17 -Wall -Wextra -pedantic scripts/read_support.cpp -o "$d/verify"
    printf "%s\n" SRR14194035 SRR14194062 SRR14194065 SRR14194037 SRR14194039 SRR14194067 |xargs -P "${JOBS:-3}" -n1 bash "$0"
    python3 scripts/close_reads.py --collect
    exit 0
fi
run=$1
if [[ -f "${CACHE:-}/$run.tab.zst" ]];then
    zstd -dc "$CACHE/$run.tab.zst"
else
    vdb-dump "data/study_reads/$run.sra" -f tab -C READ,READ_LEN
fi | "$d/verify" results/close_comparison/anchors.tsv > "$d/$run.tmp" 2> "$d/$run.stats"
mv "$d/$run.tmp" "$d/$run.hits"
wc -l "$d/$run.hits"
