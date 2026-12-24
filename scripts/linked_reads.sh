#!/usr/bin/env bash
# Spot checks on the accession of origin. The experimental neighborhoods
# were selected first, using only the two masked protein probes.
set -euo pipefail
export PATH="$PWD/env/bin:$PATH"
d=work/reassessment/extension
out=results/extension
mkdir -p "$d"
if [[ $# == 0 ]];then
    g++ -O3 -Wall -Wextra -pedantic -std=c++17 scripts/read_support.cpp -o "$d/verify"
    awk -F '\t' 'NR>1 && $8!="-" && $2!~/^Ga/{print $2}' "$out/contexts.tsv"|LC_ALL=C sort -u > "$d/runs"
    xargs -P "${JOBS:-3}" -n1 bash "$0" < "$d/runs"
    exit 0
fi
run=$1
if [[ -f "$d/$run.match" && "${REFRESH:-0}" != 1 ]];then wc -l "$d/$run.match";exit 0;fi
function stream_metagenome_reads {
    if [[ -f "${CACHE:-}/$run.tab.zst" ]];then
        zstd -dc "$CACHE/$run.tab.zst"
    else
        vdb-dump "data/study_reads/$run.sra" -f tab -C READ,READ_LEN
    fi
}
stream_metagenome_reads | "$d/verify" "$out/anchors.tsv" > "$d/$run.tmp" 2> "$d/$run.stats"
mv "$d/$run.tmp" "$d/$run.match"
wc -l "$d/$run.match"
