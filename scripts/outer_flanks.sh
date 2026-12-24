#!/usr/bin/env bash
set -euo pipefail
export PATH="$PWD/env/bin:$PATH"
d=work/reassessment
out=results/replication
g++ -std=c++17 -O3 -Wall -Wextra -pedantic scripts/read_support.cpp -o "$d/read_support"
awk -F '\t' 'NR==FNR{if($5=="focal")x[$1]=1;next} FNR==1||($1 in x)' "$out/local_anchor_map.tsv" "$out/local_anchors.tsv" >"$d/outer.tsv"
[[ $(wc -l < "$d/outer.tsv") == 8 ]]
for run in SRR14194035 SRR14194062 SRR14194065; do
    (
    if [[ -n "${READ_CACHE:-}" ]]; then
        zstd -dc "$READ_CACHE/$run.tab.zst"
    else
        vdb-dump "data/study_reads/$run.sra" -f tab -C READ,READ_LEN
    fi | "$d/read_support" "$d/outer.tsv" 16 > "$d/raw/$run.outer.tmp" 2> "$d/raw/$run.outer.stats"
    mv "$d/raw/$run.outer.tmp" "$d/raw/$run.outer"
    ) &
    pids+=("$!")
done
for pid in "${pids[@]}";do wait "$pid";done
