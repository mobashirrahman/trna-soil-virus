#!/usr/bin/env bash
set -euo pipefail
export PATH="$PWD/env/bin:$PATH"
d=work/reassessment/marine
mkdir -p "$d"
g++ -std=c++17 -O3 -Wall -Wextra -pedantic scripts/marine_body.cpp -o "$d/geometry"
for f in data/study_marine/*.contigs.fa.zst;do
    (
    n=$(basename "$f"|cut -f1 -d.)
    zstd -dc "$f"| "$d/geometry" > "$d/$n.geom.tmp" 2> "$d/$n.geom.stats"
    mv "$d/$n.geom.tmp" "$d/$n.geom"
    echo "$n" "$(wc -l < "$d/$n.geom")"
    ) &
    pids+=("$!")
done
for pid in "${pids[@]}";do wait "$pid";done
