#!/usr/bin/env bash
# Full soil read searches, using the assembled anchors and recorded marker seeds.
# Requires a clean study checkout after rebuild_assemblies.sh. No downloads.
set -euo pipefail
export LC_ALL=C PATH="$PWD/env/bin:$PATH"
d=work/reassessment
out=results/replication
export CACHE="${CACHE:-$d/read-cache}"
mkdir -p "$d"/{raw,marker,hom} "$CACHE"
python3 scripts/study_inputs.py --metadata --check soil_reads
for name in body_scan read_support marker_pileup marker_branches codon_compare; do
    g++ -O3 -std=c++17 -Wall -Wextra -pedantic "scripts/$name.cpp" -o "$d/$name"
done
cp "$out/read_libraries.tsv" "$d/panel.tsv"
cp results/extension/marker_seeds.tsv "$d/seeds.tsv"
# Reuse the stated follow-up choices. Seed identifiers and order affect path names.
awk -F '\t' -v dir="$d/marker" 'NR>1 {print $2 "\t" $4 > (dir "/" $1 ".in")}' "$d/seeds.tsv"
while read -r run spots; do
    echo "Reading $run"
    file="$CACHE/$run.tab.zst"
    vdb-dump "data/study_reads/$run.sra" -f tab -C READ,READ_LEN </dev/null | zstd -T4 -2 -c > "$file.tmp"
    mv "$file.tmp" "$file"
    zstd -dc "$file" | "$d/body_scan" --reads > "$d/raw/$run.tsv" 2> "$d/raw/$run.stats"
    [[ $(tail -1 "$d/raw/$run.stats" | cut -f3) == "$spots" ]]
    zstd -dc "$file" | "$d/read_support" "$out/anchors.tsv" > "$d/raw/$run.anchors" 2> "$d/raw/$run.anchors.stats"
    for test in 7:marker_pileup 8:marker_branches; do
        column=${test%:*}
        if awk -F '\t' -v r="$run" -v col="$column" '$1==r && $col==1 {hit=1} END{exit !hit}' "$d/seeds.tsv"; then
            zstd -dc "$file" | "$d/${test#*:}" "$d/marker/$run.in" "$spots" "$d/marker/$run"
        fi
    done
done < <(awk -F '\t' 'NR>1{print $1,$5}' "$d/panel.tsv")
python3 scripts/local_targets.py
while read -r run; do
    zstd -dc "$CACHE/$run.tab.zst" | "$d/read_support" "$out/local_anchors.tsv" > "$d/raw/$run.local" 2> "$d/raw/$run.local.stats"
done < <(awk -F '\t' 'NR>1 && $7==1{print $1}' "$d/panel.tsv")
READ_CACHE="$CACHE" bash scripts/outer_flanks.sh
python3 scripts/spot_check.py
python3 scripts/read_tables.py --collect
python3 scripts/check_flanks.py --fetch --collect
python3 scripts/marker_audit.py --collect
python3 scripts/compare_frames.py --prepare
python3 scripts/check_alignment.py --prepare
python3 scripts/phase_compare.py
python3 scripts/linked_phase.py --prepare --align
REFRESH=1 bash scripts/linked_reads.sh
python3 scripts/linked_counts.py --fetch
python3 scripts/capsid_first.py --prepare --align
bash scripts/close_reads.sh
python3 scripts/close_alignment.py
python3 scripts/verify_study.py
