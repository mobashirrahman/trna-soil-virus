#!/usr/bin/env bash
# From the project root. Supply any subset of the three run accessions.
set -euo pipefail
export PATH="$PWD/env/bin:$PATH"
d=work/reassessment/marine
out=results/marine
mkdir -p "$d" "$out"
if [ "$#" -eq 0 ];then set -- SRR1217461 SRR7467835 SRR7467836; fi
if [ "$1" == prepare ];then
    g++ -std=c++17 -O3 -Wall -Wextra -pedantic scripts/marine_reads.cpp -o "$d/reads"
    LC_ALL=C sort -k1,1 "$d"/*.geom |awk -F '\t' '$5+$6+$7+$8==18 && !seen[$11]++ {print $1"\t"$11}' > "$out/probes.tsv"
    wc -l "$out/probes.tsv"
    exit 0
fi
for run in "$@"; do
    case "$run" in SRR1217461|SRR7467835|SRR7467836) ;; *) echo "not a selected run" >&2;exit 1;; esac
    vdb-dump "data/study_reads/$run.sra" -f tab -C READ,READ_LEN | "$d/reads" "$out/probes.tsv" > "$d/$run.marine.tmp" 2> "$d/$run.marine.stats"
    mv "$d/$run.marine.tmp" "$d/$run.marine"
    echo "$run" "$(wc -l < "$d/$run.marine")"
    cat "$d/$run.marine.stats"
done
