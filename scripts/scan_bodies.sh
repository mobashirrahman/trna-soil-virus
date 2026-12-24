#!/usr/bin/env bash
# Scan assembled FASTA files with one common masked-loop rule. Assumes
# repository-root paths. The original 11 are the saved >=50 nt inputs.
set -euo pipefail
export LC_ALL=C
export PATH="$PWD/env/bin:$PATH"
mkdir -p work/reassessment/bodies
g++ -std=c++17 -O3 -Wall -Wextra -pedantic scripts/body_scan.cpp -o work/reassessment/body_scan
if [ "$#" -eq 0 ]; then
    set -- work/peat_trna/{cited,full}/SRR*.fna data/study_logan/*.contigs.fa.zst \
        data/study_lvd/all_soil_phage.fna data/carrier_3300051193/Ga0528480_contigs.fna
fi
printf '%s\0' "$@" | xargs -0 -P "${JOBS:-6}" -n 1 bash -c '
    set -euo pipefail
    file="$1"
    n=$(basename "$file" | cut -d. -f1)
    prefix=work/reassessment/bodies/"$n"
    if [[ "$file" == *.zst ]]; then
        zstd -dc "$file"
    else
        cat "$file"
    fi | work/reassessment/body_scan > "$prefix.tmp" 2> "$prefix.stats.tmp"
    mv "$prefix.tmp" "$prefix.tsv"
    mv "$prefix.stats.tmp" "$prefix.stats"
    echo "Finished $n"
' _
