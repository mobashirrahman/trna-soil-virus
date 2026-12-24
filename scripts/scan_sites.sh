#!/usr/bin/env bash
# From the repository root, scan saved public assemblies without translating
# proteins, assembling genomes or imputing residue identities.
set -euo pipefail
export LC_ALL=C
export PATH="$PWD/env/bin:$PATH"
d=work/reassessment
mkdir -p "$d" results/site_chains
g++ -std=c++17 -O3 -Wall -Wextra -pedantic scripts/site_chains.cpp -o "$d/site_chains"
if [ "$#" -eq 0 ]; then
    set -- work/peat_trna/{cited,full}/SRR*.fna data/study_logan/*.contigs.fa.zst \
        data/study_lvd/all_soil_phage.fna data/carrier_3300051193/Ga0528480_contigs.fna
fi
printf '%s\0' "$@" | xargs -0 -P "${JOBS:-4}" -n 1 bash -c '
    set -euo pipefail
    file="$1"
    n=$(basename "$file" | cut -d. -f1)
    prefix=results/site_chains/"$n"
    if [[ "$file" == *.zst ]]; then
        zstd -dc "$file"
    else
        cat "$file"
    fi | work/reassessment/site_chains "$prefix.positions.tmp" > "$prefix.counts.tmp"
    mv "$prefix.positions.tmp" "$prefix.positions.tsv"
    mv "$prefix.counts.tmp" "$prefix.counts.tsv"
    echo "Finished $n"
' _
