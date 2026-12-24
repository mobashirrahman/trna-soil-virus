#!/usr/bin/env bash
# Independent marine comparison. Only the five listed marine assemblies and
# three read libraries are searched. Start in a clean checkout.
set -euo pipefail
export LC_ALL=C PATH="$PWD/env/bin:$PATH"
d=work/reassessment/marine
mkdir -p "$d"
python3 scripts/study_inputs.py --metadata --check marine_logan marine_reads
g++ -std=c++17 -O3 -Wall -Wextra -pedantic scripts/codon_compare.cpp -o work/reassessment/codon_compare
bash scripts/marine_scan.sh
bash scripts/marine_reads.sh prepare
bash scripts/marine_reads.sh
python3 scripts/marine_probe.py --fetch
for f in data/study_marine/*.contigs.fa.zst; do
    run=$(basename "$f" .contigs.fa.zst)
    zstd -dc "$f" | makeblastdb -in - -dbtype nucl -out "$d/$run.db" -title "$run" > "$d/$run.log"
    tblastn -query results/marine/p35.faa -db "$d/$run.db" -evalue .1 -seg yes -word_size 3 \
        -num_threads "${THREADS:-4}" -max_target_seqs 500 \
        -outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore sframe slen' \
        > "$d/$run.35hit"
done
python3 scripts/marine_extract.py
python3 scripts/marine_compare.py --collect
python3 scripts/marine_pairs.py --collect
