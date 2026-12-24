#!/usr/bin/env bash
# The W test at its original threshold, two lower-cutoff diagnostics, and D.
# The E-value calibration is held fixed across the W comparisons. The
# decision uses bit scores only. Input must have one sequence line per record.
set -euo pipefail
export PATH="$PWD/env/bin:$PATH"
d=work/reassessment/post
p="$d/calls"; mkdir -p "$p"
cm=data/rfam/RF00005.cm
python3 -I scripts/motif_windows.py "$d/linked.fa" "$p/targets" 1
for how in w15 w0 max0 d15; do
    query="$p/targets.000.fna"
    case "$how" in
      w15) flags=(--nohmm --notrunc --toponly -Z 2495.4 -T 15) ;;
      w0) flags=(--nohmm --notrunc --toponly -Z 2495.4 -T 0) ;;
      max0) flags=(--max --notrunc --toponly -Z 2495.4 -T 0) ;;
      d15) flags=(-T 15); query="$d/linked.fa" ;;
    esac
    cmsearch --cpu 4 "${flags[@]}" --tblout "$p/$how.orig" "$cm" "$query" > "$p/$how.log"
    if [[ "$how" == d* ]]; then
        cp "$p/$how.orig" "$p/$how.tbl"
    else
        python3 -I scripts/lift_tbl.py "$p/$how.orig" > "$p/$how.tbl"
    fi
    python3 -I scripts/ac_loop.py --cm "$cm" --out "$p/$how.loops.tsv" --label "$how" --tbl "$p/$how.tbl" --fasta "$d/linked.fa" --cmalign cmalign
done
