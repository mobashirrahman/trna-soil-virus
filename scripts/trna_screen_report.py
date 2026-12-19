#!/usr/bin/env python3
"""Summarise ac_loop.py tables: per-sample census and candidate list.

A candidate for the conjecture's decoder is a hit whose anticodon arm is
assessable, whose measured anticodon loop is 8-12 nt, and whose loop contains
GGTAA or CGTAA. The strict form is a 10-nt loop with the pentamer at loop offset
2 or 3 (i.e. central). Hits that pass only the alignment-free hairpin test are
listed separately.

Usage: python3 -I trna_screen_report.py <label>=<loops.tsv> [...]
"""
import csv
import sys
from collections import Counter

csv.field_size_limit(10**9)


def load(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def dedup(rows):
    """One row per locus: best score among hits overlapping on the same strand."""
    rows = sorted(rows, key=lambda r: -float(r["score"]))
    kept, seen = [], {}
    for r in rows:
        a, b = sorted((int(r["sfrom"]), int(r["sto"])))
        key = (r["contig"], r["strand"])
        if any(min(b, y) - max(a, x) + 1 > 0.5 * min(b - a + 1, y - x + 1)
               for x, y in seen.get(key, [])):
            continue
        seen.setdefault(key, []).append((a, b))
        kept.append(r)
    return kept


def main():
    cands_all = []
    print("sample\thits\tloci\tassessable\tloop7\tloop6\tloop8\tloop9\tloop10\tloop11\tloop12\t"
          "loop>12\tlen>=82\tmotif_any\tmotif_in_7nt_loop\tCAND(8-12+motif)\tSTRICT(10,central)\thairpin10")
    for spec in sys.argv[1:]:
        label, path = spec.split("=", 1)
        rows = load(path)
        loci = dedup(rows)
        ass = [r for r in loci if r["assessable"] == "1"]
        c = Counter(int(r["loop_len"]) for r in ass)
        long_ = sum(int(r["seqlen"]) >= 82 for r in loci)
        many = sum(bool(r["motif_any"]) for r in loci)
        m7 = sum(1 for r in ass if r["loop_len"] == "7" and r["motif_in_loop"])
        cand = [r for r in ass if 8 <= int(r["loop_len"]) <= 12 and r["motif_in_loop"]]
        strict = [r for r in cand if r["loop_len"] == "10"
                  and any(x.split("@")[1] in ("2", "3") for x in r["motif_in_loop"].split(","))]
        hp = [r for r in loci if r["hairpin10"]]
        print("\t".join(str(x) for x in (
            label, len(rows), len(loci), len(ass), c[7], c[6], c[8], c[9], c[10], c[11], c[12],
            sum(v for k, v in c.items() if k > 12), long_, many, m7, len(cand), len(strict),
            len(hp))))
        for r in cand:
            cands_all.append((label, "CAND", r))
        for r in hp:
            if r not in cand:
                cands_all.append((label, "hairpin10-only", r))
        for r in ass:
            if r["loop_len"] == "10" and r not in cand:
                cands_all.append((label, "loop10-no-motif", r))
    print()
    for label, kind, r in cands_all:
        print(f"{kind}\t{label}\t{r['contig']}:{r['sfrom']}-{r['sto']}{r['strand']}\tctg_len={r['contig_len']}"
              f"\tscore={r['score']}\tE={r['evalue']}\ttrunc={r['trunc']}\tlen={r['seqlen']}"
              f"\tloop={r['loop_len']}:{r['loop_seq']}\tarm={r['arm_len']}\tpairs={r['stem_pairs']}"
              f"\tvar={r['var_len']}\tmotif_in_loop={r['motif_in_loop']}\thp10={r['hairpin10']}\t{r['seq']}")


if __name__ == "__main__":
    main()
