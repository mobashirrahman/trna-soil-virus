#!/usr/bin/env python3
"""Score the spiked positive control: was each engineered tRNA found and measured?

Usage: python3 -I score_loop_ctrl.py <truth.tsv> <ctrl.loops.tsv>
"""
import csv
import sys
from collections import defaultdict, Counter

truth = {r["ctrl"]: r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")}
hits = defaultdict(list)
for r in csv.DictReader(open(sys.argv[2]), delimiter="\t"):
    hits[r["contig"]].append(r)

BINS = [(0, 25), (25, 35), (35, 45), (45, 55), (55, 65), (65, 200)]
res = defaultdict(Counter)
loops = defaultdict(Counter)
for cid, t in truth.items():
    v = "wt" if t["variant"] == "wt" else "eng"
    a, b = int(t["trna_start"]), int(t["trna_end"])
    best = None
    for h in hits.get(cid, []):
        if h["strand"] != "+":
            continue
        lo, hi = int(h["sfrom"]), int(h["sto"])
        if min(hi, b) - max(lo, a) + 1 >= 30:
            if best is None or float(h["score"]) > float(best["score"]):
                best = h
    sc = float(t["wt_score"])
    bn = next(i for i, (x, y) in enumerate(BINS) if x <= sc < y)
    for key in (bn, "all"):
        k = (v, key)
        res[k]["n"] += 1
        if best is None:
            continue
        res[k]["found"] += 1
        if best["assessable"] != "1":
            continue
        res[k]["assessable"] += 1
        L = int(best["loop_len"])
        want = 7 if v == "wt" else 10
        if L == want:
            res[k]["loop_exact"] += 1
        if v == "eng":
            if 8 <= L <= 12 and best["motif_in_loop"]:
                res[k]["flagged"] += 1          # the screen's candidate criterion
            if best["hairpin10"]:
                res[k]["hairpin10"] += 1
        if key == "all":
            loops[v][(L, int(best["arm_len"]))] += 1

for v in ("wt", "eng"):
    print(f"\n== {'unmodified scaffolds (7-nt loop)' if v == 'wt' else 'engineered 10-nt loop, GGTAA/CGTAA central'}")
    print("   scaffold score    n   found  assessable  loop exact" +
          ("  flagged(8-12 nt + motif)  hairpin10" if v == "eng" else ""))
    for key in list(range(len(BINS))) + ["all"]:
        c = res[(v, key)]
        if not c["n"]:
            continue
        lab = "all" if key == "all" else f"{BINS[key][0]}-{BINS[key][1]} bits"
        line = (f"   {lab:<13} {c['n']:>5}  {c['found']:>5} ({100*c['found']/c['n']:5.1f}%)"
                f"  {c['assessable']:>5}  {c['loop_exact']:>5} ({100*c['loop_exact']/c['n']:5.1f}%)")
        if v == "eng":
            line += (f"   {c['flagged']:>5} ({100*c['flagged']/c['n']:5.1f}%)"
                     f"   {c['hairpin10']:>5} ({100*c['hairpin10']/c['n']:5.1f}%)")
        print(line)
    print("   (loop_len, arm_len) of recovered:", sorted(loops[v].items(), key=lambda x: -x[1])[:10])
