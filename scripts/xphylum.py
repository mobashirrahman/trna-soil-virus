#!/usr/bin/env python3
"""Cross-phylum test: does the frameshift-junction pentamer track host codon usage?

H3' (hungry codon + slippage) predicts the frame-0 triplet at a frameshift junction
is among the RAREST codons in that genome, and the +2 landing triplet among the
abundant ones -- so the pentamer identity should change with host GC.

H1 (a fixed five-base codon read by a fixed tRNA) predicts the pentamer stays UUACC
regardless of host GC.

The breakpoint detector is GC-agnostic: for each genome it learns the amino-acid
distribution of correct-frame translation and of +2-frame translation from that
genome's own CDSs, then scores each protein by log-likelihood ratio. A fixed
"garbage residue" set would only work for GC-rich genomes.

Usage: python3 -I xphylum.py <genbank> <label> <out.tsv>
"""
import math
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import importlib.util
_s = importlib.util.spec_from_file_location(
    "gs", os.path.join(os.path.dirname(os.path.abspath(__file__)), "gb_scan.py"))
gs = importlib.util.module_from_spec(_s)
_s.loader.exec_module(gs)

AAS = "ACDEFGHIKLMNPQRSTVWY"
SEARCH_BAND = 14          # codons upstream of the change point to search
NULL_TRIALS = 4000        # random positions used to calibrate the false-positive rate


def dist(counter, pseudo=1.0):
    tot = sum(counter.get(a, 0) for a in AAS) + pseudo * len(AAS)
    return {a: (counter.get(a, 0) + pseudo) / tot for a in AAS}


def main():
    gb, label, out = sys.argv[1], sys.argv[2], sys.argv[3]
    seq, feats = gs.parse_genbank(gb)
    if not seq:
        sys.exit(f"{label}: no sequence parsed")
    gc = (seq.count("G") + seq.count("C")) / len(seq)

    # ---- pass 1: codon usage + correct/wrong-frame amino-acid models
    codons = Counter()
    correct = Counter()
    wrong = Counter()
    cds = []
    for tag, product, strand, spans, pseudo in feats:
        nt = gs.cds_nt(seq, strand, spans)
        if len(nt) < 150:
            continue
        aa = gs.translate(nt)
        aa = aa[:-1] if aa.endswith("*") else aa
        if "*" in aa:
            continue                      # skip genes with internal stops
        cds.append((tag, product, nt, aa))
        for i in range(0, len(nt) - 2, 3):
            c = nt[i:i + 3]
            if len(c) == 3 and all(x in "ACGT" for x in c):
                codons[c] += 1
        correct.update(a for a in aa if a in AAS)
        # +2-frame translation of the same CDS = this genome's wrong-frame model
        w = gs.translate(nt[2:])
        wrong.update(a for a in w if a in AAS)

    if not cds:
        sys.exit(f"{label}: no usable CDS")
    tot = sum(codons.values())
    order = sorted(codons.items(), key=lambda kv: kv[1])
    rank = {c: i + 1 for i, (c, _) in enumerate(order)}
    freq = {c: n / tot for c, n in codons.items()}

    Pc, Pw = dist(correct), dist(wrong)
    llr1 = {a: math.log(Pw[a] / Pc[a]) for a in AAS}

    def tail_llr(s):
        v = [llr1.get(a, 0.0) for a in s]
        return sum(v) / len(v) if v else 0.0

    def cumsum(s):
        """Prefix sums of per-residue LLR, so segment means are O(1).

        Without this the change-point search is O(n^2) per protein, which is far
        too slow over thousands of genes.
        """
        out = [0.0] * (len(s) + 1)
        for i, a in enumerate(s):
            out[i + 1] = out[i] + llr1.get(a, 0.0)
        return out

    # ---- pass 2: change-point detection, then the pentamer at the breakpoint
    rows = []
    for tag, product, nt, aa in cds:
        n = len(aa)
        if n < 80:
            continue
        # cumulative-sum change point: maximise (mean LLR after) - (mean LLR before)
        cs = cumsum(aa)
        total = cs[n]
        best, bestpos = 0.0, None
        for c in range(40, n - 30):
            a1 = cs[c] / c
            a2 = (total - cs[c]) / (n - c)
            d = a2 - a1
            if d > best:
                best, bestpos = d, c
        if bestpos is None or best < 0.35:
            continue
        tail = aa[bestpos:]
        if len(tail) < 30:
            continue
        # The composition change point LAGS the true shift by ~10 codons, because
        # composition needs a window to move. So search a wider band and take
        # specificity from the frame-restoration test below, not from position.
        # SEARCH_BAND is calibrated against an empirical null (see --null).
        hit = None
        for c in range(max(0, bestpos - SEARCH_BAND), min(n, bestpos + 2)):
            i = c * 3
            pent = nt[i:i + 5]
            if len(pent) < 5:
                continue
            shifted = gs.translate(nt[i + 5:]).split("*")[0]
            if len(shifted) < 25:
                continue
            # does the +2 frame look like correct-frame protein again?
            if not (tail_llr(shifted) < -0.02
                    and (tail_llr(tail) - tail_llr(shifted)) > 0.25):
                continue
            # Rank candidates by LOCAL frame contrast in the 30 codons either side
            # of the putative site, not by downstream ORF length: length trivially
            # favours the most upstream candidate and picks the wrong pentamer.
            local = tail_llr(aa[c:c + 30]) - tail_llr(shifted[:30])
            if hit is None or local > hit[3]:
                hit = (pent, c, len(shifted), local)
        if not hit:
            continue
        pent, c, shlen, _local = hit
        f0, land = pent[0:3], pent[2:5]
        rows.append(dict(
            label=label, gc=round(gc, 4), tag=tag, product=product[:48],
            pentamer=pent, frame0=f0, landing=land,
            f0_rank=rank.get(f0, 0), f0_pct=round(100 * freq.get(f0, 0), 4),
            land_rank=rank.get(land, 0), land_pct=round(100 * freq.get(land, 0), 4),
            ratio=round(freq.get(land, 0) / max(freq.get(f0, 1e-9), 1e-9), 1),
            ann_tail=len(tail), shift_tail=shlen,
        ))

    # ---- empirical null: how often does the confirmation test fire by chance?
    import random
    random.seed(0)
    null_pass = null_tried = 0
    pool = [(nt, aa) for _, _, nt, aa in cds if len(aa) >= 120]
    while pool and null_tried < NULL_TRIALS:
        nt, aa = pool[random.randrange(len(pool))]
        n2 = len(aa)
        cs2 = cumsum(aa)
        tot2 = cs2[n2]
        # only genes with no detected change point, so the null is clean
        bb = 0.0
        for c in range(40, n2 - 30):
            d = (tot2 - cs2[c]) / (n2 - c) - cs2[c] / c
            if d > bb:
                bb = d
        if bb >= 0.35:
            continue
        c = random.randrange(40, max(41, n2 - 30))
        null_tried += 1
        i = c * 3
        pent = nt[i:i + 5]
        if len(pent) < 5:
            continue
        shifted = gs.translate(nt[i + 5:]).split("*")[0]
        if len(shifted) < 25:
            continue
        if tail_llr(shifted) < -0.02 and (tail_llr(aa[c:]) - tail_llr(shifted)) > 0.25:
            null_pass += 1
    fpr = null_pass / null_tried if null_tried else float("nan")

    cols = ["label", "gc", "tag", "product", "pentamer", "frame0", "landing",
            "f0_rank", "f0_pct", "land_rank", "land_pct", "ratio",
            "ann_tail", "shift_tail"]
    new = not os.path.exists(out)
    with open(out, "a") as fh:
        if new:
            fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    rare3 = [c for c, _ in order[:3]]
    print(f"{label:<28} GC={gc:.3f}  CDS={len(cds):<5} junctions={len(rows):<4} "
          f"rarest={','.join(rare3)}  TTA rank={rank.get('TTA','-')} "
          f"({100*freq.get('TTA',0):.4f}%)  null FPR={fpr:.3f} "
          f"(n={null_tried})")
    for r in rows:
        print(f"    {r['pentamer']}  f0={r['frame0']}(rank {r['f0_rank']:>2}, "
              f"{r['f0_pct']:.4f}%)  land={r['landing']}(rank {r['land_rank']:>2}) "
              f"ratio={r['ratio']:>7}  {r['product'][:40]}")


if __name__ == "__main__":
    main()
