#!/usr/bin/env python3
"""T1 — test for cis-encoded frameshift stimulators at five-base sites.

Classical programmed ribosomal frameshifting needs a stimulator: a Shine-Dalgarno-like
element ~10-16 nt upstream, a slippery run at the shift site, and/or downstream
secondary structure. Hungry-codon stalling needs none of these.

Compares real junction sites against in-frame NNACC/NNACG sites in the same genome
that do NOT frameshift.

Usage: python3 -I cis_scan.py <junctions.tsv> <genbank> <out_prefix>
"""
import os
import random
import subprocess
import sys
import csv
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import importlib.util
_s = importlib.util.spec_from_file_location(
    "gs", os.path.join(os.path.dirname(os.path.abspath(__file__)), "gb_scan.py"))
gs = importlib.util.module_from_spec(_s)
_s.loader.exec_module(gs)

# E. coli-type anti-SD 3' tail of 16S rRNA, written 5'->3': ...GAUCACCUCCUUA-3'
# mRNA SD pairs with CCUCC, i.e. an SD-like element looks like GGAGG on the mRNA.
ANTISD = "CCTCCTTA"          # DNA sense of the anti-SD core
PURINE = set("AG")


def revcomp(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def sd_score(upstream):
    """Best contiguous complementarity between upstream window and the anti-SD."""
    best = 0
    tgt = revcomp(ANTISD)          # what an SD must look like on the mRNA
    for L in range(8, 3, -1):
        for i in range(len(tgt) - L + 1):
            motif = tgt[i:i + L]
            if motif in upstream:
                best = max(best, L)
    return best


def max_run(s):
    best, cur = 1, 1
    for i in range(1, len(s)):
        cur = cur + 1 if s[i] == s[i - 1] else 1
        best = max(best, cur)
    return best


def fold_mfe(seqs, rnafold="RNAfold"):
    """Batch RNAfold; returns list of MFE values."""
    if not seqs:
        return []
    inp = "\n".join(s.replace("T", "U") for s in seqs) + "\n"
    try:
        p = subprocess.run([rnafold, "--noPS"], input=inp, capture_output=True,
                           text=True, timeout=600)
    except FileNotFoundError:
        return [float("nan")] * len(seqs)
    out = []
    for line in p.stdout.splitlines():
        if "(" in line and line.rstrip().endswith(")"):
            try:
                out.append(float(line[line.rfind("(") + 1:line.rfind(")")]))
            except ValueError:
                pass
    return out


def features(ctx, site_at):
    """ctx: sequence with the pentamer starting at index site_at."""
    up = ctx[max(0, site_at - 20):site_at]              # -20..-1
    up_far = ctx[max(0, site_at - 16):site_at - 3]      # -16..-4, the SD window
    down30 = ctx[site_at + 5:site_at + 35]
    pent = ctx[site_at:site_at + 5]
    return dict(
        sd=sd_score(up_far),
        purine=sum(c in PURINE for c in up) / max(1, len(up)),
        run=max_run(ctx[max(0, site_at - 3):site_at + 8]),
        down30=down30,
        pent=pent,
    )


def main():
    jtsv, gb, prefix = sys.argv[1:4]
    random.seed(0)

    # --- real sites: distinct junction contexts, pentamer at index 40
    rows = list(csv.DictReader(open(jtsv), delimiter="\t"))
    ctxs = {}
    for r in rows:
        c = r["context"]
        if c and c != "-":
            ctxs[c] = r["pentamer"]
    real = []
    for c, pent in ctxs.items():
        i = c.find(pent, 35, 50)
        if i < 0:
            continue
        real.append(features(c, i))
    sys.stderr.write(f"real distinct junction contexts: {len(real)}\n")

    # --- controls: in-frame NNACC/NNACG in the same genome, no frame break
    seq, feats = gs.parse_genbank(gb)
    ctrl, ttacc_ctrl = [], []
    for tag, product, strand, spans, pseudo in feats:
        nt = gs.cds_nt(seq, strand, spans)
        if len(nt) < 300:
            continue
        aa = gs.translate(nt)
        aa = aa[:-1] if aa.endswith("*") else aa
        if gs.find_breakpoint(aa, thr=0.65, run=10) is not None:
            continue                       # skip genes that do frameshift
        for c in range(10, len(aa) - 15):
            i = c * 3
            p = nt[i:i + 5]
            if len(p) < 5 or p[2:5] not in ("ACC", "ACG"):
                continue
            if i < 45 or i + 45 > len(nt):
                continue
            f = features(nt, i)
            ctrl.append(f)
            if p.startswith("TT"):
                ttacc_ctrl.append(f)
    sys.stderr.write(f"control sites: {len(ctrl)} (TTACC/TTACG controls: {len(ttacc_ctrl)})\n")
    ctrl_s = random.sample(ctrl, min(3000, len(ctrl)))

    # --- fold downstream windows
    for name, group in (("real", real), ("ctrl", ctrl_s), ("ttacc_ctrl", ttacc_ctrl)):
        mfes = fold_mfe([g["down30"] for g in group if len(g["down30"]) == 30],
                        rnafold=os.environ.get("RNAFOLD", "RNAfold"))
        it = iter(mfes)
        for g in group:
            g["mfe"] = next(it, float("nan")) if len(g["down30"]) == 30 else float("nan")

    def summarise(name, group):
        if not group:
            print(f"   {name}: empty")
            return
        n = len(group)
        sd = [g["sd"] for g in group]
        pur = [g["purine"] for g in group]
        run = [g["run"] for g in group]
        mfe = [g["mfe"] for g in group if g["mfe"] == g["mfe"]]
        med = lambda v: sorted(v)[len(v) // 2] if v else float("nan")
        print(f"   {name:<12} n={n:<6} "
              f"SD>=5: {100*sum(1 for x in sd if x>=5)/n:>5.1f}%   "
              f"median SD {med(sd):>3}   "
              f"purine {sum(pur)/n:>5.3f}   "
              f"run>=4: {100*sum(1 for x in run if x>=4)/n:>5.1f}%   "
              f"median dG30 {med(mfe):>6.2f}")

    print("## cis-element features: junction sites vs non-shifting controls")
    print("   (SD = longest match to the anti-SD complement in the -16..-4 window)")
    summarise("junctions", real)
    summarise("all ctrl", ctrl_s)
    summarise("TTACC ctrl", ttacc_ctrl)

    print("\n## pentamer spectrum")
    print("   junctions:", dict(Counter(g["pent"] for g in real)))
    print("   TTACC-type controls that do NOT shift:", len(ttacc_ctrl))

    with open(prefix + "_cis.tsv", "w") as fh:
        fh.write("set\tpent\tsd\tpurine\trun\tmfe30\n")
        for name, group in (("junction", real), ("control", ctrl_s),
                            ("ttacc_control", ttacc_ctrl)):
            for g in group:
                fh.write(f"{name}\t{g['pent']}\t{g['sd']}\t{g['purine']:.3f}"
                         f"\t{g['run']}\t{g['mfe']}\n")
    print(f"\nwrote {prefix}_cis.tsv")


if __name__ == "__main__":
    main()
