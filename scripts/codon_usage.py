#!/usr/bin/env python3
"""Codon usage across a set of CDS FASTA files.

Tests the 'hungry codon' model: is the frame-0 codon at a putative five-base
site (TTA) rare, and the +2 landing codon (ACC/ACG) abundant?

Usage: python3 -I codon_usage.py <dir_with_fna> [label]
"""
import sys
import os
import glob
from collections import Counter

CODON = {}
_b = "TCAG"
_a = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_i = 0
for x in _b:
    for y in _b:
        for z in _b:
            CODON[x + y + z] = _a[_i]
            _i += 1


def iter_fasta(path):
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


def main():
    d = sys.argv[1]
    label = sys.argv[2] if len(sys.argv) > 2 else d
    files = sorted(glob.glob(os.path.join(d, "**", "*.fna"), recursive=True))
    print(f"# {label}: {len(files)} CDS files", file=sys.stderr)
    cnt = Counter()
    gc_n = gc_d = 0
    per_genome_tta = []
    for f in files:
        g = Counter()
        for _, s in iter_fasta(f):
            s = s.upper()
            gc_n += s.count("G") + s.count("C")
            gc_d += len(s)
            for i in range(0, len(s) - 2, 3):
                c = s[i:i + 3]
                if len(c) == 3 and all(x in "ACGT" for x in c):
                    g[c] += 1
        cnt += g
        t = sum(g.values())
        if t:
            per_genome_tta.append((os.path.basename(os.path.dirname(f)),
                                   100 * g["TTA"] / t, 100 * g["ACC"] / t,
                                   100 * g["ACG"] / t, t))
    tot = sum(cnt.values())
    print(f"\n## {label}")
    print(f"   genomes: {len(files)}   total codons: {tot:,}   "
          f"CDS GC: {gc_n/gc_d:.3f}")

    order = sorted(cnt.items(), key=lambda kv: kv[1])
    rank = {c: i + 1 for i, (c, _) in enumerate(order)}
    print(f"\n   {'codon':<7}{'aa':<4}{'count':>12}{'pct':>9}{'rank/64':>9}")
    for c in ("TTA", "TTG", "CTA", "CTG", "CTC", "ACC", "ACG", "ACT", "ACA"):
        print(f"   {c:<7}{CODON[c]:<4}{cnt[c]:>12,}{100*cnt[c]/tot:>8.4f}%"
              f"{rank[c]:>9}")

    print(f"\n   ACC/TTA abundance ratio : {cnt['ACC']/max(1,cnt['TTA']):.1f}x")
    print(f"   ACG/TTA abundance ratio : {cnt['ACG']/max(1,cnt['TTA']):.1f}x")
    leu = sum(cnt[c] for c in ("TTA", "TTG", "CTT", "CTC", "CTA", "CTG"))
    print(f"   TTA as share of Leu     : {100*cnt['TTA']/leu:.3f}%")
    thr = sum(cnt[c] for c in ("ACT", "ACC", "ACA", "ACG"))
    print(f"   ACC+ACG share of Thr    : "
          f"{100*(cnt['ACC']+cnt['ACG'])/thr:.2f}%")

    print("\n   rarest 8 codons:")
    for c, n in order[:8]:
        print(f"      {c} ({CODON[c]})  {n:>9,}  {100*n/tot:>7.4f}%")

    print("\n   per-genome TTA% (min/median/max):")
    vals = sorted(x[1] for x in per_genome_tta)
    if vals:
        print(f"      {vals[0]:.4f} / {vals[len(vals)//2]:.4f} / {vals[-1]:.4f}")
        hi = sorted(per_genome_tta, key=lambda x: -x[1])[:3]
        for g, t, a, ag, n in hi:
            print(f"      highest: {g} TTA={t:.4f}% ACC={a:.3f}% ACG={ag:.3f}%")


if __name__ == "__main__":
    main()
