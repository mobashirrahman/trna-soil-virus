#!/usr/bin/env python3
"""Direct screen of cmsearch tRNA hits for the conjecture's decoder.

The conjecture's tRNA has a 10-nt anticodon loop whose central five bases are
GGUAA (or CGUAA in a wobble variant), complementary to UUACC / UUACG. A 10-nt
loop makes the molecule ~3 nt longer than a canonical tRNA.

This avoids parsing SS_cons, which is unreliable on divergent metagenomic hits:
there the anticodon stem can be split by insert columns (<<<..<<) and carry
Infernal local-end (~) columns, so counting contiguous brackets undercounts the
stem and mislocates the loop.

Screen: hits containing GGTAA/CGTAA, and the ungapped-length distribution.

Usage: python3 -I trna_motif.py <cmsearch.sto> [tblout] [label]
"""
import sys
import re
from collections import Counter, defaultdict


def parse_stockholm(path):
    seqs = defaultdict(str)
    for line in open(path):
        line = line.rstrip("\n")
        if not line or line.startswith("#") or line == "//":
            continue
        p = line.split(None, 1)
        if len(p) == 2:
            seqs[p[0]] += p[1]
    return seqs


def main():
    sto = sys.argv[1]
    tbl = sys.argv[2] if len(sys.argv) > 2 else None
    label = sys.argv[3] if len(sys.argv) > 3 else sto

    scores = {}
    if tbl:
        for line in open(tbl):
            if line.startswith("#"):
                continue
            f = line.split()
            if len(f) > 16:
                scores[(f[0], f[7], f[8])] = (f[14], f[15])

    seqs = parse_stockholm(sto)
    lens = Counter()
    hits = []
    for name, s in seqs.items():
        bare = re.sub(r"[.\-~]", "", s).upper().replace("U", "T")
        lens[len(bare)] += 1
        for pat in ("GGTAA", "CGTAA"):
            if pat in bare:
                hits.append((name, pat, len(bare), bare))
                break

    print(f"## {label}")
    print(f"   tRNA hits: {len(seqs)}")
    ks = sorted(lens)
    print(f"   ungapped length: min {ks[0]}, median "
          f"{sorted(x for k in ks for x in [k]*lens[k])[len(seqs)//2]}, max {ks[-1]}")
    print(f"   length distribution (top): "
          + ", ".join(f"{k}nt:{lens[k]}" for k, _ in lens.most_common(8)))
    long_hits = [k for k in ks if k >= 82]
    print(f"   hits >=82 nt (canonical ~76, a 10-nt loop adds ~3): "
          f"{sum(lens[k] for k in long_hits)}")
    print()
    print(f"   **hits containing GGTAA/CGTAA: {len(hits)}**")
    for name, pat, L, bare in hits[:25]:
        print(f"      {name}  motif={pat}  len={L}")
        print(f"         {bare}")
    if not hits:
        print("      none — the conjecture's diagnostic loop sequence is absent "
              "from every tRNA hit in this assembly")


if __name__ == "__main__":
    main()
