#!/usr/bin/env python3
"""Codon-usage profile of peat virome contigs.

The T8 question does not actually need site detection to be informative. If peat
viral contigs are AT-rich with abundant TTA, then any genuine UUACC five-base site
in them cannot be explained by UUA starvation -- which falsifies H3' and supports
the conjecture.

Reports, per accession and pooled: contig GC, TTA frequency in predicted genes,
and TTA's rank among that contig's codons.

Usage: python3 -I peat_profile.py <out.tsv> <label:genes.fna:contigs.fna> [...]
"""
import sys
from collections import Counter, defaultdict


def read_fasta(path):
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name:
        yield name, "".join(buf)


def pct(v, q):
    if not v:
        return float("nan")
    return sorted(v)[min(len(v) - 1, int(q * len(v)))]


def main():
    out = sys.argv[1]
    rows = []
    print(f"{'accession':<14}{'contigs':>9}{'med GC':>9}{'med TTA%':>10}"
          f"{'med rank':>10}{'TTA>1%':>9}{'TTA<0.1%':>10}")
    pooled = []
    for spec in sys.argv[2:]:
        label, genes_p, contigs_p = spec.split(":")
        clen, cgc = {}, {}
        for n, s in read_fasta(contigs_p):
            s = s.upper()
            clen[n] = len(s)
            cgc[n] = (s.count("G") + s.count("C")) / max(1, len(s))
        cod = defaultdict(Counter)
        for n, s in read_fasta(genes_p):
            ctg = n.rsplit("_", 1)[0]
            s = s.upper()
            for i in range(0, len(s) - 2, 3):
                c = s[i:i + 3]
                if len(c) == 3 and all(x in "ACGT" for x in c):
                    cod[ctg][c] += 1
        gcs, ttas, ranks = [], [], []
        for ctg, c in cod.items():
            tot = sum(c.values())
            if tot < 300:
                continue
            ranked = sorted(c, key=lambda x: c[x])
            tta = 100 * c["TTA"] / tot
            r = (ranked.index("TTA") + 1) if "TTA" in c else 0
            gcs.append(cgc.get(ctg, float("nan")))
            ttas.append(tta)
            ranks.append(r)
            rows.append((label, ctg, clen.get(ctg, 0), round(cgc.get(ctg, 0), 4),
                         tot, round(tta, 4), r, len(ranked)))
            pooled.append((cgc.get(ctg, 0), tta, r))
        if ttas:
            hi = 100 * sum(1 for t in ttas if t > 1.0) / len(ttas)
            lo = 100 * sum(1 for t in ttas if t < 0.1) / len(ttas)
            print(f"{label:<14}{len(ttas):>9}{pct(gcs,0.5):>9.3f}"
                  f"{pct(ttas,0.5):>10.4f}{pct(ranks,0.5):>10.0f}"
                  f"{hi:>8.1f}%{lo:>9.1f}%")
    with open(out, "w") as fh:
        fh.write("accession\tcontig\tlength\tgc\tn_codons\ttta_pct\ttta_rank\tn_codon_types\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    if pooled:
        g = [p[0] for p in pooled]
        t = [p[1] for p in pooled]
        r = [p[2] for p in pooled]
        print(f"\nPOOLED over {len(pooled)} contigs (>=300 codons):")
        for q in (0.05, 0.25, 0.5, 0.75, 0.95):
            print(f"   {int(q*100):>3}th pct   GC {pct(g,q):.3f}   "
                  f"TTA {pct(t,q):.4f}%   TTA rank {pct(r,q):.0f}")
        print(f"   contigs with TTA > 1% of codons : "
              f"{100*sum(1 for x in t if x>1.0)/len(t):.1f}%")
        print(f"   contigs with TTA < 0.1% (starved): "
              f"{100*sum(1 for x in t if x<0.1)/len(t):.1f}%")
        print(f"   contigs with GC > 0.60          : "
              f"{100*sum(1 for x in g if x>0.60)/len(g):.1f}%")
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
