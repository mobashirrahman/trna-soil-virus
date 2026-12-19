#!/usr/bin/env python3
"""T8 - do five-base sites occur only where UUA is starved?

Homology-free site detection with a STRICT register test. A frameshifted gene is
split by a gene caller into two same-strand ORFs. A genuine five-base site must:

  1. begin at a codon boundary of the UPSTREAM ORF, and
  2. end exactly at a codon boundary of the DOWNSTREAM ORF (pentamer start + 5), and
  3. sit within a few codons of the ORF1/ORF2 boundary, and
  4. put the downstream ORF in the +2 frame relative to the upstream one.

Without 1+2 the search is just "pentamer somewhere near a junction", which fires
by chance roughly 1 time in 1024 per position and produces a meaningless null.

Every NNACC/NNACG pentamer passing the same register test is counted as the
control base rate, so the TTACC share can be judged against it.

Then the actual test: in contigs carrying a registered site, what is the TTA
frequency in that contig's OWN predicted genes? Viral codon usage tracks the host
tRNA pool, so this measures UUA scarcity without identifying the host.

  H3' predicts site-bearing contigs have RARE TTA.
  H1  predicts no relationship -- the virus brings its own decoder.

Usage: python3 -I t8_peat.py <contigs.fna> <prodigal.gff> <genes.fna> <label> <out.tsv>
"""
import os
import sys
from collections import defaultdict, Counter

COMP = str.maketrans("ACGTN", "TGCAN")
WINDOW_CODONS = 6          # how far from the ORF boundary a site may sit


def rc(s):
    return s.translate(COMP)[::-1]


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


def scan_strand(seq, orfs, name, cod, gc, rows, stats):
    """orfs: list of (start0, end0) in this sequence's own 5'->3' orientation."""
    orfs.sort()
    for (s1, e1), (s2, e2) in zip(orfs, orfs[1:]):
        if not (-40 <= s2 - e1 <= 40):
            continue
        stats["junctions"] += 1
        # +2 frame relationship between the two ORFs
        if (s2 - s1) % 3 != 2:
            continue
        stats["plus2_junctions"] += 1
        lo = max(s1, e1 - WINDOW_CODONS * 3)
        hi = min(len(seq) - 5, e1 + WINDOW_CODONS * 3)
        for p in range(lo, hi + 1):
            if (p - s1) % 3 != 0:            # codon boundary of upstream ORF
                continue
            if (p + 5 - s2) % 3 != 0:        # lands on a codon boundary of ORF2
                continue
            pent = seq[p:p + 5]
            if len(pent) < 5 or pent[2:5] not in ("ACC", "ACG"):
                continue
            stats["registered_NNACC"] += 1
            stats["pent"][pent] += 1
            if pent not in ("TTACC", "TTACG"):
                continue
            tot = sum(cod[name].values())
            if tot < 300:
                continue
            ranked = sorted(cod[name], key=lambda c: cod[name][c])
            rows.append(dict(
                label=stats["label"], contig=name, length=len(seq),
                gc=round(gc, 4), pentamer=pent, pos=p, gap=s2 - e1,
                n_codons=tot,
                tta_pct=round(100 * cod[name]["TTA"] / tot, 4),
                acc_pct=round(100 * cod[name]["ACC"] / tot, 4),
                acg_pct=round(100 * cod[name]["ACG"] / tot, 4),
                tta_rank=(ranked.index("TTA") + 1) if "TTA" in cod[name] else 0,
                n_distinct_codons=len(ranked),
            ))


def main():
    contigs_p, gff_p, genes_p, label, out = sys.argv[1:6]

    orfs = defaultdict(list)
    with open(gff_p) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 7 or f[2] != "CDS":
                continue
            orfs[f[0]].append((int(f[3]), int(f[4]), f[6]))

    cod = defaultdict(Counter)
    for name, s in read_fasta(genes_p):
        ctg = name.rsplit("_", 1)[0]
        s = s.upper()
        for i in range(0, len(s) - 2, 3):
            c = s[i:i + 3]
            if len(c) == 3 and all(x in "ACGT" for x in c):
                cod[ctg][c] += 1

    rows = []
    stats = dict(label=label, junctions=0, plus2_junctions=0,
                 registered_NNACC=0, pent=Counter(), contigs=0)
    for name, seq in read_fasta(contigs_p):
        seq = seq.upper()
        lst = orfs.get(name)
        if not lst or len(lst) < 2:
            continue
        stats["contigs"] += 1
        L = len(seq)
        gc = (seq.count("G") + seq.count("C")) / L
        plus = [(s - 1, e) for s, e, st in lst if st == "+"]
        minus = [(L - e, L - s + 1) for s, e, st in lst if st == "-"]
        if len(plus) > 1:
            scan_strand(seq, plus, name, cod, gc, rows, stats)
        if len(minus) > 1:
            scan_strand(rc(seq), minus, name, cod, gc, rows, stats)

    bg = []
    for ctg, c in cod.items():
        tot = sum(c.values())
        if tot >= 300:
            bg.append(100 * c["TTA"] / tot)
    bg.sort()

    cols = ["label", "contig", "length", "gc", "pentamer", "pos", "gap",
            "n_codons", "tta_pct", "acc_pct", "acg_pct", "tta_rank",
            "n_distinct_codons"]
    new = not os.path.exists(out)
    with open(out, "a") as fh:
        if new:
            fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    med = lambda v: v[len(v) // 2] if v else float("nan")
    print(f"{label}: contigs>=2ORFs={stats['contigs']}  junctions={stats['junctions']}"
          f"  +2-frame junctions={stats['plus2_junctions']}"
          f"  registered NNACC/NNACG={stats['registered_NNACC']}"
          f"  TTACC/TTACG={len(rows)}")
    if stats["pent"]:
        top = ", ".join(f"{p}:{n}" for p, n in stats["pent"].most_common(8))
        print(f"   registered pentamer spectrum (control base rate): {top}")
    if bg:
        print(f"   background TTA% over {len(bg)} contigs: min {bg[0]:.4f} / "
              f"median {med(bg):.4f} / max {bg[-1]:.4f}")
    if rows:
        sv = sorted(r["tta_pct"] for r in rows)
        print(f"   site-bearing contigs TTA%: min {sv[0]:.4f} / median "
              f"{med(sv):.4f} / max {sv[-1]:.4f}")
        print(f"   {'contig':<30}{'len':>8}{'GC':>7}{'pent':>7}{'TTA%':>8}"
              f"{'rank':>6}{'ncod':>7}")
        seen = set()
        for r in sorted(rows, key=lambda r: r["tta_pct"]):
            k = (r["contig"], r["pos"])
            if k in seen:
                continue
            seen.add(k)
            print(f"   {r['contig'][:29]:<30}{r['length']:>8}{r['gc']:>7.3f}"
                  f"{r['pentamer']:>7}{r['tta_pct']:>8.4f}{r['tta_rank']:>6}"
                  f"{r['n_codons']:>7}")


if __name__ == "__main__":
    main()
