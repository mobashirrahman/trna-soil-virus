#!/usr/bin/env python3
"""Find frameshift junctions from tblastn HSPs and extract the pentamer + context.

A frameshifted homolog yields two HSPs in different reading frames that are
adjacent in query coordinates and a few nucleotides apart in the subject.

Usage: python3 -I junctions.py <tblastn.tsv> <genome_fasta> <contig2asm.tsv> <out.tsv>
"""
import sys
from collections import defaultdict

CODON = {}
_b = "TCAG"
_a = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_i = 0
for x in _b:
    for y in _b:
        for z in _b:
            CODON[x + y + z] = _a[_i]
            _i += 1
COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


def load_fasta(path, wanted):
    """Load only the contigs we need, streaming."""
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name in wanted:
                    seqs[name] = "".join(buf).upper()
                name = line[1:].split()[0]
                buf = []
            elif name in wanted:
                buf.append(line.strip())
    if name in wanted:
        seqs[name] = "".join(buf).upper()
    return seqs


def main():
    tsv, fasta, c2a, out = sys.argv[1:5]
    asm = dict(l.split("\t") for l in open(c2a).read().splitlines() if "\t" in l)

    hsps = defaultdict(list)
    for line in open(tsv):
        f = line.rstrip("\n").split("\t")
        if len(f) < 10:
            continue
        sid, pid, ln, qs, qe, ss, se, ev, bs, fr = f
        hsps[sid].append(dict(pid=float(pid), qs=int(qs), qe=int(qe),
                              ss=int(ss), se=int(se), fr=int(fr),
                              ev=float(ev), bs=float(bs)))

    cands = []
    for sid, hs in hsps.items():
        hs.sort(key=lambda h: h["qs"])
        for a in hs:
            for b in hs:
                if a is b or a["fr"] == b["fr"]:
                    continue
                if (a["fr"] > 0) != (b["fr"] > 0):
                    continue                      # same strand only
                qgap = b["qs"] - a["qe"]          # residues between HSPs
                if not (-2 <= qgap <= 4):
                    continue
                if a["fr"] > 0:
                    sgap = b["ss"] - a["se"]
                    if not (0 <= sgap <= 10):
                        continue
                    jlo, jhi = a["se"], b["ss"]
                else:
                    sgap = a["se"] - b["ss"]
                    if not (0 <= sgap <= 10):
                        continue
                    jlo, jhi = b["ss"], a["se"]
                if a["qe"] - a["qs"] < 40 or b["qe"] - b["qs"] < 40:
                    continue
                cands.append(dict(sid=sid, a=a, b=b, qgap=qgap, sgap=sgap,
                                  jlo=jlo, jhi=jhi))

    # de-duplicate: keep the best-scoring junction per contig
    best = {}
    for c in cands:
        k = c["sid"]
        if k not in best or (c["a"]["bs"] + c["b"]["bs"]) > \
                (best[k]["a"]["bs"] + best[k]["b"]["bs"]):
            best[k] = c
    cands = list(best.values())
    sys.stderr.write(f"contigs with HSPs: {len(hsps)}; junction candidates: {len(cands)}\n")

    seqs = load_fasta(fasta, set(c["sid"] for c in cands))

    rows = []
    for c in cands:
        s = seqs.get(c["sid"])
        if not s:
            continue
        plus = c["a"]["fr"] > 0
        # window generously around the junction, oriented 5'->3' along the gene
        lo = max(0, min(c["jlo"], c["jhi"]) - 80)
        hi = min(len(s), max(c["jlo"], c["jhi"]) + 80)
        win = s[lo:hi]
        if not plus:
            win = rc(win)
        # locate a pentamer whose last 3 nt are ACC/ACG near the window centre
        pent, ctx = None, None
        mid = len(win) // 2
        for off in range(mid - 45, mid + 45):
            p = win[off:off + 5]
            if len(p) == 5 and p[2:5] in ("ACC", "ACG", "ACA", "ACT"):
                cand_ctx = win[max(0, off - 40):off + 45]
                if pent is None or abs(off - mid) < abs(pentoff - mid):
                    pent, pentoff, ctx = p, off, cand_ctx
        rows.append(dict(contig=c["sid"], asm=asm.get(c["sid"], "?"),
                         strand="+" if plus else "-",
                         qgap=c["qgap"], sgap=c["sgap"],
                         pid_a=c["a"]["pid"], pid_b=c["b"]["pid"],
                         qa=f'{c["a"]["qs"]}-{c["a"]["qe"]}',
                         qb=f'{c["b"]["qs"]}-{c["b"]["qe"]}',
                         fr_a=c["a"]["fr"], fr_b=c["b"]["fr"],
                         pentamer=pent or "-", context=ctx or "-"))

    rows.sort(key=lambda r: (r["pentamer"], r["asm"]))
    with open(out, "w") as fh:
        cols = ["asm", "contig", "strand", "fr_a", "fr_b", "qa", "qb", "qgap",
                "sgap", "pid_a", "pid_b", "pentamer", "context"]
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    from collections import Counter
    print(f"junctions written: {len(rows)}  -> {out}")
    print("\n## pentamer at the junction")
    for p, n in Counter(r["pentamer"] for r in rows).most_common():
        print(f"   {p}  {n}")
    print("\n## frame-shift direction (fr_a -> fr_b)")
    for k, n in Counter((r["fr_a"], r["fr_b"]) for r in rows).most_common(10):
        print(f"   {k}  {n}")
    print("\n## first 12 junctions")
    for r in rows[:12]:
        print(f"   {r['asm']:<17}{r['pentamer']:<7}{r['strand']} "
              f"q{r['qa']}|{r['qb']} sgap={r['sgap']}")
        if r["context"] != "-":
            print(f"      {r['context']}")


if __name__ == "__main__":
    main()
