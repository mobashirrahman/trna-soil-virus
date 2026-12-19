#!/usr/bin/env python3
"""Build a spiked positive control for the expanded-anticodon-loop tRNA screen.

No sequence of the conjecture's tRNA is published, so the control is engineered:
real tRNAs recovered from the peat contigs (canonical 7-nt loop, across the whole
score range) have their anticodon loop replaced, in their native contig context,
by a 10-nt loop whose central five bases are GGTAA or CGTAA.

For each scaffold tRNA, five control contigs are written:
  wt   unmodified (baseline: must be recovered with loop = 7)
  A_GG / A_CG   loop = l32 l33 + MOTIF + N l37 l38      (2 + 5 + 3)
  B_GG / B_CG   loop = l32 N l33 + MOTIF + l37 l38      (3 + 5 + 2)
where l32.. are the scaffold's own loop bases and N is a seeded random base.

Usage: python3 -I make_loop_ctrl.py <out.fna> <out.truth.tsv> <flank> <loops.tsv:fasta> [...]
"""
import csv
import random
import sys

COMP = str.maketrans("ACGTN", "TGCAN")


def revcomp(s):
    return s.translate(COMP)[::-1]


def fasta_iter(path):
    name, buf = None, []
    for line in open(path):
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


def main():
    out_fa, out_truth, flank = sys.argv[1], sys.argv[2], int(sys.argv[3])
    rng = random.Random(72)
    n = 0
    with open(out_fa, "w") as fa, open(out_truth, "w") as tr:
        tr.write("ctrl\tscaffold\tvariant\twt_score\twt_loop\tnew_loop\ttrna_start\ttrna_end\n")
        for spec in sys.argv[4:]:
            tsv, fasta = spec.split(":")
            want = {}
            for r in csv.DictReader(open(tsv), delimiter="\t"):
                if (r["assessable"] == "1" and r["loop_len"] == "7" and r["arm_len"] == "17"
                        and int(r["stem_pairs"]) >= 4 and r["trunc"] == "no"
                        and 68 <= int(r["seqlen"]) <= 95
                        and int(r["seqlen"]) == int(r["hitlen"])):
                    want.setdefault(r["contig"], []).append(r)
            for name, seq in fasta_iter(fasta):
                for r in want.get(name, []):
                    seq = seq.upper()
                    a, b = sorted((int(r["sfrom"]), int(r["sto"])))
                    lo, hi = max(0, a - 1 - flank), min(len(seq), b + flank)
                    ctx = seq[lo:hi]
                    if r["strand"] == "-":
                        ctx = revcomp(ctx)
                        t0 = hi - b            # offset of the tRNA in ctx
                    else:
                        t0 = a - 1 - lo
                    trna = r["seq"]
                    if ctx[t0:t0 + len(trna)] != trna:
                        sys.exit(f"coordinate mismatch for {name}")
                    ls = t0 + int(r["loop_start"])
                    loop = ctx[ls:ls + 7]
                    if loop != r["loop_seq"]:
                        sys.exit(f"loop mismatch for {name}")
                    n += 1
                    variants = {"wt": loop}
                    for tag, mot in (("GG", "GGTAA"), ("CG", "CGTAA")):
                        variants["A_" + tag] = loop[:2] + mot + rng.choice("ACGT") + loop[5:]
                        variants["B_" + tag] = loop[0] + rng.choice("ACGT") + loop[1] + mot + loop[5:]
                    for v, new in variants.items():
                        cid = f"CTRL{n:04d}_{v}"
                        s = ctx[:ls] + new + ctx[ls + 7:]
                        fa.write(f">{cid}\n{s}\n")
                        tr.write(f"{cid}\t{name}:{a}-{b}{r['strand']}\t{v}\t{r['score']}\t"
                                 f"{loop}\t{new}\t{t0 + 1}\t{t0 + len(trna) + len(new) - 7}\n")
    sys.stderr.write(f"{n} scaffold tRNAs -> {n * 5} control contigs\n")


if __name__ == "__main__":
    main()
