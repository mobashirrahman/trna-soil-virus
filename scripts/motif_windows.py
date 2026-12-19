#!/usr/bin/env python3
"""Cut strand-specific windows around every GGTAA/CGTAA in a FASTA.

A tRNA can only be the conjecture's decoder if its anticodon loop contains GGTAA
or CGTAA. So an exhaustive (filter-free, slow) search need only cover the
neighbourhood of those pentamers, on the strand where they occur. The window is
generous: UP nt upstream and DOWN nt downstream of the pentamer, which covers a
tRNA with the pentamer anywhere in its anticodon loop, including class II tRNAs
with long variable arms. Overlapping windows on a strand are merged.

Output records are written in the orientation of the motif strand and named
    <contig>|<strand>|<start>-<end>       (1-based, on the contig's top strand)
split round-robin by size into NCHUNK files <prefix>.<i>.fna.

Usage: python3 -I motif_windows.py <in.fna> <prefix> <nchunk> [up=50] [down=80]
"""
import re
import sys

COMP = str.maketrans("ACGTN", "TGCAN")
FWD = re.compile(r"(?=[GC]GTAA)")
REV = re.compile(r"(?=TTAC[CG])")


def emit(name, seq, strand, pos_list, up, down, outs, state):
    L = len(seq)
    merged = []
    for p in pos_list:                      # p = 0-based start of the 5-mer, top strand
        if strand == "+":
            a, b = max(0, p - up), min(L, p + 5 + down)
        else:                               # motif strand runs right-to-left
            a, b = max(0, p - down), min(L, p + 5 + up)
        if merged and a <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    for a, b in merged:
        sub = seq[a:b]
        if strand == "-":
            sub = sub.translate(COMP)[::-1]
        fh = outs[state["i"] % len(outs)]
        fh.write(f">{name}|{strand}|{a + 1}-{b}\n{sub}\n")
        state["bp"] += len(sub)
        state["n"] += 1
        state["acc"] += len(sub)
        if state["acc"] >= 20000:           # advance chunk every ~20 kb for balance
            state["acc"] = 0
            state["i"] += 1


def main():
    inp, prefix, nchunk = sys.argv[1], sys.argv[2], int(sys.argv[3])
    up = int(sys.argv[4]) if len(sys.argv) > 4 else 50
    down = int(sys.argv[5]) if len(sys.argv) > 5 else 80
    outs = [open(f"{prefix}.{i:03d}.fna", "w") for i in range(nchunk)]
    state = dict(i=0, bp=0, n=0, acc=0)
    nseq = tot = 0
    name = None
    with open(inp) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                continue
            seq = line.strip().upper()      # Logan FASTA is one line per record
            nseq += 1
            tot += len(seq)
            f = [m.start() for m in FWD.finditer(seq)]
            r = [m.start() for m in REV.finditer(seq)]
            if f:
                emit(name, seq, "+", f, up, down, outs, state)
            if r:
                emit(name, seq, "-", r, up, down, outs, state)
    for o in outs:
        o.close()
    sys.stderr.write(f"{inp}: {nseq} contigs, {tot/1e6:.1f} Mbp -> {state['n']} windows, "
                     f"{state['bp']/1e6:.1f} Mbp of strand ({100*state['bp']/(2*tot):.1f}% of both strands)\n")


if __name__ == "__main__":
    main()
