#!/usr/bin/env python3
"""Locate the frame breakpoint in a CDS and test whether a +2 shift at an
NNACC/NNACG site restores a coherent reading frame.

Usage: python3 -I frame_break.py <region.fna> <gene_start_1based> <gene_end_1based>

Coordinates are relative to the FASTA given (already strand-oriented).
No third-party deps on purpose: runs before the conda env is ready.
"""
import sys

CODON = {}
_bases = "TCAG"
_aas = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")
_i = 0
for b1 in _bases:
    for b2 in _bases:
        for b3 in _bases:
            CODON[b1 + b2 + b3] = _aas[_i]
            _i += 1

# Residues over-represented when a high-GC genome is translated out of frame.
GARBAGE = set("RSAPGT")


def read_fasta(path):
    seq = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                continue
            seq.append(line.strip())
    return "".join(seq).upper().replace("U", "T")


def translate(nt):
    return "".join(CODON.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3))


def garbage_profile(aa, window=20):
    out = []
    for i in range(len(aa)):
        lo, hi = max(0, i - window // 2), min(len(aa), i + window // 2)
        w = aa[lo:hi]
        out.append(sum(c in GARBAGE for c in w) / max(1, len(w)))
    return out


def orf_len_after(nt, start):
    """Codons until the first stop, reading from `start` (0-based)."""
    n = 0
    for i in range(start, len(nt) - 2, 3):
        if CODON.get(nt[i:i + 3], "X") == "*":
            return n
        n += 1
    return n


def main():
    path, gs, ge = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    full = read_fasta(path)
    gene = full[gs - 1:ge]
    aa = translate(gene)
    print(f"# region length      : {len(full)} nt")
    print(f"# gene span (1-based): {gs}..{ge}  ({len(gene)} nt, {len(aa)} codons)")
    print(f"# first codon        : {gene[:3]}   last codon: {gene[-3:]}")
    print()
    print("## annotated-frame translation")
    for i in range(0, len(aa), 60):
        print(f"  {i+1:>4} {aa[i:i+60]}")
    print()

    prof = garbage_profile(aa)
    # Breakpoint = first position after which the garbage score stays high.
    bp = None
    for i in range(len(prof) - 10):
        if prof[i] > 0.6 and all(p > 0.5 for p in prof[i:i + 10]):
            bp = i
            break
    print("## composition profile (fraction R/S/A/P/G/T in 20-aa window)")
    for i in range(0, len(aa), 10):
        bar = "#" * int(prof[i] * 40)
        print(f"  aa {i+1:>4}  {prof[i]:.2f} {bar}")
    print()
    if bp is not None:
        print(f"## sustained wrong-frame signature begins near codon {bp+1} "
              f"(nt {bp*3+1} of gene)")
    else:
        print("## no sustained wrong-frame signature detected")
    print()

    # Candidate recoding sites: in-frame NNACC / NNACG
    print("## in-frame NNACC / NNACG sites in the annotated frame")
    print("   codon  gene_nt  pentamer  frame0_orf_left  +2shift_orf_codons  shifted_tail")
    hits = []
    for c in range(len(aa)):
        i = c * 3
        pent = gene[i:i + 5]
        if len(pent) < 5:
            break
        if pent[2:5] in ("ACC", "ACG"):
            # a +2 shift consumes 5 nt here, so the next codon starts at i+5
            shifted = orf_len_after(gene, i + 5)
            hits.append((c + 1, i + 1, pent, shifted))
    for c, nt, pent, shifted in hits:
        tail = translate(gene[nt - 1 + 5:][:60])
        flag = "  <== TTACC" if pent.startswith("TT") else ""
        print(f"   {c:>5}  {nt:>7}  {pent}     {len(aa)-c:>6}         "
              f"{shifted:>6}          {tail[:20]}{flag}")
    print()

    # Where does the longest downstream ORF open in each alternative frame?
    print("## alternative-frame ORF structure downstream of the breakpoint")
    if bp is not None:
        origin = bp * 3
        for shift in (0, 1, 2):
            s = origin + shift
            print(f"   frame +{shift}: {orf_len_after(gene, s)} codons to next stop")
    print()
    print("## raw gene nucleotides")
    for i in range(0, len(gene), 60):
        print(f"  {i+1:>5} {gene[i:i+60]}")


if __name__ == "__main__":
    main()
