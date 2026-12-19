#!/usr/bin/env python3
"""Lift cmsearch --tblout hits from motif_windows.py window coordinates to contigs.

Usage: python3 -I lift_tbl.py <window.tbl> [...] > contig.tbl
"""
import sys

for path in sys.argv[1:]:
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.split()
        if len(f) < 17:
            continue
        contig, strand, span = f[0].rsplit("|", 2)
        start, end = (int(x) for x in span.split("-"))
        a, b = int(f[7]), int(f[8])
        if f[9] != "+":
            sys.exit("window search must be --toponly")
        if strand == "+":
            f[7], f[8] = str(start - 1 + a), str(start - 1 + b)
        else:
            f[7], f[8] = str(end - a + 1), str(end - b + 1)
        f[0], f[9] = contig, strand
        print(" ".join(f[:17]) + " -")
