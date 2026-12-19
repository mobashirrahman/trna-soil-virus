#!/usr/bin/env python3
"""Stream a FASTA from stdin, emit only records at least MINLEN long.

Usage: zstd -dc x.fa.zst | python3 -I filter_len.py 5000 > filtered.fna
Prints a length summary to stderr.
"""
import sys

minlen = int(sys.argv[1])
name, buf = None, []
kept = total = 0
kept_bp = total_bp = 0
out = sys.stdout


def flush():
    global kept, kept_bp
    if name is None:
        return
    s = "".join(buf)
    if len(s) >= minlen:
        kept += 1
        kept_bp += len(s)
        out.write(">" + name + "\n")
        for i in range(0, len(s), 70):
            out.write(s[i:i + 70] + "\n")


for line in sys.stdin:
    if line.startswith(">"):
        flush()
        if name is not None:
            total += 1
        name = line[1:].strip().split()[0]
        buf = []
    else:
        buf.append(line.strip())
        total_bp += len(line.strip())
flush()
total += 1
sys.stderr.write(f"contigs: {total} ({total_bp/1e6:.1f} Mbp) -> kept >={minlen}: "
                 f"{kept} ({kept_bp/1e6:.1f} Mbp)\n")
