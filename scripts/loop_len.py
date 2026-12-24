#!/usr/bin/env python3
"""Measure the anticodon-loop length of every tRNA hit in a cmsearch -A alignment.

The conjecture requires a 10-nt anticodon loop (canonical is 7). This finds any
hit whose loop carries insertions relative to the Rfam tRNA model, which is what
a canonical caller such as tRNAscan-SE would reject or mis-call.

Usage: python3 -I loop_len.py <cmsearch.sto> [label]
"""
import sys
import re
from collections import defaultdict


def parse_stockholm(path):
    seqs = defaultdict(str)
    ss = ""
    rf = ""
    for line in open(path):
        line = line.rstrip("\n")
        if not line or line == "//":
            continue
        if line.startswith("#=GC SS_cons"):
            ss += line.split(None, 2)[2]
        elif line.startswith("#=GC RF"):
            rf += line.split(None, 2)[2]
        elif line.startswith("#"):
            continue
        else:
            parts = line.split(None, 1)
            if len(parts) == 2:
                seqs[parts[0]] += parts[1]
    return seqs, ss, rf


def anticodon_span(ss):
    """Column span of the anticodon loop: the loop of the 2nd <<<..>>> hairpin."""
    hairpins = []
    for m in re.finditer(r"<+[^<>]*>+", ss):
        seg = m.group(0)
        op = len(seg) - len(seg.lstrip("<"))
        cl = len(seg) - len(seg.rstrip(">"))
        if op >= 3 and cl >= 3:
            hairpins.append((m.start(), m.end(), m.start() + op, m.end() - cl))
    if len(hairpins) < 2:
        sys.exit("could not locate hairpins in SS_cons")
    # hairpins in model order: D-arm, anticodon arm, T-arm
    return hairpins[1][2], hairpins[1][3]


def main():
    path = sys.argv[1]
    label = sys.argv[2] if len(sys.argv) > 2 else path
    seqs, ss, rf = parse_stockholm(path)
    lo, hi = anticodon_span(ss)
    # The RF00005 consensus anticodon loop is 7 nt. Do NOT use (hi - lo) as the
    # model length: that span widens with insert columns, so a hit with an
    # expanded loop would be compared against an already-expanded reference and
    # silently pass. Compare against the fixed consensus instead.
    MODEL_LOOP = 7
    model_loop = MODEL_LOOP
    span_cols = hi - lo
    print(f"## {label}")
    print(f"   sequences: {len(seqs)}   alignment cols: {len(ss)}")
    print(f"   anticodon loop columns {lo}..{hi} ({span_cols} cols incl. inserts; "
          f"consensus loop = {model_loop} nt)")
    print(f"   SS_cons there: {ss[lo:hi]}")
    print(f"   RF there     : {rf[lo:hi]}")

    counts = defaultdict(list)
    for name, s in seqs.items():
        if len(s) != len(ss):
            continue
        loop = s[lo:hi].upper().replace("U", "T")
        n = sum(1 for c in loop if c not in ".-~")
        counts[n].append((name, loop.replace(".", "").replace("-", "")))

    print("\n   loop length distribution:")
    for n in sorted(counts):
        flag = ""
        if n > model_loop:
            flag = "   <== EXPANDED"
        print(f"      {n:>3} nt : {len(counts[n]):>4} hits{flag}")

    expanded = [(n, v) for n, v in counts.items() if n > model_loop]
    if expanded:
        print("\n   expanded-loop hits:")
        for n, lst in sorted(expanded):
            for name, loop in lst:
                mid = loop[len(loop) // 2 - 2:len(loop) // 2 + 3].upper()
                mark = "  <<< central GGTAA/CGTAA" if mid in ("GGTAA", "CGTAA") else ""
                print(f"      {n} nt  {name:<38} loop={loop.upper()}  mid5={mid}{mark}")
    else:
        print(f"\n   NO hit has an anticodon loop longer than {model_loop} nt.")

    # does any hit anywhere contain the diagnostic central pentamer?
    hits = []
    for name, s in seqs.items():
        bare = s.replace(".", "").replace("-", "").replace("~", "").upper().replace("U", "T")
        for pat in ("GGTAA", "CGTAA"):
            if pat in bare:
                # Infernal reports RNA as U and genomic DNA as T. Compare in
                # one alphabet so RNA/DNA notation cannot change the result.
                hits.append((name, pat))
    print(f"\n   hits containing GGTAA/CGTAA anywhere in the tRNA body: {len(hits)}")
    for name, pat in hits[:12]:
        print(f"      {name}  ({pat})")


if __name__ == "__main__":
    main()
