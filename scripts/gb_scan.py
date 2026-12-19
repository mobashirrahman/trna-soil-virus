#!/usr/bin/env python3
"""Genome-wide scan for the conjecture's signature:
a CDS whose annotated translation degenerates into wrong-frame composition,
with an in-frame NNACC/NNACG pentamer at the breakpoint whose +2 shift
restores a coherent ORF.

Every other in-frame NNACC/NNACG pentamer in the genome serves as a control.

Usage: python3 -I gb_scan.py <genbank> <out_prefix>
"""
import sys
import re
import json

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
GARB = set("RSAPGT")


def rc(s):
    return s.translate(COMP)[::-1]


def parse_genbank(path):
    """Return (sequence, [ (locus_tag, product, strand, [(s,e),...]) ])."""
    seq_lines, in_origin = [], False
    feats, cur = [], None
    loc_re = re.compile(r"^ {5}(\S+) +(.+)$")
    pending_loc = None
    with open(path) as fh:
        for line in fh:
            if in_origin:
                if line.startswith("//"):
                    break
                seq_lines.append(re.sub(r"[^acgtnACGTN]", "", line))
                continue
            if line.startswith("ORIGIN"):
                in_origin = True
                if cur:
                    feats.append(cur)
                    cur = None
                continue
            m = loc_re.match(line)
            if m:
                key, loc = m.group(1), m.group(2).strip()
                if cur:
                    feats.append(cur)
                    cur = None
                if key == "CDS":
                    cur = {"loc": loc, "tag": None, "product": None,
                           "old": None, "pseudo": False, "trans": ""}
                    pending_loc = cur
                else:
                    pending_loc = None
                continue
            if cur is None:
                continue
            t = line.strip()
            if t.startswith("/locus_tag="):
                cur["tag"] = t.split('"')[1]
            elif t.startswith("/old_locus_tag="):
                cur["old"] = t.split('"')[1]
            elif t.startswith("/product="):
                cur["product"] = t.split('"')[1] if '"' in t else t[9:]
            elif t.startswith("/pseudo"):
                cur["pseudo"] = True
            elif pending_loc is not None and not t.startswith("/") \
                    and cur["loc"].count("(") != cur["loc"].count(")"):
                cur["loc"] += t
    if cur:
        feats.append(cur)
    seq = "".join(seq_lines).upper()
    out = []
    for f in feats:
        loc = f["loc"]
        strand = -1 if "complement" in loc else 1
        spans = [(int(a), int(b)) for a, b in
                 re.findall(r"(\d+)\.\.>?<?(\d+)", loc)]
        if not spans:
            continue
        out.append((f["tag"] or f["old"] or "?", f["product"] or "", strand,
                    spans, f["pseudo"]))
    return seq, out


def cds_nt(seq, strand, spans):
    s = "".join(seq[a - 1:b] for a, b in spans)
    return rc(s) if strand == -1 else s


def translate(nt):
    return "".join(CODON.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3))


def orf_codons_after(nt, start):
    n = 0
    for i in range(start, len(nt) - 2, 3):
        if CODON.get(nt[i:i + 3], "X") == "*":
            return n, True
        n += 1
    return n, False


def garbage_frac(aa):
    return sum(c in GARB for c in aa) / len(aa) if aa else 0.0


def find_breakpoint(aa, win=20, thr=0.70, run=8):
    """First codon index after which composition stays wrong-frame-like."""
    n = len(aa)
    if n < win + run:
        return None
    prof = []
    for i in range(n):
        lo, hi = max(0, i - win // 2), min(n, i + win // 2)
        prof.append(garbage_frac(aa[lo:hi]))
    for i in range(n - run):
        if prof[i] > thr and all(p > thr - 0.1 for p in prof[i:i + run]):
            return i
    return None


def main():
    gb, prefix = sys.argv[1], sys.argv[2]
    seq, feats = parse_genbank(gb)
    sys.stderr.write(f"genome {len(seq)} nt, {len(feats)} CDS features\n")

    gc = (seq.count("G") + seq.count("C")) / len(seq)
    sys.stderr.write(f"GC = {gc:.3f}\n")

    candidates, all_sites = [], []
    for tag, product, strand, spans, pseudo in feats:
        nt = cds_nt(seq, strand, spans)
        if len(nt) < 90:
            continue
        aa = translate(nt)
        aa_nostop = aa[:-1] if aa.endswith("*") else aa
        bp = find_breakpoint(aa_nostop)

        # every in-frame NNACC / NNACG pentamer in this CDS = a site record
        for c in range(len(aa_nostop)):
            i = c * 3
            pent = nt[i:i + 5]
            if len(pent) < 5 or pent[2:5] not in ("ACC", "ACG"):
                continue
            tailc, hit_stop = orf_codons_after(nt, i + 5)
            all_sites.append({
                "tag": tag, "codon": c + 1, "pent": pent,
                "ncodons": len(aa_nostop),
                "in_garbage_zone": bp is not None and abs(c - bp) <= 3,
                "bp": bp,
            })

        if bp is None:
            continue
        # Does an in-frame pentamer sit at the breakpoint?
        for c in range(max(0, bp - 3), min(len(aa_nostop), bp + 4)):
            i = c * 3
            pent = nt[i:i + 5]
            if len(pent) < 5 or pent[2:5] not in ("ACC", "ACG"):
                continue
            shifted_aa = translate(nt[i + 5:])
            shifted_aa = shifted_aa.split("*")[0]
            g_before = garbage_frac(aa_nostop[bp:])
            g_after = garbage_frac(shifted_aa)
            candidates.append({
                "tag": tag, "product": product, "pseudo": pseudo,
                "strand": strand, "spans": spans,
                "len_codons": len(aa_nostop), "breakpoint_codon": bp + 1,
                "site_codon": c + 1, "pentamer": pent,
                "offset_bp_to_site": c - bp,
                "garbage_annotated_tail": round(g_before, 3),
                "garbage_shifted_tail": round(g_after, 3),
                "annotated_tail_len": len(aa_nostop) - bp,
                "shifted_tail_len": len(shifted_aa),
                "improvement": round(g_before - g_after, 3),
            })

    candidates.sort(key=lambda d: -d["improvement"])
    with open(prefix + "_candidates.json", "w") as fh:
        json.dump(candidates, fh, indent=1)

    # pentamer spectrum, breakpoint sites vs all sites
    from collections import Counter
    c_all = Counter(s["pent"] for s in all_sites)
    c_bp = Counter(s["pent"] for s in all_sites if s["in_garbage_zone"])
    with open(prefix + "_pentamers.json", "w") as fh:
        json.dump({"all": c_all, "at_breakpoints": c_bp}, fh, indent=1)

    print(f"CDSs scanned            : {len(feats)}")
    print(f"in-frame NNACC/NNACG    : {len(all_sites)}")
    print(f"frame-break candidates  : {len(candidates)}")
    print()
    print("## candidates with a pentamer at the composition breakpoint")
    print(f"{'locus':<16}{'pent':<7}{'off':>4}{'len':>6}{'bp':>6}"
          f"{'annG':>7}{'shiftG':>8}{'impr':>7}  product")
    for d in candidates:
        print(f"{d['tag']:<16}{d['pentamer']:<7}{d['offset_bp_to_site']:>4}"
              f"{d['len_codons']:>6}{d['breakpoint_codon']:>6}"
              f"{d['garbage_annotated_tail']:>7}{d['garbage_shifted_tail']:>8}"
              f"{d['improvement']:>7}  {d['product'][:44]}")
    print()
    print("## pentamer spectrum at breakpoints (top 15)")
    for p, n in c_bp.most_common(15):
        print(f"   {p}  {n:>5}   (genome-wide: {c_all[p]})")
    print()
    print("## genome-wide pentamer spectrum (top 15)")
    for p, n in c_all.most_common(15):
        print(f"   {p}  {n:>5}")


if __name__ == "__main__":
    main()
