#!/usr/bin/env python3
"""Measure the anticodon-loop length of every cmsearch tRNA hit, robustly.

Why this exists (see FINDINGS.md 1g):
  * `cmsearch -A` only saves hits passing the *inclusion* threshold (E <= 0.01),
    so a screen that reads the .sto silently drops every weak hit. This script
    works from --tblout, which lists every reported hit.
  * Parsing SS_cons of a local cmsearch alignment fails on divergent hits (split
    stems, local-end columns). Here every hit is re-fetched from the contig,
    extended to the model-predicted full tRNA, and realigned to the CM with
    `cmalign` (global to the model, truncation-aware). The loop is then defined on
    the model's *consensus* columns (the RF line), which never move:
        loop  = residues strictly between the innermost anticodon-stem consensus
                columns (consensus 7)
        arm   = residues from the outermost 5' to the outermost 3' anticodon-stem
                consensus column, inclusive (consensus 17)
    Both are compared with fixed constants, never with a per-file span.
  * As a check that does not depend on the CM alignment at all, each hit is also
    tested directly for a hairpin with a 10-nt loop whose central five bases are
    GGTAA/CGTAA (motif at loop offset 2 or 3) closed by >=4 of 5 base pairs.

Usage:
  python3 -I ac_loop.py --cm RF00005.cm --out hits.tsv --label NAME \
      --tbl a.tbl [b.tbl ...] --fasta a.fna [b.fna ...] [--cmalign PATH] [--tmp DIR]
"""
import argparse
import os
import subprocess
import sys
from collections import defaultdict

CLEN = 71
MOTIFS = ("GGTAA", "CGTAA")
COMP = str.maketrans("ACGTN", "TGCAN")
PAIRS = {("A", "T"), ("T", "A"), ("G", "C"), ("C", "G"), ("G", "T"), ("T", "G")}


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_tbl(paths):
    hits = []
    for p in paths:
        for line in open(p):
            if line.startswith("#"):
                continue
            f = line.split()
            if len(f) < 17:
                continue
            hits.append(dict(contig=f[0], mfrom=int(f[5]), mto=int(f[6]),
                             sfrom=int(f[7]), sto=int(f[8]), strand=f[9],
                             trunc=f[10], score=float(f[14]), evalue=f[15],
                             inc=f[16]))
    return hits


def fasta_iter(path):
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


def fetch(hits, fastas):
    """Attach to each hit its sequence, extended to the model-predicted extent."""
    by_contig = defaultdict(list)
    for i, h in enumerate(hits):
        by_contig[h["contig"]].append(i)
    found = 0
    for fa in fastas:
        for name, seq in fasta_iter(fa):
            if name not in by_contig:
                continue
            seq = seq.upper().replace("U", "T")
            L = len(seq)
            for i in by_contig[name]:
                h = hits[i]
                # model positions the local hit did not cover, plus slack for a
                # long variable arm or expanded loop hiding in the missing part
                miss5 = h["mfrom"] - 1
                miss3 = CLEN - h["mto"]
                ext5 = miss5 + 20 if miss5 > 0 else 0
                ext3 = miss3 + 20 if miss3 > 0 else 0
                if h["strand"] == "+":
                    a = max(1, h["sfrom"] - ext5)
                    b = min(L, h["sto"] + ext3)
                    sub = seq[a - 1:b]
                else:
                    a = max(1, h["sto"] - ext3)
                    b = min(L, h["sfrom"] + ext5)
                    sub = revcomp(seq[a - 1:b])
                h["seq"] = sub
                h["hitlen"] = abs(h["sto"] - h["sfrom"]) + 1
                h["contig_len"] = L
                found += 1
    return found


def run_cmalign(cm, hits, tmp, cmalign):
    fa = os.path.join(tmp, "ac_loop_in.fa")
    sto = os.path.join(tmp, "ac_loop_out.sto")
    with open(fa, "w") as fh:
        for i, h in enumerate(hits):
            if "seq" in h and len(h["seq"]) >= 20:
                fh.write(f">h{i}\n{h['seq']}\n")
    r = subprocess.run([cmalign, "--cpu", "16", "--mxsize", "4096", "-o", sto, cm, fa],
                       stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
    if r.returncode != 0:
        sys.exit("cmalign failed: " + r.stderr[-2000:])
    seqs = defaultdict(str)
    ss = rf = ""
    for line in open(sto):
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
            p = line.split(None, 1)
            if len(p) == 2:
                seqs[p[0]] += p[1]
    return seqs, ss, rf


def consensus_layout(ss, rf):
    """Alignment columns of the anticodon stem, from consensus columns only."""
    cons_cols = [i for i, c in enumerate(rf) if c not in ".-~"]
    if len(cons_cols) != CLEN:
        sys.exit(f"expected {CLEN} consensus columns, found {len(cons_cols)}")
    cons_ss = "".join(ss[i] for i in cons_cols)
    # hairpins in consensus coordinates: D arm, anticodon arm, T arm
    hp = []
    i = 0
    while i < CLEN:
        if cons_ss[i] == "<":
            j = i
            while cons_ss[j] == "<":
                j += 1
            k = j
            while cons_ss[k] != ">":
                k += 1
            m = k
            while m < CLEN and cons_ss[m] == ">":
                m += 1
            hp.append((i, j, k, m))      # 5' stem [i,j), loop [j,k), 3' stem [k,m)
            i = m
        else:
            i += 1
    if len(hp) != 3:
        sys.exit(f"expected 3 hairpins in consensus SS, found {len(hp)}: {cons_ss}")
    i, j, k, m = hp[1]
    if (j - i, k - j, m - k) != (5, 7, 5):
        sys.exit(f"anticodon arm is not 5/7/5 in the consensus: {cons_ss}")
    ti = hp[2][0]
    return dict(s5=[cons_cols[x] for x in range(i, j)],
                s3=[cons_cols[x] for x in range(k, m)],
                t5_first=cons_cols[ti], cons_ss=cons_ss)


def res(s):
    return "".join(c for c in s if c not in ".-~").upper()


def hairpin10(seq):
    """Alignment-free test: 10-nt loop, GGTAA/CGTAA central, >=4/5 closing pairs."""
    out = []
    for mot in MOTIFS:
        start = seq.find(mot)
        while start != -1:
            for off in (2, 3):
                ls = start - off            # loop start
                le = ls + 10                # loop end (exclusive)
                if ls - 5 < 0 or le + 5 > len(seq):
                    continue
                n = sum((seq[ls - 1 - x], seq[le + x]) in PAIRS for x in range(5))
                if n >= 4:
                    out.append(f"{mot}@{ls}:{seq[ls-5:ls].lower()}{seq[ls:le]}"
                               f"{seq[le:le+5].lower()}:{n}bp")
            start = seq.find(mot, start + 1)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cm", required=True)
    ap.add_argument("--tbl", nargs="+", required=True)
    ap.add_argument("--fasta", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--label", default="")
    ap.add_argument("--cmalign", default="cmalign")
    ap.add_argument("--tmp", default=None)
    a = ap.parse_args()
    tmp = a.tmp or os.path.dirname(os.path.abspath(a.out))

    hits = read_tbl(a.tbl)
    found = fetch(hits, a.fasta)
    if found != len(hits):
        sys.exit(f"fetched {found} of {len(hits)} hits - contig names do not match")
    seqs, ss, rf = run_cmalign(a.cm, hits, tmp, a.cmalign)
    lay = consensus_layout(ss, rf)
    s5, s3 = lay["s5"], lay["s3"]

    cols = ["label", "contig", "contig_len", "sfrom", "sto", "strand", "trunc", "score",
            "evalue", "inc", "hitlen", "seqlen", "assessable", "stem_occ", "stem_pairs",
            "loop_len", "arm_len", "var_len", "loop_start", "loop_seq", "motif_in_loop", "motif_any",
            "hairpin10", "seq"]
    n_noaln = 0
    with open(a.out, "w") as out:
        out.write("\t".join(cols) + "\n")
        for i, h in enumerate(hits):
            row = seqs.get(f"h{i}")
            seq = h["seq"]
            rec = dict(label=a.label, seqlen=len(seq), assessable=0, stem_occ=0,
                       stem_pairs=0, loop_len="", arm_len="", var_len="", loop_start="", loop_seq="",
                       motif_in_loop="", **{k: h[k] for k in
                       ("contig", "contig_len", "sfrom", "sto", "strand", "trunc",
                        "score", "evalue", "inc", "hitlen")})
            rec["motif_any"] = ",".join(m for m in MOTIFS if m in seq)
            rec["hairpin10"] = ";".join(hairpin10(seq))
            rec["seq"] = seq
            if row is None:
                n_noaln += 1
            else:
                if len(row) != len(ss):
                    sys.exit("alignment row length mismatch")
                occ5 = [row[c] not in ".-~" for c in s5]
                occ3 = [row[c] not in ".-~" for c in s3]
                pairs = sum((row[x].upper().replace("U", "T"),
                             row[y].upper().replace("U", "T")) in PAIRS
                            for x, y in zip(s5, reversed(s3)))
                loop = res(row[s5[-1] + 1:s3[0]]).replace("U", "T")
                arm = res(row[s5[0]:s3[-1] + 1])
                var = res(row[s3[-1] + 1:lay["t5_first"]])
                rec["stem_occ"] = sum(occ5) + sum(occ3)
                rec["stem_pairs"] = pairs
                # assessable: the innermost stem position on each side is present
                # and at least 3 of 5 stem positions per side are occupied
                ok = occ5[-1] and occ3[0] and sum(occ5) >= 3 and sum(occ3) >= 3
                rec["assessable"] = int(ok)
                rec["loop_len"] = len(loop)
                rec["arm_len"] = len(arm)
                rec["var_len"] = len(var)
                rec["loop_seq"] = loop
                # 0-based offset of the first loop residue within `seq`
                rec["loop_start"] = len(res(row[:s5[-1] + 1]))
                rec["motif_in_loop"] = ",".join(
                    f"{m}@{loop.find(m)}" for m in MOTIFS if m in loop)
            out.write("\t".join(str(rec[c]) for c in cols) + "\n")
    sys.stderr.write(f"{a.label}: {len(hits)} hits, {n_noaln} too short to align; "
                     f"consensus SS {lay['cons_ss']}\n")


if __name__ == "__main__":
    main()
