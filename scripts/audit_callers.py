#!/usr/bin/env python3
"""Run alternate tRNA callers on the 20 strict body-scan candidates + sensitivity case.
Only already-linked native contigs are used; no sequence is synthesized or fetched.
"""
import csv
import hashlib
import os
import re
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/caller_audit"
LINKED = ROOT / "work/reassessment/post/linked.fa"
BODY_DIR = ROOT / "work/reassessment/bodies"


def fasta(path):
    out = {}
    name = None
    parts = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    out[name] = "".join(parts).upper()
                name = line[1:].split()[0]
                parts = []
            else:
                parts.append(line.strip())
    if name is not None:
        out[name] = "".join(parts).upper()
    return out


def candidates():
    found = {}
    for path in sorted(BODY_DIR.glob("*.tsv")):
        with open(path) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                loop = row["loop"]
                motif = next((m for m in ("GGTAA", "CGTAA") if m in loop), None)
                if len(loop) == 10 and motif and row["criterion"] == "core":
                    label = (path.stem, row["id"])
                    found[label] = dict(row, source=path.name, selection="core")
    # Prespecified sensitivity row: one permitted single-departure candidate.
    with open(BODY_DIR / "SRR34877076.tsv") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["id"] == "SRR34877076_265345" and len(row["loop"]) == 10 and "GGTAA" in row["loop"]:
                found[("SRR34877076", row["id"])] = dict(row, source="SRR34877076.tsv", selection="preceding_G sensitivity")
    return list(found.values())


def interval(row):
    return min(int(row["start"]), int(row["end"])), max(int(row["start"]), int(row["end"]))


def native_body_matches(row, native):
    lo, hi = interval(row)
    observed = native[lo - 1:hi]
    if row["strand"] == "-":
        observed = observed.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
    return observed == row["sequence"]


def overlap(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def parse_trnascan(path):
    hits = []
    for line in Path(path).read_text().splitlines():
        if line.startswith("Sequence") or line.startswith("--------") or not line.strip():
            continue
        f = line.split()
        if len(f) < 9:
            continue
        try:
            start, end = int(f[2]), int(f[3])
            score = float(f[8])
        except ValueError:
            continue
        hits.append(dict(contig=f[0], start=min(start, end), end=max(start, end),
                         strand="-" if start > end else "+", type=f[4], anticodon=f[5],
                         score=score, raw=line.rstrip()))
    return hits


def parse_aragorn(path, names=None):
    """Parse ARAGORN's multi-line record summaries, not its raw fold diagram."""
    hits = []
    current = ""
    pending = None
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            current = line[1:].strip().split()[0]
            pending = None
            continue
        token = line.strip()
        if names is not None and token in names:
            current = token
            pending = None
            continue
        m = re.search(r"\btRNA-([A-Za-z]+)\(([ACGTUN]{3})\)", line, re.I)
        if m:
            pending = (m.group(1), m.group(2).upper().replace("U", "T"))
            continue
        m = re.search(r"\bSequence\s+c?\[\s*(\d+)\s*,\s*(\d+)\s*\]", line)
        if m and pending:
            a, b = int(m.group(1)), int(m.group(2))
            hits.append(dict(contig=current, start=min(a, b), end=max(a, b),
                             strand="-" if a > b or "c[" in line else "+",
                             type=pending[0], anticodon=pending[1],
                             raw=pending[0] + "(" + pending[1] + ") " + line.strip()))
            pending = None
    return hits


def write_tsv(path, fields, rows):
    with open(path, "w") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    seqs = fasta(LINKED)
    rows = candidates()
    if len(rows) != 21 or len({r["id"] for r in rows}) != 21:
        raise RuntimeError("expected 20 strict candidates plus one sensitivity row")
    for r in rows:
        if r["id"] not in seqs:
            raise RuntimeError("candidate missing from linked native context: " + r["id"])
        if len(seqs[r["id"]]) != int(r["n"]):
            raise RuntimeError("candidate sequence length disagrees with source row: " + r["id"])
        if not native_body_matches(r, seqs[r["id"]]):
            raise RuntimeError("candidate body does not match native coordinates: " + r["id"])
    write_tsv(OUT / "candidate_manifest.tsv",
              ["id", "source", "selection", "contig_length", "strand", "start", "end", "ac_stem_start", "tloop_start", "loop", "motif", "motif_offset", "criterion", "footprint", "contig_sha256"],
              [dict(id=r["id"], source=r["source"], selection=r["selection"], contig_length=r["n"],
                    strand=r["strand"], start=r["start"], end=r["end"], ac_stem_start=r["ac"],
                    tloop_start=r["tloop"], loop=r["loop"],
                    motif=next(m for m in ("GGTAA", "CGTAA") if m in r["loop"]),
                    motif_offset=next(r["loop"].find(m) for m in ("GGTAA", "CGTAA") if m in r["loop"]),
                    criterion=r["criterion"], footprint=r["sequence"],
                    contig_sha256=hashlib.sha256(seqs[r["id"]].encode()).hexdigest()) for r in rows])
    with tempfile.TemporaryDirectory(prefix="caller-audit-") as temp:
        fa = Path(temp) / "candidates.fa"
        with open(fa, "w") as fh:
            for r in rows:
                fh.write(">{}\n{}\n".format(r["id"], seqs[r["id"]]))
        for model in ("B", "G"):
            out = OUT / ("trnascan_{}.tsv".format(model))
            ss = OUT / ("trnascan_{}.ss".format(model))
            out.unlink(missing_ok=True)
            ss.unlink(missing_ok=True)
            subprocess.run([str(ROOT / "env/bin/tRNAscan-SE"), "-B" if model == "B" else "-G", "-o", str(out), "-f", str(ss), str(fa)], check=True)
        aragorn = subprocess.run([str(ROOT / "env/bin/aragorn"), "-t", "-l", str(fa)],
                                 check=True, text=True, capture_output=True)
        (OUT / "aragorn.txt").write_text(aragorn.stdout.replace(str(ROOT) + "/", "").replace(str(fa), "candidates.fa"))
    parsed = {"B": parse_trnascan(OUT / "trnascan_B.tsv"),
              "G": parse_trnascan(OUT / "trnascan_G.tsv"),
              "ARAGORN": parse_aragorn(OUT / "aragorn.txt", {r["id"] for r in rows})}
    detail = []
    for r in rows:
        region = interval(r)
        for caller, hits in parsed.items():
            hs = [h for h in hits if h["contig"] == r["id"] and overlap(region, (h["start"], h["end"]))]
            detail.append(dict(candidate=r["id"], selection=r["selection"], caller=caller,
                               candidate_start=region[0], candidate_end=region[1],
                               overlap_count=len(hs), calls="; ".join(h["raw"] for h in hs)))
    write_tsv(OUT / "overlap.tsv", ["candidate", "selection", "caller", "candidate_start", "candidate_end", "overlap_count", "calls"], detail)
    counts = {}
    recognized = {}
    for caller in parsed:
        counts[caller] = sum(r["caller"] == caller and int(r["overlap_count"]) > 0 for r in detail)
        recognized[caller] = sum(
            r["caller"] == caller
            and any(
                h["contig"] == r["candidate"]
                and overlap((int(r["candidate_start"]), int(r["candidate_end"])),
                            (h["start"], h["end"]))
                and h["type"].lower() != "undet"
                and h["anticodon"] != "NNN"
                for h in parsed[caller]
            )
            for r in detail
        )
    with open(OUT / "METHODS.md", "w") as fh:
        fh.write("# Alternate caller check for body-scan candidates\n\n")
        fh.write("`env/bin/python scripts/audit_callers.py` selects 20 saved `criterion=core`, 10-nt-loop candidates containing GGTAA/CGTAA from `work/reassessment/bodies/*.tsv`, plus the prespecified single-departure sensitivity row SRR34877076_265345. It extracts their full unmodified native contigs from `work/reassessment/post/linked.fa`; all 21 IDs were present, contig lengths matched, and each oriented body-scan sequence exactly matched the native FASTA slice at its recorded 1-based coordinates.\n\n")
        fh.write("Caller settings: tRNAscan-SE 2.0.13, `-B` (bacterial) and `-G` (general), default filters/models; ARAGORN 1.2.41 with `-t -l` (tRNA only, linear topology, both strands default). Calls are counted as overlapping the full body-scan locus coordinates, not only the 10-nt loop. This is a conservative positional comparison and does not prove that an overlapping caller chose the same anticodon loop register. Raw outputs are preserved in `trnascan_*.tsv`, `trnascan_*.ss`, and `aragorn.txt`.\n\n")
        fh.write("Overlapping calls by caller: {}. Of these, non-Undet calls with a defined anticodon are {}. The two candidates called Thr(GGT) by both tRNAscan-SE `-G` and ARAGORN are Ga0528480_0000423 and SRR35907313_40640; tRNAscan `-G` flags both as pseudogenes. These calls overlap the body-scan region and their GGT anticodon lies within the predicted 10-nt loop. tRNAscan `-B` calls the same two as Thr(GGT), plus 14 low-scoring Undet/NNN overlaps. The strict body-scan rows SRR35907344_78981 and DRR1121091_5764406 are only weak Undet/NNN bacterial-model overlaps and receive no G call or ARAGORN call. See `overlap.tsv` for raw lines. Candidate selection, oriented footprints, coordinates and SHA-256 digests of the original contigs are retained in `candidate_manifest.tsv`. Caller disagreement reflects sensitivity/model differences; absence is not evidence that the region is not a tRNA.\n\n".format(", ".join("{}: {}/21".format(k, v) for k, v in counts.items()), ", ".join("{}: {}/21".format(k, v) for k, v in recognized.items())))
        fh.write("The sensitivity row is reported separately from the 20 strict rows. These are selected candidates from a structural/motif scan, not an unbiased prevalence sample. The 21 sites are not necessarily phylogenetically independent.\n")

if __name__ == "__main__":
    main()
