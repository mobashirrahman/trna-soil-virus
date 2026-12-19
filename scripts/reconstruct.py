#!/usr/bin/env python3
"""Reconstruct the putative full-length protein under the five-base-codon
reading and compare it with the annotated (frame-0) product.

Usage: python3 -I reconstruct.py <region.fna> <cds_start> <site_nt_in_region>

cds_start and site_nt are 1-based coordinates in the given (strand-oriented)
FASTA. The site is the first base of the pentamer.
"""
import sys

CODON = {}
_bases = "TCAG"
_aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_i = 0
for b1 in _bases:
    for b2 in _bases:
        for b3 in _bases:
            CODON[b1 + b2 + b3] = _aas[_i]
            _i += 1


def read_fasta(path):
    out = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith(">"):
                out.append(line.strip())
    return "".join(out).upper().replace("U", "T")


def translate_to_stop(nt, start):
    """Translate from 0-based `start` until a stop; return (aa, stop_offset)."""
    aa = []
    i = start
    while i + 3 <= len(nt):
        c = CODON.get(nt[i:i + 3], "X")
        if c == "*":
            return "".join(aa), i
        aa.append(c)
        i += 3
    return "".join(aa), None


def wrap(seq, n=60, indent="  "):
    return "\n".join(f"{indent}{i+1:>4} {seq[i:i+n]}" for i in range(0, len(seq), n))


def main():
    path, cds_start, site = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    s = read_fasta(path)
    print(f"# region: {len(s)} nt;  CDS start {cds_start};  site at {site}")
    print(f"# pentamer at site: {s[site-1:site+4]}")
    print(f"# site is in-frame: {(site - cds_start) % 3 == 0} "
          f"(codon {(site - cds_start)//3 + 1})")
    print()

    # --- annotated frame-0 product, read to its stop
    aa0, stop0 = translate_to_stop(s, cds_start - 1)
    print(f"## annotated frame-0 product: {len(aa0)} aa, "
          f"stop at region nt {stop0+1 if stop0 else 'none'}")
    print(wrap(aa0))
    print()

    # --- five-base reading: N-terminal part, one Thr, then +2 frame
    n_term = translate_to_stop(s, cds_start - 1)[0][:(site - cds_start) // 3]
    site_aa = CODON[s[site + 1:site + 4]]          # the ACC/ACG triplet
    tail, stop2 = translate_to_stop(s, site - 1 + 5)
    recon = n_term + site_aa + tail
    print(f"## five-base reading: {len(n_term)} aa + [{site_aa}] + {len(tail)} aa "
          f"= {len(recon)} aa")
    print(f"   downstream stop at region nt {stop2+1 if stop2 else 'RAN OFF END'}"
          f"  (annotated CDS ends at nt {stop0+3 if stop0 else '?'})")
    print(f"   pentamer {s[site-1:site+4]} -> single residue {site_aa}")
    print(wrap(recon))
    print()

    print("## composition check (fraction R/S/A/P/G/T)")
    for label, seq in (("annotated tail (after site)", aa0[(site-cds_start)//3:]),
                       ("five-base tail (after site)", tail)):
        if seq:
            f = sum(c in set("RSAPGT") for c in seq) / len(seq)
            print(f"   {label:<30} n={len(seq):>4}  {f:.2f}")
    print()

    print("## nucleotides around the site (site base marked |)")
    lo, hi = site - 31, site + 34
    print(f"   {s[lo:site-1]} |{s[site-1:site+4]}| {s[site+4:hi]}")
    print()
    with open(sys.argv[4], "w") as fh:
        fh.write(f">MXAN_1862_fivebase_reconstruction {len(recon)}aa\n")
        fh.write("\n".join(recon[i:i+60] for i in range(0, len(recon), 60)) + "\n")
        fh.write(f">MXAN_1862_annotated_frame0 {len(aa0)}aa\n")
        fh.write("\n".join(aa0[i:i+60] for i in range(0, len(aa0), 60)) + "\n")
    print(f"# wrote {sys.argv[4]}")


if __name__ == "__main__":
    main()
