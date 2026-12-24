# Independent marker-alignment methods check

This audit checked the saved public marker results without regenerating the reference searches or alignment sweeps.

## Checks performed

- In `codon_compare.cpp`, DP column `j` is the consumed nucleotide-prefix length. At `j`, the ordinary codon score uses the sliding translation at `j-3`; width-4 and width-5 diagonal moves use the codon after 1 or 2 skipped bases and subtract the configured skip penalty. Affine `D` and `I` moves consume one protein residue and three nucleotide bases per step, respectively. The three across-gap slots are a modulo-3 ring, so extension connects columns `j-3` in the same row.
- Traceback stores the selected skip width and affine extension bits per cell. A width-4/5 move records the skipped interval start as `j-width` (0-based), the residue index as `i-1`, and the skipped width as 1/2. CIGAR is reversed into forward order. Synthetic tests exercise both widths and recover the expected event and CIGAR.
- `compare_frames.translate` maps each nucleotide start to its standard-code triplet, marks any triplet overlapping N as `?`, and keeps stop codons as `*`. `project` advances protein/nucleotide indices consistently across matches, `D`, and `I` operations. Start/end coordinate conversion is consistent with the marker's 1-based start.
- In `check_alignment.readblocks`, ordinary blocks consume one protein residue and three DNA bases; `dr:dd` blocks advance by their stated protein/DNA amounts. Non-triplet `dd` values identify phase changes at the pre-gap DNA offset. The stored LAST field positions and reverse-coordinate checks agree with the resulting blocks.

## Saved-output validation

The traceback projection and counts were checked over all **618** rows in `frame_alignments.tsv`: aligned-residue totals and skip counts matched CIGAR, with no discrepancies. LAST block reconstruction was checked over all **412** rows in `last_alignments.tsv`: protein end, DNA end, match counts, and non-triplet change counts all matched, with no discrepancies. Existing LAST reporting uses the best reported alignment per reference per penalty; no indexing mismatch was found in the saved results. A single raw LAST TAB row confirmed the `ref start/span/strand`, `query start/span/strand`, and final blocks field positions used by `check_alignment.py`.

The 78 fixed HSP1-site coordinates in the separate Myxococcaceae audit were also checked against contig lengths: the last three site bases begin at `site_start + 2` and match HSP2's frame modulo 3 on both strands (0/78 mismatches). Thus the first two site bases are after HSP1 and the final three form the HSP2 codon; they do not end at the HSP1 boundary.

## Tests

`env/bin/python -m unittest tests/test_codon_audit.py` passes 5 tests: synthetic one- and two-base skips, sliding translation/ambiguous codons, LAST block arithmetic, and saved CIGAR/LAST-output consistency. No correction to the three alignment scripts or saved marker tables was indicated by this check.
