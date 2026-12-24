# Myxococcaceae saved-data audit

Run `env/bin/python scripts/audit_myxo.py`. The audit uses saved Stockholm alignments, tblout files, raw HSPs, genome FASTAs, and the stored junction table; it performs no network search. It calls `ac_loop.py`/`cmalign` on every tblout hit and writes the per-hit results to `all_tblout_loops.tsv`.

Parsed 63 assemblies, 3982 Stockholm alignment sequences, and 4261 tblout rows (including 279 rows absent from Stockholm alignments). These denominators differ because the Stockholm output omits some reported hits. U was normalized to T for motif comparisons. The Stockholm loop summary is exploratory; the all-tblout CM realignment is the loop-length result.

## Motif-blind junction-coordinate check

For each contig, select the strongest-scoring adjacent same-strand, different-frame HSP pair satisfying query gap -2..4 aa, subject gap 0..10 nt, and at least 40 aligned aa per HSP. Sequence is oriented in gene direction. The tested pentamer is fixed before motif inspection: the five bases starting immediately after HSP1 (1-based anchor x.se+1 on plus strand, x.se-1 on minus). No nearby-site search or nearest-motif choice is used.

At these fixed sites, NNACN-compatible third-to-fifth bases occur in 78/78; TT is retained in 78/78; all 78 have a transition consistent with +2 phase between HSP frames. The fixed site begins immediately after HSP1; its first two bases are the added bases, and its final three bases are the full codon ACC/ACG in HSP2’s +2 frame relative to HSP1. Thus the codon starts two bases after the site start, not at the HSP1 boundary. The exact fixed 5-mer agrees with the previously recorded pentamer in 78/78 contigs. Full per-contig values are in `motif_blind_boundaries.tsv`.

## tRNA loop-length check

All-tblout `ac_loop.py`/`cmalign` results: 4261 hits; loop length counts: 0 nt: 14, 1 nt: 6, 6 nt: 41, 7 nt: 4034, 8 nt: 1, 9 nt: 1, 10 nt: 2, 11 nt: 1, 12 nt: 14, 13 nt: 1, 14 nt: 5, 15 nt: 8, 16 nt: 4, 17 nt: 1, 19 nt: 3, 20 nt: 1, 21 nt: 5, 23 nt: 13, 24 nt: 15, 25 nt: 2, 27 nt: 19, 30 nt: 3, 32 nt: 1, 33 nt: 1, 35 nt: 7, 37 nt: 4, 38 nt: 1, 39 nt: 6, 40 nt: 1, 42 nt: 7, 43 nt: 15, 45 nt: 4, 48 nt: 5, 49 nt: 2, 51 nt: 1, 54 nt: 2, 55 nt: 1, 56 nt: 2, 57 nt: 1, 75 nt: 2, 78 nt: 3, 85 nt: 1. Exactly 2 have 10-nt CM-derived loops, of which 0 contain GGTAA/CGTAA. 20 hits have >7-nt loops with a diagnostic motif in the inferred loop; these do not meet the exact 10-nt candidate criterion. The separate alignment-free hairpin screen is permissive and is retained per-hit in its output.

## Repeated variants and limits

The stored junction table has 78 records across 63 assemblies and 31 distinct 85-nt contexts; its context motifs were originally selected near the HSP midpoint, so context recurrence is not independent validation. The coordinate test above instead anchors to HSP1. Assemblies and sequence variants are not independent evolutionary origins. Candidate tRNA absence remains bounded by search/model sensitivity.
