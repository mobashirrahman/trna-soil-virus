# Independent T–V audit, 24 December 2026

The numerical claims in FINDINGS sections 1–2 reproduce from the retained
local markers, matches and tables. No material numerical correction or change
to the stated unresolved-mechanism conclusion was identified. Nine focused
offline tests are in `tests/test_close_audit.py`:

```bash
env/bin/python3 -m unittest discover -s tests -p test_close_audit.py -v
```

Only this audit note and the test file were added. No inputs were downloaded,
no whole genomes were examined, and no existing analysis script or result was
modified. The NG86 reproducibility check uses the installed Biopython method;
its experimental-module warning is expected and is not a test failure.

## What was independently checked

- The retained T and V paths are 1,397 and 1,472 bases. V is identical in its
  two named paths. The two other cited T paths contain the complete T marker
  as an exact suffix; their entire path lengths are 1,470, not 1,397.
- Direct slicing and standard-code translation reconstruct the working start
  and stop boundaries, two stop-free 405-position models and the first stop
  at ordinary T triplet 152. All 405 table rows match the actual marker bases.
- The six V ordinary site words are ACG, ACG, ACC, ACC, ACC, ACC; the shared
  word is TTACC. Excluding all seven intervals leaves 398 ordinary positions:
  260 identical codons, 112 synonymous changes and 26 amino-acid changes,
  giving 372/398 agreeing amino-acid predictions (93.467%). There are 178
  nucleotide differences, distributed 37/23/118 across codon positions.
- All retained NG86 subsets reproduce, including dN/dS 0.114179 overall,
  0.183018 before shared position 155 and 0.085370 after. The radius-three
  exclusion gives 0.124873. These are one selected pair's conditional coding
  summaries, not evidence for a change in selection strength.
- A fresh global DNA-only alignment at match +1, mismatch -1 and extension
  -1 independently returns exactly two optima at each opening cost -5 and -3.
  Each has six two-base gaps and no opposing gaps. Scores are 821 and 833.
  The first gap begins at T320 or T321; the other starts are exactly
  T362, T579, T608, T655 and T1182. The retained less-conservative scoring
  results correctly show additional gaps.
- The retained close-protein traces place all seven transitions at the listed
  words for both masked and observed T at penalties 10/15/25. The main table's
  separate custom/LAST near-transition numerators and eligibility denominators
  agree with their source summaries, including the final LAST denominator 15.

## Reads, short forms and the shared site

Every `alleles.tsv` row was recomputed from retained per-read observations,
collapsing concordant mates by run, spot and site while retaining conflicts.
Every `totals.tsv` row then reproduces from those independently checked counts.

The principal 16-base-flank counts are 531 spot-sites: 528 expected TTACC and
three same-length substitutions, across 277 spots / 206 within-run sequence-
pair fingerprints. Exact-pair collapse gives 390/393 expected pair-sites;
512/528 exact spot-sites have at least one checked mate with all five bases
at Q20. All three substitutions and their locations match FINDINGS.

All 152 shorter observations at 12-base flanks reproduce: 128 at T579 and
24 at T1182. None also passes V's corresponding 12-base anchors. Selecting
the mate with the most evaluable external bases, without selecting on its
similarity, gives additional differences 17–24 bases away for all 152.
Among the 149 exact pentamer observations at those two sites, seven have an
external difference. These results establish distinct observed local sequence
backgrounds, not an assignment of the shorter forms to V or to sequencing error.

For the close V runs, 16-base flanks yield 1,709 observations at the six ordinary
positions (1,698 expected, ten other triplets, one same-length mate conflict)
and 284 at the shared site (281 expected, two other pentamers, one same-length
conflict). At 30 bases, the six-site total is 1,283 triplets plus one conflict;
only 1,280 of those triplets are the exact expected word. The shared-site total
is 199 pentamers, of which 198 are TTACC. FINDINGS correctly distinguishes these
length counts from exact-sequence counts.

The independent distal-anchor matches reproduce 381 spot-sites: 380 spans of
37 bases and one span of 35. The sole shorter record is SRR14194035 spot
22366445 at T321; comparison of its nearer flanks gives nine differences.
These are observations conditional on the specified distant anchors and
32–42-base search window, not a population-wide exclusion of other indels.

## Linkage and remaining ambiguity

Direct reconstruction from spot checks and site matches gives full T-footprint
counts 19/14/4 in the principal runs. Exactly three spots link that footprint
to T1182, with two distinct sequence-pair fingerprints. The separate
SRR14194062_107120 footprint has 13 links / nine fingerprints, independently
recomputed; assigning those links to T would be wrong, and FINDINGS does not.
No principal spot with the 16-base anchors bridges T655 and T1182, even when
same-length site substitutions are allowed in the spot sets.

Recomputed exact-match tiling covers all 1,397 T bases with 30-base flanks,
with minimum spot depths 10/8/1. This is coverage, not long-range phase.
The T842-associated five-base words reproduce 351 TGACG and 375 TGACC at
16-base flanks, versus 40 TGACG, zero TGACC and one TGACT at 30 bases.
The two reported 556/561-base assembly overlaps contain the stated C/G
discordance near their ends. The report's explicit refusal to call the entire
1,397-base branch a verified haplotype is warranted.

The shared TTACC is not an ordinary-triplet-versus-pentamer contrast. Both
protein models assume a five-base unknown position there; downstream codon
and dN/dS comparisons are conditional on that restored frame. Masking removes
word identity while retaining the selected intervals' locations and lengths,
and the saved protein comparisons contain one chosen optimal trace per mode
and penalty. They do not prove unique alignment placement. DNA-only alignment
supplies the separate motif-unprivileged six-gap check, with the first-gap
ambiguity preserved. Historical insertion/deletion polarity is not established.

The comparison is post hoc, involves related and potentially composite local
sequences, and uses no measured peptide or tRNA activity. The supported claim
is conserved coding potential compatible with a net two-base adjustment in
these sequence backgrounds; it does not identify a five-base pairing mechanism
or the residue physically incorporated in T.
