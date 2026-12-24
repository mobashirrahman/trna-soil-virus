# Marine comparison audit

This is an offline audit of retained files. It does not retrieve reads or rerun
SRA tools. The checks are implemented in `tests/test_marine_audit.py` and can
be reproduced from the repository root with:

```sh
env/bin/python -W error::ResourceWarning -m unittest discover -s tests -p 'test_marine_audit.py' -v
```

## Reconstructed counts

The five retained assemblies have 17 full-footprint placements and 12 distinct
body sequences. The three run summaries add to 466,365,560 spots; their retained
paired-read table has 2,016 hit rows and 1,803 distinct `(run, spot)` groups.
The paired table preserves raw mate strings and qualities. Every score row maps
uniquely to one raw observation by run, spot, mate, strand, and probe/body.
Using the raw `start0`, the tests reconstruct the strand-oriented five-base
loop, its minimum Phred quality, the oriented second-mate site call and its
minimum quality, and the fragment hash. This independently checks the `+`
versus `-` sequence and quality reversals in the saved analysis.

At identity >= 0.76 and score >= 45, the plus-strand result is 207 unique spots,
198 complementary calls, and 202 fragment hashes after deduplication, of which
193 are complementary. Requiring Q20 at both the loop and called site leaves
166 spot calls, 164 complementary. The saved threshold summaries reproduce
213/202 at score 35, 207/198 at score 45, 189/182 at score 55, and 166/159 at
identity >= 0.90 and score >= 45. The flank-anchor summaries are 90/79 at the
5-of-6-per-flank threshold and 17/17 for exact six-base flanks.

The two retained discovery inputs have lengths 151 and 101 nt and share a
47-nt suffix/prefix. Their assembled interval is 197 nt and begins `ATG`.
Protein comparison files contain 458 placements but 343 unique windows. Of
those windows, 289 have alanine at the center and 337 pass the saved five-way
eligibility condition. On the 337 eligible windows, the observed comparison
has 337 exact and 337 within-one-codon matches; the masked comparison has 239
exact and 310 within-one-codon matches.

## Interpretation limits

These are internally consistent counts, not independent samples of marine
genomes or biological origins. Assemblies and windows are related/duplicated;
fragment deduplication changes 207 spot calls to 202 fragment hashes, and the
three libraries are a selected set. Discovery reads are included in the later
read counts. The body search does not use the loop or downstream site as its
acceptance criterion, but the query bodies and source cohort were selected
after motif-aware discovery. Protein windows are filtered by alignability and
the five-way condition. Thresholds are descriptive sensitivity checks, not
pre-registered significance tests. Complementarity establishes a sequence
association in these retained observations; it does not demonstrate a
mechanism of extra-base recognition or population prevalence. The reciprocal
GGTTA/TAACC pattern is not observed in the retained calls.
