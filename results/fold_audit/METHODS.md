# Conditional fold audit of the recurring footprint family

The existing sequences support a plausible 10-base anticodon-region hairpin in
some members, but **do not establish a functional expanded-loop tRNA**. The
specified 10-base loop is in the unconstrained minimum-energy fold for only
3 of 14 unique candidate footprints. The family has more model support for
that hairpin than the geometry-selected background, and less than the usual
7-base hairpin in canonical host threonine tRNAs. At 25 °C none of the 14 MFE
folds contains the selected 10-base hairpin. All numerical probabilities
below describe the specified ViennaRNA model, not biological confidence.

## Reproduction and retained data

From the repository root:

```bash
env/bin/python3 -I scripts/audit_folds.py
# Reproduce the pinned analysis without requiring the original large inputs:
env/bin/python3 -I scripts/audit_folds.py \
  --inputs results/fold_audit/input_footprints.tsv
# Tests:
env/bin/python3 -m unittest discover -s tests -p test_audit_folds.py -v
# Temperature sensitivity, using exactly the same observed sequences:
env/bin/python3 -I scripts/audit_folds.py \
  --inputs results/fold_audit/input_footprints.tsv \
  --out results/fold_audit/temperature25 --temperature 25
```

`input_footprints.tsv` retains all 134 full observed sequences, coordinates of
the tested loop and triplet, multiplicities and original references. It is
about 33 KB. No sequences were generated, changed or optimized. An existing
DNA sequence's T is interpreted as U by ViennaRNA. `selected_hits.tsv` keeps
the 20 source rows; `source_manifest.tsv` hashes every original body table and
the host-gene table consumed. All original input hashes were checked against
the current files. `run.json` records software versions, model settings,
script/input hashes and the saved parameter-file hash. The default energy
parameter tables are retained in `vienna_parameters.par`.

## Selection conditions and comparison sets

Candidates are exactly the rows in `work/reassessment/bodies/*.tsv` with
`criterion == core`, a 10-base `loop` and GGTAA or CGTAA starting at zero-based
loop offset 2 or 3. This yields 20 source hits and 14 unique full DNA footprint
strings, 71–73 bases long. Identical strings are folded once. The scan's
five-pair anticodon stem, proposed 10-base loop, T-arm landmarks, acceptor
pairing and other geometry requirements are **conditioned features**. Neither
five pairing-capable stem pairs nor recovery of the selected geometry is an
independent confirmation of that geometry.

The background comprises all 92 other unique core 10-base footprints in the
same saved body tables (119 source rows), without a central target pentamer.
It is an ascertainment-matched structural background, **not a labeled
biological negative set**. In the background, the triplet beginning at loop
offset 3 is only a positional anchor; no anticodon identity is asserted.

The canonical comparison comprises 28 unique existing host Thr sequences
(131 gene copies) from `results/host_audit/genes.tsv`, requiring the earlier
canonical 7-base-loop and nonpseudogene flags plus five pairing-capable
anticodon-stem pairs. All full caller sequences are retained; they are not
trimmed to match candidate lengths. Thus boundary lengths and encoded terminal
bases can differ, and these references are an imperfect structural benchmark.

For additional descriptive comparisons, each candidate is paired with the
nearest background and nearest host reference by
`abs(length difference) + 20*abs(GC-fraction difference) + abs(stem-GC-pair-count difference)`.
Host matching additionally requires the same anchored triplet, GGT or CGT.
No folding outcome is used to choose a match. Matching uses replacement:
14 candidates use only five distinct background and three distinct host
references. These are not 14 independent matched experiments.

## Non-circular structural calculations

ViennaRNA 2.8.0 is run on each full footprint with its default RNA energy
parameters, linear secondary structure, 37 °C, dangles 2, minimum hairpin size
3 and the library's default monovalent salt setting of 1.021 M. No tRNA
cloverleaf, anticodon stem, loop length or base pairing is imposed in the
initial minimum-free-energy (MFE) or partition-function calculation.

The **annotated-hairpin event** requires the pair immediately flanking the
specified loop and requires every nucleotide of that loop to be unpaired.
Its probability in the unconstrained ensemble is computed exactly as
`exp(-(G_event - G_unconstrained)/RT)`. `G_event` is obtained from a separate
partition-function calculation enforcing only that event. This uses a
constrained partition to *measure a subset of the unconstrained ensemble*;
it does not report a forced fold as evidence that the molecule adopts it.
The five-pair event additionally requires all five specified stem pairs.
Pair marginals from the original unconstrained partition function are also
reported. These are different quantities: a closing pair can be present while
the supposed 10-base loop folds internally.

Two explicit 7-base alternatives are supplied:

- A fixed canonical register, with the same designated triplet at loop offset
  2. For candidates, that triplet is the first three bases of the selected
  GGTAA/CGTAA motif. This is a proposed register, not an experimentally assigned
  anticodon.
- Five fixed 7-base loop starts at shifts -1, 0, +1, +2 and +3 relative to the
  selected loop start, recorded as probabilities in that order. These starts
  are chosen before inspecting energy results.

A broader local comparison enumerates every hairpin of length 3–15 enclosing
that same triplet. The exact events are mutually exclusive because each
hairpin interior is unpaired. Their probabilities can be summed by loop
length. This sum is **not renormalized**: substantial ensemble mass can instead
pair the designated triplet or adopt structures outside this range.
`modal_local_loop` means the largest of these local probability sums; it does
not imply that loop dominates the full ensemble. Standard Watson–Crick and
GU closure is required. Noncanonical closing pairs and alternative anticodon
assignments are outside this model.

## Main results at 37 °C

| Set | Unique footprints | Specified hairpin in MFE | Median specified-hairpin probability | Range |
|---|---:|---:|---:|---:|
| Candidate 10-base loops | 14 | 3 | 0.10645 | 0.000272–0.25219 |
| Canonical host Thr 7-base loops | 28 | 26 | 0.80014 | 0.00298–0.88334 |
| Other core 10-base footprints | 92 | 7 | 0.000716 | 0.000000000626–0.64609 |

For candidates, the median probability of the entire specified five-pair stem
with an unpaired 10-base loop is 0.10639. Every candidate has more probability
for its specified 10-base hairpin than for the fixed same-triplet canonical
7-base alternative. That alternative has zero model probability for 13
sequences because its required closing bases cannot pair under this model.
The exception, F011, has 7-base-event probability 0.00638, compared with
10-base-event probability 0.06913. This disfavors that particular ordinary
register; **it does not confirm the 10-base model**, since the designated
triplet can pair or occupy other structures.

Only F004, F012 and F013 have the specified 10-base hairpin in their MFE:

- F004: SRR34877076_237383, probability 0.17097.
- F012: identical footprint in SRR14194039_125815 and SRR14194067_13706,
  probability 0.22763.
- F013: SRR35907344_78981, probability 0.25219.

The most probable *local enumerated length* is 10 for 11 candidates and 4 for
three. None has an annotated-hairpin probability above 0.253. In particular,
"10 is the local modal length" must not be read as "most ensemble structures
have the proposed 10-base anticodon loop."

Candidates exceed their nearest background's specified-hairpin probability
in 11/14 matches and their same-triplet host reference in 3/14 matches. These
counts are descriptive; reference reuse, family relatedness and imperfect
matching prevent independent-sample inference or a false-positive estimate.

Eight candidate MFE structures contain an upstream 3-base hairpin; five have
no upstream MFE hairpin and one has a 5-base hairpin. That region could be a
noncanonical D arm or part of another fold, but this analysis does not assign
its biological identity. Twelve of the 28 known host references likewise lack
an upstream hairpin in their unconstrained MFE. These observations demonstrate
the limits of identifying a native cloverleaf solely from a naked-RNA MFE.

## Stem states and ascertainment

The five selected anticodon-stem positions, ordered outermost to innermost,
have the following pair states among the 14 unique footprints:

| Position | States and counts | Both sides vary? |
|---|---|---|
| 1 | GC:10, CG:3, GU:1 | yes |
| 2 | UG:10, CG:4 | no |
| 3 | CG:13, GC:1 | yes |
| 4 | GC:13, AU:1 | yes |
| 5 | GC:14 | no |

Three positions therefore show compatible changes on both sides, including
GC/CG and GC/AU alternatives. This is **compatible with compensatory change**,
but is not a statistically independent covariance result: five compatible
pairs were required for admission, so incompatible intermediates are excluded
by construction. There is no ancestral reconstruction, independent
phylogenetic replicate count, covariation significance test or estimate of
how many independent substitutions occurred. Closely related sequence
fragments and repeated sample recoveries are not independent lineages.

## Temperature sensitivity

The complete compact input set was also folded at 25 °C with all other model
settings unchanged. Full outputs and their provenance are retained under
`temperature25/`.

| Set | Specified hairpin in MFE, 25 °C | Median probability, 25 °C | Median probability, 37 °C |
|---|---:|---:|---:|
| Candidate 10-base loops | 0/14 | 0.06318 | 0.10645 |
| Canonical host Thr 7-base loops | 26/28 | 0.86058 | 0.80014 |
| Other core 10-base footprints | 5/92 | 0.000145 | 0.000716 |

Candidate specified-hairpin probabilities at 25 °C range from 0.0000872 to
0.17980. The local modal length is 4 for 12 candidates and 10 for two; again,
these modal labels do not imply dominance of the full ensemble. The selected
10-base event still exceeds the fixed same-triplet canonical 7-base event for
all 14 candidates. The temperature change exposes stronger competing folds;
it does not reveal a conventional 7-base register. This sensitivity argues
against treating a single favorable fold or temperature as confirmation.
Neither temperature is asserted to represent the intracellular conditions of
these organisms.

## Interpretation and limits

The recurring family warrants retention as a structural candidate. The
specified expanded hairpin is thermodynamically accessible in this model and
has more support than most other geometry-selected footprints. The results
also show why a stronger conclusion is premature: competing full-footprint
folds are common, a few members have very low specified-hairpin probability,
and ordinary host Thr loops generally have much stronger model support.

ViennaRNA here omits tRNA modifications, proteins, aminoacylation, tertiary
D/T interactions, pseudoknots, processing, cellular ionic conditions and
kinetic folding. It does not show expression, a mature anticodon assignment,
five-base decoding or viral origin. Loop and stem selection, the target motif
and family relatedness mean the calculations cannot supply an unconditional
likelihood ratio, population confidence interval or discovery false-positive
rate. Canonical controls also show occasional model failures. A low
unconstrained probability does not prove biological absence; a favorable
predicted hairpin does not establish a functional tRNA.

## Output map and checks

- `footprint_folds.tsv`: full sequences, unconstrained MFE, energies, event
  probabilities, fixed alternative-register probabilities and summaries.
- `local_hairpin_events.tsv`: every tested 3–15-base hairpin event and register.
- `stem_pair_probabilities.tsv`: unconstrained marginal pairing probabilities.
- `mfe_hairpins.tsv`: all MFE hairpins and upstream-region summaries.
- `candidate_stem_states.tsv`: selected stem-state variation.
- `matched_references.tsv`: deterministic matches and observable distances.
- `group_summary.tsv`: source-row/gene-copy and exact-footprint counts and summaries.
- `input_footprints.tsv`, `selected_hits.tsv`, `source_manifest.tsv`,
  `vienna_parameters.par`, `run.json`: compact observations and provenance.

Five tests check partition-ratio probabilities against a marginal probability
in a case where they must agree, event-subset bounds, invalid closures, index
conventions, retained input selection and saved result consistency.

The nine primary numerical-output, parameter and run-metadata files were
regenerated from the compact input and compared byte-for-byte; all matched.
`reproduction_hashes.json` lists the checked hashes and `verification.json`
records the checks. Probability-subset and normalization bounds also pass for
the complete 25 °C output set. Exact-footprint deduplication does not establish
independent biological loci or lineages; input multiplicities are retained.
