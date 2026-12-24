# Saved assembled-sequence screen: statistical audit

Restore the saved tables with `python3 scripts/study_inputs.py --screen`.
Reproduce from the repository root with `python3 -I scripts/audit_screen.py --out work/recount`.
The script uses Python's standard library, makes no network requests, creates no
sequences, and recalculates statistics from the saved tables. Defaults are 2,000
scaffold bootstrap replicates and random seed 72. Run the five checks with
`python3 -m unittest discover -s tests -p test_audit_screen.py -v`.
This audit does not rerun assembly, cmsearch, cmalign, or the later independent
candidate callers. SHA-256 hashes and lengths of every consumed input and the
relevant pipeline scripts are recorded in `input_manifest.tsv`.

## Counts and deduplication

The all-contig D and W tables in `work/peat_trna/full/` (seven peat samples) and
`work/peat_trna/cited/` (three cited topsoil samples and one additional sample)
are combined **within each accession**, D rows before W rows. The deduplication
rule is exactly the existing `trna_screen_report.py` rule: stable descending
bit score, discard a hit if its inclusive interval overlaps a retained hit on
the same contig and strand by **more than half the shorter interval**. This is
a greedy rule, not transitive component clustering. Opposite strands and
separate accessions remain separate loci. Reversing D/W input order leaves all
broad and strict counts unchanged. `dedup_disagreements.tsv` records suppressed
and retained rows that differ in assessability or candidacy. Among combined
D+W rows, 25 assessable rows are suppressed in favor of unassessable higher-scoring
rows; no suppressed broad or strict candidate is lost to a noncandidate.

The 6,774,096,637 bp and 11 accessions reproduce the existing exposure total.
Counts after deduplication are:

| Dataset | Raw D+W hits | Loci | Assessable | Broad loci | Strict loci |
|---|---:|---:|---:|---:|---:|
| Peat | 24,676 | 22,088 | 18,026 | 7 | 0 |
| Cited directory | 63,579 | 56,095 | 49,279 | 28 | 2 |
| Combined | 88,255 | 78,183 | 67,305 | 35 | 2 |

**The existing 85,667-locus / 74,565-assessable headline mixes deduplicated peat
counts with undeduplicated D+W topsoil counts.** Specifically,
22,088 + 63,579 = 85,667 and 18,026 + 56,539 = 74,565. The latter topsoil
assessable count is the sum of D and W assessments before deduplication.
The corrected combined counts are 78,183 loci and 67,305 assessable loci.

A broad screen hit requires assessability, an 8–12 nt measured loop and GGTAA
or CGTAA in that loop. A strict hit additionally requires a 10 nt measured loop
and the motif at zero-based offset 2 or 3. There are **two strict loci sharing
one identical recovered sequence**, in SRR14194035 and SRR14194062. There are
35 broad loci representing 27 distinct recovered sequence strings (6 peat,
21 topsoil; these sets do not overlap). Sequence hashing uses the exact
oriented, possibly model-extended `seq` field, not a standardized mature tRNA
boundary. Neither locus counts nor sequence counts establish independent
biological origins. The earlier reference to eight peat hits used an 8–14 nt
range; this audit consistently uses the documented 8–12 nt criterion.

## Calibration and uncertainty

All 592 saved scaffold tRNAs have four previously generated positives and one
unmodified baseline in `ctrl/truth.tsv`. No controls are created by this audit.
For each control, the best positive-strand hit overlapping its truth interval
by at least 30 nt is selected, following `score_loop_ctrl.py`; the same
score-greedy deduplication is applied first. `control_dedup_effect.tsv` verifies
that deduplication changes no broad/strict control outcome for any saved pass.
The `loop_exact` metric means loop 7 for unmodified baselines and loop 10 for
positives. All detection/assessability/loop/candidacy rates use *all controls of
the specified group* as denominator, including undetected controls.

| Saved benchmark | Detected positives | Broad positive sensitivity | Strict positive sensitivity |
|---|---:|---:|---:|
| D, default filters | 1,696/2,368 (71.62%) | 1,639/2,368 (69.21%) | 1,638/2,368 (69.17%) |
| W, full context | 2,357/2,368 (99.54%) | 2,239/2,368 (94.55%) | 2,231/2,368 (94.21%) |
| W, actual motif windows | 2,357/2,368 (99.54%) | 2,239/2,368 (94.55%) | 2,231/2,368 (94.21%) |
| D + window W, deduplicated | 2,357/2,368 (99.54%) | 2,239/2,368 (94.55%) | 2,231/2,368 (94.21%) |

The headline **94.6% is broad screen sensitivity**, not exact architecture
recovery or independently confirmed decoder sensitivity. In the combined
D+W control pipeline, the 95% scaffold-bootstrap interval is **93.03–95.99%**
for broad sensitivity and **92.61–95.73%** for strict sensitivity. Resampling
units are the 592 original scaffold *tRNA loci*, carrying all four variants
together, with equal probability. A second bootstrap resamples the 274 native source contigs, carrying all of
their scaffold tRNA loci and variants together; `source_contig_bootstrap_*`
columns report its intervals: **92.64–96.14% broad** and **92.26–95.92%
strict**. The ratio of recovered positives to positives
is recomputed in each draw because source contigs contain different numbers
of selected tRNAs. Identical tRNAs on different contigs are not merged for
either bootstrap.
Wilson intervals are also supplied, but treating 2,368 related positives as
independent understates their dependence. These intervals describe variation
within the selected scaffold collection, not uncertainty over all possible
natural decoders; they do not capture control-selection or model bias.
Bootstrap intervals for all-success or all-failure groups can be degenerate;
the Wilson columns should be consulted for such groups.

Heterogeneity is substantial. Broad recovery is 0/4 for 15 scaffolds and 4/4
for 532; strict recovery is 0/4 for 16 scaffolds and 4/4 for 529. Controls on
<25-bit original scaffolds yield **0/12** broad or strict flags (three scaffold
loci); 25–35-bit scaffolds yield 42/68 broad and 38/68 strict. Broad sensitivity
is 90.13% at 35–45 bits, 90.76% at 45–55 bits, 98.24% at 55–65 bits and 99.82%
at >=65 bits. The four variants range from 92.23% to 96.62% broad recovery and
91.55% to 96.45% strict recovery. `calibration.tsv` disaggregates by variant,
original score bin and source accession; source comparisons are descriptive
and confounded by their scaffold mix and small strata.

The full-context W benchmark lacks the actual window search's `--notrunc` and
`--toponly` options. Saved window tables document the actual W options and the
same 15-bit threshold. **Every engineered control agrees individually between
full and window W on all six recorded outcome flags**, not just in aggregate.
Baseline W detection differs by design (592/592 full context versus 112/592
windowed), and combined D+W recovers 566/592 baselines. There are no broad or
strict flags among these canonical baselines. This selected baseline does not
establish specificity among the full diversity of natural tRNAs and artifacts.
Saved command metadata reports Infernal **1.1.5**, whereas the repository's
brief software description says 1.1.4. `saved_control_commands.tsv` preserves
the saved metadata. D's search-space Z differs across actual samples and the
control run; screen inclusion uses bit score rather than E-value. No E-value
filter is added here.

## Interpretation and limits

The saved strict sequence was subsequently assigned an ordinary Thr(CGT) tRNA
structure in the repository's independent-caller analysis. This audit preserves
its **two screen-positive loci** and does not infer a confirmed decoder from
the RF00005 alignment. Conversely, zero independently confirmed decoders does
not inherit the 94.55% broad-screen sensitivity: **the later inspection and
rejection stage was never calibrated on these saved positives**. The final
pipeline's sensitivity is unknown. A canonical molecule's length alone cannot
exclude expansion of one arm; structural evidence is needed.

The controls were selected from already recovered, assessable canonical
7 nt-loop tRNAs with full-length hits, 68–95 nt sequences, 17 nt arms and at
least four stem pairs, then modified only in their loops by the earlier study.
They do not measure recovery of divergent backbones, missing/unassembled
carriers, low-abundance organisms, expression or function. A global 5.45%
miss probability for any putative natural decoder is therefore unsupported.
These assemblies are a habitat-based collection, not a verified random sample
of carrier lineages or an exhaustive carrier screen. Sample overlap,
co-assembly, coverage and viral assignment are not estimated here.

The two strict flags do not define a population false-positive rate: the
assemblies are not a labeled negative set, there is one repeated sequence,
and independent confirmation of every broad candidate is unavailable here.
Report them as two screen-positive loci / one sequence resolved as canonical,
with zero confirmed decoder reported by the existing follow-up. No prevalence
bound or biosphere-level absence claim follows from the present calibration.

## Output map

- `sample_census.tsv`: D, W and combined counts by sample; bp are repeated per pass.
- `retained_loci.tsv`: all combined retained loci with source and sequence hash.
- `candidates.tsv`, `candidate_counts.tsv`: broad/strict locus and sequence census.
- `loop_distribution.tsv`: assessable loop-length counts per accession.
- `dedup_disagreements.tsv`: conflicting discarded/retained annotations.
- `control_outcomes.tsv`: all 2,960 controls across six saved benchmark strategies.
- `calibration.tsv`: numerators, denominators, Wilson and both cluster-bootstrap intervals.
- `scaffold_heterogeneity.tsv`: how many scaffolds recover 0,1,2,3 or 4 positives.
- `window_full_parity.tsv`: per-outcome agreement, with IDs for disagreements.
- `control_dedup_effect.tsv`: control candidate changes after deduplication.
- `saved_control_commands.tsv`, `input_manifest.tsv`, `summary.json`: provenance and totals.
