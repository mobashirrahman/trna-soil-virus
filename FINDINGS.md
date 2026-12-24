# Seven interruptions in a soil-virus capsid marker

**An independent computational reassessment of Genome Gazing 72**
21 December 2026 · [Illustrated report](report/soil-virus-study.pdf) · [Reproduction guide](REPRODUCE.md)

## Conclusion

The earlier negative result is overturned. **The candidate genes and the extra
DNA bases are detectable.** The most informative comparison is a close relative
whose putative capsid contains ordinary threonine codons at six of the seven
disputed positions. At the seventh, both sequences have the same five bases.
The coding pattern continues on the far side of the interruption.

This supports a model in which these regions encode a conserved protein despite
the extra bases. **The physical translation mechanism is unresolved.** A tRNA
pairing to all five bases, triplet reading with a change of register, and other
ways of restoring the frame can produce this same sequence pattern. Neither
amino-acid identity nor tRNA activity was observed. The original
[conjecture](https://conjectures.claude.com/genome-gazing/72) presents
five-base decoding as a hypothesis and itself recognizes alternatives. The
previous repository summary overstated both the claim and the case against it.

| Question | Finding | Judgment |
|---|---|---|
| Are the extra bases in the DNA? | All 531 primary observations retain five bases, including three substitutions. | Strong support in these local sequence backgrounds |
| Does the extra length mark one conserved protein position? | Six ordinary triplets align to six pentamers, with the same protein frame on both sides. | Strong comparative support for a net two-base adjustment |
| Does a nearby tRNA-like gene track the pattern? | Capsid matches at 15/20 target loci and 0/116 other ten-base loops. The reciprocal comparison has only three distinct full positive intervals. | Suggestive, with ascertainment and shared ancestry |
| Does the tRNA physically read five bases or insert Thr? | No direct translation, modification, charging, RNA-structure or peptide measurements. | Undetermined |

Throughout, T in a DNA string corresponds to U in RNA. A *spot* is one
sequencing record with two mates. A *spot-site* is one spot observed at one
position, with overlapping mates reconciled. One spot can cover several
positions. Identical read pairs within a run were also collapsed by hashing
the sorted full mate sequences. These counts do not measure independent
molecules or lineages.

## 1. A direct comparison between two local markers

We analyzed six public runs of [the same soil virome project](https://www.nature.com/articles/s41467-022-33771-2).
Marker **T** is a 1,397-base local sequence extending upstream from a 71-base
candidate tRNA footprint in SRR14194062. The same 1,397 bases appear in
independently computed paths in SRR14194035 and SRR14194037. In SRR14194065
the local extension reached only 32 bases upstream. The seven sites were
nevertheless covered there. We keep SRR14194035, SRR14194062 and SRR14194065
as the principal runs identified by the source.

Marker **V** is a 1,472-base path recovered identically in SRR14194039 and
SRR14194067. Its candidate footprint differs from T. These labels refer to
local sequence hypotheses, with no inference of complete viral genomes or
independent evolutionary origins. We did not have a full reference sequence
from the source to establish identity with its reported 21-kb virus.

![Seven positions and their independent checks](figure.svg)

| Model position | T base | T word | V base | V word | T spots in 35 / 62 / 65 | Custom near | LAST near |
|---:|---:|---|---:|---|---|---:|---:|
| 80 | 321 | TTACC | 411 | ACG | 35 / 34 / 8 | 16/32 | 2/30 |
| 93 | 362 | TTACC | 450 | ACG | 20 / 25 / 10 | 27/32 | 12/30 |
| 155 | 550 | TTACC | 636 | TTACC | 29 / 47 / 10 | 32/32 | 32/32 |
| 164 | 579 | TTACC | 665 | ACC | 31 / 47 / 12 | 32/32 | 32/32 |
| 173 | 608 | TTACC | 692 | ACC | 24 / 51 / 9 | 18/32 | 6/32 |
| 188 | 655 | TTACC | 737 | ACC | 24 / 57 / 4 | 15/32 | 7/32 |
| 363 | 1182 | TTACC | 1262 | ACC | 8 / 40 / 6 | 32/32 | 15/15 |

Positions use 1-based coordinates in the oriented markers. The final two
columns give eligible ordinary homolog alignments with a net +2 transition
within three DNA bases of that word, at cost 15. Eligibility differs by
algorithm. The table counts all qualifying spot-sites, including substitutions.
[Coordinates](results/close_comparison/sites.tsv) · [Spot counts](results/replication/read_site_support.tsv) ·
[Custom alignment](results/replication/frame_site_summary.tsv) · [LAST](results/replication/last_sites.tsv)

### What the close relative adds

The proposed starts at T84 and V174 are ATGs. Stops begin at T1313 and V1391.
These are working boundaries. Ordinary translation of T from that ATG encounters
a stop at triplet 152. Counting the seven specified words of T and the one
shared word of V as single, unknown positions gives two stop-free sequences of
405 positions. Outside the seven disputed positions, 372/398 amino-acid
predictions agree (93.5%). Of 138 differing ordinary codons, 112 are synonymous.
Both sequences keep an uninterrupted coding pattern after their shared site.
The six threonine codons in V are evidence for the residues expected at these
positions. The amino acid actually incorporated by T remains unknown.

A global **DNA-only** alignment with no privileged sequence motif accounts
for the 12-base difference using six two-base gaps (match +1, mismatch −1,
gap opening −5, extension −1). Two equally good alignments put the first gap
at T320 or T321. The other five coincide exactly with the corresponding sites.
Changing the gap opening cost to 3 preserved both optima. Less expensive gaps
or an alternative scoring matrix introduced extra gaps. Aligning the V protein
model, with the shared residue unknown, to T placed all seven transitions
exactly even when all seven T words were masked, at costs 10, 15 and 25.
This check is conditional on the inferred V frame.

For the 398 ordinary positions, the first, second and third codon bases differ
37, 23 and 118 times. Excluding all seven intervals, the single-pair
[Nei–Gojobori](https://pubmed.ncbi.nlm.nih.gov/3444411/) dN/dS estimate is
0.114 overall, 0.183 before shared position 155 and 0.085 after. Removing
three neighboring codons on each side of each site gives 0.125 overall.
This is compatible with amino-acid constraint in the restored frame. One
selected pair of potentially composite sequences cannot establish a change
in selection strength or substitute for the source's multi-lineage analysis.
[Codons](results/close_comparison/positions.tsv) · [Global alignments](results/close_comparison/dna_alignment.tsv) ·
[Coding statistics](results/close_comparison/coding.tsv) · [Mask sensitivity](results/close_comparison/alignments.tsv) · [Independent check](results/close_comparison/audit.md)

## 2. Raw reads and local linkage

Both mates were scanned separately, in both orientations. The primary search
required 16 exact adjacent bases on each side of each site. It allowed any
sequence of length 0 through 10 in between. We checked retrieved spot identifiers,
sequences and qualities directly against the public SRA files. At a given site
concordant mates counted once, and conflicting mates remained explicit.

| Runs and marker | Observations | Exact expected sequence | Other same length | Shorter or longer | Conflicts |
|---|---:|---:|---:|---:|---:|
| Three principal runs, T, all seven | 531 | 528 | 3 | 0 | 0 |
| Two V runs, six ordinary positions | 1,709 | 1,698 | 10 | 0 | 1 |
| Two V runs, shared position | 284 | 281 | 2 | 0 | 1 |
| SRR34877076, separate six-site marker | 211 | 211 | 0 | 0 | 0 |

All 21 principal run-by-site combinations had support. The three substitutions
were TTACA at T655, CTACC at T579 and TAACC at T1182. At 512/528 exact
observations at least one mate had all five bases at Q20 or above. The 531
observations arose from 277 spots and 206 distinct sequence pairs. Collapsing
identical pairs per site gave 390/393 exact, with all 393 the expected length.
For V, every short position had exact triplet evidence in both runs. At 30
matching bases per side the six positions still had 1,283 triplets and one
mate conflict. The shared V site had 199 five-base observations.
[Length sensitivities](results/replication/read_flank_sensitivity.tsv) · [V comparisons](results/close_comparison/totals.tsv)

### Does the choice of flanks hide shorter forms?

| Exact adjacent bases per side, T | Spot-sites | TTACC | Substitutions | Shorter | Conflicting |
|---:|---:|---:|---:|---:|---:|
| 12 | 712 | 556 | 3 | 152 | 1 |
| 13 | 563 | 549 | 3 | 11 | 0 |
| 15 | 542 | 537 | 3 | 2 | 0 |
| 16 | 531 | 528 | 3 | 0 | 0 |
| 20 | 487 | 484 | 3 | 0 | 0 |

The 152 triplet observations occur at T579 (128) and T1182 (24). All differ
from T at one or more additional observed bases 17–24 away, compared with
7/149 exact five-base observations at those two sites. None of the 152
also passed V's 12-base flanks at that position. The short forms are real
observations compatible with other sequence backgrounds. They cannot be
assigned to V or dismissed as errors.

A separate search used only bases 17–32 on each side, leaving a 32–42 base
interval free. Of 381 spot-sites, 380 had the expected length of 37.
One was two bases shorter, with nine differences in the 32 nearer bases
(SRR14194035 spot 22366445, T321). These tests make a systematic two-base
assembly insertion unlikely. They cannot exclude rare alleles, other genomes,
or a different indel inside the longer interval.
[Flank comparison](results/replication/independent_flank_summary.tsv) ·
[Distal search](results/replication/outer_flank_summary.tsv) · [Shorter reads](results/close_comparison/shorter_reads.tsv)

### Which bases are physically linked?

The full 71-base T footprint occurs in 19, 14 and 4 spots in the three
principal runs, respectively (17, 11 and 3 distinct sequence pairs).
Three spots contain both the full footprint and the T1182 site with its
flanks. Two have identical mate sequences, leaving **two distinct sequence
pairs**. A separate marker, SRR14194062_107120, has 13 such spot links
(nine distinct pairs) to its nearby word. That total must not be assigned to T.

The conservative pileup stopped 97 bases upstream of the T footprint in
SRR14194062 and 46 in SRR14194035. We therefore also followed supported
branches. At each position we considered exact overlapping reads of 101, 81,
61 and 51 bases, using the longest available level with at least three spot
votes. The conservative path required 80% agreement. The alternative analysis
retained each base with at least three votes and at least 20% support,
merging paths with identical recent sequence and retaining the higher sum of
log vote proportions. Each side was limited to 1,400 bases. T is a selected
branch. Identical local paths in two further runs and tiled read support lend
confidence to the comparison. They do not prove long-range phase.

At 30 matching bases per side, exact tiles cover every base of T in all three
principal runs. Minimum coverage is 10, 8 and 1 spots respectively. Two public
assembly fragments overlap 556 and 561 bases of T. Both have C at T842 where
T has G. This is near their ends. With 16-base flanks, the two main local
words TGACG and TGACC have 351 and 375 observations. At 30 bases the counts
are 40 and zero, with one TGACT. No paired spot with the primary anchors
bridges T655 and T1182. **The 1,397 bases cannot be declared a single verified
haplotype.** [Paths](results/extension/marker_paths.tsv) ·
[Tiling](results/extension/marker_tiling.tsv) · [Discordant base](results/extension/marker_842.tsv) ·
[Pair links](results/extension/pair_links.tsv)

## 3. Searching independently of the anticodon word

We screened both strands of 157,572,743 sequence records, totaling
29,152,487,278 bases across 18 [Logan](https://docs.logan-search.org/)
assemblies, the [soil phage catalogue](https://doi.org/10.6084/m9.figshare.19740130)
and JGI 3300051193. The 11 previously screened Logan inputs retained the
original 50-nt minimum. The catalogue overlaps the principal project and
JGI shares sequence with SRR35907313. These files are not independent samples.

We first identified a site-rich candidate and examined nearby sequences of
capsid homologs in JGI. We then fixed a narrow family filter, detailed in the
[decision record](results/replication/analysis_plan.md). It requires a five-pair
anticodon stem around 7–12 bases, a five-base variable region, a five-pair T
stem with a seven-base loop and a conserved landmark, at least six of seven
acceptor pairs and a short D region with specified G residues. G–U pairs are
allowed. At each proposed placement the selection step ignores the sequence
inside the anticodon loop. We then read those bases, testing GGTAA or CGTAA
at zero-based offset 2 or 3 in a ten-base loop. This is a structure-based
screen tailored to an observed family. It does not imply the RNA adopts
that structure.

Placements sharing a contig, strand and T-loop coordinate count as one locus.
Of 2,003 core loci, 136 had at least one ten-base placement. Twenty met the
word criterion, representing 14 distinct full footprint sequences. Seven
occurred in the three principal assemblies, eight in the original set of
11. In a separate scan of 14 paired-read libraries (1,082,036,615 spots,
325,684,724,090 bases), 773 spots contained a core match. Principal-run
counts for any qualifying sequence were 63, 141 and 43. The smaller
counts in section 2 refer specifically to the T footprint.

[Assembly summary](results/replication/body_summary.tsv) ·
[Candidates and model retests](results/replication/candidates.tsv) ·
[Read libraries](results/replication/read_summary.tsv)

### Two directions of comparison

**Starting from the tRNA-like loci.** We examined the same window around
each T-loop coordinate (up to 1,550 bases before and 1,520 from the anchor,
clipped at contig ends). TBLASTN compared two capsid models with all seven
candidate positions in each query masked and three annotated reference
proteins. A hit required at least 50 aligned columns and E ≤ 10⁻⁵. The two
masked probes alone give the same total. Only seven target loci match an
annotated protein directly. The retained matches to annotated proteins were
distant. The T query aligns to WheeHeim major capsid protein YP_010084077.1
at 27% identity, E = 2.17 × 10⁻⁶. The second probe aligns to Toil coat protein
YP_010084110.1 at 28%, E = 2.24 × 10⁻¹². Annotation searches used only the
first viral RefSeq protein file.

| Available neighborhood | Target | Other ten-base loops | Other loop lengths |
|---|---:|---:|---:|
| All lengths | 15/20 | 0/116 | 0/1,867 |
| At least 800 bases | 12/12 | 0/62 | 0/985 |
| Outside discovery and principal inputs | 5/5 | 0/31 | 0/518 |

The last row excludes JGI, SRR35907313, SRR34877076, the three principal
assemblies and the catalogue. It still includes related runs. These are
descriptive checks, with no unbiased prevalence or discovery p-value.
[Full breakdown](results/replication/neighborhood_summary.tsv)

**Starting from capsid matches.** We took the best qualifying HSP (local
alignment) per contig independent of nearby tRNA status. The primary panel
requires at least 80% query coverage and 250 available bases beyond both
projected ends. The outcome requires an eligible TTACC or TTACG and a +2
change within three bases in at least 70% of three or more aligned references.
If the contig contributed a comparison protein, its cluster was excluded.
The [recorded thresholds](results/capsid_first/analysis_plan.md) also specify
how alignments are combined.

- With a local core tRNA hit, 4/4 intervals had the outcome. Without a local
  hit, 1/152 did. Exact sequence deduplication gives **3/3 versus 1/118**.
  Restricting the latter group to intervals with eligible TT words gives 1/76.
- All three distinct positive intervals come from discovery material. There
  are no fully covered positive intervals outside that panel. The exception
  is SRR34877076_70939, for which the source proposes a more distant tRNA.
  We did not independently verify long-range linkage. We retained this
  exception throughout.
- With all partial intervals included, the counts outside discovery are
  3/7 versus 5/2,246 after exact deduplication. Short fragments often lack
  the sequence needed to see the tRNA, making these weaker controls.

The comparison cannot recover a genome-wide carrier status from a local
absence. Nor can exact deduplication solve common ancestry.
[Counts](results/capsid_first/summary.tsv) · [Contig calls](results/capsid_first/calls.tsv) ·
[Independent audit](results/capsid_first/audit.md)

## 4. How robust is the proposed reading frame?

We used single-frame translated matches spanning at least 356 query residues
with ≥40% identity, no internal stops or unknown residues, excluding the
secondary focal contig. A greedy similarity filter using a semiglobal
alignment score of at least 0.90 of the shorter length reduced 47 and 111
candidates to 32 and 71 representatives. Related representatives still share
ancestry. This selection favors ordinary, alignable spans.

The primary local comparison scores all possible codons with BLOSUM62,
affine gaps of 11/1 and optional skips of one or two arbitrary DNA bases
immediately before a residue. It has no word-specific reward. The fixed-frame
model uses a prohibitive skip penalty. At cost 15 all 32 homologs align
better to T with skips, with a median score gain of 304.5. Masking the disputed
words in T still gives 289.5. Among 992 directed comparisons of ordinary
spans against one another the median is zero, the maximum three. None places
a +2 transition exactly at TTACC or TTACG. These are deliberately selected
controls. The flexible model has additional degrees of freedom and scores
are not likelihood ratios. The gain at costs 10 and 25 is 338.5 and 244.5.

[LAST](https://sources.debian.org/data/main/l/last-align/830-1/doc/last-tutorial.html)
provided a second algorithm. At cost 15 all 32 comparisons improve, with a
median gain of 281.5 on LAST's own scale. The best uninterrupted reference,
SRR35907344_1418657, places all seven changes exactly with both methods.
Many more distant comparisons disagree on precise placement.

| Across eligible homologs, ≥70% agreement | Custom | With disputed words masked | LAST |
|---|---:|---:|---:|
| Transition within three bases | 4/7 | 3/7 | 3/7 |
| Frame measured 4–6 codons to either side | 5/7 | 3/7 | 3/7 |

The phase test first requires 70% agreement on the incoming frame and then
70% on the outgoing frame conditional on the incoming call. At least three
references are required for each. The strongest shared localizations are
T550, T579 and T1182. A separate comparison prespecifying the boundaries
and omitting the central residue from scoring favors five over three bases
in 221/224 comparisons. When the five-base model must beat all four
alternatives, its support falls to 175/224. This last analysis is conditional
on the selected boundaries. The commonest unambiguous residue among
homologs is Thr at six sites and Ser at T362.

[Scores](results/replication/frame_score_summary.tsv) ·
[Conditional comparisons](results/replication/frame_flank_summary.tsv) ·
[Ordinary controls](results/replication/ordinary_summary.tsv) ·
[LAST](results/replication/last_summary.tsv) ·
[Phase sensitivity](results/extension/phase_summary.tsv) · [Validation](results/replication/alignment_audit.md)

### Additional soil markers and loop matching

In SRR34877076_70939 we initially found a chain of seven TTACC words.
The first at 5872 lies before the plausible ATG at 5880. Only six are
counted within this marker. All six have the five-base phase classification
at the primary distance with both aligners and the masked test. Exact
site-position agreement is less uniform. All 211 spot-sites carry TTACC.

We also applied the phase test to both assembled candidate neighborhoods
and every retained local branch with qualifying capsid homology. We collapsed
identical 65-base windows centered on each word. Of 60 eligible distinct
TTACC/TTACG windows, 33 passed the five-base phase rule. All 33 match the
nearby predicted loop (28 TTACC and five TTACG). One other window was
mixed and 26 did not establish the upstream phase. Among the 1,128 other
NNACC/G windows, 15 also passed. All 15 lie within 15 bases of a passing
TT word. Thus phase alone cannot identify the responsible bases.

Of those 33, the 29 with local public read comparisons all have exact support.
With 20 bases on each side, 1,434/1,441 run–spot–window observations match
exactly. Seven are substitutions. No lengths differ. At 16 bases, three shorter
observations and a conflict appear among 1,556. At 20 bases, **nine** windows
have direct site-to-footprint support in 51 spots (41 distinct pairs).
The remaining links rest on local paths or contiguous assembly sequence.

- In SRR11835592, five distinct pairs contain the CGTAA footprint and seven
  spots have the matched TTACG at reverse-strand coordinate 2600. One spot
  carries both. Two nearby TT words are outside the inferred frame.
- In SRR27234830, a CGTAA footprint with a four-base variable region passes
  only a one-rule relaxation. It appears in 19 spots. Two branches carry
  two TTACG sites each. Their four window counts at flank 16 are 16, 13,
  21 and 19 exact. None of those four windows has a direct full-footprint
  pair link. They may reflect related paths through the same population.

The soil variants change the last triplet ACC to ACG. Ordinary triplet
specificity can account for that distinction. Counting those variants as
evidence for pairing to the initial UU would overstate what changed.
[Windows](results/extension/unique_windows.tsv) · [Raw checks](results/extension/raw_support.tsv) ·
[Deduplicated totals](results/extension/support_summary.tsv)

## 5. Why the earlier screen missed the family

The [archived screen](archive/README.md) combined one set of deduplicated
locus counts with one set of raw hits. Reapplying one rule to both groups
gives 88,255 hits, 78,183 within-run loci and 67,305 assessable loci across
6,774,096,637 bases. Among 92 ten-base calls, the two strict positives
represent the same conventional-looking sequence. It is distinct from the
family recovered here. The old work had identified one real ambiguity in
the model's choice of loop register.

The old positive-control rate was 2,239/2,368 (94.55%) under the broad rule
and 2,231/2,368 (94.21%) under the strict one. The latter's 95% bootstrap
interval clustered by original source contig is 92.26–95.92%. Those controls
came from 592 selected conventional tRNA backbones on 274 contigs. Replacing
their loops leaves much of the familiar body available to the model. The
calibration cannot bound sensitivity to a divergent body, incomplete assembly
or an unmeasured decoding function.

On the exact eight new candidates within the original 11 assemblies, neither
historical pass found an overlapping hit at 15 bits. The shared T gene scores
only 9.3 bits and yields the proposed ten-base loop at a diagnostic zero-bit
cutoff with Infernal's maximum-sensitivity setting. A low score is weak
evidence by itself. The old `--nohmm` option still leaves filters active,
as described in the [Infernal documentation](https://manpages.debian.org/bookworm/infernal/cmsearch.1.en.html).
[Recount and calibration](results/screen_audit/METHODS.md) · [Retests](results/replication/candidates.tsv)

### Does the candidate fold like a tRNA?

Independent callers disagree. Among 20 selected contigs and one sensitivity
case, the bacterial tRNAscan-SE model overlaps 16, but 14 of these calls
lack a defined anticodon. The general model and ARAGORN both call Thr(GGT)
in the same two overlapping records in the JGI and SRR35907313 datasets.
Those two share one body sequence. The general model flags both as
pseudogenes. These are model predictions.

At 37 °C, the nominated ten-base hairpin appears in the unconstrained
minimum-energy fold for only 3/14 distinct sequences. Its median modeled
ensemble probability is 0.106, compared with 0.800 for the seven-base
hairpin of 28 distinct host Thr sequences. For the recurrent T body the
modeled probability is 0.0149. At 25 °C, 0/14 have the selected hairpin
in their minimum-energy fold. The calculation uses isolated genomic
footprints with assumed boundaries. Processing, modification, proteins
and the cellular environment may change those folds. None of these
probabilities estimates tRNA function.
[Caller audit](results/caller_audit/METHODS.md) · [Fold audit](results/fold_audit/METHODS.md)

### Host, peat and cellular controls

In 43 complete Streptosporangiaceae genomes, 2,674 canonical nonpseudogene
tRNA calls included 44 Thr(GGT) and 48 Thr(CGT) genes. A37 was encoded
in 44/44 and 48/48, respectively. AA at 37–38 occurred in 43/44 and
48/48. Ordinary homologs can therefore supply this short sequence.
The sample is a comparator, without confirmed linkage to these viruses.
An encoded A cannot tell us whether the mature base carries a
[chemical modification](https://pmc.ncbi.nlm.nih.gov/articles/PMC9654439/).
[Host methods and denominators](results/host_audit/METHODS.md)

A separate screen of seven Arctic peat libraries examined 601,583,896
spots (181,678,336,592 bases). Of 423 ten-base placements meeting the body
rule, none met the target word criterion. A relaxed variable-region rule
recovered the same sequence in two SRR8693972 spots. It was at least 28
single-base edits from the comparison footprints. This is a bounded negative
result in those peat libraries. It cannot be projected onto other soil sites.
[Peat counts](results/peat_raw/summary.tsv)

In a separate saved panel of 63 Myxococcaceae assemblies, 78 transitions
between differently framed protein matches have TTACC/G immediately after
the first match. They represent 31 distinct 85-base contexts. No matching
ten-base loop was found among 4,261 covariance-model hits. The panel was
previously selected and these observations are related. They caution against
assigning every such transition to the same tRNA.
[Cellular comparison](results/myxo_audit/METHODS.md)

## 6. Marine cross-check of the pairing argument

The [source](https://conjectures.claude.com/genome-gazing/72) presents a
separate marine family where the second base of a five-base site can
change while the last three bases stay the same. Such a comparison could
be informative about the extra bases. We independently examined five public
marine assemblies and three complete paired libraries. This is separate
from the soil analysis.

An initial motif-aware inspection informed a second, loop-blind geometry
screen of 77-base footprints. We used the 12 distinct sequences from 17
full placements, masking the full loop when searching the reads. The
read search required an exact 11-mer outside the loop, at least 25 aligned
nonloop bases and ≥76% identity there. We verified all retrieved spots
against the archives. The three runs contain 466,365,560 spots, of which
1,803 have at least one match. Only a subset can observe a downstream site.

The first mates of SRR7467835 spot 7016146 and SRR1217461 spot 6019569
share 47 bases and define an observed 197-base interval. These discovery
reads informed the assay and remain in its totals. We masked putative
residue 35. Across 343 distinct ordinary 31-residue comparison windows,
289 have Ala there. With the center omitted, a five-base interval scores
better than three, four or six bases for all 343. Searching without fixing
the transition places it at the proposed site for 337/337 eligible comparisons.
Masking the five DNA bases reduces this to 239/337 exactly and 310/337
within three bases. This is an alignment test of one selected region.

The primary nucleotide check of the opposite mate, requiring five of six
matching bases on each side, gives 79/90 complementary observations.
Exact six-base flanks on each side give 17/17. Incidental words occur in the
same fragments, so we also tested the position using translated flanks.
On the other mate of each forward-oriented loop match, we searched all
placements of three, four and five bases, omitting the center from the
score. We required at least two aligned codons on each side and at least
15 overall, scoring up to 15 per side. At a working BLOSUM62 score of 45,
207 spots qualify, with one opposite-orientation decoy above this threshold.

| Central loop word and site, DNA | Lau SRR1217461 | Yap SRR7467835 | Yap SRR7467836 | Total |
|---|---:|---:|---:|---:|
| GGTCA / TGACC | 2 | 15 | 13 | 30 |
| GGCTA / TAGCC | 21 | 80 | 58 | 159 |
| GACTA / TAGTC | 2 | 3 | 4 | 9 |
| Discordant or triplet call | 0 | 6 | 3 | 9 |
| Total | 25 | 104 | 78 | 207 |

Thus 198/207 are complementary, or 193/202 after collapsing identical pairs
within runs. At both words' minimum quality ≥Q20, the total is 164/166.
The two remaining mismatches both have GGCTA and GCCTA in the same local
sequence context. At scores 35 and 55 the complementary counts are 202/213
and 182/189. Changing the nonloop identity cutoff to 90% at score 45 gives
159/166. Thresholds, shared ancestry and library overlap restrict interpretation.

**The decisive reciprocal comparison is missing.** At this position we
observe GGTCA with TGACC but do not recover GGTTA with TAACC in the
translated-flank test. The other abundant pair, GGCTA with TAGCC, also
changes the final triplet. Our result supports linkage of several variants.
It cannot separate extra-base recognition from triplet recognition. Our
different read criteria do not reproduce the source's exact pair count.
[Design](results/marine/analysis_plan.md) · [Protein comparisons](results/marine/protein_scores.tsv) ·
[Spot IDs](results/marine/pair_detail.tsv) · [Thresholds](results/marine/pair_summary.tsv) · [Orientation audit](results/marine/audit.md)

## 7. Scope of the result

This study reuses public data and the conjecture's specified sequences and
runs. We recorded follow-up decisions in stages, after inspecting earlier
results. It is an exploratory reanalysis. It does not duplicate the original
genome collection, phylogenetic sister comparisons, pooled selection
estimates or all reported site counts. Coverage, selection for alignability,
assembly fragmentation, sharing between runs, correlated reference proteins
and alternative loop registers prevent estimates of population prevalence
or an unconditional significance test. All laboratory mechanisms remain
unmeasured here.

A net adjustment of two bases is a statement about the relation between DNA
and conserved protein sequence. Simultaneous five-base pairing is a statement
about a ribosome. A different expanded-loop tRNA has been observed to use
triplet pairing followed by a shift during translocation in
[Gamper and colleagues' study](https://pubmed.ncbi.nlm.nih.gov/33436566/).
That is a mechanistic precedent for caution, without establishing how these
soil sequences are read. The missing evidence concerns the mature RNA, which
amino acid is attached, whether a protein spans the disputed positions in
the proposed frame, and the actual pairing register during translation.

**Bottom line.** The sequence evidence is strong enough to take the recoding
hypothesis seriously. It overturns the local negative screen. It does not
demonstrate a naturally operating five-base genetic code.

[Evidence and instructions](REPRODUCE.md) · [Analysis decisions](EXPERIMENT_PLAN.md) ·
[Prior work retained for comparison](archive/README.md)
