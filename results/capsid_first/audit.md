# Independent comparative audit

Read-only review of `capsid_first.py`, `linked_phase.py`, `phase_compare.py`,
`linked_counts.py` and their saved marker-level outputs. No retrieval or
alignment generation was performed; the existing scripts and tables were not
edited. Numerical checks can be rerun with:

```bash
env/bin/python3 -m unittest discover -s tests -p test_comparative_audit.py -v
```

Seven tests independently reconstruct every capsid summary row, per-contig
outcome counts from eligible sites, focal phase summaries, and all raw-support
allele/spot/linkage counts from saved observations. They also check codon
coordinates, conditional thresholds, deduplication consistency and global
read-count denominators. These checks pass. No arithmetic inconsistency in
the stored summary tables was identified. The following interpretation and
counting qualifications matter.

## Capsid-first contrast

The primary full-margin plus >=80% projected query-coverage comparison is:

| Unit | Local core footprint present | No local core footprint |
|---|---:|---:|
| Contigs with a supported TT transition / contigs | 4/4 | 1/152 |
| After exact-interval deduplication | 3/3 | 1/118 |
| Deduplicated intervals with an eligible TT word | 3/3 | 1/76 |

The 42 other deduplicated control intervals have no eligible TT word and thus
cannot meet the TT-transition outcome. Both denominators should remain
visible. The comparison is descriptive, not an independent-binomial estimate
of biological specificity or a mechanistic test.

All four primary core-positive contigs occur in the discovery assemblies.
Two have the identical local interval: Ga0528480_0000423 and
SRR35907313_40640. Outside the three discovery assemblies, there are **zero
primary core-positive intervals**, versus 138 core-negative contigs / 105
exact intervals. The primary association therefore has no held-out positive
replication. With all margins allowed, outside-discovery counts are 7
core-positive contigs, of which 3 have a nearby TT transition and 4 have phase
class 5; these use the less restrictive interval-coverage regime.

Core status means a candidate footprint completely inside the projected
capsid interval plus its available 250-nt margins. It does not mean genome-wide
tRNA presence/absence, and it does not establish that the footprint is a
functional tRNA. The known source-linked SRR34877076_70939 interval is in the
**core-negative** group; its analyzed original-coordinate interval is
5614–7304 inclusive (stored bounds 5613–7304, zero-based half-open). It is the
one primary core-negative TT-transition-positive interval. Removing it changes
the deduplicated core-negative outcome to 0/117, but it should not be presented
as a biologically tRNA-free negative control.

Selection precedes this comparison: the capsid probes came from the discovery
markers, similarity thresholds retain recognizable members of those families,
and ordinary reference proteins were selected from long uninterrupted spans.
Coverage is a union of query positions from HSPs, not proof of one complete
collinear gene. Margins are projected from the best HSP using three bases per
query residue; they are not independently validated gene boundaries. Full-
margin filtering can favor longer, better assembled and less disrupted markers.
Exact-interval deduplication does not establish independent lineages. There
are no conflicting core/family or binary outcome annotations within duplicated
capsid contexts in these saved data.

## Phase outcomes and localization

A class-5 call requires >=70% upstream-phase support among eligible references
and >=70% downstream-width-5 support **conditional on the upstream callers**.
In general this can be as little as about 49% joint support among all eligible
references; a test supplies an explicit 5/10 example. This is not a defect if
the conditional definition is stated. In the actual saved capsid and extension
class-5 rows, five/eligible is at least 81.25%, so the potential denominator
issue does not weaken the present positives.

At cost 15 and distance 4, the principal `top` marker has:

- observed custom alignment: **5/7** focal words in class 5;
- masked custom alignment: **3/7**;
- LAST: **3/7**.

The secondary modeled interval has **6/6** at distance 4 in all three modes;
at distance 6 each has 5/6. Do not describe the principal marker as 7/7 broadly
phased or fully robust to masking/alignment method. Unresolved upstream phase
and mixed downstream phase are not affirmative evidence for a different
translation mechanism.

The broader phase outcome measures a net frame difference across flanks; it
does not locate a frame transition exactly at the pentamer or establish that
all five bases are decoded together. Fifteen distinct non-TT windows also
receive class 5 in the extension data. Every such instance is 3, 9, 12 or 15 nt
from a TT word; none is >20 nt away. They can share a nearby phase change and
are not independent negative-control events. In capsid results,
`other_distant` specifically counts the *near-transition* outcome, not the
phase outcome, although no distant non-TT phase positives were found either.
The saved extension window annotations have no across-context classification
or match/mismatch conflicts, and no identical context is assigned different
capsid families.

## Read-support units and direct linkage

The phase-5 TT analysis has 29 read-supported exact 65-nt windows across 52
(run, window, body) rows. Summing the `exact` column repeats observations when
one window is assigned to multiple body groups:

| Flank on each side | Additive exact count | Unique run–spot–window observations | Unique run–spots | Unique run–sequence-pairs |
|---|---:|---:|---:|---:|
| 12 | 1,918 | 1,657 | 1,497 | 1,234 |
| 16 | 1,793 | 1,544 | 1,392 | 1,144 |
| 20 | 1,660 | 1,434 | 1,295 | 1,056 |
| 25 | 1,510 | 1,299 | 1,189 | 962 |
| 30 | 1,322 | 1,136 | 1,042 | 837 |

Thus **1,660 is not 1,660 distinct spots or molecules**. At flank 20, 226 of the
additive observations repeat an already counted spot-window through another
body group. Counts across windows can further repeat a spot or sequence pair.
All 29 windows retain exact read support at every listed flank threshold.

Direct body/site linkage is more limited and is not inflated by this duplicate
body-group issue in the saved data. At flank 20 it comprises **51 spots / 41
sequence pairs across 9 windows**; at flank 25, **49 / 39 across 9 windows**;
at flank 30, **41 / 32 across 8 windows**. The remaining read-supported windows
do not acquire direct paired-read linkage merely by being present in a
candidate neighborhood or branch.

These fingerprints deduplicate exact unordered read-sequence pairs within a
run. They are not molecular identifiers, do not collapse every reverse-
complement/PCR variant and do not establish independent molecules or lineages.
`exact_Q20` requires at least one checked supporting read with minimum central
site Q>=20 in a spot; it is not a quality requirement on both reads or every
flanking base. The allele results are conditional on passing both exact-flank
anchors; zero shorter alleles at >=20-nt flanks does not establish absence of
all divergent site alleles in the sample.

The reads are from the same observational source libraries used for the
assembly/branch analysis. They corroborate sequence words and, for the direct
subset, local linkage; they are not a held-out biological replication and do
not phase an entire branched neighborhood. Distinct windows can also derive
from the same sequence family or evolutionary event.

## Consequence for conclusions

The local capsid association and additional read-supported words survive the
numerical audit. The strongest defensible summary is an exploratory,
family-conditioned association plus sequence-level support for selected words
and a smaller set of direct local links. The results do not identify a
five-base pairing mechanism, establish independent carrier lineages, or remove
the principal marker's method/masking sensitivity. Main corrections are to
counting units, the local meaning of a negative footprint call, and the lack
of primary held-out positive intervals.
