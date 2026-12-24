# Independent host-clade tRNA control

Run `python3 -I scripts/audit_hosts.py --workers 8` from the repository root.
This scans all local `data/streptosporangiaceae/unz/ncbi_dataset/data/*/*.fna`
files with the installed tRNAscan-SE bacterial model. All 43 source assembly
metadata records are labeled Complete Genome; `genomes.tsv` preserves each
assembly identity, organism label and call denominator. Each genome is a separate
process with one Infernal worker thread; at most eight genomes run concurrently.
The script puts `env/bin` on PATH and saves each exact command and FASTA SHA-256
in `scan_manifest.tsv`. No network access or sequence construction is involved.
The `raw/` directory retains tabular calls, structural reports, statistics,
logs and command/input fingerprints. Tool, model, configuration, library,
script and source assembly-metadata hashes are in `tool_manifest.tsv`.

To regenerate just the statistics after a completed scan, run
`python3 -I scripts/audit_hosts.py --workers 8 --reuse-scan`.
This reuses raw outputs only when the input FASTA hash, executable script hash
and command match the saved completion fingerprint. It assumes the installed
model/library/configuration assets have not changed; their hashes are supplied
for review. A full command without `--reuse-scan` reruns all scans.

For every gene, the structural report's actual anticodon start/end positions
are read and checked against both its sequence and the tabular anticodon.
The two residues immediately following the reported anticodon are taken as
positions 37 and 38. This uses the biological anticodon register rather than
raw sequence indices, which shift with insertions in earlier arms. All
intron-free predicted sequences are independently checked against the genomic
FASTA interval, reverse-complementing reverse-strand calls. Calls with unknown
or inconsistent anticodons are retained but are not assigned post-anticodon
bases. For noncanonical calls, these fields are only residues after the
called anticodon; Sprinzl-position homology is not established by this audit.
The strict canonical subset supports the position-37/38 interpretation.
`offset_audit.tsv` compares this procedure with naive raw indices.

Three filters are reported separately: all caller calls, calls not labeled as
pseudogenes, and canonical nonpseudogene calls. Pseudogenes are identified from
the caller's note or structural-report label. The primary canonical set also
requires an unambiguous three-base anticodon, no intron, and an exactly seven-dot
anticodon loop bounded by paired `>` / `<` structure positions, with two loop
residues before the anticodon and two after it. This is a structure-based
filter, not a length cutoff on the entire tRNA. Noncanonical and undetermined
calls remain visible in `genes.tsv`.

ANN-reading is assigned operationally when the oriented DNA anticodon's third
base is T, matching A in the first codon position. This captures the annotated
Ile/Thr/Asn/Lys/Ser/Arg ANN-reading classes without assuming a genomic index.
The main comparison uses the same canonical-loop and pseudogene filters for
ANN and non-ANN calls and compares their proportions within the same genome.
It is matched on genome and loop geometry, not on all sequence characteristics
or tRNA identity. The comparison is descriptive.

Gene copies and exact oriented full-prediction sequence groups are counted
separately. `sequence_groups.tsv` retains all supporting assembly accessions
and call types; deduplication does not establish independent evolutionary
origins. For sequence-deduplicated summaries, the genome count is the union of
all supporting copies, not just the first representative. Closely related
assemblies and tRNA copies remain biologically dependent. The equal-genome
mean A37 difference is accompanied by a 10,000-replicate genome bootstrap
(seed 72), which does not account for phylogeny or genome selection.

These are predicted genes and encoded bases. They do not measure expression,
t6A occupancy, modification-enzyme recognition, frameshifting, or five-base
pairing. Universal encoded A37 within a selected class would not prove every
molecule is modified in every host or infected cell. Post-anticodon motif
prevalence is descriptive evidence about the specificity of a sequence
signature, not a probability that a natural decoder exists.

`summary.tsv` supplies group-specific gene/sequence and genome denominators,
measured denominators and A37/AA37–38 counts. `per_genome.tsv` gives the same
groups per assembly. `matched_genomes.tsv` provides paired ANN/non-ANN rates;
`genes.tsv` retains every call and every exclusion flag. `audit.json` contains
scan totals, quality checks and the matched comparison. Run the parser checks
with `python3 -m unittest discover -s tests -p test_audit_hosts.py -v`.

## Recomputed results

The full independent run used tRNAscan-SE **2.0.13**, bacterial model, on **43
assemblies**. It produced 3,043 calls, including 289 pseudogene flags and six
intron-bearing calls. There are 2,754 nonpseudogene calls; 2,704 have an
unambiguous mapped anticodon/post-anticodon pair. The primary set contains
**2,674 canonical nonpseudogene genes**, representing **625 distinct full
predicted sequences**. All primary-set sequences passed the independent
FASTA-coordinate check.

| Canonical, nonpseudogene group | Genes | Genomes | A37 | AA37–38 | Unique sequences | Unique sequences with A37 / AA |
|---|---:|---:|---:|---:|---:|---:|
| Thr(GGT) | 44 | 43 | 44/44 | 43/44 | 6 | 6/6 / 5/6 |
| Thr(CGT) | 48 | 43 | 48/48 | 48/48 | 16 | 16/16 / 16/16 |
| Thr(TGT) | 44 | 43 | 44/44 | 44/44 | 11 | 11/11 / 11/11 |
| Tyr(GTA) | 53 | 43 | 53/53 | 51/53 | 17 | 17/17 / 16/17 |
| ANN-reading | 729 | 43 | 727/729 | 719/729 | 162 | 160/162 / 152/162 |
| Non-ANN | 1,945 | 43 | 1,404/1,945 | 1,041/1,945 | 463 | 293/463 / 227/463 |

Thr(GGT) AA frequency is 97.73% among copies but 83.33% among six exact
sequence groups, illustrating why copy and sequence denominators should both
be stated. All of these selected threonine sequences encode A37, including
the one distinct GGT sequence with AC at 37–38.

In the primary matched comparison, ANN-reading A37 is **99.73%** versus
**72.19%** for non-ANN calls. The equal-genome mean difference is **27.63
percentage points**, with a descriptive genome-bootstrap 95% interval of
**26.87–28.37 points**. All 43 per-genome differences are positive. Exact
sequence deduplication gives **160/162 (98.77%)** versus **293/463 (63.28%)**.
The AA comparisons are supplied separately; A37 and AA37–38 are not the same
claim.

**Encoded A37 is not universal even among these canonical ANN-reading
predictions.** Two nonpseudogene Lys(CTT) calls encode C after the anticodon:
GCF_050947145.1 / NZ_CP191998.1:3731150–3731079 (loop CTCTTCT, post-anticodon
CT, score 67.7) and GCF_050948435.1 / NZ_CP191994.1:3868011–3867940 (loop
CTCTTCA, post-anticodon CA, score 70.1). Both sequences match their source
FASTA and have caller-predicted seven-base loops. These are predicted encoded
exceptions; expression, function and chemical state are unmeasured. They are
listed in `ANN_A37_exceptions.tsv`.

Actual anticodon offsets matter: among the 2,674 primary genes, 1,859 have
an anticodon ending somewhere other than raw nucleotide 36. Naive raw
positions 37–38 disagree with the actual post-anticodon pair for **1,574
primary genes**. Naive indexing counts 1,164 A residues at raw position 37;
the actual anticodon-relative A37 count is 2,131.

The repository's earlier 2,556-gene denominator and Thr(GGT)/Thr(CGT)/Thr(TGT)/
Tyr(GTA) counts of 39/44/38/48 **do not reproduce from this explicit full run**.
The corresponding primary counts here are 44/48/44/53. The qualitative
threonine A37 and near-universal AA pattern reproduces, while the exact
reported denominators do not. This audit does not infer a cause without the
archived original host caller outputs, precise input manifest and filtering
code. The new raw outputs, exclusions, commands and input hashes make this
run independently reviewable.
