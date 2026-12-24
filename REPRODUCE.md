# Reproducing the soil-virus study

Start at the repository root or inside the extracted
[study bundle](report/soil-virus-study.zip). The [report](report/soil-virus-study.pdf)
and [detailed results](FINDINGS.md) use the same tables. The scientific
analysis was completed on 21 December 2026. A second publication check
and the portable bundle were prepared on 24 December.

## 1. Check the saved evidence

Python 3.8 or newer is sufficient for the first check. It uses only the
standard library. Run the checksum command before rebuilding any outputs.

```bash
if test -f SHA256SUMS; then sha256sum -c SHA256SUMS; fi
python3 scripts/verify_study.py
```

The expected result is **32 study-level checks passed**. These include the
number of separate sequencing spots, a direct recount of the principal
observations at three flank lengths, the T and V site coordinates, five-base
versus triplet calls, comparisons to ordinary homologs and marine counts.
This verifies internal consistency. Finding an allele omitted from the saved
matches requires returning to the raw libraries.

## 2. Repeat the comparisons offline

The analysis was tested on Linux with Bash, g++ 9.4 (C++17), Python 3.11,
Biopython 1.88 and NumPy 2.4.6. ViennaRNA 2.8.0 enables the folding tests.
Use an existing environment or install the pinned packages once.

```bash
python3.11 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements-study.txt
bash scripts/run_compact.sh
```

The driver writes outputs in place. Use a fresh copy for comparisons.
It compiles the codon aligner, recalculates both focal comparisons, 992 and
4,970 directed ordinary controls, read summaries, marker tiling, frame
agreement, association tables and marine scores. It reruns the checks and
the unit tests. Biopython can print an experimental-module warning for the
Nei–Gojobori calculation.

For the independent aligner, put LAST 1060 on PATH or set both
`LASTDB` and `LASTAL` to the corresponding executables. The analysis used
[the Ubuntu 1060 binary package](https://archive.ubuntu.com/ubuntu/pool/universe/l/last-align/last-align_1060-1_amd64.deb)
with SHA-256 `648c9aa094b84bef3179dffe3766d5dcf0b607b29d8c9bdc16273b0ca6b673b7`.
Without LAST the driver announces that it uses the archived LAST alignments.
Results with a different scoring engine or version can differ at tied sites.

The compact analysis starts from retained search hits, site observations,
pileups, marker paths, reference spans and alignments. It recomputes
summaries for the larger capsid-first and linked-marker panels from their
saved alignment evidence. It does not search the source archives again.
The raw-data drivers below include those searches and the two larger
alignment jobs. They reuse the recorded choices of runs, seeds and queries.

### Additional checks

```bash
python3 -m unittest discover -s tests -v
python3 scripts/study_inputs.py --screen
python3 -I scripts/audit_screen.py --out work/recount
python3 -I scripts/audit_folds.py --inputs results/fold_audit/input_footprints.tsv --out work/folds37
python3 -I scripts/audit_folds.py --inputs results/fold_audit/input_footprints.tsv --temperature 25 --out work/folds25
```

The screen restoration unpacks 92 historical tables from
[the evidence archive](results/provenance/screen_observations.zip). It refuses
to overwrite conflicting files. The original hashes in the
[input manifest](results/screen_audit/input_manifest.tsv) predate replacement
of local working-directory comments in the portable Infernal tables. The
bundle also makes the historical shell drivers relative to the project root.
These differences affect input hashes. The recount, calibration and resampling
outputs can be compared directly. Keep the two legacy shell drivers as
metadata for the recount.

The graphic and PDF can be rebuilt with `python3 scripts/report_study.py`.
The supplied rendering used Python 3.8, ReportLab 3.5.34, Lato and DejaVu Sans
Mono. Set `STUDY_FONTS` to the parent of the font directories `lato/` and
`dejavu/` if they are outside `/usr/share/fonts/truetype`. To package a fresh
copy, run `python3 scripts/package_study.py`.

## 3. Return to the primary inputs

Use a separate checkout with enough local storage. The retained SRA files
alone take about 154 GiB. Additional space is required for decompressed
assembly files, BLAST databases and the soil read cache. The workflows run
from the repository root. They look for utilities in `env/bin` or on PATH.
The original runs used SRA Toolkit 3.4.1, zstd 1.5.7, SeqKit 2.14.0, BLAST+
2.9.0, Infernal 1.1.5 and LAST 1060. The optional caller audits also need
tRNAscan-SE 2.0.13 and ARAGORN 1.2.41 under `env/bin`. Bash, GNU coreutils,
awk, curl, gzip and a C++17 compiler are assumed.

The [input index](results/provenance/inputs.tsv) gives 51 file paths,
sources and SHA-256 digests. The [ENA snapshot](results/provenance/ena.tsv)
describes 26 runs with project, sample, read count, base count and FASTQ
metadata. The FASTQ MD5s apply to ENA's separate FASTQ files. The SHA-256
digests apply to the SRA, Logan and other files actually analyzed.

- `python3 scripts/study_inputs.py --check soil_reads` verifies an input
  group already present. Omitting `--check` downloads missing public files
  and verifies them. A run identifier selects all its listed file types.
- JGI taxon **3300051193** was supplied locally. An authorized copy of
  `Ga0528480_contigs.fna` at the recorded path is required for the exact
  20-assembly comparison. The bundle includes short analytical intervals,
  annotations and hashes. The source assembly and access credentials are
  excluded.
- RF00005 and RefSeq viral protein file 1 are moving release URLs. The
  downloader stops on a checksum mismatch. The BLASTP annotation check
  uses the original shard only if available. Its [six retained hits](results/provenance/refseq_hits.tsv)
  and the [five neighborhood probes](results/provenance/probes.faa)
  are preserved. The two focal probes have an unknown residue at each
  disputed position. Three additional reference proteins provide independent
  search queries.

### Soil assemblies and reads

```bash
python3 scripts/study_inputs.py --metadata soil_logan peat_logan lvd rfam
python3 scripts/study_inputs.py --check jgi_local
bash scripts/rebuild_assemblies.sh
python3 scripts/study_inputs.py soil_reads
bash scripts/rebuild_reads.sh
```

The assembly driver reproduces the 50-base cutoff in the eleven earlier
Logan files, applies the family scan and site-chain scan, extracts the
same neighborhoods and retests the covariance-model thresholds. For
translated searches only, it uses at least 300 bases for the four cited
non-peat files and 200 for the other Logan and JGI files. It retains the
whole soil catalogue. Set `THREADS` to control the BLAST thread count.
The two cellular comparator scans are restored from their compact
hit tables and record totals. The [43 host](results/provenance/host_accessions.txt)
and [197 Myxococcaceae](results/provenance/myxo_accessions.txt) assembly
accessions identify those comparator panels.

The read driver checks 14 paired libraries, including three principal runs.
It uses one-based spot identifiers and checks derived spot and base totals
against ENA. It retains compressed tabular reads in `work/reassessment/read-cache`
or the directory named by `CACHE`. It replays the
[seed choices](results/extension/marker_seeds.tsv) and the separate strict
and branched marker analyses. It then verifies the evidence, computes
site and frame controls and runs both larger comparative panels. The
selected paths have bounded length. No whole genome or chromosome-scale
phasing is inferred.

### Peat and marine controls

```bash
python3 scripts/study_inputs.py --metadata
JOBS=1 bash scripts/peat_reads.sh
python3 scripts/peats.py
python3 scripts/study_inputs.py marine_logan marine_reads
bash scripts/rebuild_marine.sh
```

The peat script downloads the seven SRA archives one at a time by default,
checks their digests, scans both mates and releases each temporary archive.
Set `TMPDIR` to a filesystem with room for at least one archive per job.
The marine analysis has five Logan files, three SRA libraries, a separate
geometry screen and its own masked comparison query. It never contributes
to the soil denominators.

## 4. Finding a number in the data

| Evidence | Primary files | Counting unit |
|---|---|---|
| Assembled loci | [Body summary](results/replication/body_summary.tsv) · [Neighborhoods](results/replication/neighborhood_detail.tsv) | Assembly, record, strand and T-loop coordinate |
| Primary read counts | [Raw matches](results/replication/read_matches.tsv.gz) · [Flank choices](results/replication/read_flank_sensitivity.tsv) | Run, spot and site, after resolving mates |
| Marker linkage | [Pair links](results/extension/pair_links.tsv) · [Tiling](results/extension/marker_tiling.tsv) | Spots and within-run, sequence-distinct pairs |
| Closest relative | [Sites](results/close_comparison/sites.tsv) · [Alleles](results/close_comparison/alleles.tsv) · [Codons](results/close_comparison/positions.tsv) | Marker coordinates and ordinary translated positions |
| Homolog comparisons | [Custom](results/replication/frame_alignments.tsv) · [LAST](results/replication/last_alignments.tsv) · [Phase](results/extension/phase_summary.tsv) | Selected reference, penalty and masking mode |
| Reciprocal controls | [Capsid-first](results/capsid_first/calls.tsv) · [Linked windows](results/extension/unique_windows.tsv) | Exact context or 65-base window |
| Marine | [Per-spot results](results/marine/pair_detail.tsv) · [Sensitivity](results/marine/pair_summary.tsv) | Paired spot and within-run sequence pair |

Tables are tab-delimited, with a header unless described as aligner input.
The archived calls, statistical definitions and input requirements for
supplementary analyses are documented separately for the [older screen](results/screen_audit/METHODS.md),
[host calls](results/host_audit/METHODS.md), [alternative callers](results/caller_audit/METHODS.md),
[folds](results/fold_audit/METHODS.md) and [63-assembly junction audit](results/myxo_audit/METHODS.md).
The latter audit uses saved historical alignments and source genomes that
are outside this compact distribution.
