# Tier 0 results — computational tests of Genome Gazing #72

Run 2026-12-18. All data public (NCBI RefSeq / NCBI datasets). Scripts in `scripts/`, raw outputs in `results/`.
Conjecture under test: a soil-virus tRNA with a 10-nt anticodon loop decodes the quintuplet `UUACC` as one threonine.

**Headline: the conjecture's entire comparative evidence signature is reproducible in a public genome that has no such tRNA, and the motif it reports is predicted by host codon usage alone.** This does not disprove five-base decoding. It removes the comparative evidence's power to support it, and supplies a concrete rival that must now be excluded by experiment.

---

## 1. The myxobacterial case, worked out in full

The conjecture lists myxobacterial prophages among its limitations: five-base sites occur there, but the tRNA gene was not found. It cites `MXAN_1862` of *Myxococcus xanthus* DK1622 (`NC_008095.1`). Worked through:

`MXAN_1862` = `MXAN_RS09010`, annotated **"phage major capsid protein"**, 286 aa (`WP_011551964.1`).

- Its annotated translation degenerates into wrong-frame composition in the C-terminal third: the tail after codon 200 is **86% R/S/A/P/G/T** (`...RLSATSSSRATRLSSTRASRCGRFLSGRRTSARRMTARPSSCATPRISTSASGGRFGSSRRATSPRAR`), the signature of an annotation pipeline reading through a frameshift in a 69%-GC genome.
- There is an in-frame **`TTACC`** at codon 201 — the conjecture's exact motif, `ACC` = Thr.
- Reading `TTACC` as one residue and continuing in the +2 frame yields a **312-aa protein** whose tail is 42% R/S/A/P/G/T (normal composition) and which terminates 78 nt *past* the annotated stop.

**The reconstruction is the real protein.** `blastp` against 1,566,939 proteins from 197 Myxococcaceae assemblies:

| subject | identity | aligned | subject length |
|---|---|---|---|
| `WP_531932969.1` | 86.2% | q 1–312 | **312** |
| `WP_249348666.1` | 79.5% | q 1–312 | **312** |
| `WP_342381897.1` | 80.1% | q 1–312 | 597 (aligns 286–597) |
| `WP_531896623.1` | 79.5% | q 1–312 | 613 (aligns 302–613) |
| `WP_011551964.1` (the annotation itself) | 100% | **q 1–200 only** | 286 |

The annotated product matches only up to residue 200 — it stops exactly at the site. Relatives encode the whole 312-aa protein.

**Sister-pair comparison.** `tblastn` into the two intact relatives gives a single continuous HSP covering residues 1–312 over exactly **936 nt = 312 codons**, no frame break. At the homologous position, with near-identical flanks:

```
GCF_984164325.1  ...GACAAGAGCGCGATGCGGTACCTC [ACC]   AGCGTCGACGCCGACCTCGAC...   Thr   936 nt, intact
GCF_042231735.1  ...GACAAGAAGGCGATGCGCTTCCTG [TCG]   AGCGTCGACGCGGACCTCGGC...   Ser   936 nt, intact
M. xanthus 1862  ...GACAAGAGCAGCATGGGGTTCCTC [TTACC] AGCGTCGACGCGGACCTGGAC...   5 bases
```

So *M. xanthus* carries a **lineage-specific 2-nt insertion** where relatives have an ordinary triplet.

This reproduces, independently and in a genome without the tRNA, every element of the conjecture's Fig. 1b/1c evidence: a capsid gene, a 5-nt site where homologs have one codon, a homolog with **Thr** at that position, and a restored frame giving a protein 79–86% identical to intact relatives over its full length.

⚠️ **One relative has Ser (`TCG`), not Thr.** If this were a dedicated Thr quintuplet codon, Thr should be conserved. A close relative carrying Ser suggests the position tolerates a small polar residue and that `ACC` is simply what the local sequence supplies — which is what a slippage model predicts and a dedicated-codon model does not. The conjecture's "homologs usually had threonine (≈11 of 15 positions, vs 14% of all capsid positions)" should be re-examined with this in mind: enrichment for Thr is expected under slippage too, because `ACN` codons are where a +2 slip lands.

## 1b. The same site across the whole family — 78 junctions, no tRNA anywhere

The single gene above generalises. Using the 312-aa reconstruction as a `tblastn` query against all 197 Myxococcaceae assemblies (1.99 Gb) and detecting junctions as two HSPs in different frames that are adjacent in query coordinates (`scripts/junctions.py`):

- **78 frameshift junctions**, all **+2** in gene orientation (plus-strand 1→3, 2→1, 3→2; minus-strand the mirror)
- the pentamer is **`TTACC` in 74 and `TTACG` in 4 — 100% of junctions**, no other pentamer at any of them
- spread over **63 assemblies and 5 genera**: *Myxococcus* 41, *Corallococcus* 18, *Pseudomyxococcus* 2, *Aggregicoccus* 1, *Citreicoccus* 1

⚠️ **Independence, stated honestly.** Those 78 junctions carry only **31 distinct 85-nt contexts**, and the two commonest account for 43 of them. This is largely one ancestral site inherited across the family, not 78 independent origins — the same non-independence the conjecture flags for its marine genomes. The meaningful claim is about the *clade*: this capsid family maintains the site across genus boundaries, in 31 sequence variants.

**The control that makes it count: the tRNA really is absent.** Following Gornik's logic (do not trust a canonical caller, inspect what it rejects), `cmsearch` with the Rfam tRNA model RF00005 at a permissive `-E 50` over all 63 junction-bearing genomes, measuring the anticodon-loop length of every hit against the 7-nt consensus (`scripts/loop_len.py`):

| anticodon loop | hits |
|---|---|
| 7 nt (canonical) | 3,933 |
| 6 nt | 37 |
| 1 nt | 3 |
| 15, 20, 25, 30, 37, 56 nt | 9 total |

- **3,982 tRNA hits examined across 63 genomes**
- **zero** contain `GGTAA` or `CGTAA` anywhere in the tRNA body — the conjecture's diagnostic loop sequence is completely absent
- **zero** have a 10-nt loop. The nine outliers are 15–56 nt in 81–111-nt molecules and are not functional anticodon loops: three are the tandem repeat `UUCGCAAUUUCGCAA`, the 56-nt case sits in a 111-nt molecule (a tmRNA-like or spurious hit)

So a clade with no candidate expanded-anticodon decoder maintains the conjecture's exact pentamer, with the same `ACC`/`ACG` split, at +2 frameshift junctions in a capsid gene, across five genera.

## 1c. T1 — no *cis* stimulator at these sites

Classical programmed ribosomal frameshifting needs a stimulator. Comparing the 31 distinct junction contexts against in-frame `NNACC`/`NNACG` sites in *M. xanthus* genes that do **not** frameshift (`scripts/cis_scan.py`; SD = longest match to the anti-SD complement in the −16..−4 window; ΔG₃₀ by RNAfold on the +1..+30 window):

| set | n | SD ≥ 5 | purine (−20..−1) | slippery run ≥ 4 | median ΔG₃₀ |
|---|---|---|---|---|---|
| **junctions** | 31 | **0.0%** | 0.550 | **0.0%** | **−5.20** |
| all controls | 3,000 | 5.3% | 0.503 | 6.4% | −7.30 |
| `TTACC`-type controls | 23 | 4.3% | 0.502 | 0.0% | −6.30 |

No Shine–Dalgarno-like element at any junction, no slippery run at any junction, and downstream secondary structure **weaker** than controls — the opposite of a stimulatory pseudoknot. **H2 (classical *cis*-encoded PRF) is not supported at these sites.** This matches both *Perkinsus* reports: Masuda found no SD-like or pseudoknot stimulators, and Gornik states "we find no evidence of either of the signals of this PRF mechanism."

### The nuance that cuts the other way

The same scan found **23 in-frame `TTACC`/`TTACG` sites in *M. xanthus* genes that translate normally in frame 0**. So a hungry `TTA` does **not** force a shift — it creates the opportunity, and the ribosome reads `TTA` as Leu most of the time. Two consequences, both of which must be stated:

1. The hungry-codon model alone is **not sufficient**. Something distinguishes the capsid sites. The parsimonious reading is selection: the +2 frame encodes the real protein there and nowhere else, so only those sites are retained and visible.
2. This weakens the efficiency argument in §5 symmetrically. If slipping at `TTA` is not automatic, efficiency at a myxobacterial site may be low — and Mx alpha is a cryptic/defective prophage, so low efficiency there costs nothing. **A productive virus needing hundreds of capsid copies still needs a mechanism that is near-deterministic**, which is precisely the gap a virus-encoded slippage-promoting tRNA (H3′) would fill. The data are therefore consistent with the tRNA mattering a great deal — just not by five-base pairing.

## 1d. The cross-phylum test: `UUA` hunger is entirely GC-determined

The sharpest discriminator available without a bench. H3′ says the frame-0 codon at a site must be *locally* starved, so `UUACC` can only work in a GC-rich host. H1 says the virus brings its own decoder, so `UUACC` should work in **any** host — and should if anything be *commoner* in AT-rich hosts, where the pentamer occurs more often by chance.

Codon usage over complete reference genomes spanning GC 0.285–0.695 (`scripts/codon_usage.py`, `scripts/gb_scan.py`):

| GC | organism | `TTA` rank/64 | `TTA` % | `ACC` % | `ACG` % | `ACC`/`TTA` |
|---|---|---|---|---|---|---|
| 0.285 | *Clostridioides difficile* | 59 | 4.7122 | 0.184 | 0.172 | 0.0 |
| 0.286 | *Borreliella burgdorferi* | 58 | 4.1842 | 0.516 | 0.197 | 0.1 |
| 0.329 | *Staphylococcus aureus* | 62 | 5.4088 | 0.262 | 0.949 | 0.0 |
| 0.350 | *Lactococcus lactis* | 58 | 3.3265 | 0.656 | 0.624 | 0.2 |
| 0.380 | *Listeria monocytogenes* | 60 | 3.7262 | 0.692 | 1.289 | 0.2 |
| 0.435 | *Bacillus subtilis* | 44 | 1.9165 | 0.858 | 1.448 | 0.4 |
| 0.505 | *Escherichia coli* | 32 | 1.3532 | 2.292 | 1.513 | 1.7 |
| 0.522 | *Salmonella enterica* | 34 | 1.3356 | 2.338 | 1.886 | 1.8 |
| 0.656 | *Mycobacterium tuberculosis* | 4 | 0.1608 | 3.521 | 1.566 | 21.9 |
| 0.666 | *Pseudomonas aeruginosa* | **1** | 0.0272 | 3.280 | 0.631 | 120.4 |
| 0.671 | *Deinococcus radiodurans* | **2** | 0.0478 | 3.564 | 1.758 | 74.5 |
| 0.689 | *Myxococcus xanthus* | **1** | 0.0130 | 2.168 | 2.835 | 167.2 |
| 0.695 | *Thermus thermophilus* | 12 | 0.1116 | 2.729 | 0.944 | 24.5 |

`TTA` swings roughly **400-fold** across this range, from one of the most abundant codons in AT-rich genomes (rank 62/64 in *S. aureus*, 5.4%) to the rarest (rank 1/64 in *M. xanthus*, 0.013%). The `ACC`/`TTA` ratio — the "slip gradient" — runs from 0.0 to 167.

**The resulting prediction, and how to falsify it.** Every system in which five-base sites have been reported is GC-rich-associated: Streptosporangiaceae 71.2% CDS GC, Myxococcaceae ≈69%. Survey five-base sites against host GC:
- *H3′ predicts* sites confined to GC-rich hosts (roughly > 0.60), because only there is `UUA` starved.
- *H1 predicts* no GC dependence, or a bias toward AT-rich hosts where `UUACC` arises more often by chance and the virus's own tRNA makes host codon usage irrelevant.

**A single confirmed `UUACC` five-base site in a host below ~0.45 GC would falsify H3′ and strongly support H1.** This is the cheapest decisive test in the whole plan and it needs only sequence data. The Arctic peat viruses the conjecture mentions are the obvious place to look, since peat hosts span a wide GC range.

*Honest nuance:* GC is not perfectly deterministic. *Thermus thermophilus* at 69.5% GC has `TTA` at rank 12, not 1 — codon usage carries lineage-specific structure beyond GC. The prediction should be stated on `TTA` rarity directly, not on GC as a proxy.

**The marine case fits the same logic.** The conjecture reports that the marine alanine-type tRNA's 46 five-base sites "each begin with a stop codon" (`UGACC`, `UAACC`). A stop codon stalls the ribosome pending release factor — a different flavour of the same stalling. So both reported systems place the five-base site at a codon that halts elongation: the rarest sense codon in soil, a terminator at sea. Under H1 that coincidence is unexplained; under H3′ it is the mechanism.

## 1e. Methodological caution: composition-based site detection does not work

Worth recording because anyone replicating the conjecture will be tempted by it. I built a GC-agnostic frameshift detector (`scripts/xphylum.py`) that learns each genome's own correct-frame and +2-frame amino-acid distributions and does change-point detection by log-likelihood ratio. On *M. xanthus* the signal is real and correctly directed — `MXAN_1862` head LLR −0.565, annotated tail −0.107 (wrong-frame-like), +2-frame tail back to −0.520 — and the empirical false-positive rate of the frame-restoration test is 0.000 over 4,000 random positions.

**But it still reports the wrong pentamer.** Across three tie-break rules it returned `GCACG`, then `ATGGG`, then `GCAGC` for the capsid gene whose true site is `TTACC`. The reason is structural: the composition change point **lags the true shift by ~10 codons**, because composition needs a window to move, and within that band many positions pass a frame-restoration test. Ranking by downstream ORF length trivially favours upstream candidates; ranking by local contrast did not fix it either.

Two conclusions:
1. **Site identification must come from homology, not composition.** The 78-junction result in §1b is trustworthy because `tblastn` HSP frames locate the junction to the codon. Every composition-based result here should be treated as hypothesis-generating only.
2. A codon-usage-based detector is worse still: for `MXAN_1862` the annotated wrong-frame tail scores −0.945 and the correct +2-frame tail −0.858 — indistinguishable, because prophage genes carry non-host codon bias. Codon adaptation cannot separate frames in exactly the genes of interest.

## 1f. T8 attempted on the Arctic peat viromes — not completed, and why

Run on Logan assemblies of the seven peat accessions the conjecture cites (`SRR8676597`, `SRR8839596`, `SRR8839730`, `SRR8694729`, `SRR8839588`, `SRR8693972`, `SRR35912867`), fetched from AWS open data without credentials, contigs ≥5 kb, genes called with Prodigal `-p meta`.

### The detector has zero sensitivity — established by positive control

I first tried homology-free site detection: a frameshifted gene is split by a gene caller into two same-strand ORFs, so a pentamer at such a junction is a candidate site. A strict register test was applied (pentamer begins at a codon boundary of the upstream ORF, ends on a codon boundary of the downstream one, downstream ORF in the +2 frame).

The register test matters: in `SRR8839596` it cut `TTACC` hits from 42 to 4, and the registered pentamer spectrum — `TGACC`:10, `AGACG`:5, `AAACC`:5, **`TTACC`:4**, `TAACC`:4 — shows `TTACC` sitting at the **background rate**, not enriched. Without the register test the method simply finds "a pentamer somewhere near a junction", which fires about 1 time in 1024 per position.

**Then the positive control failed outright.** Run on *M. xanthus*, where `MXAN_1862` is a confirmed `TTACC` five-base site (§1, §1b): **752 registered `NNACC`/`NNACG` pentamers found, and zero `TTACC`/`TTACG`.** The reason is structural and fatal — Prodigal calls `MXAN_1862` as **one ORF straight through the frameshift**, because the +2 frame runs 85 codons without a stop, so frame 0 stays open. No ORF junction exists at the site. A junction-based detector therefore has **no sensitivity at all** for precisely the feature being hunted.

So the peat scan is uninterpretable, and any `TTACC` it reported there is chance. This is now the **third** detection approach to fail (composition change points §1e, codon-adaptation scoring §1e, ORF junctions here). All three failures point the same way:

> **Five-base sites can only be found by frameshift-tolerant alignment against homologous proteins** — which is exactly the custom program the conjecture's authors built. Any replication must build or obtain that; none of the cheap proxies work.

### The useful result: the peat viromes are the right test bed

Even without site detection, the codon profile settles whether peat can decide T8. Pooled over **8,618 contigs** with ≥300 codons, all seven accessions (`scripts/peat_profile.py`):

| percentile | contig GC | `TTA` % of codons | `TTA` rank |
|---|---|---|---|
| 5th | 0.398 | 0.0000 | 0 |
| 25th | 0.514 | 0.0711 | 2 |
| 50th | 0.579 | 0.2685 | 6 |
| 75th | 0.635 | 0.6813 | 13 |
| 95th | 0.681 | 2.5161 | 53 |

- **28.5% of contigs have `TTA` < 0.1% of codons** — starved
- **18.7% have `TTA` > 1%** — abundant, reaching rank 59/64 at 3.8% in the AT-rich tail
- 39.3% have GC > 0.60

Per accession the split is stark:

| accession | contigs | median GC | median `TTA` % | median rank | `TTA` > 1% | `TTA` < 0.1% |
|---|---|---|---|---|---|---|
| `SRR8839596` | 25 | 0.483 | 1.1329 | 22 | 56.0% | 0.0% |
| `SRR8839730` | 9 | 0.482 | 0.8381 | 15 | 33.3% | 0.0% |
| `SRR8839588` | 14 | 0.447 | 3.0675 | 56 | 50.0% | 7.1% |
| `SRR8694729` | 1,031 | 0.608 | 0.1041 | 3 | 23.0% | 49.4% |
| `SRR8693972` | 1,746 | 0.577 | 0.2308 | 5 | 17.2% | 38.9% |
| `SRR8676597` | 2,775 | 0.532 | 0.5809 | 12 | 36.8% | 17.8% |
| `SRR35912867` | 3,018 | 0.597 | 0.2136 | 5 | 0.9% | 25.7% |

*(The three small viromes contribute 9–25 contigs each and are too thinly sampled to weigh; the four large ones carry the result.)*

**This is what makes peat decisive.** The dataset contains both classes in quantity, so it has the power to discriminate:

> Take the conjecture's own peat five-base sites and ask which contigs they sit in. **If they fall preferentially in the `TTA`-starved contigs (28.5% of the data), H3′ is supported. If they fall in the `TTA`-abundant contigs (18.7%), H3′ is falsified and the conjecture gains its strongest evidence yet.** Score contig `TTA` rarity directly, not GC — §1d shows the two come apart.

I could not run this last step myself, because locating the sites needs the frameshift-tolerant aligner. **This is the single highest-value analysis remaining, and the authors can run it on data they already have in an afternoon.**

## 1g. The tRNA screen on seven Arctic peat viromes — a negative *with a measured sensitivity*

Everything above asks whether the *frameshift sites* need the tRNA. This asks whether the **tRNA exists** in soil at all. Unlike the three site-detection methods that failed (§1e, §1f), this one has a working positive control, so a null result is interpretable.

### What was searched

All contigs ≥50 nt — not the ≥5 kb subset, which was the stated weakness of the earlier carrier screen (§9).

| accession | contigs | Mbp |
|---|---|---|
| `SRR8839596` | 49,461 | 7.4 |
| `SRR8839730` | 86,416 | 13.0 |
| `SRR8839588` | 146,092 | 25.0 |
| `SRR8694729` | 810,358 | 179.2 |
| `SRR8693972` | 1,421,745 | 314.5 |
| `SRR8676597` | 3,370,556 | 776.9 |
| `SRR35912867` | 5,537,782 | 1,229.0 |
| **total** | **11,422,410** | **2,545.0** |

Two passes with Rfam `RF00005`:

- **D** — default Infernal filters, both strands, truncation-aware, `-T 15`.
- **W** — `--nohmm --notrunc --toponly`, i.e. **filter-free**, over ±(50, 80) nt windows around every `GGTAA`/`CGTAA` occurrence (596 Mbp of strand, 9.5–15.7% of both strands). A tRNA can only be the conjecture's decoder if its loop carries the motif, so this covers the whole search space for that specific claim without the HMM filter, which is what would otherwise discard a structure the model was not trained on.

Loop length is measured by `scripts/ac_loop.py`, which fixes two bugs that invalidated earlier attempts: it works from `--tblout` (not `-A`, which silently drops every hit above the inclusion threshold), and it re-aligns each hit to the CM with `cmalign` and reads the loop off the model's **consensus columns**, which never move — never off a per-file span (§9, constraint 2).

### Result: zero candidates

**24,676 hits → 22,088 loci → 18,026 structurally assessable.**

| anticodon loop | loci | |
|---|---|---|
| 7 nt (canonical) | 17,357 | 96.29% |
| 8 nt | 122 | |
| 9 nt | 51 | |
| **10 nt** | **21** | **none contains `GGTAA` or `CGTAA`** |
| 11 / 12 / 13 / 14 nt | 8 / 11 / 4 / 13 | |
| ≤ 6 nt | 181 | |
| > 14 nt | 258 | long variable arms, tmRNA-like and spurious hits |

- **Strict candidates (10-nt loop, motif central): 0.**
- Eight loci have an 8–14 nt loop containing the motif. None has a 10-nt loop; in every one the motif sits at loop offset 0 or 3, not the conjecture's register. The best two (`SRR8676597_2870540`, `SRR8694729_152959`, 58.4 bits, identical sequence in two independent samples) are 76-nt class I tRNAs with a structurally real **9-nt** loop `CGTAAAAAA`; `tRNAscan-SE` and ARAGORN disagree about their anticodon (`TAA` vs `AAA`), which is what an ambiguous expanded register looks like. Interesting molecules; not the claimed decoder.

### The positive control, and why the negative now counts

No sequence of the conjecture's tRNA is published, so the control was engineered. 592 real peat tRNAs (canonical 7-nt loop, spanning 18–100+ bits) were taken **in their native contig context** and had their anticodon loop replaced by a 10-nt loop whose central five bases are `GGTAA` or `CGTAA` — two motifs × two insertion registers = **2,368 engineered positives**, plus the 592 unmodified scaffolds as a baseline.

| pass | unmodified recovered | engineered **detected** | engineered **flagged** by the screen's own criterion |
|---|---|---|---|
| **W (`--nohmm`, filter-free)** | 100% | **99.5%** | **94.6%** |
| D (default filters) | 94.4% | 71.6% | 69.2% |
| the ≥5 kb, `-E 20` screen as originally specified | 100% | 84.2% | 80.5% |

*Row W is scored from `ctrl.nohmm.loops.tsv` (filter-free over the whole control set). The
windowed variant, `win/ctrl.win.loops.tsv`, gives **identical** engineered figures — 2,357
detected (99.5%) and 2,239 flagged (94.6%) — because every engineered positive contains the
motif by construction and so always falls inside a window. The two differ only on the
unmodified scaffolds (100% vs 18.9%), which mostly carry no motif and are therefore outside
the windowed search space by design. The sensitivity claim rests on the engineered figures,
which are the same either way.*

Three things follow:

1. **The negative is strong, not weak.** For a decoder of the claimed architecture sitting on any contig in these 2.5 Gbp, P(missed) ≈ 0.05. This is the first result in the project whose null has a number attached.
2. **Default Infernal filtering would have lost ~30% of them.** Any replication that runs `cmsearch` with default filters and reports "no expanded-loop tRNAs" is reporting its filter, not the data.
3. Sensitivity is scaffold-dependent: ~98–100% for scaffolds ≥55 bits, 50–90% below 35 bits. A decoder on a badly degraded or highly divergent scaffold is still reachable only by a dedicated covariance model built from the authors' own sequence.

### The false-positive trap, quantified

**707 of the 17,357 canonical 7-nt loops (4.07%) contain `GGTAA`/`CGTAA`** — and 686 of them carry it at **loop offset 2**, which is the anticodon position. Those are ordinary tRNAs: anticodon `CGT` (388), `GGT` (298), `GTA` (21). A naive motif-plus-length screen reports 707 hits here and **every one is an ordinary threonine or tyrosine tRNA**. This reproduces, and puts a number on, the 73 false positives seen in the carrier assembly (§9).

### Limits — stated plainly

1. **These seven are not the conjecture's carrier runs.** The page's carrier lineages are `SRR27234830`, `SRR11835592`, `3300036802`, `SRR35907313`, `SRR35907344`, `3300051193`, `DRR1121091`, `SRR35305938`; its topsoil virome runs are `SRR14194035/62/65/67`, `SRR14194039`. **None of the seven screened here appears on the page at all** — the handover's description of them as "the seven peat accessions the conjecture cites" is wrong. They are Arctic peat viromes, and they are the right *habitat*, but a negative in them is not a negative in the conjecture's own data. (The page's own topsoil runs are screened in §1h.)
2. Virome assemblies sample lineages shallowly; any one virus may simply not be assembled here.
3. Infernal's sensitivity to a structure RF00005 was not trained on is bounded by the control above, which is itself built by mutating *canonical* tRNAs — it cannot measure sensitivity to a decoder that is also divergent elsewhere in the molecule.
4. Absence in seven samples is not absence in the biosphere.

## 1h. The same screen on the conjecture's own cited topsoil runs

§1g screened seven accessions that, on re-reading the page, **are not cited by the conjecture at all**. The page's own topsoil virome runs are `SRR14194035`, `SRR14194062`, `SRR14194065`, `SRR14194067`, `SRR14194039` (PRJNA691683). Three of those were already on disk, unscreened. They were run through the identical, now-calibrated pipeline, plus `SRR34877076` (downloaded earlier; note the page lists `SRR34877016`, so this one is a bonus sample, not a cited run).

| accession | contigs | Mbp | tRNA loci | assessable | 10-nt loops |
|---|---|---|---|---|---|
| `SRR14194035` | 3,188,976 | 915.1 | 19,577 | 17,609 | 23 |
| `SRR14194062` | 3,525,836 | 959.1 | 21,588 | 19,441 | 32 |
| `SRR14194065` | 3,498,077 | 947.8 | 15,350 | 13,433 | 16 |
| `SRR34877076` | 7,531,951 | 1,407.1 | 7,064 | 6,056 | 8 |
| **total** | **17,744,840** | **4,229.1** | **63,579** | **56,539** | **79** |

**This run did produce one strict candidate** — a hit matching the conjecture's architecture exactly: a **10-nt anticodon loop with `CGTAA` as its central five bases**, in a 76-nt tRNA, at 46.7 bits, with the **identical sequence recovered from two independent accessions** (`SRR14194035_71568`, `SRR14194062_443153`), so not an assembly error:

```
TCAAGGGTAGCTCAGTGGTAGAGCGCCGGC GGCGTAAGCC GCTGGAGGCCGGGCGGTTCGATTCCCTCCCCTTGAG
                               ^^ CGTAA ^^^
```

It does not survive inspection. Three independent methods all parse it as an ordinary tRNA:

| method | call |
|---|---|
| **ARAGORN** | `tRNA-Thr` anticodon `(cgt)`, 76 nt |
| **tRNAscan-SE** (bacterial model) | `Type: Thr  Anticodon: CGT at 33-35`, score 55.0, **anticodon loop 7 nt** |
| **tRNAscan-SE** (general model) | identical call, score 50.1 |
| **RNAfold** on the anticodon arm | `...((.((((((((....))))))))..))...` — an **8-bp stem and a 4-nt loop** (ΔG −19.6) |

The molecule is **76 nt — canonical tRNA length**, with no room for three extra loop bases. tRNAscan draws the anticodon arm as `>>>>>.......<<<<`: a 5/4 **asymmetric** stem closing a normal 7-nt loop. RF00005's consensus requires a symmetric 5/5 anticodon stem, so `cmalign` has nowhere to put the unpaired slack and pushes it into the loop, reporting 10. That is a failure mode of fixed-architecture consensus parsing, not an expanded loop.

**And it illustrates §1i rather than contradicting it.** The loop reads `GG-CGT-AA-GCC`: anticodon `CGT`, which reads `ACG` → threonine, followed by `A`,`A` at 37–38. Even the one molecule in 4.2 Gbp that matches the conjecture's described architecture is an ordinary threonine tRNA with the ordinary A37–A38.

The rest of the candidate list says the same thing. Of 29 distinct candidates with an 8–12 nt measured loop plus the motif, every one ARAGORN could call is an ordinary tRNA:

- `CGTAATGAA` (motif at loop offset 0) → **tRNA-Ile(AAU)** × 6
- `CACGGTAAT`, `GGTGGTAAC` → **tRNA-Thr(GGU)** × 4
- `CCGGTAAAC` → **tRNA-Tyr(GUA)** × 3
- `GGCGTAAGCC` → **tRNA-Thr(CGU)** × 2 — the strict candidate above
- `GGTAAGCTC` → **tRNA-Leu(AAG)**

### Combined result

**6,774 Mbp across 11 virome accessions, including three of the conjecture's five cited topsoil runs. 85,667 tRNA loci, 74,565 structurally assessable. One strict candidate, resolved against three independent callers as an ordinary tRNA-Thr(CGU). Zero confirmed expanded-anticodon decoders**, at a measured screen sensitivity of **94.6%** and a strict false-positive rate of about **1 per 4,200 Mbp**.

The limits in §1g still apply, and one more: the page does not claim its topsoil runs *carry* the tRNA — its carrier list is separate (`SRR27234830`, `SRR11835592`, `3300036802`, `SRR35907313`, `SRR35907344`, `3300051193`, `DRR1121091`, `SRR35305938`). A negative here weakens the claim that such a molecule is common in soil; it is not a negative in the carrier lineages themselves. **The remaining computational shot worth taking is the second JGI carrier assembly `3300036802`** (§9), which is an actual carrier run and whose restore is valid to 2027-01-01.

## 1i. The loop motif carries no information — the control the authors ran and did not report

Re-reading the conjecture page closely, it states the pairing register itself:

> "the five central bases of the loop (GGUAA) are complementary to UUACC, with the **threonine anticodon GGU facing ACC** and **two adenosines facing UU**."

So the authors agree that `GGU` is an ordinary threonine anticodon and that it faces `ACC` — the +2-frame landing codon. The whole of the five-base claim therefore rests on the **two adenosines**: are they there because they pair with `UU`, or because they are what sits there anyway?

The page's Methods say: *"the frequency of adenosine at positions 37 and 38 was recorded for ordinary tRNA-Thr(GGU) genes."* **No result for that control appears anywhere on the page.** Here it is.

`tRNAscan-SE` over 43 complete **Streptosporangiaceae** genomes — the conjecture's own proposed host clade — 2,556 tRNA genes:

| gene | n | nt37–nt38 | `AA` | `A37` |
|---|---|---|---|---|
| **tRNA-Thr(GGU)** (reads `ACC`) | 39 | `AA`:38, `AC`:1 | **97.4%** | **100%** |
| **tRNA-Thr(CGU)** (reads `ACG`) | 44 | `AA`:44 | **100%** | **100%** |
| tRNA-Thr(UGU) | 38 | `AA`:38 | 100% | 100% |
| tRNA-Tyr(GUA) | 48 | `AA`:46, `AC`:2 | 95.8% | 100% |
| *all tRNA genes* | 2,556 | — | — | 76.1% |

Confirmed independently in the peat census above: of 11,265 canonical peat tRNA loci ≥40 bits, A37 = 82.4%; among tRNA-Thr(GGU) 79.5% and tRNA-Thr(CGU) 85.2% read `AA` at 37–38.

**So `GGUAA` and `CGUAA` are simply the ordinary anticodon loops of ordinary threonine tRNAs.** In the proposed host clade, *every* tRNA-Thr(GGU) and *every* tRNA-Thr(CGU) has A37, and essentially all have A37–A38. Given a threonine tRNA that reads `ACC`, the next two bases are `AA` with probability ≈ 1.

The reported five-base complementarity is therefore the arithmetic consequence of two facts that are each already explained:

1. the tRNA has a Thr anticodon reading the landing codon `ACC`/`ACG` — which §3 predicts from codon usage, since `ACC`+`ACG` are 94.6% of host Thr codons; and
2. the next two bases are `A37`–`A38` — the near-invariant state of the molecule, not a pairing surface.

`AA` is automatically complementary to the `UU` that the hungry-codon model independently requires at the stalling 0-frame codon. **Complementarity across five bases was guaranteed before any virus was sequenced.**

### This also explains the loop/site exclusivity — §6 item 2 falls

Listed in §6 as surviving evidence: `GGUAA` lineages use `UUACC` 7/7, `CGUAA` lineages use `UUACG` 4/4, and 20 `GGUAA` lineages have 0/39 `UUACG`.

Under triplet pairing this is the ordinary wobble rule, with nothing left over:

- anticodon `GGU`: G34 pairs C3 → reads `ACC` (and `ACU`). It **cannot** read `ACG`.
- anticodon `CGU`: C34 pairs G3 → reads `ACG`. It **cannot** read `ACC`.

A virus whose Thr tRNA is the `CGU` type must put its landing codon at `ACG`; a `GGU`-type virus must put it at `ACC`. The exclusivity is predicted exactly, by the standard genetic code, with no five-base pairing. The page's own chance probability for this link was already only ~0.28. **It is no longer evidence for anything.**

The same reading dissolves the marine case's extra step: loops `GGUCA` and `GGUUA` both begin `GGU`, so both read `ACC` — and both marine pentamers (`UGACC`, `UAACC`) do end in `ACC`. What differs between them is **position 37** (`C37` vs `U37`), facing the second base of the stop codon. The page argues a triplet reader "would not need a different loop for each of two sites ending in ACC." But position 37 is the classical modulator of frameshifting — it is the hypermodified position whose modification state controls +1 slipping — so a slip model does predict selection there, as a tuning knob rather than a pairing partner. The two sites also stall differently (`UGA` is released by RF2, `UAA` by RF1 and RF2), so different slip pressure is expected. The page further concedes those genomes "are not independent: their loop arose once." *(Caveat: this is inference from the motif strings quoted on the page; the marine contigs themselves are behind the IMG/VR outage, §9.)*

### The t6A37 catch-22 — the sharpest falsifiable claim available

Position 37 in a threonine tRNA is not a free base. **t6A37** (N6-threonylcarbamoyladenosine) is installed by the host TsaB/TsaD/TsaE on A37 of every tRNA decoding an `ANN` codon — and Thr codons are `ACN`, i.e. `ANN`. The page concedes this itself (Follow-ups 1, citing Kimura 2014): the *E. coli* Thr tRNA for `ACC` "carries a bulky threonylcarbamoyl group at position 37, just after its anticodon, **where the viral tRNA could form an extra base pair**."

That is the contradiction, stated by the conjecture against itself:

> **The conjecture requires A37 to act as an unmodified Watson–Crick partner. In every tRNA of this class A37 carries t6A, which does not Watson–Crick pair — it stacks, and stabilises the first codon–anticodon pair.**

And the precedent runs the same way. Gamper et al. 2021 — the page's own ref 2 — found that *natural post-transcriptional modification of SufB2 in cells prevents it from frameshifting by quadruplet pairing, so it preferentially uses triplet slippage*. Modification at the base just past the anticodon is precisely what switches an expanded-loop tRNA **away** from extended pairing and **toward** slippage.

The escape the page hopes for — that the virus has lost the modification — closes on itself:

- t6A is installed on substrate recognition of **A37 plus an `ANN` anticodon**. A viral tRNA keeping a Thr anticodon and A37 presents both determinants to the host machinery, in the host's cytoplasm, and will be modified.
- If instead the virus mutates A37 to avoid modification, it destroys the very base it needs for the fourth pair — and loses the `UU` complementarity that is the entire reported evidence.

So H1 needs the expanded loop to block TsaD recognition while preserving A37. That is a real possibility, and it is **the one thing in this conjecture that a single cheap experiment can settle.** See §8.

## 2. Genome-wide false-positive structure

Scanning all **7,305** *M. xanthus* CDSs (`scripts/gb_scan.py`) for the signature "composition breakpoint with an in-frame `NNACC`/`NNACG` pentamer at it", requiring tails ≥30 codons:

- **19,980** in-frame `NNACC`/`NNACG` pentamers genome-wide (≈2.7 per gene — these are *dense* in a high-GC genome)
- only **5** frame-break candidates survive
- 1 is `MXAN_RS09010`, the phage capsid gene
- **4 are IS5-family transposases** (`MXAN_RS38515`, `RS38790`, `RS39395`, `RS39410`), all with pentamer `TGACG`

Transposase expression by *cis*-encoded programmed ribosomal frameshifting is textbook. So the same detection signature recovers a gene class known to frameshift without any special tRNA. (The four IS5 copies are identical — n = 4 reads as n = 1 independent observation, the same non-independence issue the conjecture flags for its marine genomes.)

**Methodological warning:** with a ±8-codon tolerance between breakpoint and site, my scan mis-assigned the capsid pentamer as `GCACG` rather than the true `TTACC`. At that density you will find *some* `NNACC`/`NNACG` near almost any frame break by chance. The conjecture's disclosed ±1-codon tolerance is far tighter and this is not a hit on them — but it means the base rate must be stated. For `TTACC` specifically the base rate is low: only **39** in-frame `TTACC` and **61** `TTACG` genome-wide, so `TTACC` landing on the capsid breakpoint is not chance.

## 3. The hungry-codon model, quantified in the proposed host clade

*Myxococcus xanthus* (2,753,689 codons, GC 0.689):

- **`TTA` is the single rarest codon in the genome, rank 1/64** — 357 occurrences, 0.013%, **0.12% of Leu codons**
- `ACC` rank 46/64 (2.17%), `ACG` 2.84%
- exactly **one** `tRNA-Leu(taa)` gene among 79 tRNAs / 8 Leu tRNAs (ARAGORN)

**Streptosporangiaceae — the conjecture's proposed host clade** (43 complete RefSeq genomes, 120,645,938 codons, CDS GC 0.712):

| codon | aa | count | % | rank/64 |
|---|---|---|---|---|
| **`TTA`** | Leu | 30,132 | **0.0250%** | **2** (only `TAA` stop is rarer) |
| `CTG` | Leu | 7,377,938 | 6.12% | 63 |
| **`ACC`** | Thr | 4,254,981 | **3.53%** | 55 |
| **`ACG`** | Thr | 2,423,093 | **2.01%** | 46 |
| `ACT` | Thr | 166,508 | 0.138% | 13 |
| `ACA` | Thr | 216,631 | 0.180% | 17 |

- **`ACC`/`TTA` = 141×**, `ACG`/`TTA` = 80×
- `TTA` = **0.239% of Leu codons**; per-genome range 0.0103–0.0417%
- **`ACC` + `ACG` = 94.57% of all Thr codons**
- **single-copy `tRNA-Leu(UAA)` in all five genomes tested** — the *bldA* architecture, where one developmentally-regulated tRNA reads the rarest codon

So the pentamer `UUACC` is precisely *[rarest sense codon in the host clade, read by a single-copy tRNA] → [+2 shift onto a codon 80–141× more abundant]*. This is Gornik's unused-codon / hungry-ribosome model, and it predicts the conjecture's motif from codon usage alone, with no five-base codon.

**It also explains the `ACC`/`ACG` dichotomy** that the conjecture attributes to wobble pairing (`GGUAA` vs `CGUAA` loops): `ACC` and `ACG` are the *only two Thr codons abundant enough to serve as a landing site* — `ACT` and `ACA` are ~20× rarer. A slip model predicts the same two-codon set for a reason unrelated to the anticodon.

*Caveat, stated plainly:* codon abundance does **not** explain the conjecture's observation that individual genomes use `UUACC` or `UUACG` *exclusively* (7/7 and 4/4), tracking their own loop sequence. That within-genome exclusivity remains evidence for a *trans* factor, and the hungry-codon model alone does not account for it.

## 4. Parsimony

In the reconstructed `MXAN_1862` gene itself, Thr is already encoded **15 times by ordinary triplets** (`ACC` ×4, `ACG` ×11) and Leu 42 times (`CTC` ×23, `CTG` ×15, `TTG` ×3, `CTT` ×1). **`TTA` occurs nowhere else in the gene.** An extended Thr codon buys the virus nothing it does not already have; and the gene otherwise avoids `TTA` entirely, exactly as a hungry codon should be avoided.

## 5. Efficiency arithmetic

The conjecture's 21-kb virus has **seven** sites in one capsid gene, and 11–14 sites across 6–8 genes.

| per-site efficiency | full-length capsid over 7 sites |
|---|---|
| 0.99 | 93% |
| 0.95 | 70% |
| 0.90 | 48% |
| 0.80 | 21% |
| 0.50 | 0.78% |
| 0.03 (measured for engineered quadruplets) | 2×10⁻¹¹ |

A capsid protein is needed in hundreds of copies per virion, so the mechanism must run at **≥95% per site**. DeBenedictis, Söll & Esvelt 2022 (*eLife* 11:e76941) measured that a *single* engineered quadruplet codon can cut protein yield below **3%**; no systematic measurement of quintuplet decoding exists at all. A natural constitutive quintuplet decoder would therefore have to outperform the best engineered quadruplet systems by ~2 orders of magnitude.

This cuts **toward** the hungry-codon model, which gives near-deterministic shifting (the ribosome has nowhere else to go), and **against** a five-base pairing tRNA that must win a kinetic competition against Leu-tRNA at every one of seven sites. Note the inverse of this argument is what misled Masuda 2010 — "honest mechanisms can't be efficient enough, therefore my exotic one" — so it is offered as a constraint on any mechanism, not as proof of one.

---

## 6. What the published evidence still has that this does not explain

Being explicit about what survives:

1. **Co-occurrence.** Five-base sites in 21/36 tRNA-carrying lineages vs **1/1,570** non-carriers (0.06%), and 10/12 sister pairs where only the carrier has sites, none reversed. The hungry-codon model alone predicts sites wherever `TTA` is hungry, *regardless* of the tRNA, so it does not explain this distribution. **This is the conjecture's strongest card and nothing above touches it.** Three things should be said about it anyway, none of which is a refutation:
   - The rival in §7 — a slippage-promoting tRNA on a hungry codon — predicts co-occurrence directly, because the tRNA is what makes a multi-site capsid gene survivable. Co-occurrence discriminates *tRNA-dependent* from *tRNA-independent*; it does not discriminate *five-base pairing* from *triplet slippage*. Those are different questions and only the second is the conjecture's claim.
   - The denominator is partly circular. The page reports that the single non-carrier with sites "proved to be an incompletely assembled carrier" — i.e. the one counterexample was reclassified *because* it had sites. A 1/1,570 rate from which the exception has been reassigned on those grounds is not 1/1,570.
   - Outside the virus set the authors defined, sites without the tRNA are not rare at all: §1b found **78 junctions carrying the exact signature across 63 Myxococcaceae genomes with no candidate tRNA anywhere** (3,982 tRNA hits, zero with the loop or the motif). The page lists myxobacterial prophages as a limitation; the magnitude of that limitation is 63 genomes.
2. ~~**Within-genome loop/site exclusivity**~~ — **withdrawn, see §1i.** `GGU` reads `ACC` and cannot read `ACG`; `CGU` reads `ACG` and cannot read `ACC`. The 7/7, 4/4 and 0/39 figures are the standard wobble rule and predict nothing about five-base pairing.
3. **The marine covariation** at the second pentamer base (`GGUCA`/`GGUUA` ↔ `UGACC`/`UAACC`) — **downgraded, see §1i.** It is covariation at position **37**, the hypermodified base that classically controls frameshifting, so a slip model expects selection there; and it is one evolutionary event in genomes the page itself calls non-independent. It is no longer the hardest observation for a slip model, but it is not nothing, and the marine contigs are still unexamined (§9).

So of the three, only **co-occurrence** survives intact. And the specific rival in §7 predicts co-occurrence directly.

## 7. The hypothesis that now has to be beaten

Not "frameshifting" generically. The specific rival that explains *everything above plus* the co-occurrence:

> **A virus-encoded slippage-promoting tRNA acting on a hungry-codon frameshift.** The host's `TTA` is its rarest codon, read by a single-copy tRNA. The ribosome stalls there. The virus encodes an expanded-anticodon-loop tRNA that — as Gamper et al. 2021 showed for SufB2 — pairs as a **triplet in the 0-frame and slips to the +1/+2 frame during tRNA-mRNA translocation**, raising shift efficiency to the ≥95% a capsid gene needs. Sites co-occur with the tRNA because the tRNA is what makes them survivable. Loop and site covary because the loop's *triplet pairing register* overlaps those positions.

This is mechanistically a frameshift, not a five-base codon, and it is consistent with every observation in the conjecture.

**Note on the conjecture's own citation:** the page cites Gamper et al. 2021 (ref 2) as background for expanded loops enabling four-base reading. Gamper's actual conclusion is the opposite — *"Natural post-transcriptional modification of SufB2 in cells prevents it from frameshifting using a quadruplet-pairing mechanism such that it preferentially employs a triplet-slippage mechanism"* — supported structurally by Hong et al. 2018 (PDB 5VPO/5VPP), where the expanded ASL pairs as a triplet in the 0-frame at the A site and the +1-frame at P. The strongest mechanistic precedent available is evidence **against** quadruplet pairing, not for it.

---

## 8. Consequences for the experiment

0. **Run the t6A37 test first — it is now the cheapest decisive experiment, and it is one plate.** §1i shows the conjecture requires A37, the universal t6A substrate in `ANN` decoders, to act as an unmodified Watson–Crick partner. Two steps:
   - **(a) Is the viral tRNA t6A-modified?** Express it in *E. coli*, gel-purify, LC-MS/MS nucleoside analysis. *If A37 carries t6A, the proposed fourth and fifth pairs cannot form, and H1 is falsified as written.* The only survivable answer for H1 is that the expanded loop blocks TsaD recognition — which is a real possibility and exactly what this measures.
   - **(b) Does decoding depend on the modification?** Assay the reporter in wild-type vs `tsaB`/`tsaD`/`tsaE`-deficient *E. coli*. H1 predicts decoding **rises** when the modification is removed (the pair can now form). H3′ predicts decoding **rises too but for the opposite reason**, and — the discriminator — that it rises *without any dependence on the identity of the two UU bases*. Cross (b) with a `UU`→`CC` site mutant: under H1 the compensation axis matters, under H3′ it does not.

   This subsumes what was listed below as a secondary "modification arm". It is not secondary. It is the point of maximum leverage, because the conjecture's own Follow-up 1 already names it as the open question.

1. **The compensatory-pairing matrix stays the decisive experiment** for the general claim, and gets more important: it is the only thing that separates true five-base pairing from triplet-pairing-plus-slippage.
2. **New mandatory control: codon context.** Every reporter construct must be assayed in both a `TTA`-hungry and a `TTA`-replete background (vary `tRNA-Leu(UAA)` dosage from a second plasmid). If decoding efficiency collapses when Leu-tRNA(UAA) is supplied in excess, the event is hungry-codon-driven. **This is cheap and should be the first bench experiment, before the mutant panel.**
3. **Specify the pairing register.** Say which three bases pair and what holds the other two. If the register cannot be specified, there is no mechanism to test. The SufB2 result means the default assumption must be triplet pairing.
4. **Add the LOTTE-seq arm** (Erber et al. 2019; the method that settled *Perkinsus*): CCA-selective sequencing of the mature tRNA pool from carrier-rich soil, to show the 10-nt-loop tRNA exists as a mature, CCA-added, **Thr-charged** molecule and not merely as a contig feature. Include a positive control that the pipeline recovers a known odd tRNA. A predicted gene is not a tRNA.
5. **Junction-peptide MS must report the search space**, including alternative-frame and triplet-read peptides explicitly searched and found absent — not just the hit.
6. **Retire the "homologs have Thr" argument** as support, or re-run it against the slip null, in which `ACN` enrichment at sites is expected.

## 9. Data access status (JGI)

Run with a JGI bearer token on 2026-12-18:

- **IMG/VR v4.1 is unreachable.** `img.jgi.doe.gov` carries, verbatim: *"Since Thursday, December 3, 2026, IMG's services have been impacted by unexpected maintenance on our infrastructure... We do not yet have an estimate for when services will be back online."* The release folders are `IMG_VR_2022-09-20_7` (all sequences) and `_7.1` (high-confidence), hosted on the Genome Portal — whose old `ext-api/downloads/get-directory` endpoint now 302s to the JDP apidoc, and whose download tab is a JS shell. IMG/VR is **not** in the JGI Data Portal file index (`total=0` for every spelling tried). No public mirror found.
- **The JDP itself works** and resolves IMG taxon OIDs. Two of the conjecture's carrier runs: `3300036802` → soil, native pine forest, NSW Australia (assembly `Ga0376676`); `3300051193` → soil, El Yunque, Puerto Rico (assembly `Ga0528480`). `3300010376` → tropical forest soil, Panama (the `UUAGC` non-carrier).
- All files for those assemblies were **`PURGED`** (tape). Restore request **705308** for `Ga0528480_contigs.fna` (1.11 GB) and `Ga0528480_genes.fna` (1.18 GB) went `new` → `pending` → **`ready` in about 70 minutes**, and both downloaded successfully. Available until 2027-01-01.
- **Working recipe** (the endpoints are undocumented in readable form): `POST /request_archived_files/` with `{"ids":[...]}` returns a `request_id`; poll `GET /request_archived_files/requests/<id>`; then download each file with `GET /filedownload/<file_id>/` — **the trailing slash matters** (without it, 301; `GET /filedownload/?file_id=` and `GET /dl/<id>` both fail).
- The marine taxon OIDs `3300023216` and `3300023192` — which the cited UViGs `IMGVR_UViG_3300023216_001799` and `IMGVR_UViG_3300023192_004473` decode to — return **no JDP hits**, so those contigs need IMG/VR and are blocked until IMG returns.

Consequence: the **marine** arm is blocked on an external outage, not on method. Everything in §1–§8 above uses NCBI data and needs no JGI.

### Searching a real carrier assembly for the tRNA — inconclusive, and why

With `Ga0528480` (IMG `3300051193`, listed by the conjecture as a carrier run) in hand: 1,041,515 contigs / 1,074 Mbp, filtered to **11,372 contigs ≥5 kb (109 Mbp)**, searched with Infernal RF00005 at `-E 20` → **726 tRNA hits** (ungapped length min 54, median 73, max 116; 130 hits ≥82 nt).

A first screen reported 73 hits containing `GGTAA`/`CGTAA` — **all false positives of my own screen.** Every one is 72–73 nt (canonical) with the motif sitting at the ordinary anticodon position, e.g. `GTA`, the tyrosine anticodon. An expanded 10-nt loop would make the molecule ~79–80 nt. Restricting to hits ≥80 nt with the motif near the anticodon position leaves **three** candidates at 83–84 nt, and all three carry the motif *outside* the anticodon loop with a long variable arm — the signature of **class II tRNAs (Leu/Ser), which are naturally 83–90 nt**. None is an expanded-anticodon decoder.

**This is a weak negative and must not be read as absence.** Four reasons:
1. Only contigs ≥5 kb were searched — 965 Mbp of shorter contigs were excluded, and a virus-encoded tRNA could sit on a short one.
2. This is a whole soil metagenome; the conjecture's carrier virus is one contig within it, and may not be assembled here at all.
3. My screen is motif-plus-length, **not** a loop-length measurement. The proper measurement failed: on this divergent alignment `SS_cons` carries split stem halves (`<<<..<<`) and Infernal local-end (`~`) columns, so counting contiguous brackets undercounts the stem and mislocates the loop. (The Myxococcaceae measurement in §1b is unaffected — all 63 alignments parsed cleanly, with no silent skips.)
4. No positive control was available here, since no confirmed expanded-loop tRNA sequence is published to spike in.

So: **the conjecture's tRNA was neither confirmed nor excluded in a carrier assembly.** Doing this properly needs either the authors' tRNA sequence as a covariance-model seed, or a loop-length measurement robust to split stems — and, per Gornik, a positive control proving the pipeline can recover a known odd tRNA.

## Reproducing

```
scripts/frame_break.py     # locate a composition breakpoint and in-frame pentamers
scripts/reconstruct.py     # build the five-base-reading protein
scripts/gb_scan.py         # genome-wide scan, all CDSs as their own control
scripts/codon_usage.py     # codon usage across a CDS set
scripts/junctions.py       # frameshift junctions from tblastn HSPs, + pentamer
scripts/loop_len.py        # anticodon-loop length of every cmsearch hit
scripts/cis_scan.py        # T1: SD / slippery / downstream-structure vs controls
scripts/jgi.py             # JDP client; reads the token from $JGI_TOKEN_FILE
```
Data: `NC_008095.1` (eutils); Myxococcaceae 197 assemblies and Streptosporangiaceae 43 complete assemblies via `datasets`; Rfam `RF00005.cm`; tRNA calls via ARAGORN and Infernal 1.1.4.

**Credential handling:** the JGI bearer token was kept in the session scratchpad at mode 600, outside this directory, and read only via `$JGI_TOKEN_FILE`. It is not in any file here, and `index.html` was built before the token was supplied. The token expires 2026-12-19 03:57 UTC; delete the scratchpad copy when done.
