# Falsification plan — "A natural tRNA encoded by soil viruses may decode five bases as one amino acid"

Source: https://conjectures.claude.com/genome-gazing/72 (Genome Gazing #72). Read 2026-12-18.
Note: the page discloses that **a patent application related to the conjecture has been filed**. Assume reagents, alignments and the custom frameshift-tolerant aligner may not be freely available; this plan is written so that nothing in it depends on unpublished material.

---

## 1. The claim, decomposed into things that can individually be killed

Headline hypothesis **H1**: a virus-encoded tRNA with a **10-nt anticodon loop** (central five bases `GGUAA`, or `CGUAA` in a wobble variant) **base-pairs across all five bases of the mRNA quintuplet `UUACC`** (`UUACG`) and inserts **one threonine**, so the downstream triplet frame continues 5 nt later.

H1 is a conjunction. Each conjunct has its own falsifier, and they fail independently:

| # | Sub-claim | Falsified if |
|---|---|---|
| **S1** | The mature mRNA actually contains `UUACC` | Transcripts lack the two extra bases (editing, intron, transcriptional slippage) |
| **S2** | The tRNA is aminoacylated with Thr | It is not a Thr acceptor for the host synthetase (or any synthetase) |
| **S3** | Ribosomes translate through the site | Site acts as a terminator/stall; products truncate there |
| **S4** | Exactly one residue is inserted and the downstream frame is restored | Product carries 0 or 2 extra residues, or a different residue |
| **S5** | Frame restoration is driven **in trans** by this tRNA | It occurs without the tRNA → *cis*-encoded recoding signal |
| **S6** | Pairing involves **all five** positions | Decoding is indifferent to the identity of the two extra bases → the tRNA reads `ACC` and the `UU` is bypassed |

**S6 is the crux.** Everything else in the conjecture is consistent with the alternatives below. S6 is the only sub-claim whose truth makes this a *five-base codon* rather than a frameshift event with extra steps — and the conjecture page concedes it is unproven ("Complementarity does not establish five-base pairing; the tRNA could skip UU and read ACC alone").

### Competing explanations that a decisive experiment must exclude

- **H2 — programmed ribosomal frameshifting.** A *cis* signal (slippery sequence, upstream SD-like element, downstream stem-loop/pseudoknot) drives a +2/−1 shift; the tRNA is irrelevant or acts only as a permissive frameshift suppressor. *The conjecture page lists this as its first limitation, and notes five-base sites in Arctic peat viruses and myxobacterial prophages where the tRNA gene was not found — which is exactly what H2 predicts.*
- **H3 — `ACC` reading plus 2-nt bypass/skipping.** Classical frameshift-suppressor mechanics: the expanded loop lets the tRNA shift the ribosome without pairing across five bases.
- **H3′ — slippage-promoting tRNA acting on a hungry codon. ⟵ THE HYPOTHESIS TO BEAT.** See `FINDINGS.md`. In the proposed host clade `UUA` is the rarest sense codon (rank 2/64, 0.025%, 141× rarer than `ACC`), read by a **single-copy** `tRNA-Leu(UAA)` — the *bldA* architecture. Ribosomes stall there; the +2 register lands on `ACC`/`ACG`, which are 94.6% of all Thr codons. The virus-encoded expanded-loop tRNA then does what Gamper et al. 2021 showed SufB2 actually does — **pairs as a triplet in the 0-frame and slips during tRNA–mRNA translocation** — raising efficiency to the ≥95% per site a capsid gene needs. This explains the motif, the `ACC`/`ACG` split, the myxobacterial and peat cases *and* the tRNA/site co-occurrence, without a five-base codon.
- **H4 — mRNA-level resolution.** RNA editing, splicing or polymerase slippage removes `UU` before translation; no unusual decoding at all.
- **H5 — artifact / non-coding.** Assembly or sequencing error; or the interrupted genes are pseudogenes and never translated. (The reported dN/dS of 0.11–0.13 downstream argues against pseudogenes, but Nei–Gojobori on pooled codons is a crude instrument — see T5.)

> **Citation check.** The page cites Gamper et al. 2021 (ref 2) as background for expanded loops enabling four-base reading. Gamper's conclusion is the opposite: *"Natural post-transcriptional modification of SufB2 in cells prevents it from frameshifting using a quadruplet-pairing mechanism such that it preferentially employs a triplet-slippage mechanism."* Structurally corroborated by Hong et al. 2018 (PDB 5VPO/5VPP): the expanded anticodon stem-loop pairs as a **triplet** in the 0-frame at the A site and the +1-frame at P. The best mechanistic precedent available is evidence *against* quadruplet pairing. **Any version of this conjecture must therefore specify the pairing register — which three bases pair, and what holds the other two — or it has no mechanism to test.**

---

## 2. Design principle

The published evidence is entirely **correlational** (co-occurrence, complementarity, read support). Correlational evidence cannot separate H1 from H3, and separates it from H2 only weakly. So:

> The experiment must be one where **H1 and H3 predict opposite results**, not one where both predict "a single Thr appears."

That experiment exists and is well-precedented: **compensatory mutagenesis across the putative pairing interface**. If five bases pair, then disrupting a site base and restoring the pairing with the matching loop base must rescue decoding. No bypass model predicts rescue — under bypass, the identity of the skipped bases is not read, so there is nothing to compensate.

The conjecture already contains two *natural* hints of exactly this covariation (`CGUAA`↔`UUACG`; marine `GGUCA`/`GGUUA` ↔ `UGACC`/`UAACC`). The plan below turns that observation into a controlled 2×2 — which is the single highest-value thing to do.

### Two quantitative constraints to state before designing anything

**Efficiency.** The 21-kb virus has **seven** sites in one capsid gene. Capsid is needed in hundreds of copies per virion, so the mechanism must run at **≥95% per site** (0.95⁷ = 70%; 0.90⁷ = 48%; 0.80⁷ = 21%; 0.50⁷ = 0.8%). DeBenedictis, Söll & Esvelt 2022 (*eLife* 11:e76941) measured that a *single* engineered quadruplet codon can cut yield below **3%**, and no systematic measurement of quintuplet decoding exists at all. A natural constitutive quintuplet decoder must therefore beat the best engineered quadruplet systems by ~2 orders of magnitude. Say what pays for that, or a reviewer will. *(Note: the inverse of this argument — "honest mechanisms can't be efficient enough, therefore mine" — is precisely what misled Masuda 2010. Treat efficiency as a constraint on every mechanism, not as proof of one.)*

**Parsimony.** What does an extended Thr codon buy that `ACN` does not? In the worked myxobacterial case the same gene already encodes Thr **15×** with ordinary triplets (`FINDINGS.md`). Gornik et al. make the identical objection to *Perkinsus*: conserved Gly and Pro are encoded by ordinary triplets elsewhere in the very same transcripts, so the extended codon explains nothing. If Thr is conventionally encoded nearby in the carrier genes too, then the quintuplet reading is a *description* of a frameshift, not an explanation of a codon — and the real testable claim has to be about regulation, pausing or cost.

---

## 3. Tier 0 — Pre-registered computational tests (no bench; ~3–6 weeks)

Do these **first**. They are cheap, they can falsify H1 outright, and they tell you whether the wet work is worth funding. Register thresholds before looking.

> **Status: T0 has been run in part — see `FINDINGS.md`.** Results so far: (a) the conjecture's full comparative signature (capsid gene, 5-nt site where homologs carry one codon, a homolog with Thr there, restored frame 79–86% identical to intact relatives over 312 aa) is **reproducible in *M. xanthus*, which has no such tRNA**; (b) the motif is predicted by host codon usage alone; (c) a genome-wide scan recovers the same signature in four IS5 transposases, a class that frameshifts via *cis* signals; (d) in the same gene Thr is already encoded 15× by ordinary triplets, and `TTA` occurs nowhere else. **A new test, T7, is now the single cheapest discriminator and should be run first.**

**T8 — host-GC / `UUA`-rarity survey of five-base sites (NEW, now the single cheapest decisive test; see `FINDINGS.md` §1d).**
`UUA` frequency swings ~400-fold with genome GC: rank 62/64 and 5.41% of codons in *S. aureus*, rank 1/64 and 0.013% in *M. xanthus*. So H3′ confines five-base sites to hosts where `UUA` is starved, while H1 — a virus carrying its own decoder — predicts no such dependence, and if anything more sites in AT-rich hosts where the pentamer arises by chance. Every reported system is GC-rich (Streptosporangiaceae 71.2%, Myxococcaceae ≈69%).
*Pre-registered falsifier of H3′, and strong support for H1:* **one confirmed `UUACC` five-base site in a host below ~45% GC**, or more precisely in any host where `UUA` is not among the rarest ~10 codons. Score host `UUA` rarity directly rather than GC, since *T. thermophilus* shows the two can come apart (69.5% GC, `UUA` only rank 12).
*Where to look:* the Arctic peat viruses the conjecture cites. **Confirmed as the right test bed** (`FINDINGS.md` §1f): across 3,352 Logan-assembled peat contigs, 37.6% have `TTA` below 0.1% of codons (starved) and 22.8% above 1% (abundant), so the dataset contains both classes in quantity and can discriminate.

⚠️ **Prerequisite, learned the hard way.** T8 cannot be run without a frameshift-tolerant aligner. Three cheap detection proxies were tried and all failed — composition change points, codon-adaptation scoring, and ORF-junction register tests. The last was disproved by positive control: on *M. xanthus* it found 752 registered `NNACC`/`NNACG` pentamers and **zero** `TTACC`, because gene callers read straight through these frameshifts (the +2 frame runs 85 codons without a stop, so frame 0 never closes and no ORF junction exists). **Budget for building or obtaining the aligner before planning any site survey.**

**T7 — codon-usage and tRNA-gene-dosage audit of the carriers themselves (free).**
This is the analysis that broke the *Perkinsus* case open after 12 years, and it has not been reported for these viruses. For every carrier and non-carrier lineage compute: the frequency of `UUA` in that genome's own genes; whether `UUA` occurs anywhere *other* than at five-base sites; the `ACC`/`ACG` vs `ACU`/`ACA` ratio; and the host's `tRNA-Leu(UAA)` gene copy number.
*Pre-registered falsifier of H1:* if `UUA` is near-absent from carrier genes except at five-base sites, and the host carries a single-copy `tRNA-Leu(UAA)`, then the hungry-codon mechanism is sufficient and H1 is not required by the data. *Prediction under H1:* `UUA` should be used normally elsewhere, because a dedicated quintuplet decoder does not require `UUA` to be scarce.

**T1 — *cis*-element scan (direct test of H2).**
Extract ±60 nt around every five-base site. Against matched controls (in-frame `NNACC`/`NNACG` sites with intact triplet frames; dinucleotide-preserving shuffles; flanking windows from the same genes), test for:
- slippery heptamers / homopolymeric runs at the shift site,
- SD-like complementarity to the host 16S anti-SD at spacing −10 to −16,
- downstream secondary structure (minimum free energy and pseudoknot prediction, 3′ window 0–30 nt).

*Pre-registered falsifier of H1:* a consistent SD-like or structural signal present at ≥70% of sites and significantly enriched over controls (permutation p < 0.01) → H2 is live and H1 loses its main support.
*Prediction under H1:* no enrichment. The absence is itself publishable support.

**T2 — Phylogenetically controlled covariation (the strongest purely computational test of S6).**
The page's own probability for the `CGUAA`/`UUACG` link is **~0.28** — i.e. not significant, because it is **one evolutionary event**. Fix this by counting *independent* events across the soil family and the marine alanine-type family jointly, with Pagel-style correlated-evolution tests or tree-conditioned permutation (not naive site counting, which inflates n by shared ancestry).
*Pre-register:* H1 requires ≥3 independent loop↔site co-changes with correlated-evolution support (e.g. log-BF > 5, or permutation p < 0.01).
*Falsifier:* loop variant and site variant are uncorrelated once phylogeny is controlled. The marine Yap Trench observation (second base changing together with the matching loop base, at 4 sites in 3 genomes, with 16 + 2 supporting read pairs) is the best existing candidate — establish whether those are one event or several.

**T3 — Exhaustiveness test.**
Under obligate five-base decoding, in-frame `UUACC` inside carrier ORFs should essentially always align as one residue. Count in-frame `UUACC` in carrier genes that align *perfectly in triplet frame*. The page reports 2 of 40 as triplet/mixed.
*Pre-register:* >25% triplet-readable in-frame sites falsifies obligate decoding (it remains compatible with partial-efficiency decoding, so this bounds efficiency rather than killing H1 — state that in advance so the result is not over-read).

**T4 — Artifact audit (H5).**
Independently of the authors' pipeline, re-pull the raw runs (`SRR14194035`, `SRR14194062`, `SRR14194065`, `PRJNA691683`; carrier runs `SRR27234830`, `SRR11835592`, `SRR35907313`, …) and check the extra bases for: strand balance, position-within-read distribution, platform diversity, adjacency to homopolymers, and duplicate-collapsed counts.
*Falsifier:* extra bases enriched at read ends, on one strand, or on one platform. The reported 174 reads / 99 distinct fragments and the independent 1,051 reads / 13 sites make this unlikely — confirm it rather than assume it.

**T5 — Selection, done properly.**
Re-estimate dN/dS with a codon-substitution model (codeml / HyPhy, site positions masked), upstream vs downstream of shared sites, instead of pooled Nei–Gojobori.
*Falsifier of "not pseudogenes":* downstream ω ≈ 1 with confidence intervals excluding strong constraint.

**T6 — Charging-identity prediction (feeds S2).**
Check the viral tRNA for Thr identity elements against the proposed host clade's ThrRS (Streptosporangiaceae — note the page reports the tRNA family was **absent** from 558 host-clade genomes, so host charging is an assumption, not an observation). Output: a prediction of whether *E. coli* ThrRS will charge it, which determines whether Tier 1 can use a plain *E. coli* host or must go to flexizyme charging.

---

## 4. Tier 1 — The decisive experiment: compensatory-pairing reporter matrix

**Format.** Dual-reporter recoding cassette (Grentzmann/Atkins type): `NanoLuc — [native viral context with the 5-nt site] — firefly luciferase`, with the C-terminal reporter cloned in the **+2 frame** relative to the N-terminal ORF. N-terminal signal reports all initiation events; C-terminal signal reports only recoding events; the **ratio is the decoding efficiency**, internally normalised for copy number, transcription and initiation. Include an in-frame fusion as the 100% reference and a no-site construct as 0%.

**Host.** *E. coli* (expanded-loop 4-base decoding is known to work there — refs 1, 2). The native host is uncultured, so heterologous expression is the only realistic route; see §7 for what that costs interpretively.

**Experiment 1a — run this before the mutant panel: the Leu-tRNA dosage control.**
Assay the wild-type construct across a gradient of `tRNA-Leu(UAA)` supplied from a second compatible plasmid (and, in the other direction, in a strain where it is depleted or conditionally expressed).
- If decoding efficiency **collapses when Leu-tRNA(UAA) is supplied in excess**, the event is hungry-codon-driven (H3′) and the viral tRNA is at most an efficiency booster.
- If efficiency is **largely insensitive** to Leu-tRNA dosage, the viral tRNA is outcompeting Leu-tRNA on its own terms, which is what H1 requires.

This is one cloning step and one plate, it is the cheapest discriminator available at the bench, and it tests the hypothesis that `FINDINGS.md` shows is currently the leading rival. Do not run the full matrix first.

**The matrix.** Two axes, crossed:

*tRNA axis (plasmid-borne, own promoter + processing ends):*
1. none (empty vector)
2. viral tRNA, `GGUAA` loop (wild type)
3. viral tRNA, `CGUAA` loop (natural wobble variant)
4. loop point mutants at the two **`UU`-facing adenosines** — the positions that only matter under H1 (A→C, A→G, A→U at each)
5. 7-nt-loop version (loop contracted to canonical length) — negative control
6. anticodon-swapped control (acceptor identity kept, central triplet changed)

*mRNA site axis (single-nucleotide scan of all five positions, ≥15 variants):*
- `UUACC` (WT), `UUACG`
- position 1 and 2 variants: `AUACC`, `CUACC`, `GUACC`, `UAACC`, `UCACC`, `UGACC` …
- position 3–5 variants (the `ACC` triplet): expected to kill decoding under *both* H1 and H3 — these are the internal positive controls that the assay is sensitive
- length scan with `ACC` fixed: 3-, 4-, **5-**, 6-, 7-nt sites

**What each hypothesis predicts**

| Observation | H1 (5-base pairing) | H3 (ACC + 2-nt bypass) | H3′ (slip on hungry codon) | H2 (cis frameshift) |
|---|---|---|---|---|
| C-terminal signal with no tRNA | ≈ 0 | ≈ 0 | **low but non-zero** | **present** |
| Site positions 1–2 mutated | decoding lost | **tolerated** | lost only if `UUA` identity lost | depends on slipperiness |
| Loop mutated at `UU`-facing bases | decoding lost | **no effect** | no effect | no effect |
| **Compensatory loop+site double mutant** | **restored** | not restored | not restored | not restored |
| Length scan | **sharp optimum at exactly 5** | broader tolerance | broader tolerance | — |
| Downstream (+1) codon identity varied | little effect | **strong effect** (landing site) | strong effect | — |
| **Excess Leu-tRNA(UAA) supplied** | little effect | little effect | **collapses** | little effect |
| `UUA`→synonymous rare Leu codon (`CUA`) at site | decoding lost | decoding lost | **partly retained** | — |

**The result that decides it:** compensatory restoration. Pre-register the criterion now —

> H1 is falsified if **none of ≥4 independent compensatory pairs** at site positions 1–2 shows restoration, where restoration = ≥3-fold over the non-compensated single mismatch **and** ≥30% of wild-type efficiency, in ≥3 biological replicates, *while* the assay is demonstrably working (see false-negative guards, §7).

**Positive controls for assay sensitivity** — run in parallel, with exact sequences taken from the primary papers, not from memory:
- `sufJ`-type four-base `ACCN` decoding in *Salmonella*/*E. coli* (ref 1, Bossi & Smith 1984)
- `SufB2` (ref 2, Gamper 2021) — also the reagent for the modification arm, since its natural modification blocks four-base pairing
- an engineered five-base decoder (refs 4, 6 — Hohsaka 2001; Anderson 2002)

Blind the plate layout and have the mutant panel constructed and assayed by someone who does not know which pairs are the compensatory ones.

---

## 5. Tier 2 — Chemical identity of the product (tests S3, S4)

Purify the reporter from the WT condition; intact-mass plus bottom-up LC-MS/MS; require a **junction-spanning peptide**. Search a database containing *all* interpretations: one-Thr insertion, two-residue triplet reading, each alternative frame, and truncation.

*Falsifiers:* the junction peptide carries two extra residues (→ no recoding), a non-Thr residue (→ wrong charging, S2 fails), or products truncate at the site (→ S3 fails).

**State the limit plainly: MS cannot separate H1 from H3.** Both insert one Thr and restore frame; the product is identical. MS is confirmation that *something* recodes and what it inserts — the genetics in Tier 1 is what assigns the mechanism. Do not let a clean MS result be reported as evidence for five-base pairing.

---

## 6. Tier 3 — Reconstituted translation (removes every host confounder)

PURE-type reconstituted *E. coli* system; mRNA carrying the site; the **only** candidate reader supplied is the in-vitro-transcribed viral tRNA.

- **Charging:** two routes in parallel — (a) *E. coli* ThrRS, which tests S2 directly; (b) flexizyme charging with Thr, which bypasses identity elements entirely so that a charging failure cannot masquerade as a decoding failure.
- **Readout:** toeprinting / primer-extension inhibition to place the ribosome at nucleotide resolution before and after the site — direct physical evidence of how many bases were consumed, rather than inference from product length. Plus product mass.
- **Why it matters:** if no full-length product forms in a minimal system where the viral tRNA is the only possible reader, the phenomenon requires factors or *cis* elements absent here → H1 weakens sharply in favour of H2.
- **Kinetic supplement (secondary):** ternary-complex binding to ribosomes programmed with `UUACC` vs `UU`-mismatched variants. Five-base pairing predicts measurably tighter binding to the matched message; bypass predicts indifference.

**Modification arm** (the conjecture's own stated follow-up — t6A37, refs 2, 11). ANN-decoding tRNAs carry a threonylcarbamoyl group at position 37, and in SufB2 natural modification *prevents* four-base pairing. Test: (a) LC-MS/MS nucleoside analysis of gel-purified viral tRNA isolated from *E. coli* — is it t6A-modified? (b) compare decoding efficiency with unmodified in-vitro transcript vs cell-derived tRNA, and in a t6A-deficient background (`tsaB`/`tsaD`/`tsaE`). *Prediction:* unmodified > modified. **Label this mechanistic, not decisive** — either outcome leaves H1 standing; it speaks to how such codons could evolve, which is the interesting downstream question.

---

## 6b. Tier 3b — Does the tRNA exist as a mature, charged molecule? (the test that settled *Perkinsus*)

**A tRNA gene predicted from a metagenomic contig is not a tRNA. It is an ORF-adjacent hairpin until shown otherwise.** The *Perkinsus* extended-anticodon hypothesis survived 12 years purely because nobody looked; when Gornik et al. 2022 finally did, it died in one paragraph.

Use their method. **LOTTE-seq** (Erber et al. 2019) — 3′-CCA-selective sequencing of the mature tRNA pool — on total RNA from carrier-rich soil, or from the host if it can be cultured. This is **sequence-agnostic**: it captures mature CCA-ended tRNAs without a homology model, so it recovers oddly-shaped tRNAs that `tRNAscan-SE` would reject. Gornik's design is worth copying in full:

1. LOTTE-seq to high coverage;
2. `tRNAscan-SE` on the output, **then manual inspection + RNAfold + BLASTn of everything tRNAscan rejected** — because tRNAscan alone is circular, modelling only canonical tRNAs;
3. a **positive control** demonstrating the pipeline recovers a known non-canonical decoder (Gornik recovered the `TCA`-anticodon Trp suppressors that explain *Perkinsus*'s TGA→Trp recoding).

Then the two further requirements the conjecture's evidence does not yet meet:
- **Processing:** the 10-nt-loop transcript is 5′/3′ processed and CCA-added.
- **Charging with Thr:** acid-urea gel Northern, or periodate oxidation/β-elimination. *If the tRNA is not Thr-charged, the whole alignment argument — "the restored residue is usually Thr" — loses its basis.*

*Falsifier of H1:* the gene is not represented in the mature CCA-ended pool despite adequate coverage and a working positive control. This is a clean, cheap, decisive negative, and it is the test most likely to settle the matter fastest.

## 7. Tier 4 — Does it actually happen in soil? (tests the natural claim, not the capability)

Tiers 1–3 can only establish that the tRNA *can* do this in *E. coli*. The conjecture is about nature.

- **Targeted metaproteomics** on archived soil from the carrier-rich runs (`PRJNA691683` and the carrier run list). Custom DB with both interpretations. Require junction-spanning peptides. *Falsifier:* junction peptides matching the triplet interpretation, or abundant flanking peptides from the same protein with the junction never recovered (→ truncation at the site).
- **Long-read direct RNA-seq (ONT) with capture-probe enrichment** for carrier capsid transcripts → tests **S1**. *Falsifier:* mature transcripts lack the two extra bases (H4). The existing transcript evidence is **two molecules** — the page says so itself. This is the weakest link in the published case and the cheapest to strengthen or break.
- **Amplicon re-sequencing** of the locus from original soil DNA with a high-fidelity polymerase → independent of all assembly software (H5).

Feasibility caveat: these depend on archived material still existing. Scope Tier 4 by first asking the sample custodians (JGI / the PRJNA691683 depositors) what remains, *before* planning around it.

---

## 8. False-negative guards — what counts as "didn't work" vs "falsified"

A falsification plan is only honest if it says in advance when a negative result means nothing. H1 must **not** be called falsified if:

1. The viral tRNA is not transcribed/processed in *E. coli* — verify by Northern blot before interpreting any negative.
2. The viral tRNA is not charged — verify by **acid-urea gel Northern**. If uncharged, the *E. coli* arm is uninformative; go to flexizyme/PURE.
3. The positive controls (`sufJ`, `SufB2`, engineered 5-base decoder) fail in the same run — the assay is out.
4. Host competition masks the effect: at `UUACC` the A site presents `UUA`, so Leu-tRNA(UAA) competes in the triplet frame. Expect **partial** efficiency, possibly low single-digit %. Pre-specify the detection floor and power the assay for it; a 2% efficiency is biologically real and must not be scored as zero. (Varying Leu-tRNA levels is a supportive discriminator between H1 and hungry-codon bypass, but weak — treat as corroborative only.)
5. *E. coli* modification enzymes block pairing — hence the t6A-deficient background and the unmodified in-vitro transcript. A negative in modified *E. coli* alone is not a falsification.

---

## 9. Order of work, and the one experiment to run if you can only run one

1. **T7** — the codon-usage/tRNA-dosage audit. Free, days, and it is the analysis that resolved the closest precedent. Partly done already (`FINDINGS.md`); finish it on the carrier lineages themselves.
2. **Tier 0 (T1, T2, T4)** — weeks, compute only; T1 or T2 can kill H1 before any money is spent.
3. **Tier 3b** — LOTTE-seq for the mature charged tRNA. Cheap, fast, and the single most likely test to settle it, in either direction. **Promote this above the mutant panel.**
4. **Experiment 1a** — the Leu-tRNA dosage control. One cloning step.
5. **Tier 1** — the compensatory matrix. ~4–8 months, blinded.
6. **Tier 2** in parallel with late Tier 1.
7. **Tier 3** if Tier 1 is positive or ambiguous.
8. **Tier 4** opportunistically, gated on sample availability.

**If only one:** the **compensatory loop↔site double-mutant pair** in the dual-reporter assay, with MS on the wild-type product. That single result separates H1 from H3/H3′ and from H2 simultaneously, which nothing in the published evidence does.

**If only one and the budget is small:** LOTTE-seq (Tier 3b). It cannot confirm five-base pairing, but it can falsify the premise that there is a tRNA at all — and that is where the precedent says this class of hypothesis actually breaks.

---

## 10. Pre-registration

Register, before data collection: the mutant panel; the efficiency thresholds in §4; the T1–T5 statistical thresholds in §3; the blinding scheme; and the false-negative criteria in §8. The conjecture page itself distinguishes pre-specified from post hoc choices (it discloses four post hoc choices: ±1 codon site tolerance, the second capsid family, an extra sequence database, and the side of the capsid gene defining non-carriers). Hold the replication to at least that standard.

---

## References as numbered on the conjecture page

1. Bossi & Smith 1984, PNAS — suppressor *sufJ* (*Salmonella*)
2. Gamper et al. 2021, Nat Commun — SufB2 tRNA mechanism
3. Szabóová et al. 2018, FEMS Yeast Res — *Kazachstania sinensis* mitochondrial +1C frameshift
4. Hohsaka et al. 2001, NAR — five-base codons
5. Atkins & Björk 2009, MMBR — frameshift suppressors
6. Anderson et al. 2002, Chem Biol — codon/anticodon size limits
7. Masuda et al. 2010, NAR — *Perkinsus marinus* cox1 frameshifts
8. Zhang et al. 2011, PLoS ONE — *Perkinsus* spliced leaders and frameshifts
9. Gornik et al. 2022, MBE — *Perkinsus* frameshifts; no extended-anticodon tRNAs found
10. Atkins et al. 2016, NAR — ribosomal frameshifting review
11. Kimura et al. 2014, NAR — t6A methyltransferase in *E. coli*

Note refs 7→9: a natural five-base-decoding candidate has been proposed before (*Perkinsus*) and a later study failed to find the extended-anticodon tRNA. Read 7, 8 and 9 together before designing — that sequence of papers is the closest precedent for how this conjecture could fail.

## Additional references this plan depends on

- **Gornik et al. 2022**, *Mol Biol Evol* 39(10):msac191, doi:10.1093/molbev/msac191 — the paper that ended the *Perkinsus* tRNA hypothesis. Method to copy: LOTTE-seq of the mature CCA-ended tRNA pool + manual inspection of everything tRNAscan-SE rejected + a positive control. Also the source of the unused-codon model and of the parsimony objection.
- **Erber et al. 2019** — LOTTE-seq, the 3′-CCA-selective tRNA sequencing method.
- **Hong, Sunita, Maehigashi, Hoffer, Dunkle & Dunham 2018**, *PNAS* 115(44):11226–11231, PDB **5VPO/5VPP** — structures showing an expanded anticodon stem-loop pairing as a **triplet** in the 0-frame at the A site and the +1-frame at P. The direct structural case against quadruplet pairing.
- **DeBenedictis, Söll & Esvelt 2022**, *eLife* 11:e76941, doi:10.7554/eLife.76941 — a single quadruplet codon can reduce protein yield below 3%. The quantitative ceiling.
- **Wú, Mühleip, Gruhl, Sheiner, Maréchal & Amunts 2024**, bioRxiv 2024.05.25.595893, PDB **9FQ7/9FQ8** — 2.1 Å cryo-EM of the *P. marinus* respiratory supercomplex; 19 frameshift junctions read directly from side-chain density, including three +2 events. **Preprint, not peer-reviewed.** This is how the *Perkinsus* product was finally proven — 14 years after the authors themselves named protein-level evidence as the required test. If you get structure, read the density.
- **Sakamoto et al. 2021**, PMID 34051022 — *Perkinsus* nuclear transfection works; mitochondrial transformation does not exist. Why no compensatory mutagenesis was ever possible there. **Your system has no such excuse:** the viral tRNA and its site can both be put on plasmids in a heterologous host, which is exactly why the compensatory experiment is obligatory here.
