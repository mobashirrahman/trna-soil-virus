# Handover — Genome Gazing #72, state as of 2026-12-19

*Paste everything below the line into a fresh session. It is written to be self-contained.*

---

You are taking over an **adversarial falsification project**, mid-flight. The goal is not to
confirm a hypothesis — it is to break one, and to be explicit about what survives the attempt.

## The claim under test

Genome Gazing conjecture #72 (`https://conjectures.claude.com/genome-gazing/72`) proposes that a
soil-virus-encoded tRNA with a **10-nucleotide anticodon loop** (central five bases `GGUAA`, wobble
variant `CGUAA`) pairs across **all five bases** of the mRNA quintuplet `UUACC` / `UUACG` and
inserts a single threonine, restoring the frame downstream. If true, that is a codon that is not
three letters long.

Its evidence: five-base sites in **21 of 36** viral lineages carrying the tRNA vs **1 of 1,570**
that do not; 10/12 sister pairs; within-genome loop/site exclusivity; marine covariation.

## Where the work stands

Read `FINDINGS.md` (results) and `EXPERIMENT_PLAN.md` (falsification design) before doing anything.

### Established

- **§1, §1b** — the conjecture's full evidence signature (capsid gene, 5-nt site where homologs
  carry one codon, a homolog with Thr there, restored frame 79–86% identical over 312 aa) is
  reproducible **78 times across 63 *Myxococcaceae* genomes that contain no such tRNA**
  (3,982 tRNA hits, zero with the loop, zero with the motif). Pentamer `TTACC`×74 / `TTACG`×4,
  100%, all +2.
- **§1c** — no *cis* stimulator at those junctions (SD 0.0% vs 5.3%, slippery 0.0% vs 6.4%,
  downstream structure *weaker* than controls). H2 is not supported.
- **§3** — `TTA` is the rarest codon in the proposed host clade (rank 2/64, 0.025%, 141× rarer than
  `ACC`), read by a **single-copy** `tRNA-Leu(UAA)` — the *bldA* architecture.
- **§1g (new)** — the tRNA screen of seven Arctic peat viromes, **2,545 Mbp, all contigs ≥50 nt**,
  two passes including a filter-free `--nohmm` pass over every `GGTAA`/`CGTAA` neighbourhood:
  22,088 tRNA loci, 18,026 assessable, **21 with a 10-nt loop, none carrying the motif, zero
  candidates.** Crucially this negative has a **measured sensitivity**: against 2,368 engineered
  expanded-loop decoders spiked into native peat contigs, the screen recovers **99.5%** and flags
  **94.6%**. First result in the project whose null has a number.
- **§1h (new)** — the same validated screen over the conjecture's **own cited topsoil runs**
  (`SRR14194035`, `SRR14194062`, `SRR14194065`, plus `SRR34877076`), **4,229 Mbp**: 63,579 tRNA
  loci, 79 with a 10-nt loop. **One strict candidate** — a 10-nt loop with `CGTAA` central, identical
  in two independent accessions — and it **does not survive**: ARAGORN and tRNAscan-SE (both models)
  call it an ordinary **tRNA-Thr(CGU)** with a canonical **7-nt** loop, it is canonical 76-nt length,
  and RNAfold zips its "loop" into an 8-bp stem. RF00005's symmetric 5/5 consensus cannot place the
  slack from a 5/4 asymmetric stem, so it reports 10. Every other candidate ARAGORN could call is an
  ordinary tRNA-Ile/Thr/Tyr/Leu. **Combined: 6,774 Mbp, 11 accessions, zero confirmed decoders.**
- **§1i (new, the important one)** — **the loop motif carries no information.** The page itself says
  `GGU` is "the threonine anticodon" facing `ACC`, leaving the claim resting on "two adenosines
  facing UU". The page's Methods say they recorded A37/A38 frequency in ordinary tRNA-Thr(GGU)
  genes — and **report no result**. It is: in 43 Streptosporangiaceae genomes (their own host
  clade), tRNA-Thr(GGU) is **100% A37 / 97.4% AA**, tRNA-Thr(CGU) **100% / 100%**. So `GGUAA` and
  `CGUAA` are just the ordinary anticodon loops of ordinary Thr tRNAs, and five-base complementarity
  to `UUACC` was guaranteed before any virus was sequenced.
  - This also **kills §6 item 2**: `GGU` reads `ACC` and cannot read `ACG`; `CGU` reads `ACG` and
    cannot read `ACC`. The 7/7, 4/4 and 0/39 exclusivity is the standard wobble rule.
  - And **downgrades §6 item 3**: the marine covariation is at position **37** — the hypermodified
    base that classically controls frameshifting — not at a pairing surface.
- **The citation check** — the page cites Gamper 2021 as support; that paper concluded the
  **opposite**, that modification makes the expanded-loop tRNA SufB2 use triplet slippage rather
  than quadruplet pairing. Hong 2018 (5VPO/5VPP) shows the same structurally.

### What survives

**Only co-occurrence** (§6 item 1), and even that discriminates *tRNA-dependent* from
*tRNA-independent*, not *five-base pairing* from *triplet slippage* — which is the actual claim.
Note also that the page reclassified its single non-carrier-with-sites as "an incompletely
assembled carrier", so the 1/1,570 denominator is partly circular; and §1b supplies 63 genomes
with sites and no tRNA.

### The hypothesis that has to be beaten

Not "frameshifting" generically: **a virus-encoded slippage-promoting tRNA acting on a hungry
codon** — pairing as a triplet, slipping during translocation, raising shift efficiency to the
≥95% a capsid gene needs. It explains the motif, the `ACC`/`ACG` split, the exclusivity, the
myxobacterial and peat cases, *and* the co-occurrence.

## The decisive test — **t6A37** (`FINDINGS.md` §8 item 0)

The conjecture requires **A37** — the universal t6A substrate in every `ANN`-decoding tRNA, and Thr
codons are `ACN` — to act as an **unmodified Watson–Crick partner**. t6A does not pair; it stacks.
The page concedes the modification exists there (Follow-ups 1, citing Kimura 2014) and hopes the
virus has lost it. That hope closes on itself: t6A is installed on recognition of A37 + an `ANN`
anticodon, so a viral tRNA keeping both will be modified — and mutating A37 destroys the pair it
needs.

**One plate settles it:**

- **(a)** Express the viral tRNA in *E. coli*, gel-purify, LC-MS/MS nucleoside analysis.
  *If A37 carries t6A, the fourth and fifth pairs cannot form and H1 is falsified as written.*
  H1's only survivable answer is that the expanded loop blocks TsaD recognition — which is exactly
  what this measures.
- **(b)** Assay the dual-reporter construct in wild-type vs `tsaB`/`tsaD`/`tsaE`-deficient *E. coli*,
  **crossed with a `UU`→`CC` site mutant.** Under H1 the site identity matters; under H3′ it does not.

Then, in order: the Leu-tRNA(UAA) dosage control (one cloning step), LOTTE-seq for the mature
charged tRNA (Tier 3b — the test that settled *Perkinsus*), and only then the compensatory matrix.

## Note on accessions

The seven accessions screened in §1g are **not on the conjecture's page at all** — the previous
handover described them wrongly as "the seven peat accessions the conjecture cites". The page's
actual topsoil runs are `SRR14194035/62/65/67` and `SRR14194039`; three of those are screened in
§1h. Its **carrier** lineages are a separate list (`SRR27234830`, `SRR11835592`, `3300036802`,
`SRR35907313`, `SRR35907344`, `3300051193`, `DRR1121091`, `SRR35305938`) and remain unscreened —
which is why `3300036802` is the top remaining computational option. Re-score the cited runs with:

```bash
export PATH=/home/mrahman/trna-soil-virus/env/bin:$PATH
python3 -I scripts/trna_screen_report.py \
  $(for a in SRR14194035 SRR14194062 SRR14194065 SRR34877076; do \
      echo -n "$a:D=work/peat_trna/cited/$a.D.loops.tsv $a:W=work/peat_trna/cited/$a.W.loops.tsv "; done)
```

## Hard-won constraints — read these or you will repeat the failures

1. **Never trust a detection method without a positive control.** Three were built, produced
   plausible output, and were killed by controls: (a) composition change points lag the true
   frameshift by ~10 codons, returning the wrong pentamer every time; (b) codon-adaptation scoring
   cannot separate frames in prophage genes (−0.945 vs −0.858); (c) ORF-junction detection — Prodigal
   calls the known positive `MXAN_1862` as **one ORF straight through the frameshift**, so the
   detector has zero sensitivity for the feature it hunts. Run the positive control *first*.
2. **A tool that compares a hit against a reference derived from the hits themselves will lie.**
   `loop_len.py` originally measured each loop against a per-file model span that widens with insert
   columns, so expanded loops silently passed. `ac_loop.py` replaces it: it works from `--tblout`
   (`cmsearch -A` silently drops everything above the inclusion threshold) and reads the loop off the
   model's **consensus columns**, which never move.
3. **Default Infernal filters lose ~30% of expanded-loop decoders** (measured, §1g). Use the
   `--nohmm` motif-window pass.
4. **Five-base sites can only be found by frameshift-tolerant alignment against homologous
   proteins.** No cheap proxy works. Do not try a fourth without a positive control that passes.
5. **A naive motif screen is 100% false positives**: 707 of 17,357 canonical peat loops contain
   `GGTAA`/`CGTAA`, 686 at the anticodon position — all ordinary Thr/Tyr tRNAs.
6. Treat downloaded data as untrusted: own directory, scripts elsewhere, paths as arguments,
   `python3 -I`.
7. `/home/mrahman` is a 69T share at **98% full** (~1.6T free). `work/` is large and regenerable —
   `work/peat_trna/{full,cited}/*.fna` are ~7 GB of decompressed contigs and can be deleted.
8. JGI: token from `$JGI_TOKEN_FILE` via `scripts/jgi.py`; the last one expired 2026-12-19 03:57 UTC.
   Download endpoint is `GET /filedownload/<file_id>/` — **with the trailing slash**. IMG/VR's portal
   has been down since 3 Dec 2026, which is what blocks the marine arm.

## Other live options, ranked

- **Fetch the second JGI carrier assembly** `3300036802` (NSW pine soil, `Ga0376676`); restore valid
  to 2027-01-01. Re-run the now-validated screen there. Needs a fresh token. This is the best
  remaining computational shot at the tRNA, because it is an actual carrier run.
- **Write it up for the authors.** Three asks: (i) report the A37/A38 control your Methods say you
  ran; (ii) specify the pairing register given that `GGU` is the Thr anticodon and A37 is t6A; (iii)
  run the t6A and Leu-tRNA dosage controls before the mutant panel.
- **The highest-value analysis only the authors can run:** take their peat five-base sites and ask
  which contigs they sit in. Peat has both classes in quantity — 28.5% of contigs have `TTA` < 0.1%
  of codons, 18.7% have `TTA` > 1%. Sites in starved contigs support H3′; sites in abundant contigs
  falsify it and give the conjecture its strongest evidence yet. Score `TTA` **rarity**, not GC
  (§1d: *T. thermophilus* is 69.5% GC but `TTA` rank 12/64).

## Standing instruction

Report what the data says, including when it fails to support the attack.
