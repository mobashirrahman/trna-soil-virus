# Does a soil virus decode a five-base codon?

An adversarial computational test of **Genome Gazing conjecture #72** — the claim that a
soil-virus-encoded tRNA with a **10-nucleotide anticodon loop** base-pairs across all five
bases of an mRNA quintuplet (`UUACC` / `UUACG`) and inserts a single threonine.

**Result: no such molecule is detectable in 6,774 Mbp of soil virome, at a measured screen
sensitivity of 94.6% — and the complementarity offered as evidence for it is the default
state of an ordinary threonine tRNA.**

![Three-panel summary of the screen: measured sensitivity by scaffold score, the detection funnel from 85,667 tRNA loci down to zero confirmed decoders, and 100% adenosine-37 occupancy in host-clade threonine tRNAs](figure.svg)

---

## The claim under test

The conjecture proposes that the five central bases of the tRNA's expanded loop (`GGUAA`,
wobble variant `CGUAA`) pair with the mRNA quintuplet `UUACC`/`UUACG`, so that translation
advances five nucleotides in one step. Its own page states the register: *"the threonine
anticodon GGU facing ACC, and two adenosines facing UU."*

The competing explanation — **H3′**, the hypothesis to beat — is that this is ordinary
**triplet** decoding followed by classical +2 ribosomal slippage on a hungry codon, with
the tRNA acting as a slippage promoter rather than a five-base reader. Both models predict
the same sequence motif. They differ on whether positions 37–38 *pair*.

## What was done

A covariance-model screen (Infernal 1.1.4, Rfam `RF00005`) over all contigs ≥50 nt from
**11 virome accessions**, in two passes: default filters, and a filter-free `--nohmm` pass
over motif windows. Anticodon-loop length is read off the model's **consensus columns**
after per-hit realignment with `cmalign`, never off a per-file span.

| screened | accessions | Mbp |
|---|---|---|
| Arctic peat viromes | 7 | 2,545.0 |
| the conjecture's own cited topsoil runs (3 of 5) + 1 bonus | 4 | 4,229.1 |
| **total** | **11** | **6,774.1** |

Because three earlier detection methods in this project failed their controls, nothing here
is reported without one. **592 real peat tRNAs were taken in native contig context and had
their anticodon loop replaced by a 10-nt loop carrying the claimed motif** — 2,368
engineered positives. The screen recovers **99.5%** of them and flags **94.6%** by its own
candidate criterion (panel A). A null result therefore carries a number: for a decoder of
the claimed architecture on any contig in these 6,774 Mbp, P(missed) ≈ 0.05.

## Result

**Zero confirmed expanded-anticodon decoders** (panel B). Of 85,667 tRNA loci, 74,565 were
structurally assessable, 100 had a 10-nt anticodon loop, and **one** carried the motif in
the claimed register — in the conjecture's own cited data, with the identical 76-nt sequence
recovered from two independent accessions, so not an assembly error.

It does not survive inspection. Four methods with independent failure modes all call it an
ordinary **tRNA-Thr(CGU)** with a canonical **7-nt** loop:

| method | call |
|---|---|
| ARAGORN | `tRNA-Thr (cgt)`, 76 nt |
| tRNAscan-SE, bacterial model | `Thr`, `CGT` at 33–35, score 55.0, loop 7 nt |
| tRNAscan-SE, general model | identical, score 50.1 |
| RNAfold, anticodon arm | 8-bp stem, 4-nt loop (ΔG −19.6) |

The molecule is canonical length, with no room for three extra loop bases. tRNAscan draws a
**5/4 asymmetric** anticodon stem; `RF00005`'s consensus requires a symmetric 5/5 stem, so
`cmalign` has nowhere to put the slack and pushes it into the loop, reporting 10. That is a
failure mode of fixed-architecture consensus parsing, not biology.

### The motif carries no information

The conjecture's Methods say the adenosine frequency at positions 37–38 of ordinary
tRNA-Thr(GGU) genes was recorded. **No result for that control appears on the page.** Here
it is — `tRNAscan-SE` over 43 complete genomes of the proposed host clade, 2,556 tRNA genes:

| gene | n | A37 | `AA` at 37–38 |
|---|---|---|---|
| tRNA-Thr(GGU), reads `ACC` | 39 | **100%** | 97.4% |
| tRNA-Thr(CGU), reads `ACG` | 44 | **100%** | 100% |
| tRNA-Thr(UGU) | 38 | 100% | 100% |
| tRNA-Tyr(GUA) | 48 | 100% | 95.8% |
| *all tRNA genes* | 2,556 | 76.1% | — |

Given a threonine tRNA whose anticodon reads the landing codon, the next two bases are `AA`
with probability ≈ 1. `AA` is automatically complementary to the `UU` that the slippage
model independently requires at the stalling codon. **Five-base complementarity was
guaranteed before any virus was sequenced** (panel C).

The same reading dissolves the reported loop/site exclusivity: anticodon `GGU` reads `ACC`
and *cannot* read `ACG`; `CGU` reads `ACG` and *cannot* read `ACC`. That is the standard
wobble rule, not evidence of five-base pairing.

A related trap, quantified: **707 of 17,357 canonical 7-nt loops (4.07%) already contain
`GGTAA`/`CGTAA`**, 686 of them at the anticodon position. A naive motif-plus-length screen
reports all 707 as hits, and every one is an ordinary threonine or tyrosine tRNA.

## What this does and does not show

Stated plainly, because the distinction matters:

- **It does show** that a decoder of the described architecture is not present in these
  6,774 Mbp at 94.6% sensitivity, and that the published complementarity is not evidence
  for five-base pairing over triplet slippage.
- **It does not show** that no such molecule exists. **None of the 11 accessions is a run
  the conjecture claims *carries* the tRNA** — the carrier list is separate and unscreened.
  This is a negative about soil viromes generally, not about the carrier lineages.
- **Sensitivity has a floor.** Detection is scaffold-dependent: ~98–100% above 55 bits, but
  **0% below 25 bits** (n=12). A sufficiently divergent decoder is invisible to this screen,
  and the control is built by mutating *canonical* tRNAs, so it cannot measure sensitivity
  to a molecule that is also divergent elsewhere.
- **No sequence of the conjecture's tRNA is published**, so everything here reasons about
  the molecule as described, not as sequenced.
- One line of the original evidence — **co-occurrence** of tRNA and sites — is untouched by
  this work. It separates *tRNA-dependent* from *tRNA-independent*, not five-base pairing
  from triplet slippage.

## The decisive experiment: t6A37

The sharpest falsifiable consequence. Position 37 in a threonine tRNA is not a free base:
**t6A37** (N6-threonylcarbamoyladenosine) is installed by host TsaB/TsaD/TsaE on A37 of
every tRNA decoding an `ANN` codon, and Thr codons are `ACN`. t6A does not Watson–Crick
pair — it stacks.

> The conjecture requires A37 to act as an unmodified Watson–Crick partner. In every tRNA of
> this class, A37 carries t6A.

The escape closes on itself: a viral tRNA keeping a Thr anticodon and A37 presents both
substrate determinants to the host machinery and will be modified; mutating A37 to avoid
modification destroys the base needed for the fourth pair and the `UU` complementarity that
is the entire reported evidence. The precedent runs the same way — `SufB2` is *prevented*
from quadruplet pairing by its natural modification, and preferentially slips.

So H1 survives only if the expanded loop blocks TsaD recognition while preserving A37. That
is testable in one plate:

1. **Is the viral tRNA t6A-modified?** Express in *E. coli*, gel-purify, LC-MS/MS nucleoside
   analysis. *If A37 carries t6A, the proposed fourth and fifth pairs cannot form.*
2. **Does decoding depend on the modification?** Assay the reporter in wild-type vs
   `tsaB`/`tsaD`/`tsaE`-deficient *E. coli*, crossed with a `UU`→`CC` site mutant. Under
   five-base pairing the compensation axis matters; under slippage it does not.

## Contents

| path | what |
|---|---|
| `FINDINGS.md` | full results, §1–§9, with limits stated per section |
| `EXPERIMENT_PLAN.md` | the falsification design: sub-claims S1–S6, hypotheses H1–H5, tiers |
| `HANDOVER.md` | current state and ranked remaining options |
| `scripts/ac_loop.py` | consensus-column anticodon-loop measurement (the core tool) |
| `scripts/make_loop_ctrl.py` | builds the spiked positive control |
| `scripts/score_loop_ctrl.py` | scores recovery / assessability / flagging by score bin |
| `scripts/trna_screen_report.py` | per-sample census and candidate list |
| `scripts/motif_windows.py`, `lift_tbl.py` | windowed search and coordinate lift-back |
| `results/` | derived tables (codon usage, cross-phylum, cis-element scans) |
| `logs/` | run records |

Large intermediates (`work/`, `data/`, the conda env) are not tracked; see `FINDINGS.md`
§ Reproducing.

## Reproducing

```bash
# positive control, W pass — the sensitivity figure in panel A
python3 -I scripts/score_loop_ctrl.py work/peat_trna/ctrl/truth.tsv \
                                      work/peat_trna/ctrl/ctrl.nohmm.loops.tsv
```

Infernal 1.1.4, tRNAscan-SE 2.0, ARAGORN 1.2.41, ViennaRNA. Rfam `RF00005` (71 consensus
columns). No credentials are stored in this repository.

---

*Standing instruction for this project: report what the data says, including when it fails
to support the attack.*
