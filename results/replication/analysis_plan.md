# Analysis decisions during the reassessment

This is an exploratory replication. The source specified the two candidate
pentamers, loop lengths, organismal context and accessions. A previous analysis
also inspected these data. This document records which information informed
the new filters. It is not a prospective preregistration.

## Discovery

On 19 December 2026, the initial search across the three principal topsoil
assemblies and SRR34877076 revealed a long chain of TTACC in SRR34877076_70939.
Searching for protein homology with each disputed residue masked identified
relatives in JGI 3300051193. On examining split alignments in that assembly,
four candidate loci emerged on Ga0528480_0000423, _0047462, _0064576 and
_0288221. These were found with knowledge of both the sites and the loop
motif. Three are on contigs shorter than 5 kb. Overlapping SRR35907313
records from El Yunque are potential duplicates. These data informed the
structural model below. Their apparent association is discovery evidence.

## Follow-up defined before applying the masked body scan

* Search both strands for an uninterrupted five-pair anticodon stem enclosing
  7–12 nt, with a five-base variable region, a five-pair T stem enclosing a
  seven-base loop with the DNA landmark GTTC[AG]A[ACGT][CT]C (including
  flanking stem bases), and at least six pairs in a seven-position acceptor
  stem. Allow Watson–Crick and G–U pairs. Allow 20–23 nt between the start
  of the acceptor and the start of the anticodon stem, require G immediately
  before that stem and GG in the intervening short D region. Report offsets
  and ties. This is a deliberately narrow family test, not a general tRNA
  caller. Also examine sensitivity to individual restrictions.
* Record the entire loop **after** structural selection. Test whether a
  ten-base loop contains GGTAA or CGTAA at offset 2 or 3 (zero-based). The
  core test does not use either string, capsid similarity, or site counts as
  a selection criterion. Examine alternative loop registers.
* Independently look for loci linked to capsid homologs, recording strand,
  contig boundaries and available sequence. Compare the implicated DNA
  with uninterrupted homologs. Count fragments sharing the same sequence
  separately from distinct sequences. Do not equate sequences with origins.
* Examine both mates of the original public DNA sequencing spots separately.
  At focal sites, require exact flanks on both sides, count alternative
  interior lengths, distinguish reads from spots, and disclose sites for
  which no reads match. Query short tRNA candidates directly in reads. No
  translation, modification or amino-acid identity is observed by these tests.
* The three PRJNA691683 runs are the primary replication targets. Other
  lineages and assemblies of the same material are reported separately.
  Family ascertainment and post-selection preclude a population prevalence
  estimate, a blind replication of the source's lineage counts, or an
  unconditional discovery p-value.

## Local marker test added on 20 December, before extending any marker

A short fragment (SRR14194062_107120) brought the candidate footprint and
a TTACC between two short capsid matches onto the same contig. Raw-read
checks at this site and for the footprint have already been made in all
three topsoil runs. The following follow-up addresses how much evidence
persists away from the single known site.

1. Use SRR14194062 as the discovery sample for a local read pileup in
   the immediate vicinity of its candidate tRNA markers. Consider both
   directions since a candidate can lie at either end of a coding region.
   Limit the investigation to a capsid-sized interval (1,400 nt per
   direction). Use exact local matches, independent of the interior of
   putative coding sites, and stop at insufficient or ambiguous support.
   Record the pileup at every step. Marker extensions are population
   consensuses and cannot by themselves prove long-range linkage.
2. Examine whether a capsid homolog spans the local interval, test the
   reading frame with site identities hidden from the alignment algorithm,
   and enumerate possible TTACC transitions. Check amino-acid alternatives
   against ordinary homologs. Count incidental, upstream and out-of-frame
   copies separately. Other samples and segments are exploratory.
3. For each focal position from the discovery marker, count intervening
   sequences in the original sample, then measure support separately in
   SRR14194035 and SRR14194065. Primary rule is 16 exact bases on each side.
   Also report 12 and 20 bases, unmatched sites, length alternatives, and
   deduplicate overlapping mates by spot. These runs are same-project
   cross-checks, with earlier data exploration. They are not a clean
   holdout or evidence of independent evolution.

## Flank sensitivity added on 20 December after inspecting local read counts

The 12-nt rule retrieved three-base alternatives at positions 579 and 1182.
The 16-nt rule did not. Compare only bases 17–24 on either side of the
interval to avoid the 16 bases used in the main test and the next focal
site 29 nt away. Show a separate search of all three runs with exact
anchors at distances 17–32 on each side and a variable intervening span
of 32–42 nt. No base inside this span is used to select a read. This
checks local length using more distant sequence. It cannot localize an
indel within the interval or establish a genome-wide error rate.
