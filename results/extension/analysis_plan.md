# Additional frame and linkage analyses

This follow-up was designed after observing that four of seven principal sites
have at least 70% agreement to within one codon with the custom alignment,
three with LAST. The exact transition is less identifiable than the net
frame. Check the following alternative outcome, separate from the original.

Record every five-base word ending in ACC or ACG. Use protein-to-DNA
alignments that have no explicit preference for any site word (frame cost
15). Require ten aligned residues on each side. Examine codon starts four,
five and six codons **before** the start and the same distances **after**
a three-, four- or five-base interval. Require two of the three starts to be
aligned for a phase call. This excludes the disputed word and immediate
neighbors from the phase measurement. It does not remove them from the
unmasked alignment score. Use the same rule for LAST at the focal interval,
and inspect the masked custom alignment as a sensitivity check. Check closer
and more distant phase measurements. Test for conflicts and missing phase.
Report the fraction of all eligible alignments supporting the upstream
phase, then downstream phase conditional on this upstream phase.
Summarize positions where both tests reach 70%, at least three eligible
references and at least three callers of the upstream phase. Homologs are
correlated and this is descriptive. Other choices of cutoff must be visible.

Extend the same main custom test to all assembled candidate contexts and
all local branch outputs with detectable capsid homology (best masked
protein probe, at least 50 aligned columns, E <= 1e-5). Use the orientation
of the best HSP. Count each observed 30 + 5 + 30 nt sequence only once
when reporting distinct windows. Do not equate distinct windows with
distinct evolutionary events. Note conflicts. Read check the additional
variants, including ones from SRR27234830, SRR11835592 and the similar
markers from SRR14194039/67. Include both loop–site matches and mismatches.
Some of these candidates were seen during initial inspection. These
supplementary tests are therefore exploratory. Any results based on a
branch are contingent on its unphased sequence.
