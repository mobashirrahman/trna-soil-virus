# Capsid-first contrast

Follow-up to the tRNA-first analyses. Defined after finding the principal
and secondary markers and the nearby sites in the tRNA screens. This is
a robustness check within the same assemblies. The same masked capsid
sequences are used as queries. A lookup run based on conserved fragments
could still favor uninterrupted homologs.

1. For each contig choose the highest bit-score translated match to either
   probe among HSPs with >=80 aligned columns, >=35% identity and E<=1e-8.
   Keep the sequence from 250 bases before to 250 after the marker ends
   projected from its best HSP (three bases per missing query residue),
   truncated to the observed sequence. Consider both orientations for a
   nearby core tRNA whose whole footprint is in the interval.
2. Sum the union of query positions covered by all same-strand HSPs of
   that family on the contig (E<=1e-5, >=20 columns inside the interval).
   Primary comparison requires >=80% coverage and both margins available,
   including 250 nt at either side. Show both full-margin and shorter
   intervals separately. A failure to detect this tRNA in an interval
   does not exclude it on the remainder of a genome.
3. Score each interval with ordinary homologs of the corresponding family,
   excluding its own reference cluster if applicable. Count eligible
   positions with at least 10 aligned residues on each side in at least
   three references. First outcome: TTACC or TTACG with a +2 transition
   within one codon in at least 70% of eligible references. Also report
   the exact transition and the broader phase classification recorded
   in the extension plan. Search NNACC/G controls as well. Show counts
   of contigs with and without any eligible TT words. Show support per
   site and record the closest TT word for any positive control word.
4. Summarize the number of such intervals with nearby tRNA and without,
   repeating after exact deduplication. Retain the source-linked
   SRR34877076_70939 interval and flag it. Show the data outside of JGI,
   SRR35907313 and SRR34877076 separately. No assumed lineage independence.
