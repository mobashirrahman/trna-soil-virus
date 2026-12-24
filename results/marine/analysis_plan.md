Exploratory marine comparison, separate from the soil genome analysis.
An initial 10-nt-loop screen in the five source-listed assemblies found
GGTTA or GGTCA at loop offset 3 in six body candidates with seven acceptor
pairs (including G3:T70), a 26-base prefix, six variable nucleotides,
5/5 pairs in each of two stems, and a complete T-arm landmark.
Before examining the raw marine pairs, record the following follow-up:
search for the same body geometry without reading the loop and examine
the additional TAGCC-compatible variant noticed in SRR1217461_21858.
Query the sequencing reads from SRR7467835, SRR7467836 and SRR1217461
using the body outside the loop. Count evidence of matching and mismatched
site words on the same pair. A match from an overlapping observation of the
loop itself cannot count as a site, and confidence requires orientation
and homology of the putative site. The family was inferred from public
fragments and could fail to match the conjecture. No allele change is
counted as an independent origin solely because it appears in another run.

The geometry search (before raw retrieval) yielded 17 perfect placements,
including 11 with GGCTA. Use one query per distinct perfect body. In
each mate separately require that the central five positions are readable,
an exact 11-mer entirely outside the loop, and at least 76% agreement
across at least 25 aligned positions outside the loop. Ungapped matches only.
Report sensitivity to 90% identity. Site words are tallied after retrieval.

## Short capsid marker at putative position 35

Inspection of the early positive pairs revealed multiple incidental TAACC
and TGACC strings. A downstream local reading frame in the first mate
of SRR7467835 spot 7016146 has a candidate site at its 35th position.
It overlaps a downstream observation in SRR1217461 spot 6019569. These
are discovery observations. Test a short marker from their exact overlap,
masking residue 35 and using no nucleotide from the site to select matches.
Require >=5 of the six immediately adjacent nucleotides on each side for
the primary local read check and show other thresholds. Observe the
central word, including mismatches and shortened versions. Independently
check the relative frame against uninterrupted marine marker fragments.
A separate upstream occurrence and out-of-register words in the same reads
are not interchangeable with position 35. This site ascertainment is
retrospective. A lack of the alternative allele at this site cannot show
that the loop and the site changed together.

## Protein-based sensitivity

The six-base flanks match many GGCTA-linked sites and can also retrieve
incidental words. Test the other read of every loop match with the
translated 15-residue flanks around marker position 35. Search all possible
placements of 3, 4 and 5 bases at this position, with the central bases
unscored at that placement. Use BLOSUM62, >=2 codons per side and >=15 total.
Use 45 raw score units as a working cutoff and show thresholds 35, 45, 55.
Call a length only when its best score is strictly larger than those of the
other lengths. Retain all letters, ambiguous lengths, reverse-strand decoys
and scores. Require the tRNA match to be in the leading orientation for
the downstream site test. Directly requery all positive SRA spot IDs and
base qualities. Results from other central words or a different position
do not validate a UAACC/UGACC contrast at this homologous position.
