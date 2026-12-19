#!/bin/bash
# All-contig screen of the seven peat viromes (contigs >= 50 nt).
#   pass D: default Infernal filters, both strands, truncation-aware, -T 15, Z = own size
#   pass W: --nohmm --notrunc --toponly on windows around every GGTAA/CGTAA, -T 15, Z = 2495.4
set -u
export PATH=/home/mrahman/trna-soil-virus/env/bin:$PATH
cd /home/mrahman/trna-soil-virus
F=work/peat_trna/full
CM=data/rfam/RF00005.cm
ACCS="SRR8839596 SRR8839730 SRR8839588 SRR8694729 SRR8693972 SRR8676597 SRR35912867"
: > $F/jobs.txt
prep() {
  acc=$1
  zstd -dc data/peat_logan/$acc.contigs.fa.zst | awk -v acc=$acc -v out=$F/$acc.fna '
    /^>/ {name=substr($1,2); next}
    { n=length($0); tot++; totbp+=n; if (n>=50) { kept++; keptbp+=n; print ">" name "\n" $0 > out } }
    END { printf "%s\t%d\t%d\t%d\t%d\n", acc, tot, totbp, kept, keptbp }' > $F/$acc.counts.tsv
  mbp=$(awk '{printf "%.1f", $5/1e6}' $F/$acc.counts.tsv)
  nd=$(awk '{n=int($5/1e7)+1; print n}' $F/$acc.counts.tsv)
  nw=$(awk '{n=int($5*0.36/4e6)+1; print n}' $F/$acc.counts.tsv)
  mkdir -p $F/$acc.D $F/$acc.W
  seqkit split2 --quiet -p $nd -O $F/$acc.D $F/$acc.fna 2> /dev/null
  python3 -I scripts/motif_windows.py $F/$acc.fna $F/$acc.W/w $nw 2> $F/$acc.win.log
  z=$(awk '{printf "%.1f", 2*$5/1e6}' $F/$acc.counts.tsv)
  for f in $F/$acc.D/*.fna; do
    echo "cmsearch --cpu 0 -Z $z -T 15 --tblout ${f%.fna}.tbl $CM $f > /dev/null"
  done > $F/$acc.jobsD.txt
  for f in $F/$acc.W/*.fna; do
    echo "cmsearch --cpu 0 --nohmm --notrunc --toponly -Z 2495.4 -T 15 --tblout ${f%.fna}.tbl $CM $f > /dev/null"
  done > $F/$acc.jobsW.txt
  echo "$acc prepped $(date +%T): $mbp Mbp, $nd default chunks, $nw window chunks"
}
for acc in $ACCS; do prep $acc & done
wait
cat $F/*.jobsD.txt $F/*.jobsW.txt > $F/jobs.txt
echo "jobs: $(wc -l < $F/jobs.txt)  start $(date +%T)"
nice -n 15 parallel -j 110 --joblog $F/joblog.tsv < $F/jobs.txt
echo "searches done $(date +%T); failed jobs: $(awk 'NR>1 && $7!=0' $F/joblog.tsv | wc -l)"
for acc in $ACCS; do
  cat $F/$acc.D/*.tbl > $F/$acc.D.tbl
  python3 -I scripts/lift_tbl.py $F/$acc.W/*.tbl > $F/$acc.W.tbl
  python3 -I scripts/ac_loop.py --cm $CM --tbl $F/$acc.D.tbl --fasta $F/$acc.fna --out $F/$acc.D.loops.tsv --label $acc --tmp $F/$acc.D
  python3 -I scripts/ac_loop.py --cm $CM --tbl $F/$acc.W.tbl --fasta $F/$acc.fna --out $F/$acc.W.loops.tsv --label $acc --tmp $F/$acc.W
done
echo ALL_FULL_DONE $(date +%T)
