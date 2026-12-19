#!/bin/bash
# Specified screen: contigs >=5 kb, RF00005, -E 20. One accession per job, run in parallel.
export PATH=/home/mrahman/trna-soil-virus/env/bin:$PATH
cd /home/mrahman/trna-soil-virus
run_one() {
  acc=$1
  zstd -dc data/peat_logan/$acc.contigs.fa.zst \
    | python3 -I scripts/filter_len.py 5000 > work/peat_trna/$acc.ge5k.fna 2> work/peat_trna/$acc.filter.log
  cmsearch --cpu 8 -E 20 -A work/peat_trna/$acc.sto --tblout work/peat_trna/$acc.tbl \
    data/rfam/RF00005.cm work/peat_trna/$acc.ge5k.fna > /dev/null 2> work/peat_trna/$acc.cm.err
  echo "$acc done $(date +%T)"
}
for acc in SRR8676597 SRR8839596 SRR8839730 SRR8694729 SRR8839588 SRR8693972 SRR35912867; do
  run_one $acc &
done
wait
echo ALL_GE5K_DONE
