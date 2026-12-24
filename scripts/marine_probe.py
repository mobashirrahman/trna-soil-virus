#!/usr/bin/env python3
"""Derive a short amino acid query from two overlapping natural marker
fragments, masking the candidate position. No longer interval is required."""
from pathlib import Path
import subprocess
from Bio.Seq import Seq
from study_common import executable,WORK,rows,rc,table,identify
D=WORK/'marine'; M=Path('results/marine')
def query():
    select=[]
    for run,n in [('SRR7467835',7016146),('SRR1217461',6019569)]:
        cmd=[executable('vdb-dump'),f'data/study_reads/{run}.sra','-I','-C','READ,READ_LEN','-R',str(n),'-f','tab']
        rid,s,lengths=subprocess.run(cmd,capture_output=True,check=True,text=True).stdout.strip().split('\t')
        a,b=map(int,lengths.split(','))
        assert int(rid)==n and len(s)==a+b
        select.append(dict(run=run,spot=n,mate=1,strand='-',dna=rc(s[:a])))
    table(M/'probe_inputs.tsv',select)
def build():
    a,b=[r['dna']for r in rows(M/'probe_inputs.tsv')]
    k=max(j for j in range(1,len(b)+1)if a.endswith(b[:j]))
    dna=a[8:]+b[k:]
    assert k>=25 and dna.startswith('ATG') and len(dna)==197
    protein=str(Seq(dna[:102]).translate())+'X'+str(Seq(dna[107:]).translate())
    (M/'p35.faa').write_text('>position35\n'+protein+'\n')
    print('overlap',k,'nt, query',len(protein),'aa')
    return dna
if __name__=='__main__':
    import sys
    if '--fetch' in sys.argv:query()
    build()
