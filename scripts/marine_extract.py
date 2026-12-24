#!/usr/bin/env python3
"""Collect the Logan fragments with a translated HSP to the short
observed marine marker. No completion or extension of its protein."""
import csv, subprocess, concurrent.futures as cf
from pathlib import Path
from study_common import executable,WORK,table,rows
D=WORK/'marine'; M=Path('results/marine')
FIELDS='query contig identity length qstart qend sstart send evalue bitscore sframe slen'.split()
def collect(p):
    run=p.name.split('.')[0]
    wanted={x.split()[1] for x in p.read_text().splitlines()}
    f=Path('data/study_marine')/(run+'.contigs.fa.zst')
    proc=subprocess.Popen([executable('zstd'),'-dc',str(f)],stdout=subprocess.PIPE)
    targets={n.encode() for n in wanted}
    with (D/(run+'.35fa')).open('wb') as out,proc.stdout as inp:
        for h in inp:
            k=h[1:].split(None,1)[0];s=next(inp)
            if k in targets:
                targets.remove(k);out.write(b'>'+k+b'\n'+s)
    if proc.wait()!=0 or targets:raise ValueError((run,len(targets)))
    print(run,len(wanted),flush=True)
if __name__=='__main__':
    files=sorted(D.glob('*.35hit'))
    assert len(files)==5
    with cf.ProcessPoolExecutor(5) as pool:list(pool.map(collect,files))
    table(M/'protein_hits.tsv',(r for p in files for r in csv.DictReader(p.read_text().splitlines(),delimiter='\t',fieldnames=FIELDS)))
