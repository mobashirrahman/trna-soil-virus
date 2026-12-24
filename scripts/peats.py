#!/usr/bin/env python3
"""Independent raw peat screen, kept separate from the soil set."""
from collections import Counter
from pathlib import Path
from study_common import WORK,OUT,PEAT,rows,table,target,identify
from Bio import Align
def main():
    d=WORK/'peat';dst=Path('results/peat_raw');dst.mkdir(parents=True,exist_ok=True)
    t=[];summary=[]
    refs={r['sequence'] for r in rows(OUT/'candidates.tsv') if r['criterion']=='core'}
    refs.add(next(r['body']for r in rows('results/extension/marker_seeds.tsv') if r['footprint']=='2094fb637411'))
    a=Align.PairwiseAligner();a.mode='global';a.match_score=0;a.mismatch_score=-1;a.open_gap_score=-1;a.extend_gap_score=-1
    for run in PEAT:
        data=next(rows(d/(run+'.ena.tsv')))
        stats=next(rows(d/(run+'.stats')))
        assert (stats['spots'],stats['bases'])==(data['read_count'],data['base_count'])
        assert int(stats['spots'])*2==int(stats['records'])
        length=Counter();strict=set();relax=set()
        for r in rows(d/(run+'.tsv')):
            core=r['criterion']=='core'
            if core:length[len(r['loop'])]+=1
            if not target(r):continue
            if core:strict.add(r['id'])
            relax.add(r['id'])
            dist=min((-round(a.score(s,r['sequence'])),identify(s))for s in refs)
            t.append(dict(run=run,**r,edit_distance=dist[0],closest_sequence=dist[1]))
        summary.append(dict(run=run,project=data['study_accession'],sample=data['sample_accession'],
               **stats,**{'core_loop_'+str(i):length[i] for i in range(7,13)},core_spots=len(strict),relaxed_spots=len(relax)))
    table(dst/'summary.tsv',summary)
    table(dst/'candidates.tsv',t)
    print({key:sum(int(r[key]) for r in summary)for key in list(summary[0])[3:]})
if __name__=='__main__':main()
