#!/usr/bin/env python3
"""Aggregate geometry, placement ties and CM retests. No counts pooled as prevalence."""
import argparse, csv
from collections import defaultdict, Counter
from study_common import WORK,OUT,ORIGINAL,PRIMARY,PEAT,JGI,target,rows,table,identify

def category(n):
    if n in PRIMARY:return 'principal'
    if n in PEAT:return 'peat'
    if n=='SRR34877076':return 'secondary'
    if n in (JGI,'SRR35907313'):return 'discovery_correlated'
    if n=='all_soil_phage':return 'same_project_catalogue'
    if n in ('host','myxo'):return 'cellular_comparator'
    return 'additional'

def footprint(r):
    return r['assembly'],r['id'],r['strand'],r['tloop']

def collect():
    files=sorted(list((WORK/'bodies').glob('*.tsv'))+list((WORK/'control').glob('*.tsv')))
    meta=[];selected=[];counts=[]
    for p in files:
        stat=next(rows(p.with_suffix('.stats')))
        raw=list(rows(p))
        meta.append(dict(assembly=p.stem,group=category(p.stem),records=stat['records'],bp=stat['bases'],
                         minimum_length=50 if p.stem in ORIGINAL else 'input'))
        counts.extend(dict(assembly=p.stem,criterion=k[0],length=k[1],placements=v)
                      for k,v in sorted(Counter((r['criterion'],len(r['loop']))for r in raw).items()))
        selected.extend(dict(assembly=p.stem,**r)for r in raw if r['criterion']=='core' or target(r))
    table(OUT/'body_inputs.tsv',meta)
    table(OUT/'body_filter_counts.tsv',counts)
    table(OUT/'body_placements.tsv',selected)
    tests=[]
    for stage in ('w15','d15','w0','max0'):
        for r in rows(WORK/'post/calls'/f'{stage}.loops.tsv'):
            fields='label contig contig_len sfrom sto strand trunc score hitlen assessable loop_len loop_seq'.split()
            tests.append({k:r[k]for k in fields})
    table(OUT/'rf_retests.tsv',tests)

def cm_result(r,tests,stage):
    lo,hi=sorted([int(r['start']),int(r['end'])])
    observed=[]
    for q in tests[r['id'],stage]:
        a,b=sorted([int(q['sfrom']),int(q['sto'])])
        amount=min(hi,b)-max(lo,a)+1
        if q['strand']==r['strand'] and amount>=30:observed.append(q)
    if not observed:return ('-','-','-',0)
    q=max(observed,key=lambda y:float(y['score']))
    return q['score'],q['assessable'],q['loop_len'],int(q['assessable']=='1' and q['loop_seq']==r['loop'])

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--collect',action='store_true')
    if parser.parse_args().collect:collect()
    placements=list(rows(OUT/'body_placements.tsv'))
    tests=defaultdict(list)
    for r in rows(OUT/'rf_retests.tsv'):tests[r['contig'],r['label']].append(r)
    results=[];candidates=[]
    for m in rows(OUT/'body_inputs.tsv'):
        n=m['assembly']
        cur=[q for q in placements if q['assembly']==n]
        core=[q for q in cur if q['criterion']=='core']
        ten=[q for q in core if len(q['loop'])==10]
        hits=[q for q in ten if target(q)]
        totals=dict(m,core_rows=len(core),core_loci=len({footprint(q)for q in core}),
                     ten_rows=len(ten),ten_loci=len({footprint(q)for q in ten}),
                     target_rows=len(hits),target_loci=len({footprint(q)for q in hits}),
                     target_distinct=len({q['sequence']for q in hits}))
        for k in range(7,13):totals['len'+str(k)]=sum(len(q['loop'])==k for q in core)
        results.append(totals)
        for q in cur:
            if not target(q):continue
            summary=dict(assembly=n,group=m['group'],id=q['id'],length=q['n'],strand=q['strand'],
                   start=q['start'],end=q['end'],criterion=q['criterion'],prefix=q['prefix'],
                   variable=q['variable'],acceptor_pairs=q['acceptor_pairs'],loop=q['loop'],
                   motif=q['loop'][2:7] if q['loop'][2:7] in ('GGTAA','CGTAA') else q['loop'][3:8],
                   footprint_id=identify(q['sequence']),sequence=q['sequence'])
            for stage in ('w15','d15','w0','max0'):
                for label,value in zip(('score','assessable','loop','same'),cm_result(q,tests,stage)):
                    summary[stage+'_'+label]=value
            candidates.append(summary)
    table(OUT/'body_summary.tsv',results)
    table(OUT/'candidates.tsv',candidates)
    print('ASSEMBLED',sum(int(r['bp'])for r in results if r['group']!='cellular_comparator'))
    for tag in ('principal','original','all'):
        subset=[r for r in candidates if r['criterion']=='core' and
                (tag=='all' or tag=='original' and r['assembly'] in ORIGINAL or tag=='principal' and r['assembly'] in PRIMARY)]
        print(tag,len(subset),len({r['sequence']for r in subset}),
              [(k,sum(r[k+'_score']!='-' for r in subset),sum(r[k+'_same']for r in subset))for k in ('w15','d15','w0','max0')])
if __name__=='__main__':main()
