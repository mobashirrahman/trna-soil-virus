#!/usr/bin/env python3
"""Verify and count exact flank matches for additional tRNA-linked sites."""
import argparse,csv,gzip,hashlib,subprocess
from collections import defaultdict, Counter
from concurrent.futures import ThreadPoolExecutor
from read_tables import save_gzip,aggregate
from study_common import executable,WORK,OUT,JGI,table,rows,oriented
from phase_compare import EXT

D=WORK/'extension'
def save_observations():
    meta={r['run']:r for r in rows(OUT/'read_libraries.tsv')}
    anchors={r['id']:r for r in rows(EXT/'anchors.tsv')}
    def extract(run):
        stats=next(rows(D/f'{run}.stats'))
        for a in ('spots','bases'):assert stats[a]==meta[run][a]
        seen=defaultdict(list)
        for r in rows(D/f'{run}.match'):
            seen[r['spot']].append(r)
        ids=sorted(seen,key=int);out=[]
        for i in range(0,len(ids),512):
            ask=ids[i:i+512]
            cmd=[executable('vdb-dump'),f'data/study_reads/{run}.sra','-I','-C','READ,READ_LEN,QUALITY',
                 '-R',','.join(ask),'-f','tab']
            observed=subprocess.run(cmd,capture_output=True,check=True,text=True).stdout.splitlines()
            assert len(observed)==len(ask)
            for tag,line in zip(ask,observed):
                spot,bases,lengths,quals=line.split('\t')
                assert tag==spot
                a,b=map(int,lengths.split(','))
                q=list(map(int,quals.split(',')));assert len(bases)==len(q)==a+b
                marker=hashlib.sha256('|'.join(sorted((bases[:a],bases[a:]))).encode()).hexdigest()[:24]
                for r in seen[tag]:
                    lo,hi=(0,a) if r['mate']=='1' else (a,a+b)
                    s=oriented(bases[lo:hi],r['strand'])
                    v=q[lo:hi][::1 if r['strand']=='+' else -1]
                    o=r['observed'];z=int(r['offset']);k=z+len(o)
                    l=int(r['left_match']);h=int(r['right_match']);t=anchors[r['id']]
                    assert s[z-l:k+h]==t['left'][-l:]+o+t['right'][:h]
                    out.append(dict(run=run,**r,fragment=marker,min_Q=min(v[z:k]) if o else ''))
        print(run,len(ids),'additional spots checked',flush=True)
        return out
    runs=(D/'runs').read_text().split()
    with ThreadPoolExecutor(4) as pool:
        save_gzip(EXT/'observations.tsv.gz',(r for obs in pool.map(extract,runs)for r in obs))
def counts():
    observations=defaultdict(list);fp={};q={}
    with gzip.open(EXT/'observations.tsv.gz','rt') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            observations[r['run'],r['id']].append(r)
            fp[r['run'],r['spot']]=r['fragment']
            q[r['run'],r['spot'],r['id'],r['mate'],r['offset']]=r
    body=defaultdict(set)
    for r in rows(OUT/'spot_checks.tsv'):
        if r['kind']=='body':
            body[r['run'],r['id']].add(r['spot'])
            assert fp.get((r['run'],r['spot']),r['fragment'])==r['fragment']
    ctx={r['marker']:r for r in rows(EXT/'contexts.tsv')}
    group=defaultdict(list)
    for r in rows(EXT/'phase.tsv'):
        if r['window']=='-' or r['run']==JGI or r['relation']=='other' or int(r['eligible'])<3:continue
        group[r['run'],r['window'],ctx[r['marker']]['footprint']].append(r)
    results=[]
    for (run,w,b),g in sorted(group.items()):
        r=g[0]
        for k in (12,16,20,25,30):
            obs=observations[run,w]
            c,exact,_=aggregate(obs,r['word'],k,fp,q)
            linked={spot for a,spot in exact if spot in body[run,b]}
            results.append(dict(run=run,window=w,body=b,loop=r['loop'],site=r['word'],relation=r['relation'],
                   classification=','.join(sorted({x['classification']for x in g})),flank=k,**c,
                   body_spots=len(body[run,b]),direct_spots=len(linked),
                   distinct_linked_pairs=len({fp[run,i]for i in linked}),
                   spot_ids=','.join(sorted(linked,key=int))))
    table(EXT/'raw_support.tsv',results)
    # Multiple tRNA paths can lead to the same site window. Count it
    # once per spot in a run. Do not assign a distant site to each seed.
    summaries=[]
    for k in (12,16,20,25,30):
        by=defaultdict(set)
        for r in results:
            if r['flank']!=k or r['classification']!='5':continue
            by[r['run'],r['window']].add(r['body'])
        counts=Counter()
        spots=set();linked=set();links=set();expected=set()
        for (run,w),bodies in by.items():
            ref=next(r['site'] for r in results if r['window']==w)
            c,exact,_=aggregate(observations[run,w],ref,k,fp,q)
            counts.update({t:c[t]for t in ('exact','shorter','longer','substitution','ambiguous','conflicting','spots')})
            spots.update(exact)
            if exact:expected.add(w)
            for x in exact:
                if any(x[1] in body[run,b] for b in bodies):
                    linked.add(x);links.add(w)
        summaries.append(dict(flank=k,windows_queried=len({x[1] for x in by}),supported_windows=len(expected),
                       run_windows=len(by),**counts,exact_spots=len(spots),
                       exact_distinct_pairs=len({(r,fp[r,z])for r,z in spots}),linked_windows=len(links),
                       linked_spots=len(linked),linked_pairs=len({(r,fp[r,z])for r,z in linked})))
    table(EXT/'support_summary.tsv',summaries)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--fetch',action='store_true')
    if p.parse_args().fetch:save_observations()
    counts()
