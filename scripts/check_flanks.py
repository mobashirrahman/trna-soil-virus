#!/usr/bin/env python3
"""Investigate short-span matches without treating the nearest anchors as evidence.
Use held-out bases 17–24 and a separate search using only distant anchors.
"""
import argparse, csv, subprocess, statistics as stats
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from study_common import executable,WORK,OUT,PRIMARY,rows,table,oriented
from local_targets import TOPS,tracks
from read_tables import evidence,TOP_IDS,fingerprints

def retrieve(run):
    p=WORK/'alternatives'/f'{run}.tab'
    p.parent.mkdir(exist_ok=True,parents=True)
    ids=sorted({r['spot']for r in rows(WORK/f'raw/{run}.local')if r['id']in TOP_IDS},key=int)
    with p.open('w') as f:
        subprocess.run([executable('vdb-dump'),'data/study_reads/'+run+'.sra','-I','-C','READ,READ_LEN,QUALITY',
                      '-f','tab','-R',','.join(ids)],stdout=f,check=True)
    return run,p
def collect_flank_counts():
    s=next(tracks())[2]
    allobs=[]
    for run in PRIMARY:
        tab=WORK/'alternatives'/f'{run}.tab'
        seqs={}
        for line in tab.open():
            spot,bases,widths,qualities=line.strip().split('\t')
            a,b=map(int,widths.split(','))
            assert len(bases)==a+b
            seqs[spot]=bases[:a],bases[a:]
        for r in rows(WORK/f'raw/{run}.local'):
            if r['id'] not in TOP_IDS:continue
            t=oriented(seqs[r['spot']][int(r['mate'])-1],r['strand'])
            x=int(r['offset']);q=r['observed'];z=int(r['id'].split('.')[1])-1
            assert t[x:x+len(q)]==q
            left=list(zip(t[:x][::-1],s[:z][::-1]))
            right=list(zip(t[x+len(q):],s[z+5:]))
            assert all(a==b for a,b in left[:12]+right[:12])
            tests={};diffs=[]
            for a,b in [(16,24),(16,36),(16,60)]:
                rest=left[a:b]+right[a:b]
                tests['n_'+str(b)]=len(rest);tests['diff_'+str(b)]=sum(v!=w for v,w in rest)
            for sign,obs in ((-1,left),(1,right)):
                for j,(v,w) in enumerate(obs[16:24],17):
                    if v!=w:diffs.append(f'{sign*j}:{w}>{v}')
            allobs.append(dict(run=run,spot=r['spot'],mate=r['mate'],site=r['id'],allele=q,
                         left_match=r['left_match'],right_match=r['right_match'],**tests,changes_17_24=','.join(diffs)))
    table(OUT/'independent_flank_bases.tsv',allobs)

def summarize():
    by=defaultdict(list)
    fp,_=fingerprints()
    for r in rows(OUT/'independent_flank_bases.tsv'):
        by[r['run'],r['spot'],r['site']].append(r)
    metrics=defaultdict(list)
    for (run,spot,site),gr in by.items():
        obs={r['allele']for r in gr}
        if len(obs)!=1:continue
        allele=next(iter(obs))
        kind='exact' if allele=='TTACC' else 'shorter' if len(allele)==3 else 'other'
        # Select the mate with most evaluable external bases. Break ties
        # on mate number only. Do not select by similarity to the marker.
        row=sorted(gr,key=lambda q:(-int(q['n_24']),int(q['mate'])))[0]
        if site not in ('T.579','T.1182'):continue
        metrics[site,kind].append((run,fp[run,spot],row))
    report=[]
    for (site,kind),obs in sorted(metrics.items()):
        for collapsed in (0,1):
            data=list({(r,q):v for r,q,v in obs}.values())if collapsed else [v for r,q,v in obs]
            lengths=[int(r['n_24'])for r in data];diffs=[int(r['diff_24'])for r in data]
            assert min(lengths)>=8
            report.append(dict(site=site,allele=kind,exact_pair_collapse=collapsed,observations=len(data),
                    n_compared=sum(lengths),n_mismatch=sum(diffs),median_mismatch_fraction=round(stats.median(a/b for a,b in zip(diffs,lengths)),4),
                    exact_outer_flank=diffs.count(0),with_at_least_two_mismatches=sum(x>=2 for x in diffs)))
    table(OUT/'independent_flank_summary.tsv',report)

def outer_acquire():
    # Keep both the inner and outer observations. Do not require agreement
    # inside the two anchors when retrieving a spot.
    data=[]
    for run in PRIMARY:
        checked=next(rows(WORK/f'raw/{run}.outer.stats'))
        other=next(rows(WORK/f'raw/{run}.local.stats'))
        assert checked==other
        for r in rows(WORK/f'raw/{run}.outer'):data.append(dict(run=run,**r))
    table(OUT/'outer_flank_matches.tsv',data)

def summarize_outer():
    data=list(rows(OUT/'outer_flank_matches.tsv'))
    targets={r['id']:r for r in rows(OUT/'local_anchors.tsv')}
    report=[]
    for run in PRIMARY:
        for site in TOP_IDS:
            q=[r for r in data if r['run']==run and r['id']==site and min(int(r['left_match']),int(r['right_match']))>=16]
            spans=defaultdict(set);words=defaultdict(set)
            errors=defaultdict(list)
            t=targets[site]
            inner=t['left'][-16:]+t['right'][:16]
            for r in q:
                s=r['observed']
                errors[r['spot']].append(sum(a!=b for a,b in zip(inner,s[:16]+s[-16:])))
                spans[r['spot']].add(len(s))
                if len(s)==37:words[r['spot']].add(s[16:21])
            ns=Counter(next(iter(v)) if len(v)==1 else 'conflict' for v in spans.values())
            report.append(dict(run=run,site=site,spot_sites=len(spans),span_37=ns[37],span_35=ns[35],
                   other_length=sum(n for k,n in ns.items() if k not in (37,35,'conflict')),
                   conflict=ns['conflict'],exact_middle=sum(v=={'TTACC'} for v in words.values()),
                   mismatches_35=','.join(str(min(errors[x]))for x,v in spans.items()if v=={35}),
                   exact_inner_37=sum(min(errors[x])==0 for x,v in spans.items()if v=={37})))
    table(OUT/'outer_flank_summary.tsv',report)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--fetch',action='store_true')
    parser.add_argument('--collect',action='store_true')
    args=parser.parse_args()
    if args.fetch:
        with ThreadPoolExecutor(3) as pool:list(pool.map(retrieve,PRIMARY))
    if args.collect:collect_flank_counts();outer_acquire()
    summarize();summarize_outer()
