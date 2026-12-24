#!/usr/bin/env python3
"""Check marker provenance, read tiling, and within-spot co-observations."""
import argparse,csv,gzip,statistics
from collections import defaultdict, Counter
from itertools import combinations
from pathlib import Path
from study_common import WORK,OUT,PRIMARY,rows,table,fasta,identify,oriented
from local_targets import tracks,TOP
from read_tables import evidence,fingerprints,TOP_IDS
from phase_compare import EXT

def common_suffix(a,b):
    return next((i for i,(l,r) in enumerate(zip(reversed(a),reversed(b))) if l!=r),min(len(a),len(b)))
def collect():
    d=WORK/'marker'
    seeds=[];traces=[];paths={}
    support={ (r['run'],r['footprint_id']):r for r in rows(OUT/'read_sequence_support.tsv')}
    for p in sorted(d.glob('*.in')):
        seed=dict(s.split() for s in p.read_text().splitlines())
        branch=(d/(p.stem+'.paths.fa'))
        strict=(d/(p.stem+'.fa'))
        for label,s in seed.items():
            n=support.get((p.stem,identify(s)),{})
            seeds.append(dict(run=p.stem,marker=label,footprint=identify(s),body=s,
                    observed_spots=n.get('exact_spots','-'),criteria=n.get('criteria','-'),
                    strict=int(strict.exists()),branched=int(branch.exists())))
        if branch.exists():paths.update(fasta(branch))
        for kind,suf in [('strict','pileup'),('branched','branches')]:
            t=d/(p.stem+'.'+suf+'.tsv')
            if not t.exists():continue
            for line in t.read_text().splitlines()[1:]:
                v=line.split('\t')
                if kind=='strict':
                    name,side,step,k,a,c,g,t,conflict,nxt=v
                    n=sum(map(int,[a,c,g,t,conflict]))
                    label='-';ways=int(nxt!='.')
                else:
                    name,side,step,label,k,n,a,c,g,t,ways,*follow=v
                    nxt=','.join(follow)
                traces.append((kind,name,side,step,label,k,n,a,c,g,t,ways,nxt))
    table(EXT/'marker_seeds.tsv',seeds)
    with gzip.GzipFile(str(EXT/'pileups.tsv.gz'),'wb',mtime=0) as f:
        f.write(b'analysis\tmarker\tside\tstep\ttrack\toverlap\tspots\tA\tC\tG\tT\tways\tfollow\n')
        for r in traces: f.write(('\t'.join(map(str,r))+'\n').encode())
    with (EXT/'paths.fa').open('w')as f:
        for name,s in paths.items():print('>'+name,s,sep='\n',file=f)
    t=paths[TOP]; assert len(t)==1397
    shared=t[-71:]
    src=dict(fasta(WORK/'post/linked.fa'))
    placed=[]
    for r in rows(OUT/'candidates.tsv'):
        if r['sequence']!=shared:continue
        s=oriented(src[r['id']],r['strand'])
        i=s.index(shared);t0=len(t)-len(shared)
        start=max(0,t0-i);a=max(0,i-t0)
        end=min(len(t),start+len(s)-a)
        diff=[j for j in range(start,end)if t[j]!=s[a+j-start]]
        placed.append(dict(run=r['assembly'],contig=r['id'],strand=r['strand'],start_T=start+1,end_T=end,
                         aligned_nt=end-start,mismatch=len(diff),T_mismatch_1based=','.join(str(z+1) for z in diff)))
    table(EXT/'marker_overlap.tsv',placed)
def suffixes():
    paths=dict(fasta(EXT/'paths.fa'))
    target=paths[TOP]
    candidates=[r for r in rows(EXT/'marker_seeds.tsv') if r['body']==target[-71:]]
    trace=defaultdict(list)
    with gzip.open(EXT/'pileups.tsv.gz','rt') as f:
        for q in csv.DictReader(f,delimiter='\t'):
            if q['side']=='-':trace[q['analysis'],q['marker']].append(q)
    result=[]
    for r in candidates:
        n=r['marker']
        ss=trace['strict',n];bb=trace['branched',n]
        for tag,s in paths.items():
            if not tag.startswith(n+'.-'):continue
            result.append(dict(run=r['run'],marker=n,branch=tag,strict_left_nt=sum(int(q['ways'])for q in ss) if ss else '-',
                              branch_points=sum(int(q['ways'])>1 for q in bb),path_nt=len(s),
                              exact_suffix=common_suffix(s,target),contains_T=int(s.endswith(target)),
                              path_id=identify(s)))
    table(EXT/'marker_paths.tsv',result)
def tiling():
    t=dict(fasta(EXT/'paths.fa'))[TOP]
    tile={r['id']:int(r['start'])-1 for r in rows(OUT/'local_anchor_map.tsv') if r['tile']=='1'}
    amap={r['id']:r['site'] for name in ('anchors','local_anchors') for r in rows(OUT/(name+'.tsv'))}
    loopid,=[r['id']for r in rows(OUT/'anchor_map.tsv') if r['contig']=='SRR14194062_89911' and r['group']=='loop_core']
    kept=defaultdict(list);masks=defaultdict(set)
    fp,_=fingerprints()
    variants=defaultdict(set)
    for r in evidence():
        n=r['id'];run=r['run']
        if n=='T.838':
            for k in (12,16,20,25,30,35):
                if min(int(r['left_match']),int(r['right_match']))>=k:
                    variants[run,k,r['spot']].add(r['observed'])
        if r['observed']!=amap[n]:continue
        if n in tile:
            kept[run,n].append(r)
        if (n in TOP_IDS or n==loopid) and min(int(r['left_match']),int(r['right_match']))>=16:
            masks[run,n].add(r['spot'])
    seed=next(r for r in rows(EXT/'marker_seeds.tsv') if TOP.startswith(r['marker']+'.'))
    for r in rows(OUT/'spot_checks.tsv'):
        if r['kind']=='body' and r['id']==seed['footprint']:masks[r['run'],'full_body'].add(r['spot'])
    result=[];depths=[];links=[]
    for run in PRIMARY+('SRR14194037','SRR14194039','SRR14194067'):
        for k in (12,16,20,30,35):
            depths_by_pos=[set()for _ in t]
            for label,i in tile.items():
                for r in kept[run,label]:
                    a,b=int(r['left_match']),int(r['right_match'])
                    if min(a,b)<k:continue
                    for j in range(i-a,i+5+b):depths_by_pos[j].add(r['spot'])
            ds=[len(x)for x in depths_by_pos]
            depths.extend(dict(run=run,offset=j+1,spots=v)for j,v in enumerate(ds)if k==16)
            result.append(dict(run=run,flank=k,length=len(t),covered=sum(x>0 for x in ds),at_least3=sum(x>=3 for x in ds),
                      at_least5=sum(x>=5 for x in ds),minimum=min(ds),median=statistics.median(ds),maximum=max(ds)))
        for x,y in combinations((*TOP_IDS,loopid,'full_body'),2):
            both=masks[run,x]&masks[run,y]
            links.append(dict(run=run,first=x,second=y,spots=len(both),
                   pairs=len({fp[run,i] for i in both}),spot_ids=','.join(sorted(both,key=int))))
    counts=Counter((r,k,'/'.join(sorted(o)))for (r,k,spot),o in variants.items())
    table(EXT/'marker_842.tsv',(dict(run=r,flank=k,observed=w,spots=c)for (r,k,w),c in sorted(counts.items())))
    table(EXT/'marker_tiling.tsv',result)
    table(EXT/'marker_depth.tsv',depths)
    table(EXT/'pair_links.tsv',links)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--collect',action='store_true')
    if p.parse_args().collect:collect()
    suffixes();tiling()
