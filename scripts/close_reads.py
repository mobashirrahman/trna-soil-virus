#!/usr/bin/env python3
"""Compare two local markers from the same soil survey. Count the raw DNA
on either side, with identical length search windows for both versions."""
import argparse, csv, gzip, statistics, subprocess
from collections import Counter, defaultdict
from pathlib import Path
from Bio.Seq import Seq
from study_common import WORK,OUT,PRIMARY,rows,table,fasta,identify
from local_targets import TOP,TOPS
from read_tables import evidence,save_gzip
from phase_compare import EXT
from compare_frames import align,project
ALT='SRR14194039_125815.-0'
EQUIV='SRR14194067_13706.-0'
V=('SRR14194039','SRR14194067')
RUNS=PRIMARY+('SRR14194037',)+V
DEST=Path('results/close_comparison')
D=WORK/'close'
def codons(s,first,last,sites):
    assert s[first-1:first+2]=='ATG' and s[last:last+3] in ('TGA','TAA','TAG')
    j=first-1;pos=[];groups=[];aa=[]
    while j<last:
        w=5 if j+1 in sites else 3
        g=s[j:j+w]
        pos.append(j+1);groups.append(g)
        aa.append(str(Seq(g).translate()) if w==3 else 'X')
        j+=w
    assert j==last and '*' not in aa
    return pos,groups,''.join(aa)
def prepare():
    ss=dict(fasta(EXT/'paths.fa'))
    assert ss[ALT]==ss[EQUIV]
    t=ss[TOP];v=ss[ALT]
    pt,a,u=codons(t,84,1312,TOPS);pv,b,w=codons(v,174,1390,[636])
    assert len(u)==len(w)==405
    comparison=[];sites=[];anchors=[]
    for j in range(len(u)):
        focal=len(a[j])==5
        rec=dict(residue=j+1,T_nt=pt[j],V_nt=pv[j],T=a[j],V=b[j],aa_T=u[j],aa_V=w[j],
                 state='site' if focal else 'identical' if a[j]==b[j] else
                       'synonymous' if u[j]==w[j] else 'different_aa')
        comparison.append(rec)
        if not focal:continue
        i=pv[j]-1
        sites.append(rec)
        # read_support accepts a 5-base nominal length to query 0..10
        # intervening bases, also at V positions whose expected width is 3.
        y=i+len(b[j])
        anchors.append(dict(id='V.'+str(pt[j]),left=v[i-35:i],site='NNNNN',right=v[y:y+35]))
    table(DEST/'positions.tsv',comparison)
    table(DEST/'sites.tsv',sites)
    table(DEST/'anchors.tsv',anchors)
    assert len(sites)==7 and pv[154]==636
    checks=[]
    for start,end in ((1,405),(1,154),(156,405),(364,405)):
        selected=[r for r in comparison[start-1:end] if r['state']!='site']
        c=Counter(r['state']for r in selected)
        checks.append(dict(first=start,last=end,ordinary=len(selected),same_triplet=c['identical'],
              synonymous_changes=c['synonymous'],amino_acid_changes=c['different_aa'],
              nucleotide_changes=sum(x!=y for r in selected for x,y in zip(r['T'],r['V']))))
    table(DEST/'segments.tsv',checks)
    mr=next(r for r in rows(OUT/'frame_markers.tsv') if r['marker']=='top')
    data=[]
    for f in (10,15,25,10000):
        for mode in ('observed','masked'):
            aa,events,_=align(mr,mode,{'V':w},f)
            data.extend(aa)
    table(DEST/'alignments.tsv',data)
    print(checks)
def collect():
    meta={r['run']:r for r in rows(OUT/'read_libraries.tsv')}
    def data():
        for run in RUNS:
            stats=next(rows(D/f'{run}.stats'))
            assert all(stats[k]==meta[run][k]for k in ('spots','bases'))
            for r in rows(D/f'{run}.hits'): yield dict(run=run,**r)
    save_gzip(DEST/'observations.tsv.gz',data())
def summarize():
    by=defaultdict(list)
    for r in evidence():
        if r['run'] in RUNS and r['id'].startswith('T.'):by[r['run'],r['id']].append(r)
    with gzip.open(DEST/'observations.tsv.gz','rt') as f:
        for r in csv.DictReader(f,delimiter='\t'):by[r['run'],r['id']].append(r)
    counts=[];detail=[];shared=[]
    for k in (12,16,20,25,30,35):
        for run in RUNS:
            for site in rows(DEST/'sites.tsv'):
                sets={}
                for name in ('T','V'):
                    key=name+'.'+site['T_nt']
                    d=defaultdict(set)
                    for r in by[run,key]:
                        if min(int(r['left_match']),int(r['right_match']))>=k:d[r['spot']].add(r['observed'])
                    sets[name]=d
                    obs=Counter('/'.join(sorted(x or 'DEL'for x in vals))for vals in d.values())
                    same=obs[site[name]]
                    detail.append(dict(run=run,residue=site['residue'],flank=k,marker=name,expected=site[name],
                         spots=len(d),exact=same,triplets=sum(n for x,n in obs.items()if len(x)==3 and x!='DEL'),
                         pentamers=sum(n for x,n in obs.items() if len(x)==5 and '/'not in x),
                         conflicts=sum(n for x,n in obs.items()if '/'in x),
                         observed=','.join(f'{x}={n}'for x,n in sorted(obs.items()))))
                if run in PRIMARY:
                    for spot,obs in sets['T'].items():
                        if len(obs)!=1 or len(next(iter(obs)))!=3:continue
                        alt=sets['V'].get(spot,set())
                        shared.append(dict(run=run,T_nt=site['T_nt'],flank=k,spot=spot,
                            observed=next(iter(obs)),V_word=site['V'],also_matches_V=int(obs==alt),
                            exact_V=int(alt==obs=={site['V']})))
    for k in (12,16,20,25,30,35):
        for nm,runlist in (('principal',PRIMARY),('other',('SRR14194037',)),('close',V)):
            for name in ('T','V'):
                for label in ('six','shared'):
                    g=[r for r in detail if r['flank']==k and r['run'] in runlist and r['marker']==name and
                     (r['residue']=='155')==(label=='shared')]
                    counts.append(dict(panel=nm,flank=k,marker=name,boundaries=label,tests=len(g),
                         tests_with_exact=sum(r['exact']>0 for r in g),
                         **{key:sum(r[key]for r in g)for key in ('spots','exact','triplets','pentamers','conflicts')}))
    table(DEST/'alleles.tsv',detail)
    table(DEST/'totals.tsv',counts)
    table(DEST/'shorter_reads.tsv',shared)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--collect',action='store_true')
    p.add_argument('--prepare-only',action='store_true')
    a=p.parse_args()
    prepare()
    if a.collect:collect()
    if not a.prepare_only:summarize()
