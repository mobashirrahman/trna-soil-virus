#!/usr/bin/env python3
"""Exploratory capsid-first comparison. Uses all best hits independently
of nearby loop identity or the presence or absence of site words."""
import argparse, csv, gzip, os, statistics
from collections import defaultdict, Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from study_common import WORK,OUT,JGI,PEAT,FOCUS,rows,table,fasta,identify,oriented
from phase_compare import words,profile
from compare_frames import align
from read_tables import save_gzip

DEST=Path('results/capsid_first')
D=WORK/'capsid'
def orient(r,n):
    x,y=int(r['sstart'])-1,int(r['send'])
    return (x,y) if int(r['sframe'])>0 else (n-x-1,n-y+1)
def prepare():
    D.mkdir(parents=True,exist_ok=True)
    ctgs={};best={};groups=defaultdict(list);cluster={}
    for fam,pre in [('top','top_'),('secondary','')]:
        p=WORK/fam/'all.fa'
        ctgs.update(dict(fasta(p if p.exists() else WORK/'post/allfam.fa')))
        for r in rows(OUT/(pre+'homologs.tsv')):
            cluster[fam,r['contig']]=r['representative']
        for r in rows(OUT/(pre+'translated_hits.tsv')):
            key=r['contig']
            groups[key,fam].append(r)
            bits=float(r['bitscore'])
            if int(r['length'])>=80 and float(r['pident'])>=35 and float(r['evalue'])<=1e-8:
                if key not in best or bits>best[key][0]:
                    best[key]=(bits,fam,r)
    bodies=defaultdict(list)
    for r in rows(OUT/'candidates.tsv'):bodies[r['id']].append(r)
    panel=[];ww=[];fragments={}
    for n,(bits,fam,r) in sorted(best.items()):
        length=int(r['slen']);strand='+' if int(r['sframe'])>0 else '-'
        assert len(ctgs[n])==length
        coding=oriented(ctgs[n],strand)
        qs,qe=int(r['qstart']),int(r['qend'])
        x,y=orient(r,length)
        size=411 if fam=='top' else 395
        start=x-3*(qs-1)
        end=y+3*(size-qe)
        l=max(0,start-250);h=min(length,end+250)
        assert 0<=l<h<=length and l<=x<y<=h
        qcov=set()
        for row in groups[n,fam]:
            if (int(row['sframe'])>0)!=(strand=='+'):continue
            u,v=orient(row,length)
            if int(row['length'])>=20 and float(row['evalue'])<=1e-5 and u>=l and v<=h:
                qcov.update(range(int(row['qstart']),int(row['qend'])+1))
        s=coding[l:h]
        z=identify(s)
        assert z not in fragments or fragments[z]==s
        fragments[z]=s
        hits=[]
        for br in bodies[n]:
            a,b=sorted([int(br['start']),int(br['end'])])
            a,b=(a-1,b) if strand=='+' else (length-b,length-a+1)
            if a>=l and b<=h:hits.append(br)
        core=[u for u in hits if u['criterion']=='core']
        exclude=cluster.get((fam,n),'-')
        sig=fam+'_'+z+'_'+exclude
        m=dict(contig=n,assembly=r['assembly'],family=fam,context=z,comparison=sig,orientation=strand,n=length,
               coding_left0=l,coding_right0=h,query_length=size,q_covered=len(qcov),coverage=round(len(qcov)/size,4),
               left_margin=start,right_margin=length-end,both=int(start>=250 and length-end>=250),
               arm_complete=int(5*len(qcov)>=4*size),best_bits=bits,best_identity=r['pident'],
               core=int(bool(core)),relaxed=int(bool(hits)),motif=','.join(sorted({t['motif']for t in core})),
               excluded_cluster=exclude)
        panel.append(m)
        tt=[i for i in words(s) if s[i:i+2]=='TT']
        for i in words(s):
            word=s[i:i+5]
            joint=identify(s[i-30:i+35]) if i>=30 and i+35<=len(s) else '-'
            ww.append(dict(contig=n,position=i+1,source_pos=(l+i+1) if strand=='+' else length-l-i,
                        word=word,window=joint,nearest_TT=min([abs(j-i)for j in tt]or [99999])))
    table(DEST/'contigs.tsv',panel)
    table(DEST/'words.tsv',ww)
    with (D/'fragments.fa').open('w') as f:
        for n,s in fragments.items():print('>'+n,s,sep='\n',file=f)
    print(len(panel),'contigs,',len(fragments),'different intervals,',len(ww),'words',flush=True)
def aline(t):
    sig,fam,s,exclude=t
    refs=dict(fasta(OUT/('top_homologs.faa' if fam=='top' else 'homologs.faa')))
    if exclude!='-':del refs[exclude]
    return align(dict(marker=sig,start=1,dna=s),'observed',refs,15,tags={})[0]
def do_align():
    seq=dict(fasta(D/'fragments.fa'));tasks={}
    for r in rows(DEST/'contigs.tsv'):
        tag=r['comparison']
        tasks[tag]=(tag,r['family'],seq[r['context']],r['excluded_cluster'])
    with ProcessPoolExecutor(int(os.environ.get('JOBS',6))) as pool:
        save_gzip(DEST/'alignments.tsv.gz',(r for group in pool.map(aline,tasks.values())for r in group))
def score():
    aa=defaultdict(list)
    with gzip.open(DEST/'alignments.tsv.gz','rt') as f:
        for a in csv.DictReader(f,delimiter='\t'):aa[a['marker']].append(a)
    ww=defaultdict(dict)
    for w in rows(DEST/'words.tsv'):ww[w['contig']][int(w['position'])-1]=w
    panel=[];detail=[]
    for r in rows(DEST/'contigs.tsv'):
        n=r['contig']
        data=aa[r['comparison']]
        assert data
        info=Counter()
        for p in profile(data,ww[n]):
            k=p['eligible']
            if k<3:continue
            w=ww[n][p['position']-1]
            word=w['word']
            tt=word[:2]=='TT'
            pn=int(10*p['nearby']>=7*k)
            pe=int(10*p['exact']>=7*k)
            pp=int(p['classification']=='5')
            prefix='tt_' if tt else 'other_'
            info[prefix+'words']+=1
            info[prefix+'near']+=pn
            info[prefix+'exact']+=pe
            info[prefix+'phase']+=pp
            if not tt and int(w['nearest_TT'])>20:info['other_distant']+=pn
            detail.append(dict(contig=n,assembly=r['assembly'],family=r['family'],core=r['core'],orientation=r['orientation'],
                          word=word,window=w['window'],source_pos=w['source_pos'],nearest_TT=w['nearest_TT'],
                          **p,support=pn,exact_support=pe,phase_support=pp))
        panel.append(dict(**r,**{u:info[u]for u in ('tt_words','tt_near','tt_exact','tt_phase','other_words','other_near',
                                                   'other_exact','other_phase','other_distant')}))
    table(DEST/'calls.tsv',panel)
    save_gzip(DEST/'eligible.tsv.gz',detail)
    table(DEST/'positive.tsv',(r for r in detail if r['support'] or r['phase_support']))
def summarize():
    panel=list(rows(DEST/'calls.tsv'))
    summary=[]
    for sub in ('all','outside_discovery','peat','top','secondary','without_70939'):
        for margins in ('full','both','coverage','any'):
            batch=[r for r in panel if (sub=='all' or sub==r['family'] or (sub=='without_70939' and r['contig']!=FOCUS)
                  or (sub=='peat' and r['assembly'] in PEAT) or (sub=='outside_discovery' and r['assembly']not in
                        (JGI,'SRR35907313','SRR34877076')))]
            if margins in ('full','both'):batch=[r for r in batch if r['both']=='1']
            if margins in ('full','coverage'):batch=[r for r in batch if r['arm_complete']=='1']
            for core in ('1','0'):
                tmp=[r for r in batch if r['core']==core]
                for unit in ('contig','exact_interval'):
                    group=tmp if unit=='contig' else list({r['context']:r for r in tmp}.values())
                    summary.append(dict(panel=sub,margins=margins,core=core,unit=unit,n=len(group),
                       **{var:sum(int(r[var])>0 for r in group)for var in ('tt_words','tt_near','tt_exact','tt_phase',
                          'other_words','other_near','other_exact','other_phase','other_distant','relaxed')}))
    table(DEST/'summary.tsv',summary)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--prepare',action='store_true')
    p.add_argument('--align',action='store_true')
    p.add_argument('--summary-only',action='store_true')
    a=p.parse_args()
    if a.prepare:prepare()
    if a.align:do_align()
    if not a.summary_only:score()
    summarize()
