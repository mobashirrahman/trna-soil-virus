#!/usr/bin/env python3
"""External LAST check and an ordinary-span comparison using all other
representatives in each capsid family. These are deliberately selected
uninterrupted controls, not a population-wide specificity estimate."""
import argparse, csv, gzip, os, shutil, statistics, subprocess
from collections import defaultdict, Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from Bio.Seq import Seq
from study_common import WORK,OUT,rows,table,rc,fasta
from compare_frames import MARKERS,translate,annotate

def tool(name):
    explicit=os.getenv(name.upper())
    if explicit:return explicit
    installed=shutil.which(name)
    if installed:return installed
    return str(WORK/'thirdparty/usr/lib/last-align'/f'{name}-avx2')
def readblocks(blocks,qstart,dstart):
    r,d=qstart,dstart
    shifts=[];n=0
    for part in blocks.split(','):
        if ':' in part:
            dr,dd=map(int,part.split(':'))
            if dd%3:shifts.append((d,dd,n))
            r+=dr;d+=dd
        else:
            width=int(part);n+=width;r+=width;d+=width*3
    return r,d,n,shifts
def lastcheck():
    data=[];scores=[];support=[]
    d=WORK/'hom'
    d.mkdir(parents=True,exist_ok=True)
    for m in rows(MARKERS):
        marker=m['marker'];top=marker=='top'
        refs=OUT/('top_homologs.faa' if top else 'homologs.faa')
        db=d/f'{marker}.ldb'
        dna=d/f'{marker}.dna.fa'
        dna.write_text(f">{marker}\n{m['dna']}\n")
        subprocess.run([tool('lastdb'),'-p',str(db),str(refs)],check=True)
        for f in (0,10,15,25):
            run=[tool('lastal'),f'-F{f}','-f','TAB','-s1','-e50','-m100','-P2',str(db),str(dna)]
            result=subprocess.run(run,capture_output=True,check=True,text=True).stdout
            seen=set()
            for line in result.splitlines():
                if not line or line.startswith('#'):continue
                v=line.split()
                ref=v[1]
                if ref in seen:continue
                seen.add(ref)
                if v[4]!='+' or v[9]!='+':raise ValueError('coding strand expected')
                ai,al,u,span=map(int,(v[2],v[3],v[7],v[8]))
                r,dend,n,shifts=readblocks(v[11],ai,u)
                assert ai+al==r and u+span==dend
                first=int(m['start'])
                data.append(dict(marker=marker,penalty=f,ref=ref,score=int(v[0]),
                          protein_start=ai+1,protein_end=r,dna_start=first+u,dna_end=first+dend-1,
                          matches=n,changes=len(shifts),
                          events=','.join(f'{first+z}:{dd}'for z,dd,t in shifts),blocks=v[11]))
                if f:
                    for z,t in annotate(m).items():
                        eligible=int(u+30<=z and z+5+30<=dend)
                        diffs=[abs(x-z)for x,delta,k in shifts if delta%3==2]
                        support.append(dict(marker=marker,penalty=f,ref=ref,position=t['position'],
                              word=t['word'],role=t['role'],eligible=eligible,
                              exact=int(0 in diffs),within_three=int(any(x<=3 for x in diffs))))
        no={x['ref']:x for x in data if x['marker']==marker and x['penalty']==0}
        for f in (10,15,25):
            s=[x for x in data if x['marker']==marker and x['penalty']==f and x['ref'] in no]
            scores.append(dict(marker=marker,penalty=f,total_refs=len(dict(fasta(refs))),paired=len(s),
                   score_improved=sum(x['score']>no[x['ref']]['score'] for x in s),
                   median_changes=statistics.median(x['changes']for x in s),
                   median_frame_gain=statistics.median(x['score']-no[x['ref']]['score'] for x in s)))
    table(OUT/'last_alignments.tsv',data)
    table(OUT/'last_summary.tsv',scores)
    summary=defaultdict(Counter)
    for x in support:
        k=x['marker'],x['penalty'],x['position'],x['word'],x['role']
        if x['eligible']:
            summary[k].update({a:x[a] for a in ('eligible','exact','within_three')})
    table(OUT/'last_sites.tsv',[dict(marker=m,penalty=f,position=p,word=w,role=t,**c)
             for (m,f,p,w,t),c in sorted(summary.items())])

def save_ordinary():
    data=[]
    for group in ('top','secondary'):
        p=WORK/group/'all.fa'
        dna=dict(fasta(p if p.exists() else WORK/'post/allfam.fa'))
        for r in rows(OUT/('top_homologs.tsv' if group=='top' else 'homologs.tsv')):
            if r['contig']!=r['representative']:continue
            n=r['contig'];i,j=int(r['sstart']),int(r['send'])
            s=dna[n][i-1:j] if i<=j else rc(dna[n][j-1:i])
            assert str(Seq(s).translate())==r['protein']
            data.append(dict(marker=group,contig=n,first=i,last=j,dna=s))
    table(OUT/'reference_spans.tsv',data)

def contrast(r):
    group=r['marker']
    refs=dict(fasta(OUT/('top_homologs.faa' if group=='top' else 'homologs.faa')))
    del refs[r['contig']]
    a=translate(r['dna'])
    args=''.join(f'{n} {p} {a} {f} -\n'for n,p in refs.items()for f in (10000,15))
    cmd=[str(WORK/'codon_compare'),str(OUT/'blosum62.tsv')]
    data=subprocess.run(cmd,input=args,check=True,text=True,capture_output=True).stdout
    out=[]
    for line in data.splitlines():
        t,n,f,*x=line.split('\t')
        if f=='10000':
            prior=x;continue
        sc,ai,aj,u,w,m,idn,stops,k=map(int,x[:9])
        events=[z.split(':') for z in x[9].split(',') if z]
        twos=[int(t[0]) for t in events if t[1]=='2']
        motif_hits=sum(r['dna'][z:z+5] in ('TTACC','TTACG') for z in twos)
        out.append(dict(marker=group,subject=r['contig'],ref=n,
            score=sc,uninterrupted=int(prior[0]),gain=sc-int(prior[0]),aligned=m,
            score_per_residue=round(sc/len(a)*3,3),changes=k,plus2=len(twos),tt_sites=motif_hits))
    return out

def normal_check():
    with ProcessPoolExecutor(5) as pool:
        data=[v for arr in pool.map(contrast,rows(OUT/'reference_spans.tsv')) for v in arr]
    table(OUT/'ordinary_alignments.tsv',data)
    report=[]
    for group in ('top','secondary'):
        s=[r for r in data if r['marker']==group]
        by=defaultdict(list)
        for r in s:by[r['subject']].append(r)
        report.append(dict(marker=group,subjects=len(by),comparisons=len(s),
                any_gain=sum(r['gain']>0 for r in s),any_plus2=sum(r['plus2']>0 for r in s),
                any_motif_shift=sum(r['tt_sites']>0 for r in s),
                median_gain=statistics.median(r['gain'] for r in s),
                max_gain=max(r['gain']for r in s),max_changes=max(r['changes']for r in s),
                max_subject_median_gain=max(statistics.median(r['gain']for r in rs)for rs in by.values())))
    table(OUT/'ordinary_summary.tsv',report)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--prepare',action='store_true')
    p.add_argument('--only',choices=('last','controls'))
    a=p.parse_args()
    if a.prepare:save_ordinary()
    if a.only!='controls':lastcheck()
    if a.only!='last':normal_check()
