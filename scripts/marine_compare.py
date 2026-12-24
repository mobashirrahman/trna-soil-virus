#!/usr/bin/env python3
"""Compare uninterrupted marine peptides to the observed 197 nt interval."""
from collections import Counter
import statistics,argparse
from Bio.Seq import Seq
from study_common import WORK,OUT,rows,table,fasta,rc,identify
from marine_probe import M,D,build
from compare_frames import align
def collect():
    seqs={n:s for p in sorted(D.glob('*.35fa')) for n,s in fasta(p)}
    refs=[]
    for r in rows(M/'protein_hits.tsv'):
        a,b,i,j=map(int,[r[x]for x in 'qstart qend sstart send'.split()])
        if a>20 or b<50 or b-a+1!=int(r['length']) or 3*(b-a+1)!=abs(j-i)+1 or float(r['evalue'])>1e-5:continue
        dna=seqs[r['contig']][i-1:j]if i<=j else rc(seqs[r['contig']][j-1:i])
        p=str(Seq(dna).translate())
        if '*' in p or 'X' in p:continue
        win=p[20-a:51-a]
        assert len(win)==31
        refs.append(dict(contig=r['contig'],start=i,end=j,aa35=win[15],identity=r['identity'],
                   codon=dna[3*(35-a):3*(36-a)],peptide=win,key=identify(win)))
    table(M/'uninterrupted.tsv',refs)
def score():
    dna=build()
    refs={r['key']:r['peptide'] for r in rows(M/'uninterrupted.tsv')}
    bl={tuple(r.split()[:2]):int(r.split()[2]) for r in (OUT/'blosum62.tsv').read_text().splitlines()}
    rows1=[]
    for n,p in refs.items():
        scores={}
        for width in (3,4,5,6):
            pre=str(Seq(dna[57:102]).translate())
            post=str(Seq(dna[102+width:147+width]).translate())
            assert len(pre)==len(post)==15
            scores[width]=sum(bl[x,y]for x,y in zip(p[:15]+p[16:],pre+post))
        rows1.append(dict(key=n,residue=p[15],three=scores[3],four=scores[4],five=scores[5],six=scores[6],
                   five_gt_all=int(scores[5]>max(scores[w]for w in (3,4,6)))))
    marker=dict(marker='marine',start=1,dna=dna)
    tags={102:dict(role='focal',position=103,word=dna[102:107])}
    for mode in ('observed','masked'):
        a,b,_=align(marker,mode,refs,15,tags=tags)
        near={r['ref']:r for r in b}
        for row in rows1:
            t=near[row['key']]
            row[mode+'_eligible']=t['eligible']
            row[mode+'_near']=t['within_one_codon']
            row[mode+'_exact']=t['exact']
    table(M/'protein_scores.tsv',rows1)
    print(Counter(r['residue']for r in rows1),sum(r['five_gt_all']for r in rows1))
    for mode in ('observed','masked'):
        group=[r for r in rows1 if r[mode+'_eligible']]
        print(mode,len(group),sum(r[mode+'_near']for r in group),sum(r[mode+'_exact']for r in group))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--collect',action='store_true')
    if p.parse_args().collect:collect()
    score()
