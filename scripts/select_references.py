#!/usr/bin/env python3
"""Select uninterrupted homologs independently of the test for frame changes.
All peptide residues come from an ordinary single-frame alignment span.
"""
from pathlib import Path
import csv
from collections import Counter
import itertools
import argparse
from Bio.Seq import Seq
from Bio import Align
from study_common import WORK,OUT,FOCUS,fasta,table,rc,identify,rows

FIELDS='contig pident length qstart qend sstart send evalue bitscore sframe slen'.split()

def cluster(references,similarity=.90):
    # A perfect match has unit reward. Substitutions score zero. Affine
    # gaps to penalize patching short identical stretches across gaps.
    aligner=Align.PairwiseAligner()
    aligner.mode='global'
    aligner.match_score=1
    aligner.mismatch_score=0
    aligner.open_gap_score=-3
    aligner.extend_gap_score=-0.5
    aligner.target_end_gap_score=0
    aligner.query_end_gap_score=0
    selected=[]
    for r in references:
        p=r['protein']
        for c in selected:
            s=c['protein']
            if aligner.score(p,s)>=similarity*min(len(p),len(s)): break
        else:
            c=r
            selected.append(r)
        r['representative']=c['contig']
    return selected

def read_hits(family):
    hs=[]
    paths=list((WORK/family).glob('*.hits'))
    if family=='secondary' and not paths:
        paths=list((WORK/'survey').glob('*.hits'))+list((WORK/'more').glob('*.hits'))
    if len(paths)!=20:raise ValueError('Expected 20 search tables')
    def source_order(p):
        initial=p.stem in ('LVD','SRR14194035','SRR14194062','SRR14194065','SRR34877076')
        return (family=='secondary' and initial,p.name)
    for p in sorted(paths,key=source_order):
        title=p.name.split('.')[0]
        if title=='LVD': title='all_soil_phage'
        with p.open() as f:
            for r in csv.DictReader(f,delimiter='\t',fieldnames=FIELDS):
                hs.append(dict(assembly=title,**r))
    return hs

def main():
    d=WORK/'hom'
    d.mkdir(exist_ok=True,parents=True)
    parser=argparse.ArgumentParser()
    parser.add_argument('family',choices=['top','secondary'])
    family=parser.parse_args().family
    hs=read_hits(family)
    prefix='top_' if family=='top' else ''
    table(OUT/(prefix+'translated_hits.tsv'),hs)
    p=WORK/family/'all.fa'
    ctgs=dict(fasta(p if p.exists() else WORK/'post/allfam.fa'))
    assert set(ctgs)=={r['contig'] for r in hs}
    print(len(ctgs),'matched sequences,',len(hs),'HSPs')
    seen=set()
    refs=[]
    for r in sorted(hs,key=lambda t:(-float(t['bitscore']),t['contig'])):
        n=r['contig']
        if n==FOCUS or float(r['pident'])<40 or int(r['qend'])-int(r['qstart'])+1<356:continue
        if n in seen:continue
        i,j=int(r['sstart']),int(r['send'])
        s=ctgs[n]
        assert len(s)==int(r['slen'])
        dna=s[i-1:j] if i<=j else rc(s[j-1:i])
        assert len(dna)%3==0
        protein=str(Seq(dna).translate())
        if '*' in protein or 'X' in protein: continue
        seen.add(n)
        refs.append(dict(**r,aa=len(protein),fingerprint=identify(protein),protein=protein))
    selected=cluster(refs)
    print(len(refs),'long single-frame spans;',len(selected),'clusters')
    table(OUT/(prefix+'homologs.tsv'),refs)
    with (OUT/(prefix+'homologs.faa')).open('w') as f:
        for r in selected:
            print('>'+r['contig'],r['protein'],sep='\n',file=f)
    if family=='top': return
    s=ctgs[FOCUS]
    assert len(s)==9328
    with (d/'focal.fna').open('w') as f:
        print('>'+FOCUS,s[5859:7058],sep='\n',file=f)
    print('top:',[r['contig'] for r in selected[:6]])
if __name__=='__main__':main()
