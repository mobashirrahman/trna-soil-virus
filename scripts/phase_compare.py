#!/usr/bin/env python3
"""Measure codon phase either side of every NNACC/G, independent of exact
placement of a frame change. All internal coordinates are 0-based offsets.
"""
import argparse, csv
from collections import defaultdict, Counter
from pathlib import Path
from study_common import OUT,WORK,table,rows,fasta,identify
from compare_frames import project,MARKERS,annotate
EXT=Path('results/extension')
def codons(a):
    """Return leftmost nucleotide of each actually translated triplet."""
    s=int(a['dna_start'])-1
    if 'cigar' in a:
        return [i+k-3 for i,_,k in project(a['cigar'],0,s)]
    steps=[]
    for part in a['blocks'].split(','):
        if ':' in part:s+=int(part.split(':')[1])
        else:
            steps.extend(s+3*x for x in range(int(part)))
            s+=3*int(part)
    assert s==int(a['dna_end'])
    return steps
def words(seq):
    return [i for i in range(len(seq)-4) if seq[i+2:i+5] in ('ACC','ACG')]
def phase(starts,i,d):
    """d = nearest of three adjacent codons used to call phase."""
    offs=[3*k for k in range(d,d+3)]
    before=sum(i-x in starts for x in offs)
    after=[w for w in (3,4,5) if sum(i+w+x in starts for x in offs)>=2]
    return int(before>=2),after[0] if len(after)==1 else None
def profile(alignments,positions,distances=(4,)):
    buckets=defaultdict(list)
    for a in alignments:
        starts=codons(a)
        if len(starts)<20:continue
        aligned=set(starts)
        if 'cigar' in a:
            shifts=[int(x.split('+')[0])-1 for x in a['events'].split(',') if x.endswith('+2')]
        else:
            shifts=[int(x.split(':')[0])-1 for x in a['events'].split(',') if x and int(x.split(':')[1])%3==2]
        # Aligned codons must finish before the word or start after its end.
        for i in positions:
            if starts[9]+3>i or starts[-10]<i+5: continue
            for d in distances:
                up,dn=phase(aligned,i,d)
                near=any(abs(x-i)<=3 for x in shifts)
                exact=i in shifts
                buckets[(i,d)].append((up,dn,int(near),int(exact)))
    for i in positions:
        for d in distances:
            data=buckets[i,d]
            n=len(data)
            counts=Counter(b for a,b,_,_ in data if a)
            u=sum(counts.values())
            scoreable=n>=3 and u>=3 and 10*u>=7*n
            favored=[str(w) for w in (3,4,5) if 10*counts[w]>=7*u and u]
            verdict=('low_coverage' if n<3 else 'upstream_other' if not scoreable else
                     favored[0] if len(favored)==1 else 'mixed')
            yield dict(position=i+1,distance=d,eligible=n,up=u,three=counts[3],four=counts[4],
                       five=counts[5],unknown=counts[None],classification=verdict,
                       nearby=sum(b[2] for b in data),exact=sum(b[3] for b in data))
def focal():
    alignments=defaultdict(list)
    for name in ['frame_alignments','last_alignments']:
        for a in rows(OUT/(name+'.tsv')):
            if a['penalty'] not in ['10','15','25']:continue
            mode=a.get('mode','LAST')
            alignments[a['marker'],mode,a['penalty']].append(a)
    out=[]
    for m in rows(MARKERS):
        s=m['dna']; first=int(m['start'])-1
        tags=annotate(m)
        positions=[x+first for x in words(s)]
        for (marker,mode,f),aa in sorted(alignments.items()):
            if m['marker']!=marker:continue
            for p in profile(aa,positions,(2,4,6)):
                i=p['position']-1-first
                out.append(dict(marker=marker,mode=mode,cost=f,word=s[i:i+5],role=tags.get(i,{}).get('role','other'),**p))
    table(EXT/'focal_phase.tsv',out)
    summary=[]
    for marker,mode,f in sorted(alignments):
        for d in [2,4,6]:
            batch=[r for r in out if (r['marker'],r['mode'],r['cost'],r['distance'])==(marker,mode,f,d)]
            for label,group in [('focal',[r for r in batch if r['role']=='focal']),
                    ('other_TT',[r for r in batch if r['role']!='focal' and r['word'].startswith('TT')]),
                    ('non_TT',[r for r in batch if not r['word'].startswith('TT')])]:
                c=Counter(r['classification'] for r in group)
                summary.append(dict(marker=marker,mode=mode,cost=f,distance=d,category=label,words=len(group),
                              low_coverage=c['low_coverage'],upstream_other=c['upstream_other'],three=c['3'],
                              four=c['4'],five=c['5'],mixed=c['mixed']))
    table(EXT/'phase_summary.tsv',summary)
if __name__=='__main__':focal()
