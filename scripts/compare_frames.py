#!/usr/bin/env python3
"""Compare uninterrupted and unconstrained frame-switching homolog alignments.

Run with --prepare to extract only the two observed marker intervals from the
raw analysis. The resulting comparison can be rerun on compact retained data.
"""
import argparse, statistics, subprocess
from collections import Counter
from Bio.Seq import Seq
from study_common import WORK,OUT,FOCUS,SITES,rows,table,fasta
from local_targets import TOP,TOPS,tracks

MARKERS=OUT/'frame_markers.tsv'
MODELS=('three','four','five','six_two','five_two')
def prepare():
    main=next(tracks())[2]
    sec=dict(fasta(WORK/'survey'/f'{FOCUS}.fna'))[FOCUS]
    data=[]
    for name,source,s,a,b,sites in [('top',TOP,main,84,1312,TOPS),
                                   ('secondary',FOCUS,sec,5880,7058,SITES[1:])]:
        assert s[a-1:a+2]=='ATG' and s[b:b+3] in ('TGA','TAA','TAG')
        assert all(s[i-1:i+4]=='TTACC' for i in sites)
        data.append(dict(marker=name,source=source,start=a,end=b,sites=','.join(map(str,sites)),dna=s[a-1:b]))
    table(MARKERS,data)

def translate(s):
    """Standard-code translation of the codon at every successive base."""
    out=['?']*(len(s)-2)
    for k in range(3):
        part=s[k:k+3*((len(s)-k)//3)].replace('?','N')
        out[k::3]=str(Seq(part).translate())
    return ''.join('?' if 'N' in s[i:i+3] else c for i,c in enumerate(out))

def annotate(row):
    """Catalogue eligible controls in the frame proposed by the word-chain screen."""
    start=int(row['start'])
    z={int(u)-start for u in row['sites'].split(',')}
    s=row['dna']
    pos=0
    phase={}
    while pos+3<=len(s):
        phase[pos]=len(phase)+1
        assert s[pos:pos+3] not in ('TGA','TAA','TAG')
        pos+=5 if pos in z else 3
    assert pos==len(s) and z.issubset(phase)
    tags={}
    for i in range(len(s)-4):
        word=s[i:i+5]
        if i in z: role='focal'
        elif word in ('TTACC','TTACG'):role='other_in_frame' if i in phase else 'out_of_frame'
        elif i in phase and word[2:] in ('ACC','ACG') and 11<=phase[i]<=len(phase)-10:role='other_prefix'
        else:continue
        tags[i]=dict(marker=row['marker'],position=start+i,word=word,role=role,
                     model_residue=phase.get(i,''),model_length=len(phase))
    return tags

def project(cigar,i,j):
    """Yield the 0-based nucleotide/residue pairs along the traceback."""
    for c in cigar:
        if c=='D': i+=1
        elif c=='I': j+=3
        else:
            width=int(c)
            yield (j,i,width)
            j+=width; i+=1

def align(marker,mode,refs,penalty,flanks=False,tags=None):
    first=int(marker['start'])
    dna=marker['dna']
    if tags is None:tags=annotate(marker)
    if mode=='masked':
        for x,r in tags.items():
            if r['role']=='focal':dna=dna[:x]+'NNNNN'+dna[x+5:]
    aa=translate(dna)
    starts=','.join(map(str,tags)) if flanks else '-'
    args=''.join(f'{name} {p} {aa} {penalty} {starts}\n' for name,p in refs.items())
    cmd=[str(WORK/'codon_compare'),str(OUT/'blosum62.tsv')]
    data=subprocess.run(cmd,input=args,check=True,text=True,capture_output=True).stdout
    am,ev,fl=[],[],[]
    for line in data.splitlines():
        t,label,f,*v=line.split('\t')
        info=dict(marker=marker['marker'],ref=label,mode=mode,penalty=f)
        if t=='A':
            sc,ai,aj,u,w,m,idn,stops,k=map(int,v[:9])
            trace,cigar=v[9:11]
            steps=list(project(cigar,int(ai),int(u)))
            assert len(steps)==m
            shifts=[(z,r,a-3)for z,r,a in steps if a>3]
            assert len(shifts)==k
            am.append(dict(**info,score=sc,protein_start=ai+1,protein_end=aj,
                           dna_start=u+first,dna_end=w+first-1,aligned=m,identical=idn,
                           stops=stops,changes=k,events=','.join(f'{first+z}+{d}'for z,r,d in shifts),cigar=cigar))
            for x,tag in tags.items():
                left=sum(z+a<=x for z,r,a in steps)
                right=sum(z>=x+5 for z,r,a in steps)
                nearest=min(((abs(z-x),z-x,d)for z,r,d in shifts if d==2),default=None)
                off=nearest[1] if nearest is not None else ''
                ev.append(dict(**info,**{a:b for a,b in tag.items() if a!='marker'},
                            left_aligned=left,right_aligned=right,eligible=int(min(left,right)>=10),
                            closest_plus2=off,within_one_codon=int(off!='' and abs(off)<=3),
                            exact=int(off==0)))
        else:
            assert t=='B'
            z=int(v[0]); tag=tags[z]
            vals={}
            for i,key in enumerate(MODELS):
                score,bal,ties,res=v[4*i+1:4*i+5]
                vals.update({key:int(score),key+'_min_side':int(bal),key+'_ties':int(ties),key+'_aa':res})
            fl.append(dict(**info,**{a:b for a,b in tag.items() if a!='marker'},**vals,
                       five_minus_three=vals['five']-vals['three'],
                       five_minus_best_alternative=vals['five']-max(vals[y] for y in MODELS if y!='five')))
    return am,ev,fl

def summarize(am,ev,fl):
    summary=[];scores=[];flanks=[]
    for marker in ('top','secondary'):
        group=[r for r in am if r['marker']==marker]
        baseline=[r for r in group if r['penalty']=='10000']
        for mode,penalty in sorted({(r['mode'],r['penalty'])for r in group if r['penalty']!='10000'}):
            no={r['ref']:r['score']for r in baseline if r['mode']==mode}
            selected=[r for r in group if r['mode']==mode and r['penalty']==penalty]
            a=[r for r in ev if r['marker']==marker and r['mode']==mode and r['penalty']==penalty]
            info=dict(marker=marker,mode=mode,penalty=penalty)
            scores.append(dict(**info,n=len(selected),n_better=sum(r['score']>no[r['ref']] for r in selected),
                     median_score=statistics.median(r['score'] for r in selected),
                     median_single_frame=statistics.median(no.values()),
                     median_delta=statistics.median(r['score']-no[r['ref']] for r in selected),
                     median_changes=statistics.median(r['changes'] for r in selected),
                     median_matches=statistics.median(r['aligned'] for r in selected)))
            for pos in sorted({r['position'] for r in a}):
                sub=[r for r in a if r['position']==pos]
                ok=[r for r in sub if r['eligible']]
                r=sub[0]
                summary.append(dict(**info,position=pos,word=r['word'],role=r['role'],model_residue=r['model_residue'],
                                    references=len(sub),eligible=len(ok),exact=sum(r['exact'] for r in ok),
                                    within_one_codon=sum(r['within_one_codon'] for r in ok)))
        aa=[r for r in fl if r['marker']==marker]
        for pos in sorted({r['position'] for r in aa}):
            sub=[r for r in aa if r['position']==pos]
            ok=[r for r in sub if r['five_min_side']>=30 and r['three_min_side']>=30]
            residues=Counter(r['five_aa'] for r in ok if len(r['five_aa'])==1)
            r=sub[0]
            flanks.append(dict(marker=marker,position=pos,word=r['word'],role=r['role'],model_residue=r['model_residue'],
                           references=len(sub),balanced=len(ok),
                           favor_five_over_three=sum(r['five_minus_three']>0 for r in ok),
                           favor_five_after_penalty=sum(r['five_minus_three']>15 for r in ok),
                           favor_five_over_all=sum(r['five_minus_best_alternative']>0 for r in ok),
                           median_five_minus_three=statistics.median(r['five_minus_three'] for r in ok) if ok else '',
                           unambiguous=sum(residues.values()),modal_residue=residues.most_common(1)[0][0] if residues else '-',
                           residues=','.join(f'{a}={b}'for a,b in residues.most_common())))
    return summary,scores,flanks

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--prepare',action='store_true')
    if parser.parse_args().prepare:prepare()
    am,ev,fl=[],[],[]
    for r in rows(MARKERS):
        refs=dict(fasta(OUT/('top_homologs.faa' if r['marker']=='top' else 'homologs.faa')))
        print(r['marker'],len(refs),Counter(x['role']for x in annotate(r).values()),flush=True)
        for mode,fs in [('observed',10000),('observed',10),('observed',15),('observed',25),('masked',10000),('masked',15)]:
            x,y,z=align(r,mode,refs,fs,mode=='observed' and fs==15)
            am.extend(x);ev.extend(y);fl.extend(z)
    sm,sc,fs=summarize(am,ev,fl)
    for name,data in [('alignments',am),('transitions',ev),('flank_comparisons',fl),('site_summary',sm),('score_summary',sc),('flank_summary',fs)]:
        table(OUT/('frame_'+name+'.tsv'),data)
if __name__=='__main__':main()
