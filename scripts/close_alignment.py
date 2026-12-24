#!/usr/bin/env python3
"""DNA-only global alignment, codon-position asymmetry and a single
exploratory pairwise NG86 calculation on the undisputed codons."""
from collections import Counter
import statistics
from Bio import Align
from Bio.codonalign.codonseq import CodonSeq,cal_dn_ds
from close_reads import DEST,TOP,ALT,EXT,fasta,rows,table

def gaps():
    ss=dict(fasta(EXT/'paths.fa'))
    x,y=ss[TOP][83:1312],ss[ALT][173:1390]
    sites=[int(r['T_nt'])for r in rows(DEST/'sites.tsv')if len(r['V'])==3]
    out=[]
    for match,mm,op,ex in [(1,-1,-5,-1),(1,-1,-3,-1),(1,-1,-2,-1),(2,-3,-5,-2)]:
        a=Align.PairwiseAligner();a.mode='global';a.match_score=match;a.mismatch_score=mm
        a.open_gap_score=op;a.extend_gap_score=ex
        alns=a.align(x,y)
        assert len(alns)<1000
        for n,v in enumerate(alns):
            path=list(zip(*v.coordinates)) if hasattr(v,'coordinates')else v.path
            ins=[];dels=[]
            for (p,q),(u,w) in zip(path,path[1:]):
                if p==u:dels.append((84+p,w-q))
                elif q==w:ins.append((84+p,u-p))
                else: assert u-p==w-q
            starts=[i for i,k in ins if k==2]
            assert starts
            out.append(dict(match=match,mismatch=mm,open=op,extension=ex,score=v.score,alternative=n+1,
                      total=len(alns),insertions=','.join(f'{i}+{k}'for i,k in ins),
                      deletions=','.join(f'{i}-{k}'for i,k in dels),
                      exact=sum(i in starts for i in sites),within_one=sum(min(abs(i-j)for j in starts)<=1 for i in sites),
                      extra_gaps=len(ins)+len(dels)-len(sites)))
    # Normalize order across versions that enumerate tied optima differently.
    by=Counter()
    out.sort(key=lambda t:(t['match'],t['open'],t['insertions'],t['deletions']))
    for t in out:
        k=t['match'],t['open'];by[k]+=1;t['alternative']=by[k]
    table(DEST/'dna_alignment.tsv',out)
def coding():
    data=list(rows(DEST/'positions.tsv'));answer=[]
    sites=[int(r['residue'])for r in data if r['state']=='site']
    for start,end in ((1,405),(1,154),(156,405),(189,362),(364,405)):
        for mask in (0,3,6):
            selected=[r for r in data[start-1:end] if min(abs(int(r['residue'])-j)for j in sites)>mask]
            assert not any(r['state']=='site'for r in selected)
            x,y=(CodonSeq(''.join(r[key]for r in selected)) for key in ('T','V'))
            dn,ds=cal_dn_ds(x,y,method='NG86')
            changes=[sum(r['T'][k]!=r['V'][k] for r in selected)for k in range(3)]
            answer.append(dict(start=start,end=end,masked_radius=mask,codons=len(selected),
                    changes_pos1=changes[0],changes_pos2=changes[1],changes_pos3=changes[2],
                    synonymous=sum(r['state']=='synonymous' for r in selected),
                    changed_aa=sum(r['state']=='different_aa' for r in selected),
                    dN=round(dn,6),dS=round(ds,6),ratio=round(dn/ds,6) if dn>=0 and ds>0 else 'NA'))
    table(DEST/'coding.tsv',answer)
if __name__=='__main__':gaps();coding()
