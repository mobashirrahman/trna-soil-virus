#!/usr/bin/env python3
"""Make a reference manifest from the *assembled* fragments. No reference bases
inside the interval are used when counting alternate alleles in reads.
"""
import re
from study_common import WORK,OUT,FOCUS,SITES,subset,fasta,table,oriented,index1

def main():
    seq=dict(fasta(WORK/'post/linked.fa'))
    seq.update(fasta(WORK/'survey'/f'{FOCUS}.fna'))
    targets=[]
    meta=[]
    def add(name,s,strand,i,w,group):
        assert 12<=i<=len(s)-w-12
        pos=index1(i,len(s),strand)
        key=f'{name}.{strand}{pos}'
        targets.append(dict(id=key,left=s[max(0,i-35):i],site=s[i:i+w],right=s[i+w:i+w+35]))
        meta.append(dict(id=key,contig=name,strand=strand,pos=pos,group=group,reference=s[i:i+w]))
    s=seq[FOCUS]
    for m in re.finditer('TTAC[CG]',s[5859:7058]):
        i=5859+m.start()
        group='internal' if i+1 in SITES[1:] else 'upstream' if i+1==SITES[0] else 'incidental'
        add(FOCUS,s,'+',i,5,group)
    assert sum(r['group']=='internal' for r in meta)==6
    for r in subset():
        if r['criterion']!='core' and r['id']!='SRR34877076_265345': continue
        name,strand=r['id'],r['strand']
        s=oriented(seq[name],strand)
        i=int(r['start'])-1 if strand=='+' else len(s)-int(r['start'])
        j=i+len(r['sequence'])
        assert s[i:j]==r['sequence']
        a=i+int(r['prefix'])+5
        assert s[a:a+10]==r['loop']
        add(name,s,strand,a,10,'loop_'+r['criterion'])
        # Context positions include incidental words. These are located on
        # the tRNA strand, which need not coincide with a coding sequence.
        for m in re.finditer('TTAC[CG]',s):
            z=m.start()
            if abs(z-j)<=1500 and (z+5<=i or z>=j) and 12<=z<=len(s)-17:
                add(name,s,strand,z,5,'context')
    assert len(set(r['id'] for r in meta))==len(meta)
    table(OUT/'anchors.tsv',targets)
    table(OUT/'anchor_map.tsv',meta)
if __name__=='__main__': main()
