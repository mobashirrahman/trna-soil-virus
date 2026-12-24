#!/usr/bin/env python3
"""Generate focal read queries from observed local DNA markers."""
import re
from study_common import WORK,OUT,FOCUS,rows,table,rc,fasta,identify
TOP='SRR14194062_89911.-4'
REPEAT='SRR14194035_587439.-2'
TOPS=(321,362,550,579,608,655,1182)

def tracks():
    s={a:b for run in ('SRR14194062','SRR14194035','SRR27234830')
       for a,b in fasta(WORK/'marker'/f'{run}.paths.fa')}
    assert s[REPEAT].endswith(s[TOP])
    assert len(s[TOP])==1397
    yield 'T',TOP,s[TOP]
    for i,k in enumerate(['SRR27234830_2094fb637411.+1','SRR27234830_2094fb637411.+2',
                          'SRR27234830_9c14693edcb6.+0','SRR27234830_aede738d3a64.+2',
                          'SRR14194062_107120.+9','SRR14194062_107120.+12','SRR14194062_107120.+14']):
        yield 'P'+str(i+1),k,rc(s[k]) if 'aede' in k else s[k]

def main():
    meta,anchors,markers=[],[],[]
    for name,key,s in tracks():
        n=len(s)
        markers.append(dict(track=name,source_path=key,orientation='-' if 'aede' in key else '+',
                            length=n,sequence_id=identify(s)))
        tiles=set()
        if name=='T':
            tiles.update(range(12,n-16,5))
            tiles.add(n-17)
        for i in range(12,n-16):
            word=s[i:i+5]
            if name=='T' and i+1 in TOPS:
                assert word=='TTACC'
                target='focal'
            elif word in ('TTACC','TTACG'):
                target='other_word'
            elif word[2:] in ('ACC','ACG') and name=='T':target='other_prefix'
            elif i in tiles:target='tile'
            else: continue
            label=f'{name}.{i+1}'
            meta.append(dict(id=label,track=name,start=i+1,word=word,group=target,tile=int(i in tiles)))
            anchors.append(dict(id=label,left=s[max(0,i-35):i],site=word,right=s[i+5:i+40]))
    table(OUT/'local_anchors.tsv',anchors)
    table(OUT/'local_anchor_map.tsv',meta)
    table(OUT/'local_markers.tsv',markers)
if __name__=='__main__':main()
