#!/usr/bin/env python3
"""Extract observed neighborhoods for the same proximity test on ALL core calls.
No choice of flank uses a site word or protein alignment.
"""
import concurrent.futures as cf
import csv,os,subprocess,re,shutil
from collections import defaultdict
from pathlib import Path
from study_common import executable,WORK,OUT,PRIMARY,PEAT,ORIGINAL,JGI,rows,table,fasta,oriented,target,identify

def source(n):
    if n=='all_soil_phage':return Path('data/study_lvd/all_soil_phage.fna')
    if n==JGI:return Path('data/carrier_3300051193/Ga0528480_contigs.fna')
    if n in ORIGINAL:return Path('work/peat_trna')/('full' if n in PEAT else 'cited')/f'{n}.fna'
    return Path('data/study_logan')/f'{n}.contigs.fa.zst'

def extract(n):
    dest=WORK/'post'/n
    path=source(n)
    requested=defaultdict(list)
    for r in rows(WORK/'bodies'/(n+'.tsv')):
        if r['criterion']=='core' or (len(r['loop'])==10 and re.search('[GC]GTAA',r['loop'])):
            requested[r['id'].encode()].append(r)
    if path.suffix=='.zst':
        proc=subprocess.Popen([executable('zstd'),'-dc',str(path)],stdout=subprocess.PIPE)
        stream=proc.stdout
    else:stream=open(path,'rb')
    metadata=[]
    with stream, dest.with_suffix('.linked').open('w') as linked, dest.with_suffix('.neighborhood').open('w') as flank:
        def save(key,b):
            if key not in requested:return
            s=b''.join(b).decode().upper()
            rlist=requested.pop(key)
            if any(len(r['loop'])==10 and re.search('[GC]GTAA',r['loop']) for r in rlist):
                print('>'+key.decode(),s,sep='\n',file=linked)
            loci=defaultdict(list)
            for r in rlist:
                if r['criterion']=='core':
                    loci[(r['strand'],r['tloop'])].append(r)
            for (strand,t),group in loci.items():
                # One locus per shared T-loop coordinate, reporting all tied lengths.
                r=sorted(group,key=lambda a:(-int(a['acceptor_pairs']),int(a['prefix']),int(a['start'])))[0]
                z=oriented(s,strand)
                label=key.decode()+'.'+strand+t
                anchor=int(t)-1 if strand=='+' else len(s)-int(t)
                lo=max(0,anchor-1550);hi=min(len(s),anchor+1520)
                for q in group:
                    i=int(q['start'])-1 if strand=='+' else len(s)-int(q['start'])
                    assert len(z)==int(q['n']) and z[i:i+len(q['sequence'])]==q['sequence']
                arm=z[lo:hi]
                print('>'+label,arm,sep='\n',file=flank)
                metadata.append(dict(assembly=n,locus=label,contig=key.decode(),n=len(s),strand=strand,
                   tloop=t,context_length=len(arm),oriented_offset_0=lo,context_id=identify(arm),
                   loop_lengths=','.join(map(str,sorted(set(len(q['loop'])for q in group)))),
                   has10=int(any(len(q['loop'])==10 for q in group)),target=int(any(target(q) for q in group)),
                   loop_words=','.join(sorted(set(q['loop']for q in group))),placements=len(group)))
        key=None;buf=[]
        for line in stream:
            if line.startswith(b'>'):
                save(key,buf);buf=[]
                key=line[1:].split(None,1)[0]
            elif key in requested:buf.append(line.strip())
        save(key,buf)
    if path.suffix=='.zst' and proc.wait()!=0:raise ValueError(path)
    if requested:raise ValueError((n,len(requested)))
    return metadata

def main():
    (WORK/'post').mkdir(parents=True,exist_ok=True)
    names=sorted(p.stem for p in (WORK/'bodies').glob('*.tsv'))
    with cf.ProcessPoolExecutor(int(os.environ.get('JOBS',5))) as pool:
        metadata=[r for group in pool.map(extract,names) for r in group]
    for suffix in ('linked','neighborhood'):
        with (WORK/'post'/(suffix+'.fa')).open('wb') as out:
            for n in names:
                with (WORK/'post'/(n+'.'+suffix)).open('rb') as f:shutil.copyfileobj(f,out)
    assert len({r['locus']for r in metadata})==len(metadata)
    table(OUT/'neighborhoods.tsv',metadata)
    print(len(names),'databases',len(metadata),'loci',sum(r['target']for r in metadata),'targets')

if __name__=='__main__':main()
