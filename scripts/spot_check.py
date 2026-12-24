#!/usr/bin/env python3
"""Verify selected SRA spot IDs by explicit direct retrieval. Save read-pair
fingerprints and quality summaries, not the underlying raw libraries."""
import argparse, csv, hashlib, subprocess
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from study_common import executable,WORK,OUT,rows,table,rc,oriented,target,identify,PRIMARY,FOCUS

def read_ids(run):
    p=WORK/'raw'
    hits=defaultdict(list)
    for r in rows(p/f'{run}.tsv'):
        if target(r):hits[r['id']].append(('body',r))
    if (p/f'{run}.local').exists():
        for r in rows(p/f'{run}.local'):
            if r['id'].startswith('P') or r['id'] in ('T.321','T.362','T.550','T.579','T.608','T.655','T.1182'):
                hits[r['spot']].append(('local',r))
    for r in rows(p/f'{run}.anchors'):
        if (r['id'].startswith(FOCUS+'.') or r['id'].startswith('SRR14194062_107120.')
            or min(int(r['left_match']),int(r['right_match']))>=16):
            hits[r['spot']].append(('assembly',r))
    return hits

def main(run):
    p=WORK/'raw';hits=read_ids(run)
    out=p/f'{run}.checked.tsv'
    if not hits:
        out.write_text('run\tspot\tfragment\n')
        return
    anchors={r['id']:r for param in ('anchors','local_anchors') for r in rows(OUT/(param+'.tsv'))}
    print(run,len(hits),'spots',flush=True)
    records=[]
    ids=sorted(hits,key=int)
    for start in range(0,len(ids),512):
        requested=ids[start:start+512]
        cmd=[executable('vdb-dump'),f'data/study_reads/{run}.sra','-I','-C','READ,READ_LEN,QUALITY',
              '-R',','.join(requested),'-f','tab']
        result=subprocess.run(cmd,capture_output=True,check=True,text=True).stdout.splitlines()
        assert len(result)==len(requested),(run,len(result),len(requested))
        for line,asked in zip(result,requested):
            spot,bases,lengths,quals=line.split('\t')
            assert spot==asked
            a,b=map(int,lengths.split(','))
            values=list(map(int,quals.split(',')))
            assert len(values)==len(bases)==a+b
            # Collapse exact pairs even if the labels of the two ends are exchanged.
            pair='|'.join(sorted((bases[:a],bases[a:])))
            fragment=hashlib.sha256(pair.encode()).hexdigest()[:24]
            for kind,r in hits[spot]:
                lower,upper=(0,a) if r['mate']=='1' else (a,a+b)
                strand=r['strand'];s=oriented(bases[lower:upper],strand)
                q=values[lower:upper][::1 if strand=='+' else -1]
                if kind=='body':
                    i=int(r['start'])-1 if strand=='+' else len(s)-int(r['start'])
                    observed=r['sequence']
                    tag=identify(observed)
                else:
                    i=int(r['offset']);observed=r['observed'];tag=r['id']
                    j=i+len(observed)
                    l=int(r['left_match']);h=int(r['right_match'])
                    assert s[i-l:i]==anchors[tag]['left'][-l:]
                    assert s[j:j+h]==anchors[tag]['right'][:h]
                assert s[i:i+len(observed)]==observed
                sub=q[i:i+len(observed)]
                records.append(dict(run=run,spot=spot,fragment=fragment,kind=kind,id=tag,mate=r['mate'],
                       strand=strand,oriented_offset_0=i,exact_span=observed if kind!='body' else len(observed),
                       min_Q=min(sub) if sub else '',mean_Q=round(sum(sub)/len(sub),2) if sub else '',
                       n_below_20=sum(x<20 for x in sub)))
    table(out,records)
    print(run,len(records),'verified spans',flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('runs',nargs='*')
    a=ap.parse_args()
    runs=a.runs or sorted(p.stem for p in (WORK/'raw').glob('*.anchors'))
    with ThreadPoolExecutor(4) as pool:list(pool.map(main,runs))
    table(OUT/'spot_checks.tsv',(r for run in runs for r in rows(WORK/'raw'/f'{run}.checked.tsv')))
