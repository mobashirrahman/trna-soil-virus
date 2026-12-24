#!/usr/bin/env python3
"""Evaluate paired marine observations. Local strands are oriented for
a downstream translated site. The second test uses translated flanks."""
import argparse, csv, gzip, hashlib, subprocess
from collections import defaultdict, Counter
from study_common import executable,WORK,OUT,rows,table,fasta,rc,identify,oriented
from marine_probe import M,D,build
from compare_frames import translate
from read_tables import save_gzip
RUNS=('SRR1217461','SRR7467835','SRR7467836')
def collect():
    meta=[];hits=[]
    for run in RUNS:
        inputrows=list(rows(D/(run+'.marine')))
        by=defaultdict(list)
        for t in inputrows:by[t['spot']].append(t)
        ids=sorted(by,key=int)
        for i in range(0,len(ids),512):
            ask=ids[i:i+512]
            cmd=[executable('vdb-dump'),'data/study_reads/'+run+'.sra','-I','-C','READ,READ_LEN,QUALITY',
                 '-R',','.join(ask),'-f','tab']
            observed=subprocess.run(cmd,capture_output=True,check=True,text=True).stdout.splitlines()
            assert len(observed)==len(ask)
            for tag,line in zip(ask,observed):
                spot,bases,lengths,quals=line.split('\t')
                assert tag==spot
                a,b=map(int,lengths.split(','))
                q=list(map(int,quals.split(',')));assert len(bases)==len(q)==a+b
                for r in by[tag]:
                    assert r['m1']==bases[:a] and r['m2']==bases[a:]
                    hits.append(dict(run=run,**r,q1=''.join(chr(33+x)for x in q[:a]),
                                          q2=''.join(chr(33+x)for x in q[a:])))
        stats=next(rows(D/(run+'.marine.stats')))
        ena=next(rows(D/(run+'.ena.tsv')))
        assert (stats['spots'],stats['bases'])==(ena['read_count'],ena['base_count'])
        meta.append(dict(run=run,project=ena['study_accession'],sample=ena['sample_accession'],**stats,
                    hits=len(inputrows),unique_spots=len(ids)))
        print(run,len(inputrows),len(ids),flush=True)
    table(M/'runs.tsv',meta)
    save_gzip(M/'paired_observations.tsv.gz',hits)
    asm=[];summ=[]
    for p in sorted(D.glob('*.geom')):
        stats=next(rows(p.with_suffix('.geom.stats')))
        c=Counter()
        for r in rows(p):
            tot=sum(int(r[k])for k in ('acceptor','ac_stem','t_stem','g3t70'))
            info={k:v for k,v in r.items() if k!='context'}
            asm.append(dict(run=p.stem,**info,score=tot))
            c[tot]+=1
        summ.append(dict(run=p.stem,**stats,full=c[18],score17=c[17],score16=c[16]))
    table(M/'geometry.tsv',asm);table(M/'assemblies.tsv',summ)
def score_at_35(dna,protein,bl):
    aa=translate(dna);n=len(dna)
    left=[];right=[]
    for j in range(n+1):
        a,b=min(15,j//3),min(15,(n-j)//3)
        left.append(sum(bl.get((aa[j-3*k],protein[34-k]),0)for k in range(1,a+1)))
        right.append(sum(bl.get((aa[j+3*k],protein[35+k]),0)for k in range(b)))
    scores={};places={}
    for w in (3,4,5):
        d=[(left[j]+right[j+w],j)for j in range(6,n-5-w)if min(15,j//3)+min(15,(n-j-w)//3)>=15]
        scores[w]=max(s for s,i in d)
        places[w]=[i for s,i in d if s==scores[w]]
    m=max(scores.values())
    top=[w for w,s in scores.items() if s==m]
    w=top[0];j=places[w][0]
    call=(str(w) if len(top)==1 and len(places[w])==1 else 'ambiguous')
    return dict(score=m,s3=scores[3],s4=scores[4],s5=scores[5],call=call,pos0=j,
                ties=sum(len(places[k])for k in top),observed=dna[j:j+w]if call!='ambiguous' else '-')
def anchor(s,dna):
    """For each placement discard the intervening bases, keep all ties."""
    left,right=dna[96:102],dna[107:113]
    hits=[]
    for j in range(6,len(s)-8):
        x=sum(a==b for a,b in zip(s[j-6:j],left))
        if x<5:continue
        for w in range(3,8):
            if j+w+6>len(s):break
            y=sum(a==b for a,b in zip(s[j+w:j+w+6],right))
            if y>=5:hits.append((x+y,j,w))
    if not hits:return dict(anchor=0,anchor_score=0,anchor_pos0='',anchor_word='-')
    hits.sort(reverse=True)
    val,i,w=hits[0]
    tied=sum(x[0]==val for x in hits)>1
    return dict(anchor=1,anchor_score=val,anchor_pos0=i,anchor_word='ambiguous'if tied else s[i:i+w])
def evaluate(runrows):
    dna=build()
    protein=next(fasta(M/'p35.faa'))[1]
    bl={tuple(r.split()[:2]):int(r.split()[2]) for r in (OUT/'blosum62.tsv').read_text().splitlines()}
    bodies=dict(line.split() for line in (M/'probes.tsv').read_text().splitlines())
    for r in runrows:
        run=r['run'];mate=r['mate'];other=str(3-int(mate));strand=r['strand'];i=int(r['start0'])
        a=oriented(r['m'+mate],strand);b=oriented(r['m'+other],'-' if strand=='+' else '+')
        aq=r['q'+mate][::1 if strand=='+' else -1];bq=r['q'+other][::-1 if strand=='+' else 1]
        motif=a[i+34:i+39]
        probe=bodies[r['probe']]
        ox=[j for j in range(77)if (j<31 or j>=41) and 0<=i+j<len(a)]
        assert len(ox)==int(r['total']) and sum(a[i+j]==probe[j]for j in ox)==int(r['matched'])
        assert len(motif)==5
        fp=hashlib.sha256('|'.join(sorted((r['m1'],r['m2']))).encode()).hexdigest()[:24]
        info=dict(run=run,spot=r['spot'],fragment=fp,mate=mate,strand=strand,
            body=r['probe'],matched=r['matched'],total=r['total'],identity=round(int(r['matched'])/len(ox),5),
            loop_word=motif,loop_Q=min(ord(c)-33 for c in aq[i+34:i+39]))
        base=score_at_35(b,protein,bl)
        decoy=score_at_35(rc(b),protein,bl)
        ac=anchor(b,dna)
        z=base['pos0'];w=base['call']
        q=min(ord(c)-33 for c in bq[z:z+int(w)]) if w!='ambiguous' else ''
        yield dict(**info,**ac,**base,word_Q=q,reverse_score=decoy['score'],
                   complementary=int(base['observed']==rc(motif)))
def summary(data):
    allrows=[];details=[]
    for cut in (35,45,55,'anchor','exact_anchor'):
        for idmin in (.76,.90):
            for run in RUNS:
                seen=defaultdict(list)
                sub=[r for r in data if r['run']==run and float(r['identity'])>=idmin and r['strand']=='+']
                for r in sub:
                    if cut in ('anchor','exact_anchor'):
                        if int(r['anchor_score'])<(12 if cut=='exact_anchor'else 10):continue
                        word=r['anchor_word']
                    else:
                        if int(r['score'])<cut:continue
                        word=r['observed']
                    seen[r['spot']].append((r,word))
                groups=defaultdict(list)
                for k,options in seen.items():
                    first,word=options[0]
                    vals={(t['loop_word'],w)for t,w in options}
                    if len(vals)!=1:
                        groups['conflict','conflict'].append(first)
                    else:groups[first['loop_word'],word].append(first)
                for (motif,word),group in sorted(groups.items()):
                    details.append(dict(cutoff=cut,identity=idmin,run=run,loop_word=motif,site=word,
                            complementary=int(word==rc(motif)),spots=len(group),
                            pairs=len({r['fragment']for r in group}),
                            both_Q20=sum(int(r['loop_Q'])>=20 and int(r['word_Q']or 0)>=20 and
                                       r['observed']==word for r in group) if isinstance(cut,int) else '',
                            spot_ids=','.join(str(r['spot'])for r in group)))
                allrows.append(dict(cutoff=cut,identity=idmin,run=run,
                       eligible=len({r['spot']for r in sub}),called=len(seen),
                       complementary=sum(len(g)for (m,w),g in groups.items() if w==rc(m)),
                       reverse_decoys=len({r['spot']for r in sub if int(r['reverse_score'])>=cut})if isinstance(cut,int) else ''))
    table(M/'pair_summary.tsv',allrows);table(M/'pair_detail.tsv',details)
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--collect',action='store_true')
    if p.parse_args().collect:collect()
    with gzip.open(M/'paired_observations.tsv.gz','rt') as f:
        data=list(evaluate(csv.DictReader(f,delimiter='\t')))
    table(M/'pair_scores.tsv',data)
    summary(data)
if __name__=='__main__':main()
