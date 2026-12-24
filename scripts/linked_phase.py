#!/usr/bin/env python3
"""Exploratory follow-up. Linkage with assembled or unphased local
neighborhoods. Repeat all eligible sites, including alternatives."""
import argparse, csv, gzip, subprocess, re
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from study_common import WORK,OUT,JGI,rows,table,fasta,identify,rc
from compare_frames import align
from phase_compare import EXT,profile,words

D=WORK/'extension'
def prepare():
    D.mkdir(exist_ok=True)
    records={};meta=[]
    ctgs=dict(fasta(WORK/'post/neighborhood.fa'))
    for r in rows(OUT/'neighborhoods.tsv'):
        if r['target']!='1': continue
        key=r['locus'];s=ctgs[key]
        body,={q['sequence'] for q in rows(OUT/'candidates.tsv') if
               q['id']==r['contig'] and q['criterion']=='core'}
        assert body in s
        records[key]=s
        meta.append((key,r['assembly'],'assembly',body))
    for p in sorted((WORK/'marker').glob('*.paths.fa')):
        seeds=dict(line.split() for line in p.with_suffix('').with_suffix('.in').read_text().splitlines())
        for key,s in fasta(p):
            k,ext=key.rsplit('.',1)
            assert s.startswith(seeds[k]) if ext[0]=='+' else s.endswith(seeds[k])
            assert key not in records
            records[key]=s
            meta.append((key,k.split('_')[0],'branch',seeds[k]))
    with (D/'records.fa').open('w') as f:
        for n,s in records.items(): print('>'+n,s,sep='\n',file=f)
    queries=dict(fasta(WORK/'hom/both.faa'))
    with (D/'masked.faa').open('w') as f:
        for n in ('topsoil_7X','7site'):print('>'+n,queries[n],sep='\n',file=f)
    cmd=['tblastn','-query',str(D/'masked.faa'),'-subject',str(D/'records.fa'),'-evalue','0.01','-seg','yes',
         '-word_size','3','-max_target_seqs','15000','-outfmt',
         '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore sframe slen']
    hits=defaultdict(list)
    data=subprocess.run(cmd,capture_output=True,check=True,text=True).stdout
    fields='probe marker pident length qstart qend sstart send evalue bitscore sframe slen'.split()
    search=list(csv.DictReader(data.splitlines(),fieldnames=fields,delimiter='\t'))
    table(EXT/'local_hits.tsv',search)
    for r in search:
        if float(r['evalue'])<=1e-5 and int(r['length'])>=50:hits[r['marker']].append(r)
    panel=[];ww=[];anchors={}
    for key,run,origin,seq in meta:
        h=max(hits[key],key=lambda q:float(q['bitscore'])) if hits[key] else None
        motif,=set(re.findall('[GC]GTAA',seq))
        q='top' if h and h['probe']=='topsoil_7X' else 'secondary' if h else '-'
        strand='-' if h and int(h['sframe'])<0 else '+'
        s=records[key] if strand=='+' else rc(records[key])
        panel.append(dict(marker=key,run=run,source=origin,footprint=identify(seq),loop=motif,n=len(s),
                          context=identify(s),family=q,orientation=strand,best_bits=h['bitscore'] if h else ''))
        if not h:continue
        for i in words(s):
            word=s[i:i+5]
            uid=identify(s[i-30:i+35]) if len(s)-35>=i>=30 else '-'
            role='other' if word[:2]!='TT' else 'match' if word==rc(motif) else 'mismatch'
            ww.append(dict(marker=key,position=i+1,word=word,relation=role,window=uid))
            if role!='other' and uid!='-' and run!=JGI:
                a=dict(id=uid,left=s[i-30:i],site=word,right=s[i+5:i+35])
                assert uid not in anchors or anchors[uid]==a
                anchors[uid]=a
    table(EXT/'contexts.tsv',panel)
    table(EXT/'words.tsv',ww)
    table(EXT/'anchors.tsv',anchors.values())
    print('candidate neighborhoods',Counter((r['source'],r['family'])for r in panel),len(anchors),'read anchors')
def align_one(args):
    n,f,s=args
    refs=dict(fasta(OUT/('top_homologs.faa' if f=='top' else 'homologs.faa')))
    return align(dict(marker=n,start=1,dna=s),'observed',refs,15,tags={})[0]
def do_align():
    records=dict(fasta(D/'records.fa'))
    tasks={}
    for r in rows(EXT/'contexts.tsv'):
        if r['family']=='-':continue
        n=r['marker']
        s=records[n] if r['orientation']=='+' else rc(records[n])
        assert r['context']==identify(s)
        tasks[r['context']]=(r['context'],r['family'],s)
    with ProcessPoolExecutor(5) as pool:
        out=[a for group in pool.map(align_one,tasks.values()) for a in group]
    table(EXT/'alignments.tsv',out)
def summarize():
    maps={r['marker']:r for r in rows(EXT/'contexts.tsv')}
    words_at=defaultdict(dict)
    for w in rows(EXT/'words.tsv'):words_at[w['marker']][int(w['position'])-1]=w
    aa=defaultdict(list)
    for a in rows(EXT/'alignments.tsv'):
        aa[a['marker']].append(a)
    out=[];unique=defaultdict(list)
    for n,positions in words_at.items():
        m=maps[n]
        alns=aa[m['context']]
        assert alns
        for p in profile(alns,positions):
            w=positions[p['position']-1]
            r=dict(marker=n,run=m['run'],source=m['source'],context=m['context'],family=m['family'],
                   loop=m['loop'],word=w['word'],relation=w['relation'],window=w['window'],**p)
            out.append(r)
            if w['window']!='-' and r['eligible']>=3:unique[w['window']].append(r)
    table(EXT/'phase.tsv',out)
    ww=[]
    for k,g in sorted(unique.items()):
        def vals(key):return ','.join(sorted(set(str(x[key])for x in g)))
        ww.append(dict(window=k,word=vals('word'),loop=vals('loop'),relation=vals('relation'),family=vals('family'),
                       origins=vals('source'),runs=vals('run'),instances=len(g),contexts=len(set(x['context']for x in g)),
                       classification=vals('classification'),min_up=min(r['up']for r in g),max_up=max(r['up']for r in g),
                       min_nearby=min(r['nearby']for r in g),max_nearby=max(r['nearby']for r in g),
                       markers=vals('marker')))
    table(EXT/'unique_windows.tsv',ww)
    for cs in ['assembly','branch','all']:
        rows1=[r for r in ww if cs=='all' or cs in r['origins']]
        print(cs,len(rows1),Counter((r['relation'],r['classification'])for r in rows1))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--prepare',action='store_true')
    p.add_argument('--align',action='store_true')
    args=p.parse_args()
    if args.prepare:prepare()
    if args.align:do_align()
    summarize()
