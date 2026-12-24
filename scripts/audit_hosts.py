#!/usr/bin/env python3
"""Independently call saved host genomes and audit bases after actual anticodons.

python3 -I scripts/audit_hosts.py [--workers 8] [--reuse-scan]
Only local FASTA files and the established local tRNAscan-SE are used.
"""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import random
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[1]
BIN=ROOT/'env/bin/tRNAscan-SE'
DATA=ROOT/'data/streptosporangiaceae/unz/ncbi_dataset/data'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path,rows,fields=None):
    rows=list(rows)
    with path.open('w') as f:
        w=csv.DictWriter(f, fieldnames=fields or list(rows[0]), delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(rows)


def scan(fasta,out,reuse):
    acc=fasta.parent.name
    raw=out/'raw'
    prefix=raw/acc
    cmd=[str(BIN),'-B','--thread','1','-Q','-o',str(prefix)+'.tsv',
         '-f',str(prefix)+'.ss','-m',str(prefix)+'.stats',str(fasta)]
    cache=prefix.with_suffix('.done.json')
    fingerprint=dict(command=cmd,input_sha256=sha(fasta),binary_sha256=sha(BIN))
    if not(reuse and cache.exists() and json.loads(cache.read_text())==fingerprint):
        env=dict(os.environ,PATH=str(ROOT/'env/bin')+os.pathsep+os.environ.get('PATH',''),
                 TMPDIR=str(out/'tmp'))
        with open(str(prefix)+'.log','w') as log:
            subprocess.run(cmd,env=env,stdout=log,stderr=subprocess.STDOUT,check=True,cwd=ROOT)
        cache.write_text(json.dumps(fingerprint,indent=2)+'\n')
    return dict(accession=acc,fasta=str(fasta.relative_to(ROOT)),input_sha256=fingerprint['input_sha256'],
                input_bytes=fasta.stat().st_size,command=json.dumps([s.replace(str(ROOT)+os.sep, "") for s in cmd]))


def structures(path):
    records={}
    for block in re.split(r'\n\s*\n',path.read_text()):
        h=re.search(r'^(\S+)\.trna(\d+)\s+\((\d+)-(\d+)\)',block,re.M)
        if not h: continue
        ac=re.search(r'Type:\s+(\S+)\s+Anticodon:\s+(\S+)\s+at\s+(\d+)-(\d+)',block)
        seq=re.search(r'^Seq:\s*(\S+)',block,re.M)
        st=re.search(r'^Str:\s*(\S+)',block,re.M)
        records[h[1],int(h[2])]=dict(ac_start=int(ac[3]) if ac else 0,
              ac_end=int(ac[4]) if ac else 0,anticodon=ac[2] if ac else '',
              sequence=seq[1].upper().replace('U','T') if seq else '',
              structure=st[1] if st else '',ss_pseudo='pseudogene' in block.lower())
    return records


def after_anticodon(seq,start,end):
    """Use reported 1-based inclusive positions; never assume seq[36:38]."""
    if start < 1 or end-start!=2 or len(seq)<end+2:
        return ''
    return seq[end:end+2]


def canonical_loop(structure,start,end):
    # The canonical 7-base loop starts two residues before the anticodon.
    left=start-3;right=end+2
    return (left>0 and right<len(structure) and structure[left:right]=='.'*7
            and structure[left-1]=='>' and structure[right]=='<')


def parse(acc,path):
    ss=structures(path.with_suffix('.ss'))
    records=[]
    for line in path.read_text().splitlines():
        f=line.split()
        if len(f)<9 or not f[1].isdigit() or not f[2].isdigit():continue
        key=f[0],int(f[1])
        if key not in ss:raise ValueError(f'Missing structure for {acc}:{key}')
        s=ss[key]
        a,b=s['ac_start'],s['ac_end'];seq=s['sequence']
        ac=seq[a-1:b] if a else ''
        valid=(bool(a) and ac==s['anticodon'].upper().replace('U','T') and ac==f[5]
               and len(ac)==3 and set(ac)<=set('ACGT'))
        post=after_anticodon(seq,a,b) if valid else ''
        pseudo=s['ss_pseudo'] or 'pseudo' in ' '.join(f[4:]).lower()
        intron=int(f[6])!=0 or int(f[7])!=0
        canonical=valid and not intron and canonical_loop(s['structure'],a,b)
        records.append(dict(accession=acc,contig=f[0],trna_number=f[1],start=f[2],end=f[3],
            type=f[4],anticodon=f[5],score=f[8],note=' '.join(f[9:]),pseudo=int(pseudo),
            intron=int(intron),ac_start=a,ac_end=b,anticodon_valid=int(valid),
            canonical_loop=int(canonical),post_anticodon=post,A37=int(post[:1]=='A'),
            AA37_38=int(post=='AA'),ANN_reading=int(valid and ac.endswith('T')),
            sequence_sha256=hashlib.sha256(seq.encode()).hexdigest(),sequence=seq))
    if len(records)!=len(ss):raise ValueError(f'Table/structure count mismatch for {acc}')
    return records


def verify_genomic_sequences(fasta,records):
    seqs={};name=None
    for line in fasta.read_text().splitlines():
        if line.startswith('>'):
            name=line[1:].split()[0];seqs[name]=[]
        elif name:seqs[name].append(line.strip())
    seqs={k:''.join(v).upper() for k,v in seqs.items()}
    for r in records:
        start,end=int(r['start']),int(r['end'])
        seq=seqs[r['contig']][min(start,end)-1:max(start,end)]
        if start>end:seq=seq.translate(str.maketrans('ACGT','TGCA'))[::-1]
        # Intron-bearing predictions require a separate spliced coordinate map.
        if not r['intron'] and seq!=r['sequence']:
            raise ValueError(f"Genomic sequence mismatch for {r['accession']}:{r['contig']}:{start}-{end}")


def summaries(rows,scope,filter_name,members=None):
    groups={'all':rows,'ANN_reading':[r for r in rows if r['ANN_reading']],
            'non_ANN':[r for r in rows if not r['ANN_reading']]}
    for key in ('Thr_GGT','Thr_CGT','Thr_TGT','Tyr_GTA'):
        iso,ac=key.split('_');groups[key]=[r for r in rows if r['type']==iso and r['anticodon']==ac]
    result=[]
    for group,rs in groups.items():
        measured=[r for r in rs if len(r['post_anticodon'])==2]
        hashes={r['sequence_sha256'] for r in rs}
        support=rs if members is None else [r for r in members if r['sequence_sha256'] in hashes]
        result.append(dict(scope=scope,filter=filter_name,group=group,genes=len(rs),
            measured=len(measured),genomes=len({r['accession'] for r in support}),
            A37=sum(r['A37'] for r in measured),AA37_38=sum(r['AA37_38'] for r in measured),
            A37_rate=sum(r['A37'] for r in measured)/len(measured) if measured else '',
            AA_rate=sum(r['AA37_38'] for r in measured)/len(measured) if measured else '',
            post_distribution=json.dumps(dict(sorted(Counter(r['post_anticodon'] for r in measured).items())))))
    return result


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,default=ROOT/'results/host_audit')
    ap.add_argument('--workers',type=int,default=8)
    ap.add_argument('--reuse-scan',action='store_true')
    a=ap.parse_args();out=a.out.resolve()
    for p in (out,out/'raw',out/'tmp'):p.mkdir(parents=True,exist_ok=True)
    files=sorted(DATA.glob('*/*.fna'))
    if not files:raise RuntimeError('No saved host FASTA files')
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        manifest=list(pool.map(lambda p:scan(p,out,a.reuse_scan),files))
    write(out/'scan_manifest.tsv',manifest)
    records=[]
    for p in files:
        calls=parse(p.parent.name,out/'raw'/f'{p.parent.name}.tsv')
        verify_genomic_sequences(p,calls)
        records.extend(calls)
    write(out/'genes.tsv',records)
    write(out/'ANN_A37_exceptions.tsv',[
        r for r in records if r['canonical_loop'] and not r['pseudo']
        and r['ANN_reading'] and not r['A37']],fields=list(records[0]))
    metadata={r['accession']:r for r in (json.loads(line) for line in
              (DATA/'assembly_data_report.jsonl').read_text().splitlines())}
    genome_rows=[]
    for p in files:
        acc=p.parent.name;meta=metadata[acc]
        rs=[r for r in records if r['accession']==acc]
        genome_rows.append(dict(accession=acc,organism=meta['organism']['organismName'],
            taxid=meta['organism']['taxId'],assembly_level=meta['assemblyInfo']['assemblyLevel'],
            calls=len(rs),pseudogenes=sum(r['pseudo'] for r in rs),
            canonical_nonpseudo=sum(r['canonical_loop'] and not r['pseudo'] for r in rs),
            unique_call_sequences=len({r['sequence_sha256'] for r in rs})))
    write(out/'genomes.tsv',genome_rows)
    offsets=[]
    for selected,rs in (('all_calls',records),('canonical_nonpseudo',[
            r for r in records if r['canonical_loop'] and not r['pseudo']])):
        measured=[r for r in rs if r['anticodon_valid']]
        offsets.append(dict(filter=selected,calls=len(rs),mapped=len(measured),
            anticodon_end_not_36=sum(r['ac_end']!=36 for r in measured),
            naive_37_38_disagreements=sum(r['sequence'][36:38]!=r['post_anticodon'] for r in measured),
            naive_A37=sum(r['sequence'][36:37]=='A' for r in measured),
            actual_A37=sum(r['A37'] for r in measured)))
    write(out/'offset_audit.tsv',offsets)
    summary=[];genomes=[]
    for filter_name in ('all_calls','nonpseudo','canonical_nonpseudo'):
        rs=[r for r in records if filter_name=='all_calls' or
            (not r['pseudo'] and (filter_name=='nonpseudo' or r['canonical_loop']))]
        summary.extend(summaries(rs,'gene_copies',filter_name))
        unique={}
        for r in rs:unique.setdefault(r['sequence_sha256'],r)
        summary.extend(summaries(list(unique.values()),'unique_sequences',filter_name,members=rs))
        for acc in sorted({r['accession'] for r in records}):
            genomes.extend(dict(accession=acc,**r) for r in summaries(
                [r for r in rs if r['accession']==acc],'gene_copies',filter_name))
    write(out/'summary.tsv',summary);write(out/'per_genome.tsv',genomes)
    # Preserve every copy when enumerating the membership of a sequence group.
    groupseq=defaultdict(list)
    for r in records:groupseq[r['sequence_sha256']].append(r)
    write(out/'sequence_groups.tsv',[dict(sequence_sha256=k,copies=len(v),
         genomes=len({r['accession'] for r in v}),types=','.join(sorted({r['type'] for r in v})),
         anticodons=','.join(sorted({r['anticodon'] for r in v})),
         pseudo_copies=sum(r['pseudo'] for r in v),accessions=','.join(sorted({r['accession'] for r in v})))
         for k,v in sorted(groupseq.items())])
    # Pair ANN and non-ANN rates within each genome to control the assembly mix.
    matched=[]
    for acc in sorted({r['accession'] for r in records}):
        rs=[r for r in records if r['accession']==acc and not r['pseudo'] and r['canonical_loop']]
        x=[r for r in rs if r['ANN_reading']];y=[r for r in rs if not r['ANN_reading']]
        if x and y:
            matched.append(dict(accession=acc,ANN_n=len(x),nonANN_n=len(y),
                ANN_A37=sum(r['A37'] for r in x)/len(x),nonANN_A37=sum(r['A37'] for r in y)/len(y),
                A37_difference=sum(r['A37'] for r in x)/len(x)-sum(r['A37'] for r in y)/len(y),
                ANN_AA=sum(r['AA37_38'] for r in x)/len(x),nonANN_AA=sum(r['AA37_38'] for r in y)/len(y)))
    write(out/'matched_genomes.tsv',matched)
    version=subprocess.run([str(BIN),'-h'],capture_output=True,text=True)
    (out/'software.txt').write_text(version.stdout+version.stderr)
    assets=[ROOT/'env/bin'/name for name in ('tRNAscan-SE','cmsearch','cmalign','tRNAscan-SE.conf')]
    assets += [p for p in (ROOT/'env/lib/tRNAscan-SE').rglob('*') if p.is_file()]
    assets += [Path(__file__).resolve(),DATA/'assembly_data_report.jsonl']
    write(out/'tool_manifest.tsv',[dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p))
                                  for p in sorted(assets)])
    rng=random.Random(72)
    differences=[r['A37_difference'] for r in matched]
    bs=sorted(sum(rng.choice(differences) for _ in differences)/len(differences) for _ in range(10000))
    audit=dict(genomes=len(files),calls=len(records),pseudogenes=sum(r['pseudo'] for r in records),
       introns=sum(r['intron'] for r in records),unmapped_or_ambiguous_anticodons=sum(not r['anticodon_valid'] for r in records),
       genomic_sequences_verified=sum(not r['intron'] for r in records),
       canonical_nonpseudo=sum(r['canonical_loop'] and not r['pseudo'] for r in records),
       matched_genomes=len(matched),equal_genome_mean_A37_difference=sum(differences)/len(differences),
       genome_bootstrap_A37_difference_low=bs[249],genome_bootstrap_A37_difference_high=bs[9749])
    (out/'audit.json').write_text(json.dumps(audit,indent=2)+'\n')
    print(json.dumps(audit,indent=2))


if __name__=='__main__':main()
