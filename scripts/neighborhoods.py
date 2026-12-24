#!/usr/bin/env python3
"""Compare target and comparator tRNA-like neighborhoods without pooling
assembly fragments as independent evolutionary observations."""
import argparse,csv,subprocess
from collections import defaultdict
from study_common import WORK,OUT,JGI,PRIMARY,rows,table,fasta

def search():
    out=WORK/'post/neighborhood.hits'
    with out.open('w') as f:
        subprocess.run(['tblastn','-query',str(WORK/'hom/both.faa'),'-subject',str(WORK/'post/neighborhood.fa'),
                        '-evalue','.01','-seg','yes','-word_size','3','-max_target_seqs','15000',
                        '-outfmt','6 qseqid sseqid pident length qstart qend sstart send evalue bitscore sframe slen'],
                       stdout=f,check=True)
    fields='query locus pident length qstart qend sstart send evalue bitscore sframe slen'.split()
    with out.open() as f:
        table(OUT/'neighborhood_hits.tsv',csv.DictReader(f,delimiter='\t',fieldnames=fields))

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--search',action='store_true')
    if parser.parse_args().search:search()
    matches=defaultdict(list)
    for r in rows(OUT/'neighborhood_hits.tsv'):
        if float(r['evalue'])<=1e-5 and int(r['length'])>=50:
            matches[r['locus']].append(r)
    annotated=[]
    for r in rows(OUT/'neighborhoods.tsv'):
        hits=matches[r['locus']]
        refseq=[q for q in hits if q['query'].startswith('YP_')]
        other=[q for q in hits if q['query'] in ('7site','topsoil_7X')]
        best=max(hits,key=lambda q: float(q['bitscore'])) if hits else None
        annotated.append(dict(**r,hit=int(bool(hits)),masked_hit=int(bool(other)),refseq_hit=int(bool(refseq)),
                             best_query=best['query'] if best else '-',best_bits=best['bitscore'] if best else '-',
                             best_length=best['length'] if best else '-'))
    table(OUT/'neighborhood_detail.tsv',annotated)
    summary=[]
    for panel in ('all','outside_discovery','principal','outside_discovery_and_principal'):
        chosen=[q for q in annotated if (panel=='all' or
                 (panel=='outside_discovery' and q['assembly'] not in (JGI,'SRR35907313','SRR34877076')) or
                 (panel=='principal' and q['assembly'] in PRIMARY) or
                 (panel=='outside_discovery_and_principal' and q['assembly'] not in (JGI,'SRR35907313','SRR34877076','all_soil_phage',*PRIMARY)))]
        for minimum in (0,300,800):
            for category in ('target','other10','other_lengths'):
                cur=[q for q in chosen if int(q['context_length'])>=minimum and
                    ('target' if q['target']=='1' else 'other10' if q['has10']=='1' else 'other_lengths')==category]
                summary.append(dict(panel=panel,minimum_nt=minimum,category=category,loci=len(cur),
                         hit=sum(q['hit'] for q in cur),masked_hit=sum(q['masked_hit']for q in cur),
                         published_protein_hit=sum(q['refseq_hit']for q in cur),distinct_contexts=len({q['context_id']for q in cur}),
                         distinct_with_hit=len({q['context_id']for q in cur if q['hit']})))
    table(OUT/'neighborhood_summary.tsv',summary)
if __name__=='__main__':main()
