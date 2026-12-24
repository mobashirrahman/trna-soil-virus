#!/usr/bin/env python3
"""SRA evidence extraction, independent pair deduplication and flank sensitivities."""
import argparse,csv,gzip,io
from collections import defaultdict, Counter
from pathlib import Path
from study_common import WORK,OUT,PRIMARY,FOCUS,JGI,ORIGINAL,SITES,rows,table,identify,target
from local_targets import TOPS

RAW=WORK/'raw'
TOP_IDS=tuple(f'T.{i}' for i in TOPS)
S2_IDS=tuple(f'{FOCUS}.+{i}' for i in SITES[1:])
EXTRA=('SRR14194037','SRR14194039','SRR14194067')
def save_gzip(p,stream):
    with open(p,'wb') as file,gzip.GzipFile(filename='',fileobj=file,mode='wb',mtime=0) as g,io.TextIOWrapper(g,encoding='utf8') as f:
        writer=None
        for r in stream:
            if writer is None:
                writer=csv.DictWriter(f,fieldnames=list(r),delimiter='\t',lineterminator='\n'); writer.writeheader()
            writer.writerow(r)
def evidence():
    with gzip.open(OUT/'read_matches.tsv.gz','rt') as f:
        yield from csv.DictReader(f,delimiter='\t')
def collect():
    library=[];candidate=[];raw_totals=[]
    files=sorted(p.stem for p in RAW.glob('*.anchors'))
    def joined():
        for run in files:
            meta=next(rows(WORK/f'{run}.ena.tsv'))
            body=next(rows(RAW/f'{run}.stats'))
            assert int(body['records'])==2*int(body['spots'])
            assert (run,body['spots'],body['bases'])==(meta['run_accession'],meta['read_count'],meta['base_count'])
            local=int((RAW/f'{run}.local').exists())
            library.append(dict(run=run,project=meta['study_accession'],sample=meta['sample_accession'],
                         title=meta['sample_title'],spots=body['spots'],bases=body['bases'],local=local))
            ct=Counter()
            for r in rows(RAW/f'{run}.tsv'):
                if r['criterion']=='core':ct[len(r['loop'])]+=1
                if target(r):candidate.append(dict(run=run,**r))
            raw_totals.append(dict(run=run,**{'loop_'+str(i):ct[i]for i in range(7,13)}))
            for kind,suff in [('assembly','anchors')]+([('local','local')] if local else []):
                stat=next(rows(RAW/f'{run}.{suff}.stats'))
                assert stat['bases']==body['bases'] and stat['spots']==body['spots']
                for r in rows(RAW/f'{run}.{suff}'):
                    yield dict(run=run,kind=kind,**r)
    save_gzip(OUT/'read_matches.tsv.gz',joined())
    table(OUT/'read_libraries.tsv',library)
    table(OUT/'read_geometry.tsv',raw_totals)
    table(OUT/'read_bodies.tsv',candidate)

def fingerprints():
    fp={};qs={}
    for q in rows(OUT/'spot_checks.tsv'):
        k=q['run'],q['spot']
        assert fp.setdefault(k,q['fragment'])==q['fragment']
        qs[k+(q['id'],q['mate'],q['oriented_offset_0'])]=q
    return fp,qs

def body_summary(lib,raw,fp):
    body=[];seq_support=[];obs_map=defaultdict(set)
    found=[r for r in rows(OUT/'candidates.tsv') if r['criterion']=='core' or r['id']=='SRR34877076_265345']
    targets={r['sequence'] for r in found}
    for l in lib:
        run=l['run']
        all_hits=[r for r in raw if r['run']==run]
        core=[r for r in all_hits if r['criterion']=='core']
        spots={r['id']for r in core}
        copies={(r['id'],r['mate'])for r in core}
        pairs={fp[run,i]for i in spots}
        frags={r['id'] for r in core if r['sequence']in targets}
        body.append(dict(**l,placements=len(core),mates=len(copies),core_spots=len(spots),
               core_unique_pairs=len(pairs),core_sequences=len({r['sequence']for r in core}),
               spots_matching_any_assembly_body=len(frags),spots_relax_one=len({r['id'] for r in all_hits})))
        for s in sorted(targets | {q['sequence'] for q in all_hits}):
            obs=[r for r in all_hits if r['sequence']==s]
            ids={r['id']for r in obs}
            obs_map[run,s]=ids
            seq_support.append(dict(run=run,footprint_id=identify(s),assembled=int(s in targets),
                criteria=','.join(sorted({r['criterion']for r in obs})),exact_spots=len(ids),
                unique_pairs=len({fp[run,i]for i in ids}),mates=len({(r['id'],r['mate'])for r in obs}),
                offset_strand_patterns=len({(r['strand'],r['start'])for r in obs})))
    table(OUT/'read_summary.tsv',body)
    table(OUT/'read_sequence_support.tsv',seq_support)
    assembly=[]
    for r in found:
        run=r['assembly'] if r['assembly']!=JGI else 'SRR35907313'
        here=obs_map[run,r['sequence']]
        assembly.append(dict(assembly=r['assembly'],contig=r['id'],criterion=r['criterion'],
             footprint_id=identify(r['sequence']),run_queried=run,source='same_accession' if r['assembly']==run else 'related_run_only',
             spots=len(here),unique_pairs=len({fp[run,i]for i in here})))
    table(OUT/'read_assembly_support.tsv',assembly)
    return obs_map

def classify(observed,word):
    if len(observed)>1:return 'conflicting'
    allele,=observed
    if set(allele)-set('ACGT'):return 'ambiguous'
    if allele==word:return 'exact'
    if len(allele)==len(word):return 'substitution'
    return 'shorter' if len(allele)<len(word) else 'longer'

def aggregate(records,word,k,fp,qs):
    eligible=defaultdict(list)
    for r in records:
        if min(int(r['left_match']),int(r['right_match']))>=k:eligible[r['run'],r['spot']].append(r)
    c=Counter();alleles=Counter();quality=Counter()
    pairs=set();spots=set();directions=Counter();offsets=set()
    for key,rs in eligible.items():
        obs={r['observed']for r in rs}
        status=classify(obs,word)
        c[status]+=1;alleles['/'.join(sorted(x or 'DEL' for x in obs))]+=1
        if status=='exact':
            spots.add(key)
            if key in fp:pairs.add((key[0],fp[key]))
            dirs={r['strand']for r in rs}
            directions['both' if len(dirs)>1 else next(iter(dirs))]+=1
            q=[]
            for r in rs:
                offsets.add((r['strand'],int(r['offset'])))
                match=qs.get(key+(r['id'],r['mate'],r['offset']))
                if match and match['min_Q']!='':q.append(int(match['min_Q']))
            if q:quality['checked']+=1;quality['q20']+=max(q)>=20
    ans=dict(spots=len(eligible),**{u:c[u]for u in ('exact','substitution','shorter','longer','ambiguous','conflicting')},
             exact_plus_only=directions['+'],exact_minus_only=directions['-'],exact_both=directions['both'],
             exact_unique_pairs=len(pairs) if quality['checked']==len(spots) else 'NA',
             exact_checked=quality['checked'],exact_Q20=quality['q20'],exact_offset_patterns=len(offsets),
             alleles=','.join(f'{a}={count}'for a,count in sorted(alleles.items())))
    return ans,spots,set(eligible)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--collect',action='store_true')
    if parser.parse_args().collect:collect()
    lib=list(rows(OUT/'read_libraries.tsv'))
    fp,qs=fingerprints()
    observed=body_summary(lib,list(rows(OUT/'read_bodies.tsv')),fp)
    amap={r['id']:('assembly',r['site'])for r in rows(OUT/'anchors.tsv')}
    amap.update({r['id']:('local',r['site'])for r in rows(OUT/'local_anchors.tsv')})
    focal=set(TOP_IDS+S2_IDS)
    by=defaultdict(list)
    for r in evidence(): by[r['run'],r['id']].append(r)
    result=[];all_targets=[];summary=[];linked=[]
    hitseq={r['id']:r['sequence']for r in rows(OUT/'candidates.tsv') if r['criterion']=='core'}
    for l in lib:
        run=l['run']
        for label,(kind,word) in amap.items():
            if kind=='local' and l['local']=='0':continue
            val,exact,total=aggregate(by[run,label],word,16,fp,qs)
            all_targets.append(dict(run=run,id=label,reference=word,**val))
        for site,name in [('T.1182','SRR14194062_89911'),('SRR14194062_107120.-47','SRR14194062_107120')]:
            if l['local']=='0':continue
            for k in (12,16,20):
                v,exact,allsp=aggregate(by[run,site],'TTACC',k,fp,qs)
                both={x for x in exact if x[1] in observed[run,hitseq[name]]}
                linked.append(dict(run=run,site=site,body=name,flank=k,
                    body_spots=len(observed[run,hitseq[name]]),site_spots=len(exact),linked_spots=len(both),
                    linked_pairs=len({fp[x]for x in both}),spot_ids=','.join(sorted([x[1]for x in both],key=int))))
    for panel,runs,sites in [('principal',PRIMARY,TOP_IDS),('other_project_runs',EXTRA,TOP_IDS),('secondary',('SRR34877076',),S2_IDS)]:
        for k in (12,13,14,15,16,18,20,25,30,35):
            counts=Counter();unique=set();exact_set=set();pair_sites=set();exact_pair_sites=set()
            for run in runs:
                for site in sites:
                    rec,exact,allsp=aggregate(by[run,site],'TTACC',k,fp,qs)
                    result.append(dict(panel=panel,run=run,site=site,flank=k,**rec))
                    for f,v in rec.items():
                        if isinstance(v,int):counts[f]+=v
                    unique.update(allsp);exact_set.update(exact)
                    pair_sites.update((x[0],fp[x],site) for x in allsp)
                    exact_pair_sites.update((x[0],fp[x],site) for x in exact)
            summary.append(dict(panel=panel,flank=k,spot_sites=counts['spots'],exact=counts['exact'],
                substitution=counts['substitution'],shorter=counts['shorter'],longer=counts['longer'],
                ambiguous=counts['ambiguous'],conflicting=counts['conflicting'],unique_spots=len(unique),
                unique_exact_spots=len(exact_set),unique_pair_sites=len(pair_sites),
                unique_exact_pair_sites=len(exact_pair_sites),unique_pairs=len({(r,f)for r,f,j in pair_sites}),
                exact_Q20=counts['exact_Q20'],exact_plus_only=counts['exact_plus_only'],
                exact_minus_only=counts['exact_minus_only'],exact_both=counts['exact_both']))
    table(OUT/'read_site_support.tsv',result)
    table(OUT/'read_flank_sensitivity.tsv',summary)
    table(OUT/'read_all_targets.tsv',all_targets)
    table(OUT/'read_links.tsv',linked)
if __name__=='__main__':main()
