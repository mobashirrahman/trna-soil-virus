#!/usr/bin/env python3
"""Conditional structural audit of existing observational footprint sequences.

Run env/bin/python3 -I scripts/audit_folds.py. Compact inputs are saved for
reproduction with --inputs results/fold_audit/input_footprints.tsv.
No sequence construction, modification, downloads, or covariance-model fitting.
"""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics
import sys
import RNA

ROOT=Path(__file__).resolve().parents[1]
PAIRS={'AT','TA','GC','CG','GT','TG'}


def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))


def write(path,rows,fields=None):
    rows=list(rows)
    with path.open('w') as f:
        w=csv.DictWriter(f,fieldnames=fields or list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(rows)


def md(temp):
    model=RNA.md();model.temperature=temp;model.dangles=2
    return model


def pairmap(structure):
    stack=[];pairs={}
    for i,c in enumerate(structure):
        if c=='(':stack.append(i)
        elif c==')':
            j=stack.pop();pairs[j]=i;pairs[i]=j
    return pairs


def hairpins(structure):
    pairs=pairmap(structure)
    return [(i,j,j-i-1) for i,j in pairs.items() if i<j and '(' not in structure[i+1:j]]


def event_probability(seq,start,length,ensemble_g,temp=37.0,stem=1):
    """Exact hairpin event in the unconstrained ensemble; indices are zero-based.

    Force the closing pair(s) and force all interior loop bases unpaired. The
    constrained/unconstrained partition-function ratio is the joint event's
    probability, not a fold trained or optimized to fit these candidates.
    """
    pairs=[(start-1-k,start+length+k) for k in range(stem)]
    if any(i<0 or j>=len(seq) or seq[i]+seq[j] not in PAIRS for i,j in pairs):return 0.0
    fc=RNA.fold_compound(seq,md(temp));context=RNA.CONSTRAINT_CONTEXT_ALL_LOOPS|RNA.CONSTRAINT_CONTEXT_ENFORCE
    for i,j in pairs:fc.hc_add_bp(i+1,j+1,context)
    for i in range(start,start+length):fc.hc_add_up(i+1,context)
    _,g=fc.pf()
    if g>1e4:return 0.0
    rt=.00198717*(273.15+temp)
    return min(1.0,math.exp(-(g-ensemble_g)/rt))


def prepare(out):
    source_paths=sorted((ROOT/'work/reassessment/bodies').glob('*.tsv'))
    hits=[];background=[]
    for path in source_paths:
        for r in read(path):
            if r['criterion']!='core' or len(r['loop'])!=10:continue
            start=int(r['prefix'])+5
            assert r['sequence'][start:start+10]==r['loop']
            offsets=[i for i in (2,3) if r['loop'][i:i+5] in ('GGTAA','CGTAA')]
            item=dict(group='candidate' if offsets else 'core10_background',sequence=r['sequence'],
              loop_start=start,loop_len=10,anchor=start+(offsets[0] if offsets else 3),
              source=str(path.relative_to(ROOT)),reference=f"{r['id']}:{r['start']}-{r['end']}:{r['strand']}",
              source_id=r['id'],prefix=r['prefix'])
            (hits if offsets else background).append(item)
    write(out/'selected_hits.tsv',hits)
    groups={}
    for r in hits+background:
        key=r['group'],r['sequence']
        groups.setdefault(key,[]).append(r)
    compact=[]
    for (group,seq),rs in sorted(groups.items()):
        starts={(r['loop_start'],r['anchor']) for r in rs}
        # Distinct geometry registers on the same negative sequence are retained
        # as one deterministic reference; candidates must agree exactly.
        if group=='candidate':assert len(starts)==1
        r=min(rs,key=lambda x:(x['loop_start'],x['reference']))
        compact.append(dict(group=group,sequence=seq,loop_start=r['loop_start'],loop_len=10,
            anchor=r['anchor'],copies=len(rs),references=json.dumps(sorted({x['source']+'|'+x['reference'] for x in rs})),
            geometry_registers=len(starts)))
    hostpath=ROOT/'results/host_audit/genes.tsv';source_paths.append(hostpath)
    hosts=defaultdict(list)
    for r in read(hostpath):
        if r['pseudo']!='0' or r['canonical_loop']!='1' or r['type']!='Thr':continue
        seq=r['sequence'];start=int(r['ac_start'])-3
        if sum(seq[start-1-k]+seq[start+7+k] in PAIRS for k in range(5))!=5:continue
        hosts[seq].append(r)
    for seq,rs in sorted(hosts.items()):
        r=rs[0];start=int(r['ac_start'])-3
        assert len({int(x['ac_start']) for x in rs})==1
        compact.append(dict(group='canonical_host_Thr',sequence=seq,loop_start=start,loop_len=7,
            anchor=int(r['ac_start'])-1,copies=len(rs),
            references=json.dumps(sorted({x['accession']+'|'+x['contig']+':'+x['start']+'-'+x['end'] for x in rs})),
            geometry_registers=1))
    for i,r in enumerate(compact,1):r['footprint_id']=f'F{i:03d}'
    write(out/'input_footprints.tsv',compact)
    write(out/'source_manifest.tsv',[dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=digest(p)) for p in source_paths])
    return compact


def features(seq,start,n):
    return dict(length=len(seq),GC=sum(x in 'GC' for x in seq)/len(seq),
         stem_GC=sum(seq[start-1-k]+seq[start+n+k] in ('GC','CG') for k in range(5)))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,default=ROOT/'results/fold_audit')
    ap.add_argument('--inputs',type=Path)
    ap.add_argument('--temperature',type=float,default=37.0)
    a=ap.parse_args();out=a.out.resolve();out.mkdir(parents=True,exist_ok=True)
    inputs=read(a.inputs) if a.inputs else prepare(out)
    results=[];events=[];pair_rows=[];dloops=[]
    for r in inputs:
        seq=r['sequence'];start=int(r['loop_start']);length=int(r['loop_len']);anchor=int(r['anchor'])
        fc=RNA.fold_compound(seq,md(a.temperature));ss,mfe=fc.mfe();fc.exp_params_rescale(mfe);_,g=fc.pf()
        pp=fc.bpp();pairs=pairmap(ss)
        annotated=event_probability(seq,start,length,g,a.temperature)
        fullstem=event_probability(seq,start,length,g,a.temperature,5)
        site_events=[]
        for n in range(3,16):
            # Enumerate every hairpin enclosing the same specified triplet.
            for s in range(anchor-(n-3),anchor+1):
                if s<=0 or s+n>=len(seq):continue
                p=event_probability(seq,s,n,g,a.temperature)
                e=dict(footprint_id=r['footprint_id'],group=r['group'],loop_start=s,
                    loop_len=n,anchor_offset=anchor-s,closing_bases=seq[s-1]+seq[s+n],probability=p,
                    in_mfe=int(pairs.get(s-1)==s+n and not any(c in '()' for c in ss[s:s+n])))
                site_events.append(e);events.append(e)
        bylength={n:sum(x['probability'] for x in site_events if x['loop_len']==n) for n in range(3,16)}
        assert sum(bylength.values())<=1.0001
        canonical_start=anchor-2
        canonical7=event_probability(seq,canonical_start,7,g,a.temperature)
        # Fixed alternative starts relative to the selected loop: no fit to energy.
        fixed7=[event_probability(seq,start+d,7,g,a.temperature) for d in range(-1,4)]
        for k in range(5):
            i=start-1-k;j=start+length+k
            pair_rows.append(dict(footprint_id=r['footprint_id'],group=r['group'],stem_position_inner_to_outer=k,
                 left=i,right=j,bases=seq[i]+seq[j],pair_probability=pp[i+1][j+1],in_mfe=int(pairs.get(i)==j)))
        hps=hairpins(ss)
        upstream=[n for i,j,n in hps if j<start-5]
        dloops.append(dict(footprint_id=r['footprint_id'],group=r['group'],upstream_mfe_hairpin_lengths=json.dumps(upstream),
            all_mfe_hairpins=json.dumps(hps)))
        results.append(dict(footprint_id=r['footprint_id'],group=r['group'],copies=int(r['copies']),
            **features(seq,start,length),loop_start=start,annotated_loop_len=length,sequence=seq,
            anchor_triplet=seq[anchor:anchor+3],
            mfe_structure=ss,mfe_energy=mfe,ensemble_energy=g,annotated_hairpin_probability=annotated,
            annotated_five_pair_stem_probability=fullstem,canonical_offset2_seven_probability=canonical7,
            max_fixed7_probability=max(fixed7),probability_loop7=bylength[7],probability_loop10=bylength[10],
            probability_loop3_15=sum(bylength.values()),
            modal_local_loop=max(bylength,key=bylength.get),
            annotated_hairpin_in_mfe=int(pairs.get(start-1)==start+length and not any(c in '()' for c in ss[start:start+length])),
            annotated_all_five_pairs_in_mfe=int(all(pairs.get(start-1-k)==start+length+k for k in range(5))),
            annotated_closing_pair_probability=pp[start][start+length+1],
            fixed7_probabilities=json.dumps(fixed7),upstream_mfe_hairpin_lengths=json.dumps(upstream)))
    write(out/'footprint_folds.tsv',results);write(out/'local_hairpin_events.tsv',events)
    write(out/'stem_pair_probabilities.tsv',pair_rows);write(out/'mfe_hairpins.tsv',dloops)
    covariation=[]
    selected=[r for r in inputs if r['group']=='candidate']
    for k in range(5):
        states=Counter(r['sequence'][int(r['loop_start'])-5+k]+r['sequence'][int(r['loop_start'])+14-k] for r in selected)
        covariation.append(dict(stem_position_outer_to_inner=k,unique_footprints=len(selected),
            pair_states=json.dumps(dict(sorted(states.items()))),distinct_states=len(states),
            both_sides_vary=int(len({x[0] for x in states})>1 and len({x[1] for x in states})>1)))
    write(out/'candidate_stem_states.tsv',covariation)
    # Two deterministic nearest reference matches per candidate (one from each pool).
    # No outcome/energy enters the distance; repeated reference use is recorded.
    matches=[]
    for r in results:
        if r['group']!='candidate':continue
        for group in ('core10_background','canonical_host_Thr'):
            pool=[x for x in results if x['group']==group]
            if group=='canonical_host_Thr':
                pool=[x for x in pool if x['anchor_triplet']==r['anchor_triplet']]
            if not pool:continue
            distance=lambda x: abs(x['length']-r['length'])+20*abs(x['GC']-r['GC'])+abs(x['stem_GC']-r['stem_GC'])
            best=min(pool,key=lambda x:(distance(x),x['footprint_id']))
            matches.append(dict(candidate_id=r['footprint_id'],reference_id=best['footprint_id'],reference_group=group,
                distance=distance(best),candidate_length=r['length'],reference_length=best['length'],
                candidate_GC=r['GC'],reference_GC=best['GC'],candidate_stem_GC=r['stem_GC'],reference_stem_GC=best['stem_GC'],
                candidate_annotated_probability=r['annotated_hairpin_probability'],
                reference_annotated_probability=best['annotated_hairpin_probability']))
    write(out/'matched_references.tsv',matches)
    summary=[]
    for group in sorted({r['group'] for r in results}):
        rs=[r for r in results if r['group']==group]
        summary.append(dict(group=group,unique_footprints=len(rs),input_rows=sum(r['copies'] for r in rs),
            annotated_in_mfe=sum(r['annotated_hairpin_in_mfe'] for r in rs),
            all_five_in_mfe=sum(r['annotated_all_five_pairs_in_mfe'] for r in rs),
            median_annotated_probability=statistics.median(r['annotated_hairpin_probability'] for r in rs),
            min_annotated_probability=min(r['annotated_hairpin_probability'] for r in rs),
            max_annotated_probability=max(r['annotated_hairpin_probability'] for r in rs),
            median_five_pair_probability=statistics.median(r['annotated_five_pair_stem_probability'] for r in rs),
            median_local7_probability=statistics.median(r['probability_loop7'] for r in rs),
            median_local10_probability=statistics.median(r['probability_loop10'] for r in rs),
            local_modal_loop_counts=json.dumps(dict(sorted(Counter(r['modal_local_loop'] for r in rs).items())))))
    write(out/'group_summary.tsv',summary)
    RNA.params_save(str(out/'vienna_parameters.par'))
    (out/'run.json').write_text(json.dumps(dict(ViennaRNA=RNA.__version__,python=sys.version,temperature=a.temperature,
        dangles=2,salt=md(a.temperature).salt,min_loop_size=md(a.temperature).min_loop_size,
        model='default ViennaRNA RNA parameters; no tRNA-specific constraints or modifications',
        parameter_sha256=digest(out/'vienna_parameters.par'),
        compact_input_sha256=digest(a.inputs or out/'input_footprints.tsv'),
        script_sha256=digest(Path(__file__)),probabilities='constrained/unconstrained partition-function ratios'),indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
