#!/usr/bin/env python3
"""Check the principal published numbers directly from the saved evidence.
No external dependencies. Fail closed even when Python is run with -O.
"""
from pathlib import Path
from collections import Counter,defaultdict
import csv,gzip,statistics,hashlib
from study_common import OUT,ORIGINAL,PRIMARY,rows,table,fasta,identify,rc
EXT=Path('results/extension');CLOSE=Path('results/close_comparison')
MAR=Path('results/marine');CF=Path('results/capsid_first')
checks=[]
def verify(test,actual,expected):
    if actual!=expected:raise ValueError((test,actual,expected))
    checks.append((test,actual))
def count(group,key):return sum(int(q[key]) for q in group)
def totals(group,*keys):return tuple(count(group,k)for k in keys)
def pick(p,**keys):
    row,=[r for r in rows(p)if all(r[k]==str(v)for k,v in keys.items())]
    return row
def audit():
    census=[r for r in rows('results/screen_audit/sample_census.tsv')if r['strategy']=='D+W']
    verify('Earlier screen re-count',totals(census,'raw_hits','loci','assessable','loop10','broad','strict'),
        (88255,78183,67305,92,35,2))
    q=[r for r in rows(OUT/'body_summary.tsv') if r['group']!='cellular_comparator']
    verify('Assembly records, nucleotides and loci',(len(q),)+totals(q,'records','bp','core_loci','ten_loci','target_loci'),
       (20,157572743,29152487278,2003,136,20))
    c=[r for r in rows(OUT/'candidates.tsv') if r['criterion']=='core']
    verify('Distinct footprints',len({r['sequence']for r in c}),14)
    prev=[r for r in c if r['assembly'] in ORIGINAL]
    verify('New candidates missed at 15 bits',(len(prev),sum(r['w15_score']!='-'or r['d15_score']!='-'for r in prev)),(8,0))
    n=list(rows(OUT/'neighborhood_detail.tsv'))
    verify('Capsid matches in ten-base loops',Counter((r['target'],r['hit'])for r in n if r['has10']=='1'),
           Counter({('1','1'):15,('1','0'):5,('0','0'):116}))
    d=list(rows(OUT/'read_libraries.tsv'))
    verify('Soil read panel',(len(d),)+totals(d,'spots','bases'),(14,1082036615,325684724090))
    q=list(rows('results/peat_raw/summary.tsv'))
    verify('Peat comparison',totals(q,'spots','bases','core_spots','relaxed_spots'),(601583896,181678336592,0,2))
    paths=dict(fasta(EXT/'paths.fa'));T=paths['SRR14194062_89911.-4'];V=paths['SRR14194039_125815.-0']
    verify('T marker length and complete recurring paths',(len(T),sum(s.endswith(T)for s in paths.values())),(1397,3))
    verify('V is shared',V,paths['SRR14194067_13706.-0'])
    verify('Marker coordinates',[(T[int(r['T_nt'])-1:int(r['T_nt'])+4],V[int(r['V_nt'])-1:int(r['V_nt'])-1+len(r['V'])])for r in rows(CLOSE/'sites.tsv')],
           [('TTACC',w)for w in ('ACG','ACG','TTACC','ACC','ACC','ACC','ACC')])
    verify('Both total and synonymous ordinary differences',
           Counter(r['state']for r in rows(CLOSE/'positions.tsv')),Counter(identical=260,synonymous=112,different_aa=26,site=7))
    verify('Two-base gaps in all tied main DNA alignments',
           sorted((int(r['exact']),int(r['within_one']),int(r['extra_gaps']))for r in rows(CLOSE/'dna_alignment.tsv') if r['open']=='-5'and r['match']=='1'),[(5,6,0),(6,6,0)])
    # Independent counting, with no imported aggregation routine.
    tag={'T.'+r['T_nt'] for r in rows(CLOSE/'sites.tsv')}
    groups=defaultdict(set)
    with gzip.open(OUT/'read_matches.tsv.gz','rt') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            if r['id'] not in tag or r['run']not in PRIMARY:continue
            for k in (12,16,20):
                if min(int(r['left_match']),int(r['right_match']))>=k:groups[k,r['run'],r['id'],r['spot']].add(r['observed'])
    for k,target in [(12,(712,556,152,1)),(16,(531,528,0,0)),(20,(487,484,0,0))]:
        a=[s for (t,r,n,i),s in groups.items()if k==t]
        verify(f'Principal TV sites at flank {k}',(len(a),a.count({'TTACC'}),sum(len(s)==1 and len(next(iter(s)))<5 for s in a),sum(len(s)>1 for s in a)),target)
    verify('Principal spot-sites with five bases',sum(k==16 and len(s)==1 and len(next(iter(s)))==5 for (k,*_),s in groups.items()),531)
    verify('Principal spots',len({(r,i) for (k,r,n,i)in groups if k==16}),277)
    verify('All principal site-run combinations',len({(r,n)for (k,r,n,i) in groups if k==16}),21)
    a=[r for r in rows(CLOSE/'alleles.tsv') if r['flank']=='16'and r['run']in ('SRR14194039','SRR14194067')and r['marker']=='V'and r['residue']!='155']
    verify('Short form at six positions',totals(a,'spots','exact','triplets','pentamers','conflicts'),(1709,1698,1708,0,1))
    v=[r for r in rows(OUT/'read_links.tsv')if r['run']in PRIMARY and r['site']=='T.1182' and r['flank']=='16']
    verify('Physical links to whole footprint',totals(v,'linked_spots','linked_pairs'),(3,2))
    verify('Distal anchor test',totals(list(rows(OUT/'outer_flank_summary.tsv')),'spot_sites','span_37','span_35'),(381,380,1))
    a=[r for r in rows(OUT/'frame_alignments.tsv') if r['marker']=='top' and r['mode']=='observed']
    d={r['ref']:int(r['score']) for r in a if r['penalty']=='10000'}
    gains=[int(r['score'])-d[r['ref']]for r in a if r['penalty']=='15']
    verify('Paired alignment gains',(len(gains),sum(v>0 for v in gains),statistics.median(gains)),(32,32,304.5))
    a=[r for r in rows(OUT/'frame_flank_summary.tsv')if r['marker']=='top'and r['role']=='focal']
    verify('Fixed boundaries',totals(a,'balanced','favor_five_over_three','favor_five_over_all'),(224,221,175))
    for f,near,expected in [('last_sites','within_three',3),('frame_site_summary','within_one_codon',4)]:
        a=[r for r in rows(OUT/(f+'.tsv'))if r['marker']=='top'and r['role']=='focal'and r['penalty']=='15'and r.get('mode','observed')=='observed']
        verify(f+' sites over 70%',sum(10*int(r[near])>=7*int(r['eligible'])for r in a),expected)
    cf={r['context']:r for r in rows(CF/'calls.tsv')if r['both']==r['arm_complete']=='1'}
    verify('Capsid-first local association',Counter((r['core'],int(r['tt_near'])>0)for r in cf.values()),
          Counter({('1',True):3,('0',True):1,('0',False):117}))
    a=[r for r in rows(EXT/'unique_windows.tsv')if r['classification']=='5'and r['word'].startswith('TT')]
    verify('Distinct phase-positive TT windows',(len(a),sum(r['relation']=='match'for r in a)),(33,33))
    r=pick(EXT/'support_summary.tsv',flank=20)
    verify('Unique spot-window and linked-pair totals',tuple(int(r[k])for k in ('exact','spots','linked_windows','linked_spots','linked_pairs')),(1434,1441,9,51,41))
    verify('Marine panel',totals(list(rows(MAR/'runs.tsv')),'spots','bases','unique_spots'),(466365560,131768289720,1803))
    marine=[r for r in rows(MAR/'pair_scores.tsv')if r['strand']=='+' and int(r['score'])>=45]
    verify('Qualifying marine spots',len({(r['run'],r['spot'])for r in marine}),207)
    for mq,expected in [(0,(207,198,202,193)),(20,(166,164,162,160))]:
        g=[r for r in marine if int(r['loop_Q'])>=mq and int(r['word_Q']or 0)>=mq]
        h=[r for r in g if r['observed']==rc(r['loop_word'])]
        verify(f'Marine complementarity Q{mq}',(len(g),len(h),len({(r['run'],r['fragment'])for r in g}),
               len({(r['run'],r['fragment'])for r in h})),expected)
    print(f'{len(checks)} study-level checks passed.')
if __name__=='__main__':audit()
