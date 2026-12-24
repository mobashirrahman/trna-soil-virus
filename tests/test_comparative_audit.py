"""Read-only numerical audit: env/bin/python3 -m unittest discover -s tests -p test_comparative_audit.py -v."""
from collections import Counter,defaultdict
import csv
import gzip
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
import phase_compare


def read(name):
    p=ROOT/name
    with (gzip.open(p,'rt') if str(p).endswith('.gz') else p.open()) as f:
        return list(csv.DictReader(f,delimiter='\t'))


class ComparativeAuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.calls=read('results/capsid_first/calls.tsv')
        cls.eligible=read('results/capsid_first/eligible.tsv.gz')
        cls.observations=read('results/extension/observations.tsv.gz')
        cls.raw=read('results/extension/raw_support.tsv')

    def test_all_capsid_summary_rows(self):
        outcomes=('tt_words','tt_near','tt_exact','tt_phase','other_words','other_near',
                  'other_exact','other_phase','other_distant','relaxed')
        for row in read('results/capsid_first/summary.tsv'):
            selected=[]
            for r in self.calls:
                panel=row['panel']
                included=(panel=='all' or panel==r['family'] or
                  (panel=='without_70939' and r['contig']!='SRR34877076_70939') or
                  (panel=='outside_discovery' and r['assembly'] not in
                   ('Ga0528480_contigs','SRR35907313','SRR34877076')) or
                  (panel=='peat' and r['assembly'] in
                   ('SRR35912867','SRR8676597','SRR8839596','SRR8839730','SRR8694729','SRR8839588','SRR8693972')))
                if not included or r['core']!=row['core']:continue
                if row['margins'] in ('full','both') and r['both']!='1':continue
                if row['margins'] in ('full','coverage') and r['arm_complete']!='1':continue
                selected.append(r)
            if row['unit']=='exact_interval':selected=list({r['context']:r for r in selected}.values())
            self.assertEqual(len(selected),int(row['n']))
            for key in outcomes:self.assertEqual(sum(int(r[key])>0 for r in selected),int(row[key]))

    def test_capsid_calls_recomputed_from_eligible_sites(self):
        grouped=defaultdict(list)
        for r in self.eligible:grouped[r['contig']].append(r)
        for r in self.calls:
            c=Counter()
            for site in grouped[r['contig']]:
                n=int(site['eligible']);self.assertGreaterEqual(n,3)
                pre='tt_' if site['word'].startswith('TT') else 'other_'
                c[pre+'words']+=1
                c[pre+'near']+=10*int(site['nearby'])>=7*n
                c[pre+'exact']+=10*int(site['exact'])>=7*n
                c[pre+'phase']+=site['classification']=='5'
                if pre=='other_' and int(site['nearest_TT'])>20:
                    c['other_distant']+=10*int(site['nearby'])>=7*n
            for key in ('tt_words','tt_near','tt_exact','tt_phase','other_words','other_near',
                        'other_exact','other_phase','other_distant'):
                self.assertEqual(c[key],int(r[key]))

    def test_focal_phase_summary(self):
        data=read('results/extension/focal_phase.tsv')
        for row in read('results/extension/phase_summary.tsv'):
            group=[r for r in data if all(r[k]==row[k] for k in ('marker','mode','cost','distance'))]
            category=row['category']
            group=[r for r in group if (category=='focal' and r['role']=='focal') or
                    (category=='other_TT' and r['role']!='focal' and r['word'].startswith('TT')) or
                    (category=='non_TT' and not r['word'].startswith('TT'))]
            c=Counter(r['classification'] for r in group)
            self.assertEqual(len(group),int(row['words']))
            for key,classification in (('low_coverage','low_coverage'),('upstream_other','upstream_other'),
                  ('three','3'),('four','4'),('five','5'),('mixed','mixed')):
                self.assertEqual(c[classification],int(row[key]))

    def test_phase_codons_and_conditioning(self):
        self.assertEqual(phase_compare.codons(dict(dna_start='101',cigar='3353')),[100,103,108,111])
        base=list(range(0,63,3))+list(range(150,213,3))
        alignments=[]
        for i in range(10):
            starts=base+([82,85,88] if i<7 else [])+([117,120,123] if i<5 else [115,118,121])
            alignments.append(dict(cigar='',events='',synthetic=sorted(starts)))
        with patch.object(phase_compare,'codons',lambda r:r['synthetic']):
            result=list(phase_compare.profile(alignments,[100]))[0]
        # Two conditional 70% criteria need not imply 70% joint/all-reference support.
        self.assertEqual((result['eligible'],result['up'],result['five'],result['classification']),(10,7,5,'5'))

    def test_raw_support_from_observations(self):
        observations=defaultdict(list)
        for r in self.observations:observations[r['run'],r['id']].append(r)
        bodies=defaultdict(set)
        for r in read('results/replication/spot_checks.tsv'):
            if r['kind']=='body':bodies[r['run'],r['id']].add(r['spot'])
        for r in self.raw:
            eligible=defaultdict(list);k=int(r['flank'])
            for o in observations[r['run'],r['window']]:
                if min(int(o['left_match']),int(o['right_match']))>=k:eligible[o['spot']].append(o)
            classes=Counter();exact=set();pairs=set()
            for spot,obs in eligible.items():
                alleles={o['observed'] for o in obs}
                if len(alleles)>1:status='conflicting'
                else:
                    allele=next(iter(alleles))
                    status=('ambiguous' if set(allele)-set('ACGT') else 'exact' if allele==r['site']
                            else 'substitution' if len(allele)==len(r['site']) else
                            'shorter' if len(allele)<len(r['site']) else 'longer')
                classes[status]+=1
                if status=='exact':exact.add(spot);pairs.add(obs[0]['fragment'])
            self.assertEqual(len(eligible),int(r['spots']))
            for key in ('exact','shorter','longer','substitution','ambiguous','conflicting'):
                self.assertEqual(classes[key],int(r[key]))
            self.assertEqual(len(pairs),int(r['exact_unique_pairs']))
            linked=exact & bodies[r['run'],r['body']]
            self.assertEqual(len(linked),int(r['direct_spots']))
            self.assertEqual(len(bodies[r['run'],r['body']]),int(r['body_spots']))
            self.assertEqual(len({obs[0]['fragment'] for spot,obs in eligible.items() if spot in linked}),
                             int(r['distinct_linked_pairs']))
            self.assertEqual(linked,set(filter(None,r['spot_ids'].split(','))))
            self.assertLessEqual(int(r['exact_Q20']),int(r['exact_checked']))
            self.assertLessEqual(int(r['exact_checked']),int(r['exact']))

    def test_dedup_context_consistency(self):
        for data in (self.calls,read('results/extension/contexts.tsv')):
            groups=defaultdict(list)
            for r in data:groups[r['context']].append(r)
            for group in groups.values():
                self.assertEqual(len({r['family'] for r in group}),1)
                if 'core' in group[0]:self.assertEqual(len({r['core'] for r in group}),1)

    def test_global_read_deduplication(self):
        observations=defaultdict(list)
        for r in self.observations:observations[r['run'],r['id']].append(r)
        selected=[r for r in self.raw if r['classification']=='5' and r['flank']=='20']
        spot_windows=set();spots=set();pairs=set()
        for r in selected:
            eligible=defaultdict(list)
            for o in observations[r['run'],r['window']]:
                if min(int(o['left_match']),int(o['right_match']))>=20:eligible[o['spot']].append(o)
            for spot,obs in eligible.items():
                if {o['observed'] for o in obs}=={r['site']}:
                    spot_windows.add((r['run'],spot,r['window']))
                    spots.add((r['run'],spot));pairs.add((r['run'],obs[0]['fragment']))
        self.assertEqual(len({r['window'] for r in selected}),29)
        self.assertEqual(sum(int(r['exact']) for r in selected),1660)
        self.assertEqual((len(spot_windows),len(spots),len(pairs)),(1434,1295,1056))


if __name__=='__main__':unittest.main()
