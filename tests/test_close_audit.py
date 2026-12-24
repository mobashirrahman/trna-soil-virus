"""Offline audit: env/bin/python3 -m unittest discover -s tests -p test_close_audit.py -v."""
from collections import Counter,defaultdict
import csv
import gzip
from pathlib import Path
import unittest
from Bio import Align
from Bio.Seq import Seq
from Bio.codonalign.codonseq import CodonSeq,cal_dn_ds

ROOT=Path(__file__).resolve().parents[1]
PRIMARY=('SRR14194035','SRR14194062','SRR14194065')
RUNS=PRIMARY+('SRR14194037','SRR14194039','SRR14194067')
TOP='SRR14194062_89911.-4'
ALT='SRR14194039_125815.-0'
SITES=(321,362,550,579,608,655,1182)


def read(name):
    p=ROOT/name
    with (gzip.open(p,'rt') if str(p).endswith('.gz') else p.open()) as f:
        return list(csv.DictReader(f,delimiter='\t'))


def fasta(name):
    out={};key=None
    for line in (ROOT/name).read_text().splitlines():
        if line.startswith('>'):key=line[1:].split()[0];out[key]=''
        else:out[key]+=line.strip()
    return out


def model(seq,start,end,sites):
    result=[];i=start
    while i<=end:
        width=5 if i in sites else 3
        word=seq[i-1:i-1+width]
        result.append((i,word,'X' if width==5 else str(Seq(word).translate())))
        i+=width
    assert i==end+1
    return result


class CloseAuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.paths=fasta('results/extension/paths.fa')
        cls.positions=read('results/close_comparison/positions.tsv')
        cls.sites=read('results/close_comparison/sites.tsv')
        cls.by=defaultdict(list)
        cls.matches=read('results/replication/read_matches.tsv.gz')
        for r in cls.matches:
            if r['run'] in RUNS and r['id'].startswith('T.'):cls.by[r['run'],r['id']].append(r)
        for r in read('results/close_comparison/observations.tsv.gz'):
            cls.by[r['run'],r['id']].append(r)
        cls.checks=read('results/replication/spot_checks.tsv')
        cls.fp={}
        for r in cls.checks:
            key=r['run'],r['spot']
            assert cls.fp.setdefault(key,r['fragment'])==r['fragment']

    def alleles(self,run,label,k):
        result=defaultdict(set)
        for r in self.by[run,label]:
            if min(int(r['left_match']),int(r['right_match']))>=k:result[r['spot']].add(r['observed'])
        return result

    def test_marker_models_and_ordinary_residues(self):
        t,v=self.paths[TOP],self.paths[ALT]
        self.assertEqual((len(t),len(v)),(1397,1472))
        self.assertEqual(v,self.paths['SRR14194067_13706.-0'])
        self.assertTrue(self.paths['SRR14194035_587439.-2'].endswith(t))
        self.assertTrue(self.paths['SRR14194037_43106520e7dc.-2'].endswith(t))
        for s,a,b in ((t,84,1312),(v,174,1390)):
            self.assertEqual(s[a-1:a+2],'ATG');self.assertIn(s[b:b+3],('TAG','TGA','TAA'))
        a,b=model(t,84,1312,SITES),model(v,174,1390,{636})
        self.assertEqual((len(a),len(b)),(405,405))
        self.assertNotIn('*',''.join(x[2] for x in a+b))
        self.assertEqual(str(Seq(t[83:1313]).translate()).index('*')+1,152)
        for row,x,y in zip(self.positions,a,b):
            self.assertEqual((int(row['T_nt']),row['T'],row['aa_T']),x)
            self.assertEqual((int(row['V_nt']),row['V'],row['aa_V']),y)
            state=('site' if len(x[1])==5 else 'identical' if x[1]==y[1]
                   else 'synonymous' if x[2]==y[2] else 'different_aa')
            self.assertEqual(row['state'],state)
        ordinary=[r for r in self.positions if len(r['T'])==3]
        self.assertEqual(len(ordinary),398)
        self.assertEqual(sum(r['aa_T']==r['aa_V'] for r in ordinary),372)
        self.assertEqual(sum(r['T']!=r['V'] for r in ordinary),138)
        self.assertEqual(sum(r['T']!=r['V'] and r['aa_T']==r['aa_V'] for r in ordinary),112)
        self.assertEqual([r['V'] for r in self.sites],['ACG','ACG','TTACC','ACC','ACC','ACC','ACC'])

    def test_coding_statistics(self):
        sites=[int(r['residue']) for r in self.positions if r['state']=='site']
        for r in read('results/close_comparison/coding.tsv'):
            a,b,k=int(r['start']),int(r['end']),int(r['masked_radius'])
            selected=[x for x in self.positions[a-1:b] if min(abs(int(x['residue'])-s) for s in sites)>k]
            self.assertEqual(len(selected),int(r['codons']))
            self.assertEqual([sum(x['T'][i]!=x['V'][i] for x in selected) for i in range(3)],
                             [int(r['changes_pos'+str(i)]) for i in (1,2,3)])
            dn,ds=cal_dn_ds(CodonSeq(''.join(x['T'] for x in selected)),
                           CodonSeq(''.join(x['V'] for x in selected)),method='NG86')
            self.assertAlmostEqual(dn,float(r['dN']),places=6)
            self.assertAlmostEqual(ds,float(r['dS']),places=6)
            self.assertAlmostEqual(dn/ds,float(r['ratio']),places=6)

    def test_dna_only_gap_ambiguity(self):
        t=self.paths[TOP][83:1312];v=self.paths[ALT][173:1390]
        self.assertEqual(len(t)-len(v),12)
        for opening,score in ((-5,821),(-3,833)):
            aligner=Align.PairwiseAligner();aligner.mode='global'
            aligner.match_score=1;aligner.mismatch_score=-1
            aligner.open_gap_score=opening;aligner.extend_gap_score=-1
            alns=aligner.align(t,v);self.assertEqual(len(alns),2);self.assertEqual(alns.score,score)
            patterns=set()
            for aln in alns:
                path=list(zip(*aln.coordinates));gaps=[]
                for (p,q),(u,w) in zip(path,path[1:]):
                    if q==w:gaps.append((84+p,u-p))
                    elif p==u:self.fail('Unexpected deletion under primary scoring')
                self.assertEqual([n for _,n in gaps],[2]*6)
                patterns.add(tuple(i for i,_ in gaps))
            self.assertEqual(patterns,{(320,362,579,608,655,1182),(321,362,579,608,655,1182)})

    def test_saved_protein_trace_and_masking(self):
        for r in read('results/close_comparison/alignments.tsv'):
            if r['penalty'] not in ('10','15','25'):continue
            self.assertEqual((r['aligned'],r['changes']),('405','7'))
            self.assertEqual(r['events'],','.join(str(p)+'+2' for p in SITES))
            self.assertEqual(r['identical'],'372' if r['mode']=='masked' else '378')
            pos=int(r['dna_start']);events=[]
            for c in r['cigar']:
                self.assertIn(c,('3','5'))
                if c=='5':events.append(pos)
                pos+=int(c)
            self.assertEqual(events,list(SITES));self.assertEqual(pos,int(r['dna_end'])+1)

    def test_all_allele_and_total_tables(self):
        details=read('results/close_comparison/alleles.tsv')
        for r in details:
            alleles=self.alleles(r['run'],r['marker']+'.'+next(s['T_nt'] for s in self.sites if s['residue']==r['residue']),int(r['flank']))
            self.assertEqual(len(alleles),int(r['spots']))
            self.assertEqual(sum(vals=={r['expected']} for vals in alleles.values()),int(r['exact']))
            self.assertEqual(sum(len(vals)>1 for vals in alleles.values()),int(r['conflicts']))
            for width,key in ((3,'triplets'),(5,'pentamers')):
                self.assertEqual(sum(len(vals)==1 and len(next(iter(vals)))==width for vals in alleles.values()),int(r[key]))
        for r in read('results/close_comparison/totals.tsv'):
            runs=PRIMARY if r['panel']=='principal' else ('SRR14194037',) if r['panel']=='other' else ('SRR14194039','SRR14194067')
            selected=[x for x in details if x['run'] in runs and x['flank']==r['flank'] and x['marker']==r['marker']
                      and (x['residue']=='155')==(r['boundaries']=='shared')]
            self.assertEqual(len(selected),int(r['tests']))
            for key in ('spots','exact','triplets','pentamers','conflicts'):
                self.assertEqual(sum(int(x[key]) for x in selected),int(r[key]))
            self.assertEqual(sum(int(x['exact'])>0 for x in selected),int(r['tests_with_exact']))

    def test_principal_read_counts_and_shorter_backgrounds(self):
        spots=set();pairs=set();pair_sites=set();exact_pairs=set();exact=Counter();classes=Counter();short=[];good_q=0
        qs={(r['run'],r['spot'],r['id'],r['mate'],r['oriented_offset_0']):r for r in self.checks}
        for run in PRIMARY:
            for site in SITES:
                label='T.'+str(site)
                for spot,vals in self.alleles(run,label,16).items():
                    self.assertEqual(len(vals),1);word=next(iter(vals));self.assertEqual(len(word),5)
                    spots.add((run,spot));pairs.add((run,self.fp[run,spot]));pair_sites.add((run,self.fp[run,spot],site))
                    if word=='TTACC':
                        exact_pairs.add((run,self.fp[run,spot],site));classes['exact']+=1
                        reads=[r for r in self.by[run,label] if r['spot']==spot and min(int(r['left_match']),int(r['right_match']))>=16]
                        quality=[int(qs[run,spot,label,r['mate'],r['offset']]['min_Q']) for r in reads]
                        good_q+=max(quality)>=20
                    else:classes['other']+=1;exact[site,word]+=1
                for spot,vals in self.alleles(run,label,12).items():
                    if len(vals)==1 and len(next(iter(vals)))==3:
                        short.append((run,spot,site))
                        self.assertNotEqual(vals,self.alleles(run,'V.'+str(site),12).get(spot,set()))
        self.assertEqual((classes['exact'],classes['other'],len(spots),len(pairs)),(528,3,277,206))
        self.assertEqual((len(exact_pairs),len(pair_sites),good_q),(390,393,512))
        self.assertEqual(dict(exact),{(655,'TTACA'):1,(579,'CTACC'):1,(1182,'TAACC'):1})
        self.assertEqual(Counter(x[2] for x in short),{579:128,1182:24})
        groups=defaultdict(list)
        for r in read('results/replication/independent_flank_bases.tsv'):groups[r['run'],r['spot'],r['site']].append(r)
        for run,spot,site in short:
            r=min(groups[run,spot,'T.'+str(site)],key=lambda x:(-int(x['n_24']),int(x['mate'])))
            self.assertGreater(int(r['diff_24']),0)

    def test_linkage_and_haplotype_limits(self):
        import hashlib
        body=hashlib.sha256(self.paths[TOP][-71:].encode()).hexdigest()[:12]
        bodies=defaultdict(set)
        for r in self.checks:
            if r['kind']=='body' and r['id']==body:bodies[r['run']].add(r['spot'])
        self.assertEqual([len(bodies[run]) for run in PRIMARY],[19,14,4])
        links=[]
        for run in PRIMARY:
            exact={spot for spot,vals in self.alleles(run,'T.1182',16).items() if vals=={'TTACC'}}
            links.extend((run,spot) for spot in exact & bodies[run])
            self.assertFalse(set(self.alleles(run,'T.655',16)) & set(self.alleles(run,'T.1182',16)))
        self.assertEqual((len(links),len({(run,self.fp[run,spot]) for run,spot in links})),(3,2))
        rows=[r for r in read('results/replication/read_links.tsv') if r['run'] in PRIMARY and r['flank']=='16'
              and r['body']=='SRR14194062_107120']
        self.assertEqual((sum(int(r['linked_spots']) for r in rows),sum(int(r['linked_pairs']) for r in rows)),(13,9))
        other,={r['sequence'] for r in read('results/replication/candidates.tsv')
                if r['id']=='SRR14194062_107120' and r['criterion']=='core'}
        other_id=hashlib.sha256(other.encode()).hexdigest()[:12]
        other_bodies=defaultdict(set);other_sites=defaultdict(set)
        for r in self.checks:
            if r['kind']=='body' and r['id']==other_id:other_bodies[r['run']].add(r['spot'])
        for r in self.matches:
            if (r['id']=='SRR14194062_107120.-47' and r['observed']=='TTACC'
                and min(int(r['left_match']),int(r['right_match']))>=16):
                other_sites[r['run']].add(r['spot'])
        other_links=[(run,spot) for run in PRIMARY for spot in other_sites[run]&other_bodies[run]]
        self.assertEqual((len(other_links),len({(run,self.fp[run,spot]) for run,spot in other_links})),(13,9))
        tiles=[r for r in read('results/extension/marker_tiling.tsv') if r['run'] in PRIMARY and r['flank']=='30']
        self.assertEqual([int(r['covered']) for r in tiles],[1397]*3)
        self.assertEqual([int(r['minimum']) for r in tiles],[10,8,1])
        variants=read('results/extension/marker_842.tsv')
        counts=lambda flank,word:sum(int(r['spots']) for r in variants if r['run'] in PRIMARY and r['flank']==str(flank) and r['observed']==word)
        self.assertEqual((counts(16,'TGACG'),counts(16,'TGACC')),(351,375))
        self.assertEqual((counts(30,'TGACG'),counts(30,'TGACC'),counts(30,'TGACT')),(40,0,1))

    def test_outer_interval_lengths_and_independent_flank_bases(self):
        eligible=defaultdict(list)
        for r in read('results/replication/outer_flank_matches.tsv'):
            if min(int(r['left_match']),int(r['right_match']))>=16:
                eligible[r['run'],r['id'],r['spot']].append(r)
        widths=Counter();short=[]
        for key,rs in eligible.items():
            lengths={len(r['observed']) for r in rs}
            self.assertEqual(len(lengths),1)
            width=next(iter(lengths));widths[width]+=1
            if width==35:short.append((key,rs))
        self.assertEqual(widths,{37:380,35:1})
        self.assertEqual(short[0][0],('SRR14194035','T.321','22366445'))
        anchors={r['id']:r for r in read('results/replication/local_anchors.tsv')}
        a=anchors['T.321'];ref=a['left'][-16:]+a['right'][:16]
        self.assertEqual(min(sum(x!=y for x,y in zip(ref,r['observed'][:16]+r['observed'][-16:]))
                            for r in short[0][1]),9)
        rows=[r for r in read('results/replication/independent_flank_summary.tsv')
              if r['exact_pair_collapse']=='0' and r['site'] in ('T.579','T.1182')]
        exact=[r for r in rows if r['allele']=='exact']
        self.assertEqual(sum(int(r['observations']) for r in exact),149)
        self.assertEqual(sum(int(r['observations'])-int(r['exact_outer_flank']) for r in exact),7)

    def test_tiling_and_discordant_base_from_retained_matches(self):
        tile={r['id']:int(r['start'])-1 for r in read('results/replication/local_anchor_map.tsv') if r['tile']=='1'}
        seq=self.paths[TOP];depth={run:[set() for _ in seq] for run in PRIMARY}
        variants=defaultdict(set)
        for r in self.matches:
            run=r['run']
            if run not in PRIMARY:continue
            left,right=int(r['left_match']),int(r['right_match'])
            if r['id']=='T.838':
                for k in (16,30):
                    if min(left,right)>=k:variants[run,k,r['spot']].add(r['observed'])
            if r['id'] not in tile or min(left,right)<30:continue
            i=tile[r['id']]
            if r['observed']!=seq[i:i+5]:continue
            self.assertTrue(0<=i-left<i+5+right<=len(seq))
            for j in range(i-left,i+5+right):depth[run][j].add(r['spot'])
        self.assertEqual([min(map(len,depth[run])) for run in PRIMARY],[10,8,1])
        self.assertTrue(all(all(positions) for positions in depth.values()))
        c=Counter((k,'/'.join(sorted(v))) for (run,k,spot),v in variants.items())
        self.assertEqual((c[16,'TGACG'],c[16,'TGACC'],c[30,'TGACG'],c[30,'TGACC'],c[30,'TGACT']),
                         (351,375,40,0,1))


if __name__=='__main__':unittest.main()
