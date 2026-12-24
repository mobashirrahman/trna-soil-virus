import importlib.util
from pathlib import Path
import unittest

SPEC = importlib.util.spec_from_file_location('audit_screen', Path(__file__).resolve().parents[1]/'scripts/audit_screen.py')
audit = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(audit)


def row(start=1, end=100, score=20, strand='+', **extra):
    return dict(contig='a', sfrom=str(start), sto=str(end), score=str(score), strand=strand, **extra)


class AuditTests(unittest.TestCase):
    def test_strict_overlap_boundary_and_strands(self):
        # Exactly half of a 100-base locus does not suppress; 51 bases does.
        retained, removed = audit.dedup([row(), row(51, 150), row(50,149,19), row(1,100,18,'-')])
        self.assertEqual(len(retained), 3)
        self.assertEqual(len(removed), 1)

    def test_greedy_is_not_transitive(self):
        # A--B--C chain: greedy keeps A and C, whereas component clustering keeps one.
        retained, _ = audit.dedup([row(1,100,30), row(45,144,20), row(90,189,10)])
        self.assertEqual([r['sfrom'] for r in retained], ['1','90'])

    def test_broad_strict_and_assessability(self):
        base = dict(assessable='1', loop_len='10', motif_in_loop='CGTAA@2', hairpin10='')
        self.assertEqual(audit.flags(base)['strict'],1)
        self.assertEqual(audit.flags(dict(base, motif_in_loop='CGTAA@0'))['strict'],0)
        self.assertEqual(audit.flags(dict(base, loop_len='9'))['broad'],1)
        self.assertEqual(audit.flags(dict(base, assessable='0'))['broad'],0)
        self.assertEqual(audit.flags(None)['detected'],0)

    def test_truth_requires_positive_strand_and_30_bases(self):
        t = dict(trna_start='100', trna_end='180')
        self.assertIsNone(audit.match_truth(t,[row(1,128),row(100,180,30,'-')]))
        self.assertIsNotNone(audit.match_truth(t,[row(1,129)]))

    def test_saved_pipeline_counts_and_calibration(self):
        import csv
        root = Path(__file__).resolve().parents[1]/'results/screen_audit'
        with (root/'sample_census.tsv').open() as f:
            census = list(csv.DictReader(f, delimiter='\t'))
        merged = [r for r in census if r['strategy']=='D+W']
        self.assertEqual(sum(int(r['loci']) for r in merged),78183)
        self.assertEqual(sum(int(r['assessable']) for r in merged),67305)
        self.assertEqual(sum(int(r['strict']) for r in merged),2)
        with (root/'calibration.tsv').open() as f:
            rates=list(csv.DictReader(f, delimiter='\t'))
        counts={r['metric']:int(r['successes']) for r in rates
                if r['strategy']=='D+W_window' and r['group']=='engineered'}
        self.assertEqual(counts['broad'],2239)
        self.assertEqual(counts['strict'],2231)


if __name__ == '__main__':
    unittest.main()
