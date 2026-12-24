import importlib.util
from pathlib import Path
import unittest

SPEC=importlib.util.spec_from_file_location('audit_hosts',Path(__file__).resolve().parents[1]/'scripts/audit_hosts.py')
h=importlib.util.module_from_spec(SPEC);SPEC.loader.exec_module(h)


class HostAuditTests(unittest.TestCase):
    def test_positions_follow_anticodon(self):
        seq='C'*34+'GGT'+'AA'+'C'*20
        self.assertEqual(h.after_anticodon(seq,35,37),'AA')
        self.assertNotEqual(seq[36:38],'AA')
        self.assertEqual(h.after_anticodon(seq,0,0),'')

    def test_loop_register(self):
        structure='>'*5+'.'*7+'<'*5
        self.assertTrue(h.canonical_loop(structure,8,10))
        self.assertFalse(h.canonical_loop(structure,7,9))

    def test_saved_calls_parse_blank_notes(self):
        acc='GCF_050942225.1'
        path=Path(__file__).resolve().parents[1]/f'results/host_audit/raw/{acc}.tsv'
        records=h.parse(acc,path)
        self.assertGreater(len(records),50)
        self.assertEqual(records[0]['anticodon'],'GAT')
        self.assertEqual(records[0]['ac_start'],35)
        self.assertEqual(records[0]['post_anticodon'],'AA')

    def test_primary_summary_and_exceptions(self):
        import csv
        root=Path(__file__).resolve().parents[1]/'results/host_audit'
        with (root/'summary.tsv').open() as f:
            rows=list(csv.DictReader(f,delimiter='\t'))
        rows={r['group']:r for r in rows if r['scope']=='gene_copies'
              and r['filter']=='canonical_nonpseudo'}
        self.assertEqual(int(rows['all']['genes']),2674)
        self.assertEqual(int(rows['ANN_reading']['A37']),727)
        self.assertEqual(int(rows['ANN_reading']['genes']),729)
        self.assertEqual(int(rows['Thr_GGT']['A37']),44)
        self.assertEqual(int(rows['Thr_GGT']['AA37_38']),43)


if __name__=='__main__':unittest.main()
