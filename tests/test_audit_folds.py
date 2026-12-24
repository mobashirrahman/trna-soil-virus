"""Run with env/bin/python3 -m unittest discover -s tests -p test_audit_folds.py."""
import csv
import importlib.util
from pathlib import Path
import unittest
try:
    import RNA
except ModuleNotFoundError as e:
    if e.name != "RNA": raise
    raise unittest.SkipTest("The optional fold tests require ViennaRNA 2.8.0. Use env/bin/python3.") from e

ROOT=Path(__file__).resolve().parents[1]
SPEC=importlib.util.spec_from_file_location('audit_folds',ROOT/'scripts/audit_folds.py')
audit=importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(audit)


class FoldAuditTests(unittest.TestCase):
    def test_exact_hairpin_event_equals_marginal_when_interior_cannot_pair(self):
        seq='GGGAAACCC'
        fc=RNA.fold_compound(seq,audit.md(37))
        _,g=fc.pf()
        p=audit.event_probability(seq,3,3,g)
        self.assertAlmostEqual(p,fc.bpp()[3][7],places=5)
        self.assertGreater(p,0)

    def test_stem_is_subset_and_invalid_closure_is_zero(self):
        seq='GGGAAACCC'
        fc=RNA.fold_compound(seq,audit.md(37));_,g=fc.pf()
        hairpin=audit.event_probability(seq,3,3,g)
        fullstem=audit.event_probability(seq,3,3,g,stem=3)
        self.assertLessEqual(fullstem,hairpin+1e-6)
        self.assertEqual(audit.event_probability(seq,2,3,g),0)
        self.assertEqual(audit.event_probability(seq,0,3,g),0)

    def test_hairpin_parser(self):
        self.assertEqual(audit.hairpins('(((...)))'),[(2,6,3)])
        self.assertEqual(audit.hairpins('((..((...))..))'),[(5,9,3)])

    def test_compact_observational_inputs(self):
        with (ROOT/'results/fold_audit/input_footprints.tsv').open() as f:
            rows=list(csv.DictReader(f,delimiter='\t'))
        candidates=[r for r in rows if r['group']=='candidate']
        self.assertEqual(len(candidates),14)
        self.assertEqual(sum(int(r['copies']) for r in candidates),20)
        self.assertEqual(len({r['sequence'] for r in candidates}),14)
        for r in candidates:
            start=int(r['loop_start']);loop=r['sequence'][start:start+10]
            self.assertTrue(any(loop[i:i+5] in ('GGTAA','CGTAA') for i in (2,3)))

    def test_saved_joint_probabilities_and_alternatives(self):
        with (ROOT/'results/fold_audit/footprint_folds.tsv').open() as f:
            rows=list(csv.DictReader(f,delimiter='\t'))
        for r in rows:
            p=float(r['annotated_hairpin_probability'])
            self.assertLessEqual(float(r['annotated_five_pair_stem_probability']),p+1e-5)
            self.assertLessEqual(p,float(r['annotated_closing_pair_probability'])+1e-5)
            self.assertLessEqual(float(r['probability_loop3_15']),1.0001)
        selected=[r for r in rows if r['group']=='candidate']
        self.assertEqual(sum(int(r['annotated_hairpin_in_mfe']) for r in selected),3)
        self.assertEqual(sum(float(r['canonical_offset2_seven_probability'])>0 for r in selected),1)
        self.assertTrue(all(float(r['annotated_hairpin_probability'])>
                            float(r['canonical_offset2_seven_probability']) for r in selected))


if __name__=='__main__':unittest.main()
