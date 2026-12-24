import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
import audit_callers


class CallerAuditTests(unittest.TestCase):
    def test_overlap_includes_boundary_and_rejects_disjoint(self):
        self.assertTrue(audit_callers.overlap((10, 20), (20, 30)))
        self.assertFalse(audit_callers.overlap((10, 19), (20, 30)))

    def test_native_candidate_body_coordinate_orientation(self):
        plus = {"start": "3", "end": "7", "strand": "+", "sequence": "TTACC"}
        minus = {"start": "7", "end": "3", "strand": "-", "sequence": "TTACC"}
        self.assertTrue(audit_callers.native_body_matches(plus, "AATTACCGG"))
        self.assertTrue(audit_callers.native_body_matches(minus, "AAGGTAATT"))

    def test_trnascan_tabular_parse_keeps_strand_and_call(self):
        with tempfile.NamedTemporaryFile(mode="w+") as f:
            f.write("Sequence tRNA Bounds tRNA Anti Intron Bounds Inf\n")
            f.write("toy 1 101 31 Thr GGT 0 0 29.8\n")
            f.flush()
            hits = audit_callers.parse_trnascan(f.name)
        self.assertEqual(len(hits), 1)
        self.assertEqual((hits[0]["start"], hits[0]["end"], hits[0]["strand"]), (31, 101, "-"))
        self.assertEqual((hits[0]["type"], hits[0]["anticodon"]), ("Thr", "GGT"))

    def test_aragorn_multiline_summary_and_linear_header_parse(self):
        text = """toy_ctg
100 nucleotides in sequence

1.

    tRNA-Thr(ggt)
    73 bases
    Sequence c[20,91]

"""
        with tempfile.NamedTemporaryFile(mode="w+") as f:
            f.write(text)
            f.flush()
            hits = audit_callers.parse_aragorn(f.name, {"toy_ctg"})
        self.assertEqual(len(hits), 1)
        self.assertEqual((hits[0]["contig"], hits[0]["start"], hits[0]["end"], hits[0]["strand"]),
                         ("toy_ctg", 20, 91, "-"))
        self.assertEqual(hits[0]["anticodon"], "GGT")


if __name__ == "__main__":
    unittest.main()
