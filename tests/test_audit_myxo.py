import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'scripts'))
import audit_myxo


class MotifBlindCoordinateTests(unittest.TestCase):
    def test_plus_anchor_is_first_base_after_hsp(self):
        seq = 'A' * 9 + 'TTACC' + 'G' * 8
        self.assertEqual(audit_myxo.oriented_site(seq, 9, '+'), 'TTACC')

    def test_minus_anchor_is_first_base_after_hsp_in_gene_direction(self):
        # Genomic coordinates 20..16 are the reverse complement of TTACG.
        seq = 'A' * 15 + 'CGTAA' + 'G' * 10
        self.assertEqual(audit_myxo.oriented_site(seq, 21, '-'), 'TTACG')

    def test_frame_registers(self):
        self.assertTrue(audit_myxo.phase_compatible('TTACC', -1, -3))
        self.assertTrue(audit_myxo.phase_compatible('TTACC', 1, 3))
        self.assertFalse(audit_myxo.phase_compatible('TTACC', 1, 2))
        self.assertFalse(audit_myxo.phase_compatible('TTAC', 1, 3))


if __name__ == '__main__':
    unittest.main()
