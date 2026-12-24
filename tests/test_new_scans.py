"""Small register/coordinate checks for the reassessment C++ scans."""
import os
import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


class ScanTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.bins = {}
        for name in ("body_scan", "site_chains", "read_support"):
            out = os.path.join(cls.tmp.name, name)
            subprocess.run(
                ["g++", "-std=c++17", "-O2", str(ROOT / "scripts" / f"{name}.cpp"), "-o", out],
                check=True,
            )
            cls.bins[name] = out

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_site_chain_consumes_five_nt_per_site(self):
        seq = "TTACC" * 4
        p = subprocess.run([self.bins["site_chains"], os.path.join(self.tmp.name, "coords.tsv")],
                           input=f">toy\n{seq}\n", text=True, capture_output=True, check=True)
        with open(os.path.join(self.tmp.name, "coords.tsv")) as f:
            rows = [x.rstrip("\n").split("\t") for x in f]
        four = [r for r in rows if len(r) > 4 and r[4] == "4"]
        self.assertEqual(len(four), 1)
        self.assertEqual(four[0][6], "1,6,11,16")
        self.assertEqual(four[0][5], "20")

    def test_read_support_reports_exact_observed_site_and_offset(self):
        left = "ACGTCAGTACGA"
        right = "GATCCGTAGTCA"
        manifest = os.path.join(self.tmp.name, "targets.tsv")
        with open(manifest, "w") as f:
            f.write("id\tleft\tref\tright\n")
            f.write(f"toy\t{left}\tTTACC\t{right}\n")
        read = left + "TTACC" + right
        p = subprocess.run([self.bins["read_support"], manifest],
                           input=f"{read}\t{len(read)},0\n", text=True,
                           capture_output=True, check=True)
        rows = [x.split("\t") for x in p.stdout.splitlines()[1:]]
        self.assertTrue(any(r[0] == "toy" and r[3] == "+" and r[5] == str(len(left)) and r[8] == "TTACC" for r in rows))
        # Reverse-complemented read should map to the same reference-oriented site.
        comp = str.maketrans("ACGT", "TGCA")
        rev = right.translate(comp)[::-1] + "TTACC".translate(comp)[::-1] + left.translate(comp)[::-1]
        q = subprocess.run([self.bins["read_support"], manifest],
                           input=f"{rev}\t{len(rev)},0\n", text=True,
                           capture_output=True, check=True)
        reverse_rows = [x.split("\t") for x in q.stdout.splitlines()[1:]]
        self.assertTrue(any(r[0] == "toy" and r[3] == "-" and r[5] == str(len(left)) and r[8] == "TTACC" for r in reverse_rows))

        # N inside the unanchored interval is reported, not silently treated as a base call.
        ambig = left + "TTNCC" + right
        q = subprocess.run([self.bins["read_support"], manifest],
                           input=f"{ambig}\t{len(ambig)},0\n", text=True,
                           capture_output=True, check=True)
        ambig_rows = [x.split("\t") for x in q.stdout.splitlines()[1:]]
        self.assertTrue(any(r[0] == "toy" and r[3] == "+" and r[8] == "TTNCC" for r in ambig_rows))

    def test_body_scan_normalizes_u_to_t(self):
        # Same natural tRNA-like observation in DNA and RNA alphabets must yield
        # the same candidate body and coordinates.
        seq = "GGGCTATAGCTCAGACGGTTAGAGCGCTTCCCTGATAAGGAAGAGGTCCCAGGTTCAAGTCCTGGTAGCCCCA"
        outs = []
        for s in (seq, seq.replace("T", "U")):
            p = subprocess.run([self.bins["body_scan"]], input=f">toy\n{s}\n", text=True,
                               capture_output=True, check=True)
            outs.append(p.stdout.splitlines()[1:])
        self.assertEqual(outs[0], outs[1])


if __name__ == "__main__":
    unittest.main()
