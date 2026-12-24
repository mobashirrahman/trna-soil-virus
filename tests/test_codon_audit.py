"""Synthetic recurrence and traceback checks for observational alignment tools."""
import csv
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import compare_frames
import check_alignment


class CodonAuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.bin = Path(cls.tmp.name) / "codon_compare"
        subprocess.run(["g++", "-std=c++17", "-O2", str(ROOT / "scripts/codon_compare.cpp"),
                        "-o", str(cls.bin)], check=True)
        cls.matrix = Path(cls.tmp.name) / "matrix.tsv"
        with open(cls.matrix, "w") as f:
            for a in "AWX?":
                for b in "AWX?":
                    score = 11 if a == b == "W" else 4 if a == b == "A" else -10
                    f.write(f"{a} {b} {score}\n")

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def align(self, dna):
        p = subprocess.run([str(self.bin), str(self.matrix)], input=f"toy AA {dna} 2 -\n",
                           text=True, capture_output=True, check=True)
        return p.stdout.rstrip().split("\t")

    def test_one_nt_skip_traceback_coordinate_and_cigar(self):
        row = self.align("A??XA")
        self.assertEqual(row[3], "6")
        self.assertEqual(row[8:12], ["2", "2", "0", "1"])
        self.assertEqual(row[12], "3:1:1:A")
        self.assertEqual(row[13], "34")
        steps = list(compare_frames.project(row[13], int(row[4]), int(row[6])))
        self.assertEqual(steps, [(0, 0, 3), (3, 1, 4)])

    def test_two_nt_skip_traceback_coordinate_and_cigar(self):
        row = self.align("A??XXA")
        self.assertEqual(row[12], "3:2:1:A")
        self.assertEqual(row[13], "35")
        self.assertEqual(list(compare_frames.project(row[13], int(row[4]), int(row[6]))),
                         [(0, 0, 3), (3, 1, 5)])

    def test_sliding_translation_and_ambiguous_codons(self):
        self.assertEqual(compare_frames.translate("ATGTAA"), "MCV*")
        self.assertEqual(compare_frames.translate("ATGNNN"), "M???")

    def test_last_block_indexing(self):
        r, d, matches, shifts = check_alignment.readblocks("2,1:2,3", 10, 20)
        self.assertEqual((r, d, matches), (16, 37, 5))
        self.assertEqual(shifts, [(26, 2, 2)])

    def test_saved_traceback_totals_and_coordinates(self):
        with open(ROOT / "results/replication/frame_markers.tsv") as fh:
            marker_rows = list(csv.DictReader(fh, delimiter="\t"))
        starts = {r["marker"]: int(r["start"]) for r in marker_rows}
        with open(ROOT / "results/replication/frame_alignments.tsv") as fh:
            alignments = list(csv.DictReader(fh, delimiter="\t"))
        self.assertTrue(alignments)
        for row in alignments:
            steps = list(compare_frames.project(row["cigar"], int(row["protein_start"]) - 1,
                                                int(row["dna_start"]) - starts[row["marker"]]))
            self.assertEqual(len(steps), int(row["aligned"]))
            self.assertEqual(sum(width > 3 for _, _, width in steps), int(row["changes"]))
        with open(ROOT / "results/replication/last_alignments.tsv") as fh:
            last_rows = list(csv.DictReader(fh, delimiter="\t"))
        self.assertTrue(last_rows)
        for row in last_rows:
            r, d, matches, shifts = check_alignment.readblocks(
                row["blocks"], int(row["protein_start"]) - 1,
                int(row["dna_start"]) - starts[row["marker"]])
            self.assertEqual(matches, int(row["matches"]))
            self.assertEqual(len(shifts), int(row["changes"]))
            self.assertEqual(r, int(row["protein_end"]))
            self.assertEqual(d, int(row["dna_end"]) - starts[row["marker"]] + 1)


if __name__ == "__main__":
    unittest.main()
