"""Offline arithmetic/orientation checks for the retained marine comparison."""
import csv
import gzip
import hashlib
import unittest
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
M = ROOT / "results/marine"


def table(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def observations():
    with gzip.open(M / "paired_observations.tsv.gz", "rt", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def rc(seq):
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def qmin(q, start, end):
    return min(ord(x) - 33 for x in q[start:end]) if end > start else ""


class MarineAuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.runs = table(M / "runs.tsv")
        cls.obs = observations()
        cls.scores = table(M / "pair_scores.tsv")

    def test_run_and_probe_denominators(self):
        self.assertEqual(len(table(M / "assemblies.tsv")), 5)
        self.assertEqual(sum(int(r["full"]) for r in table(M / "assemblies.tsv")), 17)
        with open(M / "probes.tsv") as fh:
            probes = [line.split() for line in fh]
        self.assertEqual(len(probes), 12)
        self.assertEqual(len({x[1] for x in probes}), 12)
        self.assertEqual(sum(int(r["spots"]) for r in self.runs), 466_365_560)
        self.assertEqual(sum(int(r["hits"]) for r in self.runs), 2016)
        self.assertEqual(sum(int(r["unique_spots"]) for r in self.runs), 1803)
        self.assertEqual(len(self.obs), 2016)
        self.assertEqual(len({(r["run"], r["spot"]) for r in self.obs}), 1803)

    def test_discovery_interval_overlap(self):
        rows = table(M / "probe_inputs.tsv")
        a, b = [r["dna"] for r in rows]
        k = max(j for j in range(1, len(b) + 1) if a.endswith(b[:j]))
        interval = a[8:] + b[k:]
        self.assertEqual((len(a), len(b), k, len(interval)), (151, 101, 47, 197))
        self.assertEqual(interval[:3], "ATG")

    def test_saved_pair_orientation_and_quality_fields(self):
        # pair_scores intentionally omits start0. The remaining fields identify
        # exactly one retained hit; start0 is then independently used from that hit.
        keyed = {(r["run"], r["spot"], r["mate"], r["strand"], r["probe"]): r
                 for r in self.obs}
        self.assertEqual(len(keyed), len(self.obs))
        self.assertEqual(len(self.scores), len(self.obs))
        for r in self.scores:
            key = (r["run"], r["spot"], r["mate"], r["strand"], r["body"])
            raw = keyed[key]
            mate = r["mate"]
            seq = raw["m" + mate]
            qual = raw["q" + mate]
            if r["strand"] == "-":
                seq, qual = rc(seq), qual[::-1]
            i = int(raw["start0"])
            motif = seq[i + 34:i + 39]
            self.assertEqual(r["loop_word"], motif)
            self.assertEqual(int(r["loop_Q"]), qmin(qual, i + 34, i + 39))
            other = str(3 - int(mate))
            osq, oq = raw["m" + other], raw["q" + other]
            if r["strand"] == "+":
                osq, oq = rc(osq), oq[::-1]
            if r["call"] == "ambiguous":
                self.assertEqual(r["observed"], "-")
                self.assertEqual(r["word_Q"], "")
            else:
                z, w = int(r["pos0"]), int(r["call"])
                self.assertEqual(r["observed"], osq[z:z + w])
                self.assertEqual(int(r["word_Q"]), qmin(oq, z, z + w))
            fragment = hashlib.sha256("|".join(sorted((raw["m1"], raw["m2"]))).encode()).hexdigest()[:24]
            self.assertEqual(r["fragment"], fragment)

    def test_pair_counts_duplicates_quality_and_thresholds(self):
        comp = lambda r: r["observed"] == rc(r["loop_word"])
        positive = [r for r in self.scores if r["strand"] == "+"
                    and float(r["identity"]) >= .76 and int(r["score"]) >= 45]
        byspot = defaultdict(list)
        for r in positive:
            byspot[(r["run"], r["spot"])].append(r)
        self.assertEqual(len(byspot), 207)
        self.assertTrue(all(len({(r["loop_word"], r["observed"]) for r in group}) == 1
                            for group in byspot.values()))
        chosen = [group[0] for group in byspot.values()]
        self.assertEqual(sum(comp(r) for r in chosen), 198)
        unique_pairs = {(r["run"], r["fragment"]): r for r in chosen}
        self.assertEqual(len(unique_pairs), 202)
        self.assertEqual(sum(comp(r) for r in unique_pairs.values()), 193)
        q20 = [r for r in chosen if int(r["loop_Q"]) >= 20 and int(r["word_Q"] or 0) >= 20]
        self.assertEqual((len(q20), sum(comp(r) for r in q20)), (166, 164))
        expected = {("35", "0.76"): (213, 202), ("45", "0.76"): (207, 198),
                    ("55", "0.76"): (189, 182), ("45", "0.9"): (166, 159)}
        summaries = table(M / "pair_summary.tsv")
        for key, values in expected.items():
            sub = [r for r in summaries if (r["cutoff"], r["identity"]) == key]
            self.assertEqual((sum(int(r["called"]) for r in sub),
                              sum(int(r["complementary"]) for r in sub)), values)
        anchor = [r for r in summaries if r["cutoff"] == "anchor" and r["identity"] == "0.76"]
        exact = [r for r in summaries if r["cutoff"] == "exact_anchor" and r["identity"] == "0.76"]
        self.assertEqual((sum(int(r["called"]) for r in anchor), sum(int(r["complementary"]) for r in anchor)), (90, 79))
        self.assertEqual((sum(int(r["called"]) for r in exact), sum(int(r["complementary"]) for r in exact)), (17, 17))

    def test_protein_window_denominators_and_masked_results(self):
        uninterrupted = table(M / "uninterrupted.tsv")
        scores = table(M / "protein_scores.tsv")
        self.assertEqual((len(uninterrupted), len({r["key"] for r in uninterrupted})), (458, 343))
        self.assertEqual(len(scores), 343)
        self.assertEqual(sum(r["residue"] == "A" for r in scores), 289)
        self.assertEqual(sum(int(r["five_gt_all"]) for r in scores), 343)
        for mode, exact, near in (("observed", 337, 337), ("masked", 239, 310)):
            eligible = [r for r in scores if r[mode + "_eligible"] == "1"]
            self.assertEqual(len(eligible), 337)
            self.assertEqual(sum(int(r[mode + "_exact"]) for r in eligible), exact)
            self.assertEqual(sum(int(r[mode + "_near"]) for r in eligible), near)


if __name__ == "__main__":
    unittest.main()
