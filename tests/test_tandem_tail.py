"""Small sequence-only controls; no native tools are launched."""

import random
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from TandemTail import backoff_plan, clean_core, genomic_unique, homologous_tract, placed, rc, terminal


class TailTests(unittest.TestCase):
    def test_exact_and_noisy_copy_series(self):
        for p in (1, 2, 6, 8, 17, 92, 150, 500):
            with self.subTest(p=p):
                rng = random.Random(300 + p)
                word = "A" if p == 1 else "TA" if p == 2 else "".join(rng.choices("ACGT", k=p))
                array = word * max(12, 2400 // p)
                core = "".join(rng.choices("ACGT", k=6000))
                t = terminal(array + core, "L")
                self.assertEqual(t["period"], p)
                self.assertLessEqual(abs(t["end"] - len(array)), 3)
                noisy = list(array)
                for i in rng.sample(range(len(array)), len(array) // 45):
                    noisy[i] = rng.choice([x for x in "ACGT" if x != noisy[i]])
                t = terminal("".join(noisy) + core, "L")
                self.assertEqual(t["status"], "tract")
                self.assertGreater(t["length"], 0.9 * len(array))
                self.assertTrue(homologous_tract(t, terminal(array, "L")))

    def test_indels_phase_rotation_harmonic(self):
        r = random.Random(100)
        m = "".join(r.choices("ACGT", k=92))
        x = "".join(m if i % 2 else m[:33] + "A" + m[33:] for i in range(35))
        t = terminal(x, "L")
        self.assertGreater(t["length"], 0.95 * len(x))
        self.assertTrue(homologous_tract(t, terminal((m[7:] + m[:7]) * 32, "R")))
        self.assertFalse(homologous_tract(t, terminal("TA" * 1500, "L")))

    def test_distributed_repeat_and_complex_island(self):
        r = random.Random(161)
        dna = lambda n: "".join(r.choices("ACGT", k=n))
        ltr = dna(400)
        te = ltr + dna(7000) + ltr
        self.assertEqual(terminal(te, "R")["status"], "none")
        self.assertEqual(terminal("AT" * 4500 + dna(1000), "R")["status"], "none")
        self.assertFalse(clean_core("TA" * 1500))
        self.assertIsNone(backoff_plan(dna(5000) + "TA" * 10100, "R", True))

    def test_baseline_census_wrap_duplicates_reverse_and_no_baseline(self):
        r = random.Random(7)
        s = "".join(r.choices("ACGT", k=3500))
        hits = [(i, s[i : i + 31]) for i in (10, 1010, 2510)]
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "base.fa"
            path.write_text(">x\n" + "\n".join(s[i : i + 12] for i in range(0, len(s), 12)) + "\n")
            words = {w for _, w in hits}
            self.assertTrue(placed(hits, genomic_unique(path, words)))
            self.assertFalse(placed(hits, genomic_unique(None, words)))
            with path.open("a") as f:
                f.write(">paralog\n" + rc(s) + "\n")
            self.assertFalse(genomic_unique(path, words))
