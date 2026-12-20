"""Offline tests. Run python -B -m unittest discover -v in this directory."""
import csv
from decimal import Decimal as D
from fractions import Fraction
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from binomial import critical, nulls, test_record as decide, two_state_cap, upper_tail
from evaluate import evaluate
from power import grid, model, powers
from preregister import ALPHA, FIELDS, design, digest, encode, load_plan, save
from simulate import generate, stream


def exact_tail(n, k, p):
    return sum(math.comb(n, j)*p**j*(1-p)**(n-j) for j in range(k, n+1))


class Inference(unittest.TestCase):
    def test_exact_outward_bounds(self):
        for s in ["0", ".03", "0.5", "0.91", "0.999", "1"]:
            for n in (1, 2, 10, 27):
                for k in range(n+2):
                    p = Fraction(s)
                    low, high = upper_tail(n, k, D(s))
                    target = exact_tail(n, k, p)
                    self.assertLessEqual(Fraction(low), target)
                    self.assertGreaterEqual(Fraction(high), target)
                    self.assertTrue(0 <= low <= high <= 1)

    def test_small_tail_no_underflow(self):
        lo, hi = upper_tail(20000, 20000, D(".5"))
        self.assertGreater(lo, 0)
        self.assertLess(hi, D("1e-6000"))
        self.assertTrue(Fraction(lo) <= Fraction(1, 2**20000) <= Fraction(hi))

    def test_rejection_is_inclusive(self):
        self.assertEqual(critical(10, D(".5")), 9)
        self.assertEqual(critical(1, D(".025")), 1)
        self.assertEqual(critical(10, D("0.91")), 11)
        self.assertTrue(decide(10, 9, D(".5"))["reject"])
        self.assertFalse(decide(10, 8, D(".5"))["reject"])
        self.assertEqual(decide(10, 9, D(".5"))["alpha"], str(ALPHA))

    def test_binomial_input_errors(self):
        for args in [(0, 0, D(".91")), (8, -1, D(".90")), (8, 10, D(".9")),
                     (5, 3, D("1.2")), (4, 2, D("NaN")), (False, 0, D("0.5"))]:
            with self.assertRaises(ValueError):
                upper_tail(*args)

    def test_cap_and_widening(self):
        exact = two_state_cap()
        wide = two_state_cap("0.09", "2.01")
        self.assertAlmostEqual(float(exact), .9057124609266844, 15)
        self.assertAlmostEqual(float(wide), .9128981890230103, 15)
        self.assertGreater(wide, exact)
        self.assertTrue(two_state_cap("0.085", "2.01") > wide)
        self.assertTrue(two_state_cap("0.09", "2.02") > wide)
        # Independent discrete scan to check sign and time units.
        for i in range(1, 200):
            r = i/10
            success = .5+.5*(math.exp(-.09*r)-math.exp(-2.01*r))
            self.assertLess(success, float(wide))

    def test_fixed_design_and_joint_power(self):
        plan = design(4096, "emulated", ["0.09", "0.11"], ["1.99", "2.01"])
        bounds, alternatives = nulls(plan), model(plan)
        self.assertLess(alternatives["window_low"], alternatives["nominal"])
        self.assertLess(alternatives["nominal"], alternatives["window_high"])
        rows = powers(4096, bounds, alternatives)
        self.assertEqual(rows["two_state"]["critical_successes"], 3775)
        self.assertEqual(rows["over_91"]["critical_successes"], 3764)
        self.assertEqual(rows["both"]["power"], rows["two_state"]["power"])
        self.assertTrue(decide(4096, 3764, bounds["over_91"])["reject"])
        self.assertFalse(decide(4096, 3764, bounds["two_state"])["reject"])
        self.assertAlmostEqual(float(rows["both"]["power"]["nominal"][0]), .505455454276, 10)
        self.assertAlmostEqual(float(rows["over_91"]["power"]["nominal"][0]), .74197256218, 10)

    def test_grid_search_accounts_for_discreteness(self):
        bounds = {"two_state": D(".50"), "over_91": D(".60")}
        found = grid(bounds, D(".93"), D(".8"), 4, 160)
        n = found["both"]["n"]
        self.assertEqual(n % 4, 0)
        for j in range(4, n+1, 4):
            cut = critical(j, D(".60"))
            self.assertEqual(upper_tail(j, cut, D(".93"))[0] >= D(".8"), j == n)
        self.assertIsNone(grid(bounds, D(".5"), D(".95"), 4, 16)["both"])

    def test_robust_design(self):
        plan = design(4096, "emulated", ["0.09", "0.11"], ["1.99", "2.01"])
        estimates = model(plan, "robust")
        self.assertAlmostEqual(float(estimates["nominal"]), .95447303383285, 14)
        self.assertAlmostEqual(float(estimates["window_low"]), .95004179102254, 14)
        out = powers(plan["n"], nulls(plan), {"specified": D(".9283455")})
        self.assertAlmostEqual(float(out["both"]["power"]["specified"][0]), .9536236220595, 12)


class Protocol(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory(dir=Path(__file__).resolve().parent)
        root = Path(self.tmp.name)
        self.plan, self.csv = root/"plan.json", root/"trial.csv"
        self.design = design(2, "simulated", ["0.09", "0.11"], ["1.99", "2.01"])
        self.design["created_utc"] = "2026-12-14T00:00:00+00:00"
        self.raw = encode(self.design)
        self.header = ",".join(FIELDS)+"\n"
        self.rows = ["1,simulated,short,0.09,A,short\n", "2,simulated,long,2.01,C,long\n"]
        save(self.plan, self.raw)
        save(self.csv, (self.header+"".join(self.rows)).encode())

    def tearDown(self):
        self.tmp.cleanup()

    def test_precommitment_and_file_safety(self):
        p, sha = load_plan(self.plan)
        self.assertEqual(sha, digest(self.raw))
        self.assertEqual(p["n"], 2)
        with self.assertRaises(FileExistsError):
            save(self.plan, b"attempted overwrite")
        with self.assertRaises(ValueError):
            evaluate(self.plan, self.csv, "0"*64)
        self.plan.write_bytes(encode(dict(p, alpha_each="0.1")))
        with self.assertRaises(ValueError):
            load_plan(self.plan)
        self.plan.write_bytes(encode(dict(p, n=3)))
        with self.assertRaises(ValueError):
            evaluate(self.plan, self.csv, sha)

    def test_positive_and_boundary_inputs(self):
        report = evaluate(self.plan, self.csv, digest(self.raw))
        self.assertEqual(report["correct"], 2)
        self.assertEqual(report["source"], "simulated")
        self.assertTrue(report["external_hash_checked"])
        self.assertEqual(report["by_label"]["short"]["min_elapsed_s"], "0.09")
        self.assertFalse(report["tests"]["two_state"]["reject"])
        self.assertEqual(report["csv_sha256"], digest(self.csv.read_bytes()))

    def test_invalid_registration(self):
        for change in [dict(n=0), dict(n=2.5), dict(source="bad"), dict(short_window=["0", "0.1"]),
                       dict(short_window=["0.11", "0.12"]), dict(short_window=["0.1", "2.0"]),
                       dict(long_window=["2", "1"]), dict(long_window=["1.9", "Infinity"]),
                       dict(short_states=["A", "A"]), dict(long_states=["B"]), dict(long_states=[])]:
            args = dict(n=10, source="real", short_window=["0.1", "0.1"], long_window=["2", "2"])
            with self.assertRaises(ValueError):
                design(**dict(args, **change))

    def test_malformed_csv_blocks_all_tests(self):
        raw = self.header+"".join(self.rows)
        variants = [
            "", raw.replace("trial_id", "id"), raw.replace("1,simulated", "2,simulated"),
            raw.replace("2,simulated", "1,simulated"), raw.replace("simulated", "real", 1),
            raw.replace("simulated", "emulated"), raw.replace("0.09", "nan"), raw.replace("2.01", "2e0"),
            raw.replace("2.01", "2.0100000000000001"), raw.replace("0.09", "0.08999999999999"),
            raw.replace(",C,long", ",C,short"), raw.replace(",C,long", ",D,long"),
            raw.replace(",short,", ",yes,"), raw.replace(",C,long", ",C,long,extra"),
            raw.replace("2.01", '""2.01'), raw+" \n", raw+self.rows[0], self.header+self.rows[0],
            raw.replace("short", "short\0"), raw.replace("2.01", "2"*3000)
        ]
        for sample in variants:
            self.csv.write_bytes(sample.encode())
            with self.subTest(sample=sample[:80]), self.assertRaises((ValueError, csv.Error)):
                evaluate(self.plan, self.csv)

    def test_emulation_and_physical_are_separate(self):
        for tag in ("real", "emulated"):
            design2 = dict(self.design, **design(2, tag, ["0.09", "0.11"], ["1.99", "2.01"]))
            with self.assertRaises(ValueError):
                generate(design2, 123)
            self.plan.write_bytes(encode(design2))
            self.csv.write_bytes((self.header+"".join(self.rows)).replace("simulated", tag).encode())
            self.assertEqual(evaluate(self.plan, self.csv)["source"], tag)

    def test_seed_replay_and_separation(self):
        p = dict(self.design, n=800)
        seed = 103323
        a, b = generate(p, seed), generate(p, seed+1)
        self.assertNotEqual(a, b)
        self.assertNotEqual(a, generate(p, seed, "robust"))
        self.assertEqual(a, generate(p, seed))
        self.assertNotEqual(stream(seed, "time").random(), stream(seed, "label").random())
        self.plan.write_bytes(encode(p))
        self.csv.write_bytes(a)
        self.assertGreater(evaluate(self.plan, self.csv)["correct"], 650)
        self.assertTrue(all(r[1] == "simulated" for r in list(csv.reader(a.decode().splitlines()))[1:]))


if __name__ == "__main__":
    unittest.main()

