import csv
import io
import itertools
import math
import pathlib
import random
import re
import unittest

import rc

HERE = pathlib.Path(__file__).resolve().parent


class CircuitTests(unittest.TestCase):
    def test_external_spice(self):
        raw = (HERE / "spice_results.txt").read_text(encoding="ascii")
        results = {k: float(v) for k, v in re.findall(r"^(\w+)\s*=\s*([-+.0-9e]+)", raw, re.M)}
        for t, key, suffix in [(rc.SHORT, "short", "s"), (rc.LONG, "long", "l")]:
            o = rc.Cell().run(t)
            self.assertAlmostEqual(o["endpoint"], results[key+"_v"], delta=1e-5)
            self.assertAlmostEqual(o["start"], results["charged"], delta=1e-5)
            self.assertAlmostEqual(o["after_reset"], results["reset_"+key], delta=1e-8)
            self.assertAlmostEqual(o["source"]*1e6, results["source_"+suffix+"_uj"], delta=1e-4)

    def test_parameter_box(self):
        box = rc.limits()
        self.assertGreater(box["short_V"][0], rc.THRESHOLD+.717)
        self.assertLess(box["long_V"][1], rc.THRESHOLD-.990)
        corners = ((2.7, 3.3), (673200, 686800), (9900, 10100), (9900, 10100),
                   (9e6, 11e6), (10e6, math.inf), (.9e-6, 1.11e-6), (.18, .22), (.18, .22))
        for params in itertools.product(*corners):
            cell = rc.Cell(*params)
            for t, key in [(.1, "short_V"), (2., "long_V")]:
                for delta, vstart in itertools.product([-.02, .02], repeat=2):
                    o = cell.run(t+delta, vstart)
                    self.assertGreaterEqual(o["endpoint"]-.100, box[key][0]-1e-12)
                    self.assertLessEqual(o["endpoint"]+.100, box[key][1]+1e-12)
                    self.assertGreaterEqual(o["source"]*1e6, box["source_uJ"][0]-1e-12)
                    self.assertLessEqual(o["source"]*1e6, box["source_uJ"][1]+1e-12)
                    self.assertLess(abs(o["after_reset"]), 1e-6)
                    self.assertLess(abs(o["balance"]), 1e-17)
                    self.assertGreaterEqual(min(o["losses"].values()), 0)

    def test_sequence_energy(self):
        # Carry actual residual voltage into the next simulated cycle.
        rng, residual, cell, ledger = random.Random(2026), 0., rc.Cell(), 0.
        for _ in range(500):
            t = rng.choice((.1, 2.))
            out = cell.run(t, residual)
            self.assertEqual(rc.guess(out["endpoint"]), t)
            residual = out["end"]
            ledger += out["source"] - sum(out["losses"].values())
        self.assertAlmostEqual(ledger, cell.c*residual**2/2, delta=1e-16)

    def test_decoder_and_parameters(self):
        self.assertEqual(rc.guess(1.30), .1)
        self.assertEqual(rc.guess(1.299), 2.)
        self.assertLess(rc.Cell(meter=1e6).tau, rc.Cell().tau)
        for arg in (math.nan, math.inf, -math.inf):
            with self.assertRaises(ValueError):
                rc.guess(arg)
        for arg in (0., -1., math.nan):
            with self.assertRaises(ValueError):
                rc.Cell(c=arg)


class IntakeTests(unittest.TestCase):
    def raw(self, change=None, energy=False):
        # Synthetic in-memory unit-test rows only. Never written to trials.csv.
        rows = io.StringIO()
        writer = csv.DictWriter(rows, fieldnames=rc.FIELDS)
        writer.writeheader()
        for i, t in enumerate([.1, 2.0]*100):
            row = dict(id=str(i), target_s=t, elapsed_s=t, supply_V=3.0,
                       charge_s=.2, reset_s=.2, endpoint_V=rc.Cell().run(t)["endpoint"])
            if energy:
                row.update(rc_J=.00001, coil_J=.056, other_J=.05)
            if i == 1 and change:
                row.update(change)
            writer.writerow(row)
        rows.seek(0)
        return rows

    def test_valid(self):
        report = rc.score(self.raw())
        self.assertTrue(report["screening_pass"])
        self.assertIsNone(report["mean_total_J"])
        self.assertAlmostEqual(rc.score(self.raw(energy=True))["mean_total_J"], .10601)

    def test_failures_retained(self):
        for change in (dict(endpoint_V=""), dict(endpoint_V="nan"), dict(endpoint_V=1.4),
                       dict(elapsed_s=.1), dict(supply_V=3.4), dict(charge_s=.25)):
            r = rc.score(self.raw(change))
            self.assertEqual(r["invalid_ids"], ["1"])
            self.assertEqual(r["trials"], 200)
            self.assertFalse(r["screening_pass"])

    def test_bad_input(self):
        for change in (dict(id=0), dict(target_s=1), dict(other_J=-1)):
            with self.assertRaises(ValueError):
                rc.score(self.raw(change, energy=True))
        with self.assertRaisesRegex(ValueError, "empty template"):
            rc.score(io.StringIO((HERE / "trials.csv").read_text(encoding="ascii")))


if __name__ == "__main__":
    unittest.main()
