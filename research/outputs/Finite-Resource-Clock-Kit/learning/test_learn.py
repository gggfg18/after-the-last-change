import json
from pathlib import Path
import unittest

import learn as a


class ReadoutTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        rows = a.load()
        cls.train, cls.test = rows[:a.SPLIT], rows[a.SPLIT:]
        cls.states = [r["state"] for r in cls.test]
        cls.rule = a.fit(cls.train)
        cls.pred = a.predict(cls.rule, cls.states)

    def test_split(self):
        self.assertEqual((self.train[-1]["trial_id"],self.test[0]["trial_id"]), ("2048","2049"))
        self.assertEqual(self.rule, {"A":"short","B":"short","C":"long"})
        self.assertEqual(a.fit([]), dict.fromkeys("ABC", "short"))
        self.assertEqual(a.hits(self.pred,[r["target"] for r in self.test]),1952)

    def test_no_metadata_inputs(self):
        # Delete all ancillary data before calibration. Replace every
        # non-state field on the held-out half, including both label columns.
        clean = [dict(state=r["state"], target=r["target"]) for r in self.train]
        poisoned = [dict(state=r["state"], target="wrong", prediction="wrong",
                         trial_id="wrong", elapsed_s="wrong", source="wrong")
                    for r in self.test]
        self.assertEqual(a.predict(a.fit(clean), [r["state"] for r in poisoned]), self.pred)

    def test_exact_coverage_bound(self):
        for k,j in ((1952,9367),(96,334)):
            self.assertTrue(a.safe_grid_point(k,2048,j))
            self.assertFalse(a.safe_grid_point(k,2048,j+1))
            self.assertEqual(a.lower_count(k,2048),j)
        self.assertEqual(a.lower_count(0,10),0)
        self.assertEqual(a.lower_count(10,10),6019)
        self.assertLessEqual(160*6019**10, 10000**10)
        self.assertGreater(160*6020**10, 10000**10)

    def test_same_margins(self):
        for overlap, matches in ((0,52),(486,1024),(950,1952),(998,2048)):
            y = a.align(self.pred, 998, overlap)
            self.assertEqual(y.count("long"),998)
            self.assertEqual(a.hits(self.pred,y),matches)
        with self.assertRaises(ValueError):
            a.align(self.pred,998,999)

    def test_direction_and_state_changes(self):
        r = a.report()
        self.assertEqual((r["swapped_validation_labels_correct"], r["swapped_both_labels_correct"]),
                         (96,1952))
        self.assertEqual(r["swapped_state_codes_correct"], {"AB":1952,"AC":276,"BC":870})
        self.assertEqual(r["forbidden_timestamp_only_correct"],2048)
        self.assertEqual(r["adversarial_changes_to_empirical_chance"],928)

    def test_published_numbers(self):
        reference = Path(__file__).with_name("results.json")
        self.assertEqual(a.report(),json.loads(reference.read_text(encoding="ascii")))


if __name__ == "__main__":
    unittest.main()
