"""Optional browser regression tests. Run python -B test_web.py.
Requires Playwright for Python and its Chromium browser. The HTML itself is standalone.
"""
import csv
import math
from pathlib import Path
import sys
import unittest

try:
    from playwright.sync_api import sync_playwright
except ImportError:
    sync_playwright = None

HERE = Path(__file__).resolve().parent
THEORY = HERE.parent / "theory"


@unittest.skipIf(sync_playwright is None, "Playwright not installed")
class OfflineCalculator(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.pw = sync_playwright().start()
        cls.browser = cls.pw.chromium.launch()
        cls.tab = cls.browser.new_page(offline=True)
        cls.errors = []
        cls.tab.on("pageerror", lambda e: cls.errors.append(str(e)))
        cls.tab.on("request", lambda req: cls.errors.append(req.url)
                   if req.url.startswith(("https:", "http:")) else None)

    @classmethod
    def tearDownClass(cls):
        cls.browser.close()
        cls.pw.stop()

    def setUp(self):
        self.tab.set_viewport_size({"width": 1280, "height": 900})
        self.tab.goto((HERE / "index.html").as_uri())

    def tearDown(self):
        self.assertEqual(self.errors, [])

    def text(self, name):
        return self.tab.locator("#"+name).inner_text()

    def test_presets_and_scale(self):
        for i, count in enumerate(("3", "793", "72,626")):
            self.tab.locator("[data-r]").nth(i).click()
            self.assertEqual(self.text("count"), count)
        energy = self.text("energy")
        self.tab.locator("#s").fill("1000")
        self.assertEqual(self.text("duration"), "1010 秒")
        self.assertEqual(self.text("count"), "72,626")
        self.assertEqual(self.text("energy"), energy)
        self.tab.locator("#reset").click()
        self.assertEqual(self.text("count"), "3")
        self.assertEqual(self.text("duration"), "2 秒")

    def test_age(self):
        self.assertIn('0.28815348',self.text('age'))
        for n in (2,3,17,793,72626,400000):
            for p in (.51,.91,.999):
                value=self.tab.evaluate('([n,p])=>ceiling(n,1+1/horizon(n,p,1))',[n,p])
                self.assertAlmostEqual(value,p,delta=1e-10)
        self.tab.locator('#s').fill('')
        self.assertEqual(self.text('age'),'—')

    def test_controls(self):
        self.tab.locator("#ratio").press("Home")
        self.assertEqual(self.text("count"), "72,626")
        self.tab.locator("#ratio").press("End")
        self.assertEqual(self.tab.locator("#r").input_value(), "100")
        self.tab.locator("#accuracy").press("Home")
        self.assertEqual(self.text("count"), "2")
        self.assertEqual(self.text("prev"), "50%")
        self.tab.locator("#accuracy").press("End")
        self.assertEqual(self.tab.locator("#p").input_value(), "99.9")
        for field, v in (("r", "1.0099"), ("s", ""), ("p", "99.92")):
            self.tab.locator("#"+field).fill(v)
            self.assertTrue(self.text("warn"))
            self.assertEqual(self.text("count"), "—")
            self.assertFalse(self.tab.is_visible("#plot"))
            self.tab.locator("#reset").click()
            self.assertTrue(self.tab.is_visible("#plot"))

    def test_near_ceiling(self):
        self.tab.locator("#p").fill("90.57124609267")
        self.assertIn("区间", self.text("count"))
        self.assertFalse(self.tab.is_visible("#plot"))
        for value, want in [("90.57124", "2"), ("90.57125", "3")]:
            self.tab.locator("#p").fill(value)
            self.assertEqual(self.text("count"), want)
            self.assertTrue(self.tab.is_visible("#plot"))

    @unittest.skipUnless((THEORY/"verified.csv").is_file(), "optional theory fixtures missing")
    def test_verified_cases(self):
        with (THEORY/"verified.csv").open(encoding="utf-8-sig", newline="") as f:
            rows = list(csv.DictReader(f))
        self.assertGreaterEqual(len(rows), 11)
        for row in rows:
            r, p = float(row["long_to_short"]), float(row["target"])
            got = self.tab.evaluate("([r,p])=>minimum(r,p)", [r,p])
            self.assertFalse(got["near"])
            self.assertEqual(got["n"], int(row["min_states"]))
            self.assertAlmostEqual(got["prev"], float(row["preceding_supremum_rounded"]), delta=3e-12)
            self.assertAlmostEqual(got["next"], float(row["new_supremum_rounded"]), delta=3e-12)

    @unittest.skipUnless((THEORY/"frontier.py").is_file(), "optional theory reference missing")
    def test_energy_and_states(self):
        sys.path.insert(0, str(THEORY))
        try:
            from frontier import common_bounds, min_states
        finally:
            sys.path.pop(0)
        for r in (1.01, 1.0123, 1.1, 1.29, 1.5, 3.4, 20, 100):
            for p in (.51, .67, .9, .95, .985, .999):
                energy, result = self.tab.evaluate("([r,p])=>[budget(r,p),minimum(r,p)]", [r,p])
                reference = common_bounds(1,r,2*p-1)["lower_B_any_n"]
                self.assertTrue(math.isclose(energy,reference,rel_tol=1e-10))
                try:
                    n = min_states(1,r,p)
                except ArithmeticError:
                    self.assertTrue(result["near"])
                else:
                    self.assertEqual(result["n"], n)

    def test_mobile_and_desktop(self):
        for width in (320, 390, 761, 1024, 1366):
            self.tab.set_viewport_size({"width":width, "height":800})
            self.tab.locator("[data-r]").last.click()
            self.tab.locator("summary").click()
            self.assertTrue(self.tab.evaluate("document.documentElement.scrollWidth<=innerWidth"))
            self.assertGreater(self.tab.locator("#plot").bounding_box()["width"], 200)
            self.assertIn("72,626", self.tab.locator("#plot").text_content())


if __name__ == "__main__":
    unittest.main(verbosity=2)

