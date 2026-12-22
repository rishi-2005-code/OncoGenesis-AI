import unittest
from oncogenesis.calibration import reliability_bins

class CalibrationTests(unittest.TestCase):
    def test_endpoints(self):
        r=reliability_bins([0,1],[0,1],3)
        self.assertEqual([b["count"] for b in r["bins"]],[1,0,1])
        self.assertIsNone(r["bins"][1]["observed_fraction"])
        self.assertEqual(r["ece"],0)
    def test_error(self):
        self.assertAlmostEqual(reliability_bins([0,1],[.25,.75],2)["ece"],.25)
    def test_nan(self):
        with self.assertRaises(ValueError):
            reliability_bins([1],[float("nan")])
