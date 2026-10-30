import unittest
import numpy as np
import pandas as pd
from spatialtx_desktop.reliability.core import compute_axis_reliability
from spatialtx_desktop.reliability.detection import program_detection, detection_display
from spatialtx_desktop.reliability.exports import build_pair_summary


class DetectionTests(unittest.TestCase):
    def test_invalid_and_zero_denominators(self):
        r = compute_axis_reliability([0]*5,[0]*5,
            activity_C=[0,1,0,-1,np.nan], activity_S=[1,0,0,1,1])
        before = r.direction_D.copy()
        d = program_detection(r)
        self.assertEqual(d['detection_valid_n'],3)
        self.assertEqual(d['detection_invalid_n'],2)
        self.assertAlmostEqual(d['C_zero_fraction'],2/3)
        self.assertAlmostEqual(d['S_zero_fraction'],2/3)
        self.assertAlmostEqual(d['both_zero_fraction'],1/3)
        np.testing.assert_array_equal(r.direction_D,before)

    def test_unavailable_not_zero(self):
        r = compute_axis_reliability([np.nan],[np.nan])
        self.assertTrue(np.isnan(program_detection(r)['C_zero_fraction']))
        old = detection_display(pd.DataFrame([{'pair_label':'old'}]))
        self.assertEqual(old.iloc[0]['C_zero'],'N/A')
        self.assertIn('Unavailable',old.iloc[0]['guidance'])

    def test_pair_export_and_guidance(self):
        r = compute_axis_reliability([0]*40,[0]*40,
            activity_C=[0]*40,activity_S=[1]*40)
        table = build_pair_summary('pair',r,r)
        self.assertEqual(table.iloc[0]['pre_C_zero_fraction'],1)
        display = detection_display(table)
        self.assertEqual(len(display),2)
        self.assertEqual(display.iloc[0]['C_zero'],'100.0%')
        self.assertIn('robustness has not been tested',display.iloc[0]['guidance'])

    def test_empty(self):
        self.assertTrue(detection_display(pd.DataFrame()).empty)
