import tempfile
from pathlib import Path
import unittest

import anndata as ad
import numpy as np
from spatialtx_desktop import workflow as w
from spatialtx_desktop.tissue_review import review, export_review
from spatialtx_desktop.weighted_boundary import weighted_boundary


class WeightedBoundaryTests(unittest.TestCase):
    def test_hand_calculation_reversal_and_zeros(self):
        c = np.array([3., 0., 0., 3.])
        s = np.array([0., 1., 0., 0.])
        i = np.array([0, 1, 0, 0])
        j = np.array([1, 0, 2, 3])
        axes, delta, scores = weighted_boundary(c-1, s-1, c, s, i, j)
        self.assertAlmostEqual(delta[0], 2.)
        self.assertAlmostEqual(scores[0], 3.)
        self.assertAlmostEqual(scores[0], scores[1])
        self.assertTrue(np.isnan(scores[2]))
        self.assertEqual(scores[3], 0.)
        self.assertTrue(np.isnan(axes.direction_D[2]))

    def test_program_export_and_support(self):
        a = ad.AnnData(np.random.default_rng(5).integers(1, 55, (9, 12)))
        a.var_names = w.DEFAULT_C_GENES + w.DEFAULT_S_GENES
        a.obs["array_row"] = np.repeat(range(3), 3)
        a.obs["array_col"] = np.tile(range(3), 3)
        a.obsm["spatial"] = a.obs[["array_col","array_row"]].to_numpy(float)
        a.obs["in_tissue"] = [0]+[1]*8
        a.X[1, :] = 0
        a.X[2, :6] = 0
        _, base = w.score_adata(a, w.DEFAULT_C_GENES, w.DEFAULT_S_GENES)
        result = review(a, "square")
        spots, edges, meta, _ = result
        self.assertTrue(edges.W[~edges.eligible].isna().all())
        self.assertEqual(meta["W_defined"], edges.W.notna().sum())
        self.assertEqual(meta["W_defined"]+meta["W_unavailable"], edges.eligible.sum())
        self.assertTrue(np.isnan(spots.direction_D.iloc[1]))
        self.assertAlmostEqual(spots.direction_D.iloc[2], -1.)
        np.testing.assert_array_equal(spots.legacy_interface, base["interface"])
        self.assertAlmostEqual(spots.activity_A.iloc[3],
                               base["C_activity"][3]+base["S_activity"][3])
        with tempfile.TemporaryDirectory() as tmp:
            html = export_review(result, Path(tmp)/"review", "Test").read_text(encoding="utf8")
            self.assertIn("modes.W=", html)
            self.assertIn("Common support", html)
            self.assertIn("W", (Path(tmp)/"review"/"edges.csv").read_text().splitlines()[0].split(","))
