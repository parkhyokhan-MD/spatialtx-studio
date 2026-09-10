from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd

from spatialtx_desktop.comparative.models import ComparativeConfig
from spatialtx_desktop.comparative import multi_pair
from spatialtx_desktop.comparative.multi_pair import PairSpec, run_multi_pair_analysis
from spatialtx_desktop.reliability.models import ReliabilityConfig
from tests.comparative_fixtures import C_GENES, S_GENES, write_comparative_h5ad


def config(**changes):
    values = dict(mode="pairwise", reference="Pre", target="Post", c_genes=C_GENES,
                  s_genes=S_GENES, enable_h_expr=True, enable_v_expr=True,
                  h_genes=["CA9", "VEGFA"], v_genes=["PECAM1", "VWF"],
                  context_smoothing="none", bootstrap_iterations=100, use_cache=False)
    values.update(changes)
    return ComparativeConfig(**values)


def reliability(**changes):
    values = dict(enabled=True, bootstrap_iterations=10, permutation_iterations=10)
    values.update(changes)
    return ReliabilityConfig(**values)


class ContextDependenceIntegrationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temporary = tempfile.TemporaryDirectory()
        cls.root = Path(cls.temporary.name)
        cls.pairs = [PairSpec(
            f"pair_{i}",
            write_comparative_h5ad(cls.root / f"pre_{i}.h5ad", seed=40 + i),
            write_comparative_h5ad(cls.root / f"post_{i}.h5ad", pattern="diffuse", seed=50 + i),
        ) for i in range(2)]
        cls.captured = []
        original = multi_pair._sample_context_dependence

        def capture(pair, role, axis, fields, metrics, analysis_config, qc_config):
            cls.captured.append((pair.label, role, axis, fields))
            return original(pair, role, axis, fields, metrics, analysis_config, qc_config)

        with patch.object(multi_pair, "_sample_context_dependence", side_effect=capture):
            cls.result = run_multi_pair_analysis(cls.pairs, config(), cls.root,
                                                run_tag="enabled", reliability_config=reliability())

    @classmethod
    def tearDownClass(cls):
        cls.temporary.cleanup()

    def test_all_samples_and_sources_reach_exports_without_pooling(self):
        table = self.result.context_dependence_long
        self.assertEqual(len(table), 28)
        self.assertEqual(table.groupby(["pair_label", "sample_role"]).size().tolist(), [7] * 4)
        self.assertTrue(table["permutation_p_value"].isna().all())
        self.assertTrue(table["bh_fdr"].isna().all())
        self.assertFalse(table["inference_eligible"].any())
        self.assertTrue(table["total_spot_count"].eq(36).all())
        self.assertTrue(table.loc[table.metric_i.eq("D"), "score_scale_i"].eq("dimensionless_direction").all())
        for label, role, axis, fields in self.captured:
            row = table.loc[table.pair_label.eq(label) & table.sample_role.eq(role)
                            & table.metric_i.eq("A") & table.metric_j.eq("H")].iloc[0]
            mask = axis.valid_input & np.isfinite(axis.activity_A) & np.isfinite(fields["H_expr_raw"])
            expected = np.corrcoef(axis.activity_A[mask], fields["H_expr_raw"][mask])[0, 1]
            self.assertAlmostEqual(row.pearson_correlation, expected, places=12)
            self.assertIn("raw_existing_noncentered_unsmoothed", row.score_source_j)
        matrix = pd.read_csv(self.result.run_dir / "context_dependence_matrix.csv")
        self.assertEqual(len(matrix), 100)
        self.assertEqual(matrix.groupby(["pair_label", "sample_role"]).size().tolist(), [25] * 4)
        disk = pd.read_csv(self.result.run_dir / "context_dependence_long.csv")
        self.assertEqual(list(disk.columns), list(table.columns))
        self.assertEqual(len(disk), 28)
        self.assertIn(self.result.run_dir / "context_dependence_heatmap.png", self.result.figures)
        meta = json.loads((self.result.run_dir / "run_metadata.json").read_text(encoding="utf-8"))
        self.assertIn("environment", meta)
        self.assertEqual(meta["context_dependence"]["row_count"], 28)
        self.assertFalse(meta["context_dependence"]["inference_eligible"])

    def test_feature_disabled_is_additive_and_preserves_all_legacy_pair_values(self):
        baseline = run_multi_pair_analysis(self.pairs, config(), self.root, run_tag="disabled")
        pd.testing.assert_frame_equal(baseline.pair_results, self.result.pair_results)
        self.assertTrue(baseline.context_dependence_long.empty)
        self.assertEqual(baseline.context_dependence_qc["status"], "disabled")
        self.assertFalse((baseline.run_dir / "context_dependence_long.csv").exists())
        meta = json.loads((baseline.run_dir / "run_metadata.json").read_text(encoding="utf-8"))
        self.assertNotIn("context_dependence", meta)

    def test_context_failure_is_visible_without_falsifying_legacy_pair_status(self):
        with patch.object(multi_pair, "_sample_context_dependence", side_effect=ValueError("injected alignment error")):
            result = run_multi_pair_analysis(self.pairs[:1], config(), self.root,
                                            run_tag="error", reliability_config=reliability())
        self.assertEqual(result.pair_results.iloc[0]["status"], "PASS")
        self.assertEqual(result.context_dependence_qc["status"], "calculation_error")
        self.assertEqual(len(result.context_dependence_qc["calculation_errors"]), 2)
        self.assertIn("calculation_error", result.summary_text)
        self.assertTrue((result.run_dir / "context_dependence_heatmap.png").is_file())

    def test_no_context_requested_has_explanatory_schema_empty_output(self):
        result = run_multi_pair_analysis(self.pairs[:1], config(enable_h_expr=False, enable_v_expr=False),
                                        self.root, run_tag="no_context", reliability_config=reliability())
        self.assertEqual(result.context_dependence_qc["status"], "not_requested")
        self.assertTrue(result.context_dependence_long.empty)
        self.assertTrue(pd.read_csv(result.run_dir / "context_dependence_long.csv").empty)

    def test_plot_failure_keeps_legacy_results_and_completed_context_tables(self):
        with patch("spatialtx_desktop.reliability.context_exports._plot_heatmap", side_effect=OSError("plot unavailable")):
            result = run_multi_pair_analysis(self.pairs[:1], config(), self.root,
                                            run_tag="plot_error", reliability_config=reliability())
        self.assertEqual(result.context_dependence_qc["status"], "export_error")
        self.assertEqual(result.pair_results.iloc[0]["status"], "PASS")
        self.assertEqual(len(result.context_dependence_long), 14)
        self.assertTrue((result.run_dir / "pair_results.csv").is_file())
        meta = json.loads((result.run_dir / "run_metadata.json").read_text(encoding="utf-8"))
        self.assertEqual(meta["context_dependence"]["status"], "export_error")
        self.assertTrue((result.run_dir / "context_dependence_long.csv").is_file())
        self.assertNotIn(result.run_dir / "context_dependence_heatmap.png", result.figures)

    def test_missing_requested_context_is_not_a_zero_correlation(self):
        result = run_multi_pair_analysis(self.pairs[:1], config(h_genes=["MISSING_H"]), self.root,
                                        run_tag="missing_context", reliability_config=reliability())
        table = result.context_dependence_long
        missing = table.loc[table.metric_i.eq("H") | table.metric_j.eq("H")]
        self.assertEqual(len(missing), 8)
        self.assertTrue(missing.pearson_correlation.isna().all())
        self.assertFalse(missing.support_eligible.any())
        self.assertTrue(missing.qc_status.eq("source_unavailable").all())
        self.assertEqual(len(table), 14)


if __name__ == "__main__":
    unittest.main()
