import unittest
from dataclasses import replace

import numpy as np
import pandas as pd

from spatialtx_desktop.reliability.core import compute_axis_reliability
from spatialtx_desktop.reliability.context_dependence import (
    CONTEXT_DEPENDENCE_COLUMNS,
    compute_context_dependence,
)
from spatialtx_desktop.reliability.models import ReliabilityConfig


class ContextDependenceTests(unittest.TestCase):
    def setUp(self):
        self.cfg = ReliabilityConfig(enabled=True)
        rng = np.random.default_rng(65)
        self.c = rng.uniform(0.1, 5, 100)
        self.s = rng.uniform(0.1, 5, 100)
        self.axis = compute_axis_reliability(self.c, self.s, self.cfg)
        self.h = rng.normal(size=100)
        self.v = rng.normal(size=100)

    def compute(self, contexts, **kwargs):
        return compute_context_dependence(
            kwargs.pop("axis", self.axis), contexts, kwargs.pop("config", self.cfg),
            pair_label="pair_1", sample_role="Pre", **kwargs,
        )

    def test_both_contexts_seven_expected_combinations_and_no_inference(self):
        result = self.compute({"H": self.h, "V": self.v})
        self.assertEqual(set(zip(result.metric_i, result.metric_j)), {
            ("B", "H"), ("B", "V"), ("A", "H"), ("A", "V"),
            ("D", "H"), ("D", "V"), ("H", "V"),
        })
        self.assertTrue(result.support_eligible.all())
        self.assertFalse(result.inference_eligible.any())
        self.assertTrue(result.inference_reason.eq("spatial_null_not_calibrated").all())
        self.assertTrue(result[["permutation_p_value", "bh_fdr"]].isna().all().all())
        self.assertTrue(result.sample_id.eq("pair_1:Pre").all())

    def test_one_context_has_three_comparisons(self):
        for context in ("H", "V"):
            result = self.compute({context: self.h})
            self.assertEqual(len(result), 3)
            self.assertTrue(result.metric_j.eq(context).all())

    def test_disabled_contexts_and_disabled_audit_are_schema_empty(self):
        for result in (
            self.compute({}),
            self.compute({"H": self.h}, config=replace(self.cfg, dependence_qc=False)),
        ):
            self.assertTrue(result.empty)
            self.assertEqual(list(result.columns), CONTEXT_DEPENDENCE_COLUMNS)

    def test_unavailable_context_is_explicit_and_does_not_disable_other_context(self):
        result = self.compute({"H": None, "V": self.v})
        unavailable = result[result.metric_j.eq("H") | result.metric_i.eq("H")]
        self.assertEqual(len(unavailable), 4)
        self.assertTrue(unavailable.pearson_correlation.isna().all())
        self.assertFalse(unavailable.support_eligible.any())
        self.assertTrue(unavailable.qc_status.eq("source_unavailable").all())
        self.assertTrue(result.loc[result.metric_j.eq("V") & result.metric_i.ne("H"),
                                   "support_eligible"].all())

    def test_mismatch_nonvector_and_unknown_context_fail_explicitly(self):
        for contexts in ({"H": self.h[:-1]}, {"H": self.h[:, None]}, {"Z": self.h}):
            with self.assertRaises(ValueError):
                self.compute(contexts)
        with self.assertRaises(ValueError):
            self.compute({"H": self.h}, axis=replace(self.axis, direction_defined=np.ones(99)))

    def test_constant_scores_have_no_correlation_or_inference(self):
        result = self.compute({"H": np.ones(100)})
        self.assertTrue(result.pearson_correlation.isna().all())
        self.assertTrue(result.spearman_correlation.isna().all())
        self.assertFalse(result.support_eligible.any())
        self.assertTrue(result.qc_reason.str.contains("constant").all())

    def test_partial_common_support_fails_even_when_each_source_passes(self):
        h, v = self.h.copy(), self.v.copy()
        h[:15], v[15:30] = np.nan, np.nan
        row = self.compute({"H": h, "V": v}).iloc[-1]
        self.assertEqual(row.valid_spot_count, 70)
        self.assertEqual(row.valid_fraction, 0.7)
        self.assertEqual(row.source_valid_fraction_i, 0.85)
        self.assertEqual(row.source_valid_fraction_j, 0.85)
        self.assertFalse(row.support_eligible)
        self.assertIn("common_low_valid_fraction", row.qc_reason)
        self.assertTrue(np.isfinite(row.pearson_correlation))

    def test_high_correlation_is_warning_without_mutation_or_permutation(self):
        h = self.axis.balance_B.copy()
        originals = {name: value.copy() for name, value in vars(self.axis).items()
                     if isinstance(value, np.ndarray)}
        before = h.copy()
        first = self.compute({"H": h})
        second = self.compute({"H": h}, config=replace(self.cfg, seed=777))
        row = first[first.metric_i.eq("B")].iloc[0]
        self.assertAlmostEqual(row.pearson_correlation, 1)
        self.assertEqual(row.qc_status, "warning_high_dependence")
        self.assertTrue(row.support_eligible)
        pd.testing.assert_frame_equal(first, second)
        np.testing.assert_array_equal(h, before)
        for name, value in originals.items():
            np.testing.assert_array_equal(getattr(self.axis, name), value)

    def test_source_qc_failure_preserves_descriptive_value_without_support(self):
        result = self.compute({"H": self.h}, context_statuses={"H": "low_gene_coverage"},
                              source_metadata={"sample_id": "pre.h5ad", "H": {
                                  "score_source": "existing_raw_H", "score_scale": "log1p"}})
        self.assertTrue(result.pearson_correlation.notna().all())
        self.assertFalse(result.support_eligible.any())
        self.assertTrue(result.qc_reason.str.contains("low_gene_coverage").all())
        self.assertTrue(result.score_source_j.eq("existing_raw_H").all())
        self.assertTrue(result.score_scale_j.eq("log1p").all())
        self.assertTrue(result.sample_id.eq("pre.h5ad").all())

    def test_upstream_metric_coverage_is_honored_independently(self):
        result = self.compute({"H": self.h, "V": self.v}, source_metadata={
            "B": {"status": "partial_gene_coverage"},
            "A": {"status": "low_gene_coverage"},
            "D": {"status": "low_gene_coverage"},
        })
        self.assertFalse(result.loc[result.metric_i.ne("H"), "support_eligible"].any())
        self.assertTrue(result.loc[result.metric_i.eq("H"), "support_eligible"].all())
        self.assertTrue(result.pearson_correlation.notna().all())

    def test_available_status_is_accepted_but_cannot_override_missing_array(self):
        result = self.compute({"H": self.h}, context_statuses={"H": "available"})
        self.assertTrue(result.support_eligible.all())
        missing = self.compute({"H": None}, context_statuses={"H": "available"})
        self.assertFalse(missing.support_eligible.any())
        self.assertTrue(missing.source_status_j.eq("unavailable").all())

    def test_direction_requires_valid_activity_and_defined_support(self):
        c, s = self.c.copy(), self.s.copy()
        c[:25], s[:25] = 0, 0
        axis = compute_axis_reliability(self.c, self.s, self.cfg, activity_C=c, activity_S=s)
        result = self.compute({"H": self.h}, axis=axis)
        self.assertTrue(result.loc[result.metric_i.eq("B"), "support_eligible"].all())
        self.assertTrue(result.loc[result.metric_i.eq("A"), "support_eligible"].all())
        row = result[result.metric_i.eq("D")].iloc[0]
        self.assertEqual(row.valid_spot_count, 75)
        self.assertFalse(row.support_eligible)
        self.assertIn("D_defined_fraction_below_pass_threshold", row.qc_reason)

    def test_activity_mask_does_not_reduce_legacy_balance_support(self):
        c = self.c.copy()
        c[:30] = -1
        axis = compute_axis_reliability(self.c, self.s, self.cfg, activity_C=c, activity_S=self.s)
        result = self.compute({"H": self.h}, axis=axis).set_index("metric_i")
        self.assertEqual(result.loc["B", "valid_spot_count"], 100)
        self.assertTrue(result.loc["B", "support_eligible"])
        self.assertEqual(result.loc["A", "valid_spot_count"], 70)
        self.assertFalse(result.loc["A", "support_eligible"])
        self.assertFalse(result.loc["D", "support_eligible"])

    def test_small_or_empty_samples_have_explicit_support_failure(self):
        for n in (0, 2, 10):
            axis = compute_axis_reliability(self.c[:n], self.s[:n], self.cfg)
            result = self.compute({"H": self.h[:n]}, axis=axis)
            self.assertEqual(len(result), 3)
            self.assertFalse(result.support_eligible.any())
            self.assertTrue(result.qc_reason.str.contains("insufficient_valid_spots").all())


if __name__ == "__main__":
    unittest.main()
