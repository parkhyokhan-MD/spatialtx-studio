from __future__ import annotations

import hashlib
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd

from spatialtx_desktop.reliability.core import compute_axis_reliability
from spatialtx_desktop.reliability.dependence import (
    bh_adjust, compute_axis_dependence, direction_dependence_matrix, canonical_dependence_table,
)
from spatialtx_desktop.reliability.exports import (
    build_pair_summary, build_metric_qc_table, write_reliability_sidecars,
    _legacy_balance_bh_fdr_compatibility,
)
from spatialtx_desktop.reliability.models import ReliabilityConfig, ReliabilityResult
from spatialtx_desktop.reliability.support import metric_support, support_state


CFG = ReliabilityConfig(enabled=True, bootstrap_iterations=9, permutation_iterations=9)


def fixture(n, total=100, *, axis="axis", shift=0.):
    x = np.linspace(.2, 2., total)
    c, s = np.full(total, -1.), np.ones(total)
    c[:n] = x[:n] + shift
    s[:n] = x[:n][::-1] + .1
    return compute_axis_reliability(x, .2*x, CFG, axis=axis, activity_C=c, activity_S=s)


class P0SupportTests(unittest.TestCase):
    def check_case(self, n, total, status):
        pre, post = fixture(n, total), fixture(n, total, shift=1.)
        row = build_pair_summary("pair", pre, post, CFG).iloc[0]
        for name in ("A", "CA_strength"):
            with self.subTest(metric=name, n=n, total=total):
                self.assertEqual(row[f"delta_{name}_inference_qc_status"], status)
                self.assertEqual(row[f"pre_{name}_support_n"], n)
                self.assertEqual(row[f"pre_{name}_support_denominator_n"], total)
                self.assertEqual(row[f"pre_{name}_support_fraction"], n/total)
                self.assertEqual(row[f"delta_{name}_inference_eligible"], status == "PASS")
                for suffix in ("permutation_p_value", "bh_fdr", "bootstrap_ci_low", "bootstrap_ci_high"):
                    self.assertEqual(np.isfinite(row[f"delta_{name}_{suffix}"]), status == "PASS")
                self.assertEqual(np.isfinite(row[f"pre_{name}"]), n > 0)

    def test_two_spots_no_inference(self): self.check_case(2, 100, "FAIL")
    def test_twenty_nine_no_inference(self): self.check_case(29, 100, "FAIL")
    def test_thirty_at_least_eighty_percent(self): self.check_case(30, 37, "PASS")
    def test_exact_eighty_percent(self): self.check_case(32, 40, "PASS")
    def test_seventy_nine_percent(self): self.check_case(79, 100, "CAUTION")
    def test_fifty_percent(self): self.check_case(50, 100, "CAUTION")
    def test_forty_nine_percent(self): self.check_case(49, 100, "FAIL")
    def test_zero_spots(self): self.check_case(0, 100, "FAIL")

    def test_exact_count_fraction_boundary_helper(self):
        self.assertEqual(support_state(30, .80, CFG)[0], "PASS")

    def test_zero_activity_valid_for_strength_but_not_fraction(self):
        result = compute_axis_reliability(np.zeros(100), np.zeros(100), CFG)
        row = build_pair_summary("zero", result, result, CFG).iloc[0]
        self.assertEqual(row.pre_A, 0)
        self.assertEqual(row.pre_CA_strength, 0)
        self.assertTrue(row.delta_A_inference_eligible)
        self.assertTrue(row.delta_CA_strength_inference_eligible)
        self.assertFalse(row.direction_inference_eligible)
        self.assertFalse(row.ca_inference_eligible)
        self.assertTrue(np.isnan(row.delta_D_bh_fdr))
        self.assertTrue(np.isnan(row.delta_CA_fraction_bh_fdr))

    def test_masks_independent_with_nonfinite_strength(self):
        result = fixture(100)
        result.ca_strength[0] = np.nan
        row = build_pair_summary("different", result, result, CFG).iloc[0]
        self.assertEqual(row.pre_A_support_n, 100)
        self.assertEqual(row.pre_CA_strength_support_n, 99)
        self.assertTrue(row.delta_A_inference_eligible)
        self.assertFalse(row.delta_CA_strength_inference_eligible)
        self.assertIn("nonfinite_metric", row.delta_CA_strength_inference_qc_reason)

    def test_b_signed_support_is_independent_of_invalid_activity(self):
        result = fixture(0)
        row = build_pair_summary("B", result, result, CFG).iloc[0]
        self.assertTrue(row.delta_B_inference_eligible)
        self.assertFalse(row.delta_A_inference_eligible)
        self.assertTrue(np.isfinite(row.delta_B_permutation_p_value))

    def test_sparse_signed_balance_also_gated(self):
        result = fixture(100)
        result.balance_finite_input[2:] = False
        result.balance_B[2:] = np.nan
        row = build_pair_summary("B", result, result, CFG).iloc[0]
        self.assertFalse(row.delta_B_inference_eligible)
        self.assertTrue(np.isnan(row.delta_B_permutation_p_value))
        self.assertTrue(np.isnan(row.delta_B_bh_fdr))
        # Compatibility gate operates on original C/S, so ensure the actual
        # scientific constructor also gates all B aliases when source is sparse.
        result = compute_axis_reliability(np.r_[1., 2., np.full(98, np.nan)], np.ones(100), CFG)
        row = build_pair_summary("sparseB", result, result, CFG).iloc[0]
        self.assertTrue(np.isnan(row.delta_B_bh_fdr))
        self.assertTrue(np.isnan(row.delta_B_reliability_v3_bh_fdr))

    def test_resampling_not_called_for_unsupported_main_metrics(self):
        result = fixture(2)
        with patch("spatialtx_desktop.reliability.exports._legacy_balance_bh_fdr_compatibility", return_value=np.nan), \
             patch("spatialtx_desktop.reliability.exports._bootstrap_delta_ci", return_value=(0., 0.)) as ci, \
             patch("spatialtx_desktop.reliability.exports._label_permutation_p", return_value=.02) as p:
            row = build_pair_summary("sparse", result, result, CFG).iloc[0]
        self.assertEqual(ci.call_count, 1)
        self.assertEqual(p.call_count, 1)
        self.assertTrue(np.isnan(row.delta_A_bh_fdr))
        self.assertTrue(np.isnan(row.delta_CA_strength_bh_fdr))

    def test_bh_explicit_eligibility_excludes_finite_p(self):
        actual = bh_adjust([.01, .001, np.nan, .04, np.inf], [True, False, True, True, False])
        np.testing.assert_allclose(actual[[0, 3]], [.02, .04])
        self.assertTrue(np.isnan(actual[[1, 2, 4]]).all())
        with self.assertRaises(ValueError): bh_adjust([.1], [True, False])

    def test_legacy_compatibility_cannot_use_low_fraction_companions(self):
        # Signed C/S finite everywhere; only 30% nonnegative. Previously this
        # absolute-count-only branch admitted Activity and CA companion p's.
        result = compute_axis_reliability(np.r_[np.linspace(1, 2, 30), -np.ones(70)], np.ones(100), CFG)
        with patch("spatialtx_desktop.reliability.exports._label_permutation_p", return_value=.03) as p:
            adjusted = _legacy_balance_bh_fdr_compatibility("legacy", result, result, CFG)
        self.assertEqual(p.call_count, 1)
        self.assertEqual(adjusted, .03)

    def test_direction_and_fraction_low_defined_support_retained(self):
        for n in (0, 2, 29, 49, 50, 79):
            with self.subTest(n=n):
                result = compute_axis_reliability(np.r_[np.ones(n), np.zeros(100-n)], np.zeros(100), CFG)
                row = build_pair_summary("D", result, result, CFG).iloc[0]
                self.assertFalse(row.direction_inference_eligible)
                self.assertFalse(row.ca_inference_eligible)
                self.assertTrue(np.isnan(row.delta_D_permutation_p_value))
                self.assertTrue(np.isnan(row.delta_CA_fraction_bh_fdr))

    def test_axis_activity_low_fraction_has_no_p(self):
        table = compute_axis_dependence({"a": fixture(30, axis="a"), "b": fixture(100, axis="b")}, CFG)
        row = table.loc[table.dependence_type.eq("activity_dependence")].iloc[0]
        self.assertFalse(row.metric_inference_eligible)
        self.assertTrue(np.isfinite(row.pearson_correlation))
        self.assertTrue(np.isnan(row.permutation_p_value))
        self.assertTrue(np.isnan(row.bh_fdr))

    def test_common_support_is_required_in_axis_path(self):
        a, b = fixture(80, axis="a"), fixture(80, axis="b")
        for attr in ("valid_input", "activity_A", "direction_D", "direction_defined"):
            getattr(b, attr)[:] = np.roll(getattr(b, attr), 20)
        table = compute_axis_dependence({"a": a, "b": b}, CFG)
        row = table.loc[table.dependence_type.eq("activity_dependence")].iloc[0]
        self.assertEqual(row.valid_spot_count, 60)
        self.assertFalse(row.metric_inference_eligible)
        self.assertIn("common", row.metric_inference_qc_reason)

    def test_metric_qc_export_has_actual_denominators(self):
        result = fixture(79)
        table = build_metric_qc_table("pair", result, result, CFG)
        self.assertTrue(table.A_support_denominator.eq("total_spot_count").all())
        self.assertTrue(table.CA_strength_support_n.eq(79).all())
        self.assertTrue(table.A_qc_status.eq("CAUTION").all())


def multi_table():
    tables = []
    x = np.linspace(.2, 2., 40)
    for pair in ("P1", "P2"):
        for role in ("Pre", "Post"):
            axes = {"a": compute_axis_reliability(x, x[::-1], CFG, axis="a"),
                    "b": compute_axis_reliability(x if role == "Pre" else x[::-1],
                                                   x[::-1] if role == "Pre" else x, CFG, axis="b"),
                    "c": compute_axis_reliability(x + (pair == "P2"), np.ones(40), CFG, axis="c")}
            tables.append(compute_axis_dependence(axes, CFG, sample_id="reused", pair_label=pair, sample_role=role))
    return pd.concat(tables, ignore_index=True)


class P0MatrixTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls): cls.table = multi_table()

    def test_two_pairs_preserved(self):
        matrix = direction_dependence_matrix(self.table, ["a", "b", "c"])
        self.assertEqual(set(matrix.index.get_level_values("pair_label")), {"P1", "P2"})
        self.assertEqual(matrix.shape, (12, 3))

    def test_pre_and_post_opposite_correlations_preserved(self):
        matrix = direction_dependence_matrix(self.table, ["a", "b", "c"])
        self.assertAlmostEqual(matrix.loc[("P1", "reused", "Pre", "direction_dependence", "a"), "b"], 1)
        self.assertAlmostEqual(matrix.loc[("P1", "reused", "Post", "direction_dependence", "a"), "b"], -1)

    def test_all_axis_pairs_and_analysis_types_remain(self):
        table = canonical_dependence_table(self.table)
        self.assertEqual(len(table), 60)
        self.assertEqual(table.groupby(["pair_label", "sample_role"]).size().tolist(), [15]*4)
        self.assertEqual(table.dependence_type.nunique(), 4)

    def test_repeated_export_is_deterministic_and_repairs_stale_matrix(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            snapshots = []
            for i in range(2):
                result = ReliabilityResult(axis_dependence_long=self.table.sample(frac=1, random_state=i),
                                           axis_dependence_matrix=pd.DataFrame([[999]], columns=["stale"]))
                write_reliability_sidecars(root, result, CFG)
                snapshots.append({p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in root.iterdir()})
            self.assertEqual(snapshots[0], snapshots[1])
            saved = pd.read_csv(root / "axis_dependence_matrix.csv")
            self.assertEqual(len(saved), 12)
            self.assertEqual(saved.sample_role.nunique(), 2)
            self.assertEqual(pd.read_csv(root / "axis_dependence_long.csv").shape[0], 60)
            self.assertEqual(json.loads((root / "reliability_qc.json").read_text())["axis_count"], 3)

    def test_order_and_axis_inventory_order_do_not_change_matrix(self):
        a = direction_dependence_matrix(self.table, ["a", "b", "c"])
        b = direction_dependence_matrix(self.table.iloc[::-1], ["c", "a", "b"])
        pd.testing.assert_frame_equal(a, b)

    def test_last_sample_cannot_replace_first(self):
        first = self.table.loc[self.table.pair_label.eq("P1") & self.table.sample_role.eq("Pre")]
        before = direction_dependence_matrix(first, ["a", "b", "c"])
        after = direction_dependence_matrix(self.table, ["a", "b", "c"])
        pd.testing.assert_frame_equal(before, after.loc[before.index])

    def test_duplicate_identity_fails_instead_of_overwrite(self):
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            direction_dependence_matrix(pd.concat([self.table, self.table.iloc[:1]]), ["a", "b", "c"])

    def test_reverse_symmetric_duplicate_is_rejected(self):
        reversed_row = self.table.iloc[:1].copy()
        reversed_row[["axis_i", "axis_j"]] = reversed_row[["axis_j", "axis_i"]].to_numpy()
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            direction_dependence_matrix(pd.concat([self.table, reversed_row]), ["a", "b", "c"])

    def test_missing_inventory_axis_is_not_dropped(self):
        matrix = direction_dependence_matrix(self.table, ["a"])
        self.assertEqual(list(matrix.columns), ["a", "b", "c"])

    def test_dataframe_index_is_not_result_identity(self):
        repeated_index = self.table.copy()
        repeated_index.index = np.zeros(len(repeated_index), dtype=int)
        pd.testing.assert_frame_equal(
            direction_dependence_matrix(self.table, ["a", "b", "c"]),
            direction_dependence_matrix(repeated_index, ["a", "b", "c"]),
        )


if __name__ == "__main__": unittest.main()
