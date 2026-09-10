from __future__ import annotations

import copy
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd
from pandas.testing import assert_frame_equal

from spatialtx_desktop.reliability.context_exports import (
    CONTEXT_COLUMNS, ContextDependenceExportError, DESCRIPTIVE_CAPTION,
    _low_qc, _placeholder_message, _qc_marker, write_context_dependence_sidecars,
)


def context_row(role="Pre", sample_id="slide_pre", value=0.9, left="B", right="H"):
    return {
        "pair_label": "pair_1", "sample_role": role, "sample_id": sample_id,
        "metric_i": left, "metric_j": right, "pearson_correlation": value,
        "spearman_correlation": value, "valid_spot_count": 100, "total_spot_count": 100,
        "valid_fraction": 1.0, "qc_status": "PASS", "qc_reason": "adequate_support",
        "support_eligible": True, "inference_eligible": False,
        "inference_reason": "descriptive_only", "permutation_p_value": np.nan,
        "bh_fdr": np.nan, "score_source_i": "legacy_signed_cs",
        "score_source_j": "existing_H_context",
    }


def twelve_sample_context_table():
    comparisons = [(metric, context) for metric in ("B", "A", "D") for context in ("H", "V")]
    comparisons.append(("H", "V"))
    rows = []
    for pair_index in range(6):
        for role_index, role in enumerate(("Pre", "Post")):
            sample_index = pair_index * 2 + role_index
            for comparison_index, (left, right) in enumerate(comparisons):
                value = (comparison_index - 3) / 4 * (-1 if role_index else 1)
                row = context_row(role, f"GSM945268{sample_index}_sample_{30 + pair_index}_{role.lower()}",
                                  value=value, left=left, right=right)
                row.update(pair_label=f"pair_{pair_index + 1}",
                           spearman_correlation=value * 0.9,
                           score_scale_i="sample_mean_gene_zscore" if left == "B" else "nonnegative_log1p",
                           score_scale_j="existing_context_score")
                if left == "D" and pair_index == 0:
                    row.update(support_eligible=False, qc_status="CAUTION", qc_reason="low_defined_fraction",
                               valid_fraction=0.5, valid_spot_count=50)
                if left == "H" and pair_index == 5:
                    row.update(pearson_correlation=np.nan, spearman_correlation=np.nan,
                               support_eligible=False, qc_status="FAIL", qc_reason="constant_score")
                rows.append(row)
    return pd.DataFrame(rows)


class ContextExportTests(unittest.TestCase):
    def test_opposite_pre_post_correlations_preserve_sample_keys(self):
        data = pd.DataFrame([context_row(), context_row("Post", "slide_post", -0.9)])
        original = data.copy(deep=True)
        status = {"status": "available", "details": {"reason": "observational"}}
        original_status = copy.deepcopy(status)
        with tempfile.TemporaryDirectory() as directory:
            files = write_context_dependence_sidecars(directory, data, status)
            self.assertEqual(len(files), 4)
            self.assertTrue(all(path.is_file() for path in files))
            matrix = pd.read_csv(Path(directory) / "context_dependence_matrix.csv")
            bh = matrix.loc[matrix.row_metric.eq("B") & matrix.column_metric.eq("H")]
            self.assertEqual(bh.sample_id.tolist(), ["slide_pre", "slide_post"])
            self.assertEqual(bh.pearson_correlation.tolist(), [0.9, -0.9])
            self.assertEqual(bh.spearman_correlation.tolist(), [0.9, -0.9])
            self.assertEqual(len(matrix), 50)
            self.assertEqual(set(pd.read_csv(files[0]).sample_role), {"Pre", "Post"})
            self.assertTrue(files[3].read_bytes().startswith(b"\x89PNG\r\n\x1a\n"))
        assert_frame_equal(data, original)
        self.assertEqual(status, original_status)

    def test_unmeasured_and_undefined_remain_missing_while_zero_stays_zero(self):
        data = pd.DataFrame([
            context_row(value=0.0), context_row(value=np.nan, left="D", right="V"),
        ])
        with tempfile.TemporaryDirectory() as directory:
            with patch("spatialtx_desktop.reliability.context_exports._plot_heatmap"):
                files = write_context_dependence_sidecars(directory, data, {"status": "available"})
            matrix = pd.read_csv(files[1]).set_index(["row_metric", "column_metric"])
            self.assertEqual(matrix.loc[("B", "H"), "pearson_correlation"], 0.0)
            self.assertEqual(matrix.loc[("H", "B"), "spearman_correlation"], 0.0)
            self.assertTrue(pd.isna(matrix.loc[("D", "V"), "pearson_correlation"]))
            self.assertTrue(matrix.loc[("D", "V"), "measured"])
            self.assertFalse(matrix.loc[("B", "A"), "measured"])
            for metric in ("B", "A", "D", "H", "V"):
                self.assertTrue(pd.isna(matrix.loc[(metric, metric), "pearson_correlation"]))
                self.assertFalse(matrix.loc[(metric, metric), "measured"])

    def test_empty_status_is_explicit_with_headers_and_placeholder(self):
        status = {"status": "disabled", "reason": "H/V context axes not enabled.", "optional": np.nan}
        with tempfile.TemporaryDirectory() as directory:
            files = write_context_dependence_sidecars(directory, pd.DataFrame(), status)
            self.assertEqual(list(pd.read_csv(files[0]).columns), CONTEXT_COLUMNS)
            self.assertTrue(pd.read_csv(files[1]).empty)
            qc = json.loads(files[2].read_text(encoding="utf-8"))
            self.assertEqual(qc["status"], "disabled")
            self.assertEqual(qc["sample_count"], 0)
            self.assertIsNone(qc["optional"])
            self.assertIn("H/V context axes not enabled", _placeholder_message(qc))
            self.assertGreater(files[3].stat().st_size, 1000)

    def test_low_support_is_visually_marked_without_hiding_descriptive_value(self):
        row = context_row(value=0.6)
        row.update(support_eligible=False, qc_status="FAIL", valid_spot_count=5)
        self.assertTrue(_low_qc(row))
        self.assertFalse(_low_qc(context_row()))
        with tempfile.TemporaryDirectory() as directory:
            with patch("spatialtx_desktop.reliability.context_exports._plot_heatmap") as plot:
                files = write_context_dependence_sidecars(directory, pd.DataFrame([row]), {})
            plotted = plot.call_args.args[0]
            measured = plotted.loc[plotted.measured]
            self.assertTrue((measured.pearson_correlation == 0.6).all())
            self.assertTrue((measured.qc_status == "FAIL").all())
            self.assertTrue((~measured.support_eligible).all())
            exported = pd.read_csv(files[0]).iloc[0]
            self.assertTrue(pd.isna(exported.permutation_p_value))
            self.assertTrue(pd.isna(exported.bh_fdr))

    def test_duplicate_same_sample_comparison_is_not_silently_overwritten(self):
        data = pd.DataFrame([context_row(), context_row(value=-0.9)])
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaisesRegex(ValueError, "Duplicate context comparison"):
                write_context_dependence_sidecars(directory, data, {})

    def test_heatmap_failure_preserves_csvs_and_failure_qc_not_partial_png(self):
        data = pd.DataFrame([context_row()])
        original = data.copy(deep=True)
        status = {"status": "completed", "calculation_errors": [], "export_errors": []}
        original_status = copy.deepcopy(status)

        def fail_after_partial_save(_matrix, _status, output):
            output.write_bytes(b"partial PNG")
            raise RuntimeError("simulated renderer failure")

        with tempfile.TemporaryDirectory() as directory:
            with patch("spatialtx_desktop.reliability.context_exports._plot_heatmap",
                       side_effect=fail_after_partial_save):
                with self.assertRaises(ContextDependenceExportError) as caught:
                    write_context_dependence_sidecars(directory, data, status)
            error = caught.exception
            self.assertEqual(len(error.available_files), 3)
            self.assertTrue(all(path.is_file() for path in error.available_files))
            self.assertEqual(len(pd.read_csv(error.available_files[0])), 1)
            self.assertEqual(len(pd.read_csv(error.available_files[1])), 25)
            qc = json.loads(error.available_files[2].read_text(encoding="utf-8"))
            self.assertEqual(qc["status"], "export_error")
            self.assertEqual(qc["calculation_status"], "completed")
            self.assertEqual(qc["export_errors"][0]["stage"], "context_dependence_heatmap")
            self.assertIn("simulated renderer failure", qc["calculation_errors"][0]["error"])
            self.assertEqual(qc, error.status)
            self.assertEqual(qc["output_files"], [path.name for path in error.available_files])
            self.assertTrue((Path(directory) / "context_dependence_heatmap.png").is_file())
            self.assertNotIn("context_dependence_heatmap.png", qc["output_files"])
        assert_frame_equal(data, original)
        self.assertEqual(status, original_status)

    def test_high_dependence_marker_is_distinct_from_low_support_and_significance(self):
        high = context_row()
        high["qc_status"] = "warning_high_dependence"
        self.assertEqual(_qc_marker(high), "*")
        self.assertFalse(_low_qc(high))
        high["support_eligible"] = False
        self.assertEqual(_qc_marker(high), "\u2020*")
        self.assertIn("not significance", DESCRIPTIVE_CAPTION)
        self.assertEqual(_qc_marker(context_row()), "")

    def test_twelve_samples_preserve_all_seven_comparisons_and_score_provenance(self):
        data = twelve_sample_context_table()
        with tempfile.TemporaryDirectory() as directory:
            files = write_context_dependence_sidecars(directory, data, {"status": "available"})
            exported = pd.read_csv(files[0])
            matrix = pd.read_csv(files[1])
            qc = json.loads(files[2].read_text(encoding="utf-8"))
            self.assertEqual(len(exported), 84)
            self.assertEqual(len(matrix), 300)
            self.assertEqual(qc["sample_count"], 12)
            self.assertEqual(exported.score_scale_i.tolist(), data.score_scale_i.tolist())
            self.assertEqual(exported.score_scale_j.tolist(), data.score_scale_j.tolist())
            self.assertTrue(exported.permutation_p_value.isna().all())
            self.assertTrue(exported.bh_fdr.isna().all())
            for sample_key, sample in matrix.groupby(["pair_label", "sample_role", "sample_id"]):
                self.assertEqual(len(sample), 25, sample_key)
                self.assertEqual(sample.measured.sum(), 14, sample_key)
            self.assertGreater(files[3].stat().st_size, 10000)

    def test_pair_label_is_part_of_identity_even_when_sample_ids_are_reused(self):
        first = context_row(value=0.8)
        second = context_row(value=-0.6)
        second["pair_label"] = "pair_2"
        with tempfile.TemporaryDirectory() as directory:
            with patch("spatialtx_desktop.reliability.context_exports._plot_heatmap"):
                files = write_context_dependence_sidecars(directory, pd.DataFrame([first, second]), {})
            matrix = pd.read_csv(files[1])
            bh = matrix.loc[matrix.row_metric.eq("B") & matrix.column_metric.eq("H")]
            self.assertEqual(bh.pair_label.tolist(), ["pair_1", "pair_2"])
            self.assertEqual(bh.pearson_correlation.tolist(), [0.8, -0.6])


if __name__ == "__main__":
    unittest.main()
