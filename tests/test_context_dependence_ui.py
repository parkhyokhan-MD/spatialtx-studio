from __future__ import annotations

import tkinter as tk
import unittest
from pathlib import Path

import pandas as pd

from spatialtx_desktop.comparative.multi_pair import MultiPairRunResult
from spatialtx_desktop.multi_pair_ui import (
    MultiPairAnalysisPanel,
    _axis_dependence_status,
    _calculation_error_detail,
    _context_dependence_for_display,
    _context_dependence_status,
    _multi_pair_completion_status,
)


def _empty_result(**overrides) -> MultiPairRunResult:
    result = MultiPairRunResult(
        run_dir=Path.cwd(),
        pair_results=pd.DataFrame([{"pair_label": "P1", "status": "PASS"}]),
        comparative_overview=pd.DataFrame(),
        comparability_qc=pd.DataFrame(),
        cohort_summary=pd.DataFrame(),
    )
    for key, value in overrides.items():
        setattr(result, key, value)
    return result


def _context_rows() -> pd.DataFrame:
    return pd.DataFrame([{
        "pair_label": "P1", "sample_role": "Pre", "sample_id": "sample_30_pre",
        "metric_i": "B", "metric_j": "H", "pearson_correlation": 0.93,
        "spearman_correlation": 0.89, "valid_spot_count": 80,
        "total_spot_count": 100, "valid_fraction": 0.8,
        "qc_status": "warning_high_dependence", "qc_reason": "possible_biological_coupling",
        "support_eligible": True, "inference_reason": "spatial_null_not_calibrated",
        "score_source_i": "legacy_signed_cs", "score_source_j": "context.H_expr",
        "score_scale_i": "signed", "score_scale_j": "log1p_program_mean",
        "source_status_i": "ok", "source_status_j": "ok",
        "source_valid_spot_count_i": 100, "source_valid_spot_count_j": 80,
        "source_valid_fraction_i": 1.0, "source_valid_fraction_j": 0.8,
    }])


class ContextDependenceDisplayTests(unittest.TestCase):
    def test_status_names_and_reasons_are_explicit(self) -> None:
        for status, label in {
            "disabled": "Disabled", "not_requested": "Not requested",
            "completed": "Completed", "completed_with_warnings": "Completed with QC warnings",
            "unavailable": "Unavailable", "calculation_error": "Calculation error",
            "export_error": "Export error",
        }.items():
            with self.subTest(status=status):
                text = _context_dependence_status({"status": status, "reason": "reason_visible"})
                self.assertIn(label, text)
                self.assertIn("reason_visible", text)
        self.assertIn("Not run", _context_dependence_status(None))

    def test_support_eligible_never_displays_inferential_significance(self) -> None:
        original = _context_rows()
        display = _context_dependence_for_display(original)
        self.assertEqual(display.loc[0, "pearson_correlation"], 0.93)
        self.assertTrue(display.loc[0, "support_eligible"])
        self.assertEqual(display.loc[0, "inferential_test"], "p/FDR: N/A — spatial_null_not_calibrated")
        self.assertNotIn("inferential_test", original.columns)

    def test_empty_context_display_keeps_schema_without_fabricated_rows(self) -> None:
        table = pd.DataFrame(columns=["sample_id", "metric_i", "metric_j"])
        display = _context_dependence_for_display(table)
        pd.testing.assert_frame_equal(display, table)

    def test_legacy_axis_status_explains_single_paired_axis(self) -> None:
        text = _axis_dependence_status(pd.DataFrame(), {"paired_pole_axes": ["FRAME2.6_CS"]})
        self.assertIn("insufficient_paired_axes", text)
        self.assertIn("Context dependence", text)
        self.assertIn("disabled or not requested", _axis_dependence_status(pd.DataFrame(), {}))

    def test_legacy_axis_error_is_not_mistaken_for_insufficient_axes(self) -> None:
        text = _axis_dependence_status(pd.DataFrame(), {"calculation_errors": ["bad input"]})
        self.assertIn("calculation errors", text)
        self.assertNotIn("insufficient_paired_axes", text)

    def test_completion_exposes_errors_even_when_all_legacy_pairs_pass(self) -> None:
        result = _empty_result(
            reliability_qc={"calculation_errors": [{"pair_label": "P1", "error": "bad scale"}]},
            context_dependence_qc={"status": "calculation_error"},
        )
        text = _multi_pair_completion_status(result)
        self.assertIn("1/1 pairs passed", text)
        self.assertIn("Reliability calculation errors (1)", text)
        self.assertIn("Context dependence calculation error", text)

    def test_completion_includes_unavailable_and_warning_reasons(self) -> None:
        for status in ("unavailable", "completed_with_warnings"):
            with self.subTest(status=status):
                result = _empty_result(context_dependence_qc={"status": status, "reason": "insufficient_support"})
                self.assertIn("insufficient_support", _multi_pair_completion_status(result))

    def test_completion_exposes_optional_export_failure(self) -> None:
        result = _empty_result(context_dependence_qc={"status": "export_error"})
        text = _multi_pair_completion_status(result)
        self.assertIn("1/1 pairs passed", text)
        self.assertIn("Context dependence export error", text)
        self.assertIn("legacy results retained", text)

    def test_error_detail_accepts_structured_and_text_errors(self) -> None:
        self.assertEqual(_calculation_error_detail("old format"), "old format")
        self.assertEqual(
            _calculation_error_detail({"pair_label": "P1", "sample_role": "Post", "reason": "unavailable"}),
            "P1 Post: unavailable",
        )


class ContextDependencePanelTests(unittest.TestCase):
    def setUp(self) -> None:
        try:
            self.window = tk.Tk()
            self.window.withdraw()
        except tk.TclError as exc:
            self.skipTest(f"Tk display unavailable: {exc}")
        self.panel = MultiPairAnalysisPanel(
            self.window, get_genes=lambda: (["C1"], ["S1"]),
            get_quantiles=lambda: (0.75, 0.75, 0.5), get_scoring_options=lambda: None,
            get_output=lambda: str(Path.cwd()),
        )

    def tearDown(self) -> None:
        if hasattr(self, "window"):
            # Remove scheduled polling before destroying this isolated Tk interpreter.
            for job in self.window.tk.call("after", "info"):
                self.window.tk.call("after", "cancel", job)
            self.window.destroy()

    def test_context_subtab_populates_with_provenance_and_qc(self) -> None:
        panel = self.panel
        tabs = [panel.reliability_notebook.tab(tab, "text") for tab in panel.reliability_notebook.tabs()]
        self.assertIn("Axis dependence", tabs)
        self.assertIn("Context dependence", tabs)
        panel._load_result(_empty_result(
            context_dependence_long=_context_rows(),
            context_dependence_qc={"status": "completed_with_warnings", "reason": "high_dependence"},
            reliability_qc={"paired_pole_axes": ["FRAME2.6_CS"]},
        ))
        tree = panel.context_dependence_tree
        self.assertEqual(len(tree.get_children()), 1)
        row = dict(zip(tree["columns"], tree.item(tree.get_children()[0], "values")))
        self.assertEqual(row["sample_id"], "sample_30_pre")
        self.assertEqual(row["qc_status"], "warning_high_dependence")
        self.assertEqual(row["score_source_j"], "context.H_expr")
        self.assertIn("spatial_null_not_calibrated", row["inferential_test"])
        self.assertIn("source_valid_fraction_i", row)
        self.assertEqual(row["source_valid_spot_count_j"], "80")
        self.assertEqual(row["total_spot_count"], "100")
        self.assertIn("high_dependence", panel.context_dependence_status_var.get())
        self.assertIn("insufficient_paired_axes", panel.axis_dependence_status_var.get())

    def test_rerun_clear_removes_prior_values_and_figure(self) -> None:
        panel = self.panel
        panel._load_result(_empty_result(context_dependence_long=_context_rows()))
        panel.figure_label_to_path = {"old heatmap": Path("old.png")}
        panel.figure_var.set("old heatmap")
        panel.figure_canvas.create_text(10, 10, text="old")
        panel._clear_result_display()
        self.assertIsNone(panel.last_result)
        self.assertEqual(len(panel.context_dependence_tree.get_children()), 0)
        self.assertEqual(panel.figure_label_to_path, {})
        self.assertEqual(panel.figure_var.get(), "")
        self.assertEqual(panel.figure_canvas.find_all(), ())
        self.assertEqual(str(panel.open_button["state"]), "disabled")
        self.assertIn("Not run", panel.context_dependence_status_var.get())

    def test_loading_disabled_result_cannot_leave_previous_rows_or_text(self) -> None:
        panel = self.panel
        panel._load_result(_empty_result(context_dependence_long=_context_rows()))
        panel.context_summary_text.configure(state="normal")
        panel.context_summary_text.insert("end", "STALE RESULTS")
        panel._load_result(_empty_result(context_dependence_qc={"status": "disabled", "reason": "reliability_disabled"}))
        self.assertEqual(len(panel.context_dependence_tree.get_children()), 0)
        self.assertNotIn("STALE RESULTS", panel.context_summary_text.get("1.0", "end"))
        self.assertIn("Disabled", panel.context_dependence_status_var.get())

    def test_loading_errors_shows_reasons_in_log_and_completion(self) -> None:
        panel = self.panel
        panel._load_result(_empty_result(
            reliability_qc={"calculation_errors": ["failed scoring"]},
            context_dependence_qc={
                "status": "calculation_error", "reason": "one slide failed",
                "calculation_errors": [{"pair_label": "P1", "sample_role": "Post", "error": "failed context"}],
            },
        ))
        log = panel.log_text.get("1.0", "end")
        self.assertIn("Reliability ERROR — failed scoring", log)
        self.assertIn("P1 Post: failed context", log)
        self.assertIn("Reliability calculation errors", panel.status_var.get())
        self.assertIn("Context dependence calculation error", panel.status_var.get())


if __name__ == "__main__":
    unittest.main()
