import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

from spatialtx_desktop.gene_resolution import resolve_genes, canonicalize_gene
from spatialtx_desktop.reliability.audit import gene_coverage_audit
from spatialtx_desktop.workflow import (
    _gene_indices, ScoringOptions, write_parameter_log, load_scoring_parameters,
)


class GeneResolutionTests(unittest.TestCase):
    def test_legacy_order_duplicates_and_first_feature_preserved(self):
        adata = SimpleNamespace(var_names=['a', 'A', ' ENSG001.2 ', 'B'])
        self.assertEqual(_gene_indices(adata, ['A', 'B', 'A', 'ENSG001']),
                         ([0, 3, 0], ['a', 'B', 'a'], ['ENSG001']))
        self.assertEqual(resolve_genes(adata.var_names, ['a'])[0]['matching_indices'], [0, 1])

    def test_canonical_is_explicit_and_does_not_alter_legacy(self):
        self.assertEqual(canonicalize_gene(' ensg001.2 '), 'ENSG001')
        self.assertIsNone(resolve_genes(['ENSG001.2'], ['ENSG001'])[0]['selected_index'])
        self.assertEqual(resolve_genes(['ENSG001.2'], ['ENSG001'], mode='canonical_audit')[0]['selected_index'], 0)

    def test_alias_chain_kept(self):
        self.assertEqual(canonicalize_gene('a', {'A': 'B', 'B': 'C'}), 'C')

    def test_audit_exposes_canonical_only_coverage(self):
        row = gene_coverage_audit({'CS': {'C': ['ENSG001']}}, iter(['ENSG001.2'])).iloc[0]
        self.assertEqual(row['n_genes_present'], 1)
        self.assertEqual(row['scorer_n_genes_present'], 0)
        self.assertEqual(row['matching_consistency'], 'MISMATCH')

    def test_audit_identical_indices_report_match(self):
        row = gene_coverage_audit({'CS': {'C': ['abc']}}, ['ABC']).iloc[0]
        self.assertEqual(row['matching_consistency'], 'MATCH')
        self.assertEqual(json.loads(row['scorer_selected_indices']), [0])

    def test_ambiguity_is_visible(self):
        row = gene_coverage_audit({'CS': {'C': ['A']}}, ['a', 'A']).iloc[0]
        self.assertEqual(row['scorer_ambiguous_genes'], 'A')


class ParameterReplayTests(unittest.TestCase):
    def setUp(self):
        self.temp = TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.path = Path(self.temp.name) / 'parameters.json'
        write_parameter_log(self.path, input_file='example.h5ad', output_folder=self.temp.name,
                            sample_name='sample', c_genes=['C'], s_genes=['S'],
                            c_q=.8, s_q=.7, g_q=.6,
                            options=ScoringOptions(smoothing_k=9), memory_info={},
                            metrics={'expression_transform': 'existing_processed_scale'})

    def test_round_trip_and_no_automatic_paths(self):
        values = load_scoring_parameters(self.path)
        self.assertEqual(values['options'].smoothing_k, 9)
        self.assertEqual(values['c_genes'], ['C'])
        self.assertEqual(values['s_q'], .7)
        self.assertNotIn('input_file_path', values)
        self.assertNotIn('output_folder', values)

    def test_contract_logs_uncertainty(self):
        payload = json.loads(self.path.read_text())
        self.assertEqual(payload['input_contract']['declared_scale'], 'unspecified')
        self.assertIn('Heuristic', payload['input_contract']['scale_warning'])

    def test_unknown_contract_rejected(self):
        payload = json.loads(self.path.read_text())
        for key, value in [('matrix_source', 'layers.counts'), ('scale_policy', 'raw_counts'),
                           ('gene_matching', 'canonical')]:
            with self.subTest(key=key):
                modified = json.loads(json.dumps(payload))
                modified['input_contract'][key] = value
                self.path.write_text(json.dumps(modified))
                with self.assertRaises(ValueError):
                    load_scoring_parameters(self.path)

    def test_old_log_not_silently_interpreted(self):
        self.path.write_text('{}')
        with self.assertRaises(ValueError):
            load_scoring_parameters(self.path)

    def test_ui_load_applies_settings_without_running(self):
        from spatialtx_desktop.app import SpatialTXDesktop
        app = SimpleNamespace(busy=False, c_text=Mock(), s_text=Mock(),
                              cq=Mock(), sq=Mock(), gq=Mock(),
                              _invalidate_stale_qubo_candidates=Mock(), _write_log=Mock())
        for name in ('smoothing_mode', 'normalization_mode', 'smoothing_k', 'gaussian_sigma',
                     'perturbation_check', 'parameter_log_export', 'input_source', 'input_layer', 'input_scale'):
            setattr(app, name, Mock())
        with patch('spatialtx_desktop.app.filedialog.askopenfilename', return_value=str(self.path)):
            SpatialTXDesktop._load_main_parameters(app)
        app.smoothing_k.set.assert_called_once_with(9)
        app.c_text.insert.assert_called_once_with('1.0', 'C')
        app._invalidate_stale_qubo_candidates.assert_called_once()
        self.assertEqual(app.loaded_scoring_options.smoothing_k, 9)

    def test_ui_invalid_log_keeps_existing_state(self):
        from spatialtx_desktop.app import SpatialTXDesktop
        self.path.write_text('{}')
        app = SimpleNamespace(busy=False, c_text=Mock(), s_text=Mock())
        with patch('spatialtx_desktop.app.filedialog.askopenfilename', return_value=str(self.path)), \
             patch('spatialtx_desktop.app.messagebox.showwarning') as warning:
            SpatialTXDesktop._load_main_parameters(app)
        warning.assert_called_once()
        app.c_text.delete.assert_not_called()
