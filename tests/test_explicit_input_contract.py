import unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
import anndata as ad
from scipy import sparse
from spatialtx_desktop.input_contract import resolve_input
from spatialtx_desktop.workflow import score_adata, ScoringOptions, optimize_genes, optimize_genes_multiseed
from spatialtx_desktop.comparative.models import ComparativeConfig, SampleRecord


class InputContractTests(unittest.TestCase):
    def data(self, sparse_matrix=False):
        x = np.array([[1., 2.], [3., 4.], [5., 1.]])
        a = ad.AnnData(sparse.csr_matrix(x) if sparse_matrix else x)
        a.var_names = ['C', 'S']
        a.layers['counts'] = a.X.copy()
        a.obsm['spatial'] = np.array([[0., 0.], [1., 0.], [0., 1.]])
        return a

    def test_small_raw_counts_log_even_below_20(self):
        a = self.data()
        _, fields = score_adata(a, ['C'], ['S'], options=ScoringOptions(input_scale='raw_counts'))
        np.testing.assert_allclose(fields['C_activity'], np.log1p([1., 3., 5.]))

    def test_log_values_are_not_logged_twice(self):
        a = self.data()
        a.X *= 100
        _, fields = score_adata(a, ['C'], ['S'], options=ScoringOptions(input_scale='log1p'))
        np.testing.assert_array_equal(fields['C_activity'], [100., 300., 500.])

    def test_layer_overrides_X_without_mutation(self):
        a = self.data()
        a.X *= 100
        original = a.X.copy()
        metrics, fields = score_adata(a, ['C'], ['S'], options=ScoringOptions(input_layer='counts', input_scale='raw_counts'))
        np.testing.assert_allclose(fields['S_activity'], np.log1p([2., 4., 1.]))
        np.testing.assert_array_equal(a.X, original)
        self.assertIn('counts', metrics['input_contract_json'])

    def test_sparse_and_dense_equal(self):
        for scale in ['legacy_auto', 'raw_counts', 'log1p', 'processed']:
            with self.subTest(scale=scale):
                options = ScoringOptions(input_layer='counts', input_scale=scale)
                _, a = score_adata(self.data(), ['C'], ['S'], options=options)
                _, b = score_adata(self.data(True), ['C'], ['S'], options=options)
                np.testing.assert_array_equal(a['R'], b['R'])

    def test_missing_layer_does_not_fallback(self):
        with self.assertRaisesRegex(ValueError, 'refusing fallback'):
            resolve_input(self.data(), layer='missing')

    def test_negative_counts_rejected(self):
        a = self.data()
        a.X[0, 0] = -1
        with self.assertRaises(ValueError):
            resolve_input(a, scale='raw_counts')
        self.assertFalse(resolve_input(a, scale='processed')[1])

    def test_noninteger_counts_rejected(self):
        a = self.data()
        a.X[0, 0] = .5
        with self.assertRaises(ValueError):
            resolve_input(a, scale='raw_counts')

    def test_nonfinite_explicit_rejected(self):
        a = self.data()
        a.X[0, 0] = np.nan
        for scale in ['raw_counts', 'log1p', 'processed']:
            with self.assertRaises(ValueError):
                resolve_input(a, scale=scale)

    def test_legacy_threshold_preserved(self):
        a = self.data()
        self.assertFalse(resolve_input(a)[1])
        a.X[0, 0] = 21
        self.assertTrue(resolve_input(a)[1])

    def test_unwired_comparative_contract_fails_closed(self):
        c = ComparativeConfig('pairwise', 'A', 'B', ['C'], ['S'], scoring_options={'input_scale': 'raw_counts'})
        with self.assertRaisesRegex(ValueError, 'integration is pending'):
            c.validate()

    def test_direct_comparative_api_rejects_before_cache_or_file_access(self):
        from spatialtx_desktop.comparative.metrics import analyze_sample
        c = ComparativeConfig('pairwise', 'A', 'B', ['C'], ['S'], scoring_options={'input_layer': 'counts'})
        with self.assertRaisesRegex(ValueError, 'integration is pending'):
            analyze_sample(SampleRecord('sample', Path('not_present.h5ad'), 'A'), c, Path('unused_cache'))

    def test_qubo_single_and_multiseed_layer_matches_same_matrix_in_X(self):
        counts = np.random.default_rng(42).integers(0, 10, size=(16, 4)).astype(float)
        a = ad.AnnData(np.zeros_like(counts))
        a.var_names = ['C1', 'C2', 'C3', 'S1']
        a.layers['counts'] = counts
        a.obsm['spatial'] = np.array([[x, y] for y in range(4) for x in range(4)], dtype=float)
        b = a.copy()
        b.X = counts.copy()
        kwargs = dict(k=2, pool_size=3, iterations=10, candidate_genes=['C1', 'C2', 'C3'])
        for function, extra in ((optimize_genes, {'seed': 42}),
                                (optimize_genes_multiseed, {'seeds': [42, 43]})):
            with self.subTest(function=function.__name__):
                with patch('spatialtx_desktop.workflow._read_h5ad', return_value=a):
                    layer_result = function('example.h5ad', 'C', ['C1', 'C2'], ['S1'],
                                            options=ScoringOptions(input_layer='counts', input_scale='raw_counts'), **kwargs, **extra)
                with patch('spatialtx_desktop.workflow._read_h5ad', return_value=b):
                    x_result = function('example.h5ad', 'C', ['C1', 'C2'], ['S1'],
                                        options=ScoringOptions(input_scale='raw_counts'), **kwargs, **extra)
                self.assertEqual(layer_result[0], x_result[0])
                if function is optimize_genes:
                    self.assertEqual(layer_result[-1]['qubo_energy'], x_result[-1]['qubo_energy'])
                else:
                    np.testing.assert_array_equal(layer_result[1]['qubo_energy'], x_result[1]['qubo_energy'])
