import json
from dataclasses import asdict
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import Mock

from spatialtx_desktop.app import SpatialTXDesktop
from spatialtx_desktop.workflow import ScoringOptions, write_parameter_log, load_scoring_parameters


class InputSelectorTests(unittest.TestCase):
    def test_layer_discovery_uses_intersection_without_changing_selection(self):
        import h5py
        with TemporaryDirectory() as tmp:
            paths = [Path(tmp) / f'{i}.h5ad' for i in range(2)]
            for i, path in enumerate(paths):
                with h5py.File(path, 'w') as handle:
                    layers = handle.create_group('layers')
                    layers.create_group('counts')
                    layers.create_group(f'private{i}')
            app = SimpleNamespace(busy=False, _selected=lambda: paths,
                                  input_layer_widget=Mock())
            SpatialTXDesktop._refresh_input_layers(app)
            app.input_layer_widget.configure.assert_called_once_with(values=('counts',))

    def app(self, source='X', layer='', scale='legacy_auto'):
        values = dict(input_source=source, input_layer=layer, input_scale=scale,
                      gaussian_sigma='0', smoothing_k=6, smoothing_mode='none',
                      normalization_mode='raw_mean', perturbation_check=False,
                      parameter_log_export=True)
        app = SimpleNamespace(**{k: Mock(get=Mock(return_value=v)) for k, v in values.items()})
        app.loaded_scoring_options = ScoringOptions()
        app._scoring_options = lambda: SpatialTXDesktop._scoring_options(app)
        app._selected = Mock(return_value=['sample.h5ad'])
        return app

    def test_default_and_explicit_options(self):
        self.assertEqual(self.app()._scoring_options(), ScoringOptions())
        options = self.app('layer', 'counts', 'raw_counts')._scoring_options()
        self.assertEqual(options.input_layer, 'counts')
        self.assertEqual(options.input_scale, 'raw_counts')

    def test_empty_layer_rejected_and_unused_layer_ignored(self):
        with self.assertRaises(ValueError):
            self.app('layer')._scoring_options()
        self.assertIsNone(self.app('X', 'counts')._scoring_options().input_layer)

    def test_unconnected_analysis_guard(self):
        self.assertEqual(SpatialTXDesktop._legacy_analysis_samples(self.app()), ['sample.h5ad'])
        for app in (self.app('layer', 'counts'), self.app(scale='log1p')):
            with self.assertRaises(ValueError):
                SpatialTXDesktop._legacy_analysis_samples(app)
            app._selected.assert_not_called()

    def test_explicit_log_roundtrip_and_inconsistent_log_rejected(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / 'parameters.json'
            for scale in ('legacy_auto', 'raw_counts', 'log1p', 'processed'):
                options = ScoringOptions(input_layer='counts', input_scale=scale)
                write_parameter_log(path, input_file='sample.h5ad', output_folder=tmp,
                    sample_name='sample', c_genes=['C'], s_genes=['S'],
                    c_q=.8, s_q=.8, g_q=.6, options=options, memory_info={})
                self.assertEqual(json.dumps(asdict(load_scoring_parameters(path)['options'])),
                                 json.dumps(asdict(options)))
                data = json.loads(path.read_text())
                data['input_contract']['matrix_source'] = 'AnnData.X'
                path.write_text(json.dumps(data))
                with self.assertRaises(ValueError):
                    load_scoring_parameters(path)
