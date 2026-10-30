import queue
import unittest
from types import SimpleNamespace
from unittest.mock import Mock, patch

from spatialtx_desktop.app import SpatialTXDesktop, DEFAULT_C_GENES


class Widget:
    def __init__(self, value=''):
        self.value = value
        self.options = {}

    def get(self, *args):
        return self.value

    def delete(self, *args):
        self.value = ''

    def insert(self, index, value):
        self.value += value

    def configure(self, **kwargs):
        self.options.update(kwargs)


class CandidateStateTests(unittest.TestCase):
    def setUp(self):
        self.app = SimpleNamespace(
            c_text=Widget('C0'), s_text=Widget('S0'),
            pending_genes={'C': ['NEWC'], 'S': ['NEWS']},
            pending_opposite={'C': frozenset(['S0']), 'S': frozenset(['C0'])},
            apply_c_button=Widget(), apply_s_button=Widget(),
            qubo_c_status=Widget(), qubo_s_status=Widget(),
            qubo_c_text=Widget(), qubo_s_text=Widget(),
            _write_log=Mock(), messages=queue.Queue(), progress=Mock(),
            _set_controls=Mock(), after=Mock(), _poll_messages=Mock(), busy=False,
        )
        self.app._invalidate_stale_qubo_candidates = lambda: SpatialTXDesktop._invalidate_stale_qubo_candidates(self.app)

    def test_single_side_works_and_invalidates_other_candidate(self):
        SpatialTXDesktop._apply_optimized_side(self.app, 'C')
        self.assertEqual(self.app.c_text.value, 'NEWC')
        self.assertEqual(self.app.s_text.value, 'S0')
        self.assertIsNone(self.app.pending_genes['S'])
        self.assertEqual(self.app.apply_s_button.options['state'], 'disabled')

    def test_reverse_order_supported(self):
        SpatialTXDesktop._apply_optimized_side(self.app, 'S')
        self.assertEqual(self.app.s_text.value, 'NEWS')
        self.assertIsNone(self.app.pending_genes['C'])

    def test_manual_edit_blocks_even_nonoverlapping_stale_result(self):
        self.app.s_text.value = 'OTHER'
        with patch('spatialtx_desktop.app.messagebox.showwarning') as warning:
            SpatialTXDesktop._apply_optimized_side(self.app, 'C')
        self.assertEqual(self.app.c_text.value, 'C0')
        self.assertIn('Rerun', warning.call_args.args[1])

    def test_case_whitespace_order_are_not_changes(self):
        self.app.pending_opposite['C'] = frozenset(['S0', 'S1'])
        self.app.s_text.value = ' s1, s0 '
        self.assertNotIn('C', self.app._invalidate_stale_qubo_candidates())

    def test_missing_provenance_fails_closed(self):
        self.app.pending_opposite['C'] = None
        self.assertIn('C', self.app._invalidate_stale_qubo_candidates())

    def test_rerun_after_first_apply_accepts_new_snapshot(self):
        SpatialTXDesktop._apply_optimized_side(self.app, 'C')
        self.app.pending_genes['S'] = ['NEWS']
        self.app.pending_opposite['S'] = frozenset(['NEWC'])
        SpatialTXDesktop._apply_optimized_side(self.app, 'S')
        self.assertEqual(self.app.s_text.value, 'NEWS')

    def test_fixed_restore_invalidates_opposite(self):
        SpatialTXDesktop._restore_fixed_side(self.app, 'C')
        self.assertEqual(self.app.c_text.value, ', '.join(DEFAULT_C_GENES))
        self.assertIsNone(self.app.pending_genes['S'])
        self.assertIsNone(self.app.pending_opposite['C'])

    def test_overlap_guard_still_blocks_fresh_but_invalid_candidate(self):
        self.app.pending_genes['C'] = ['S0']
        with patch('spatialtx_desktop.app.messagebox.showwarning') as warning:
            SpatialTXDesktop._apply_optimized_side(self.app, 'C')
        self.assertEqual(self.app.c_text.value, 'C0')
        self.assertIn('overlap', warning.call_args.args[1])

    def test_delayed_completion_uses_original_snapshot_both_modes(self):
        for kind in ('optimizer_done', 'optimizer_multiseed_done'):
            with self.subTest(kind=kind):
                self.app.s_text.value = 'EDITED_WHILE_RUNNING'
                self.app.messages.put((kind, ('C', ['NEWC'], {}, [], frozenset(['S0']))))
                SpatialTXDesktop._poll_messages(self.app)
                self.assertIsNone(self.app.pending_genes['C'])
                self.assertEqual(self.app.apply_c_button.options['state'], 'disabled')

    def test_poll_invalidates_manual_edit(self):
        self.app.c_text.value = 'EDITED'
        SpatialTXDesktop._poll_messages(self.app)
        self.assertIsNone(self.app.pending_genes['S'])


if __name__ == '__main__':
    unittest.main()
