import tkinter as tk
import unittest
from spatialtx_desktop.multi_pair_ui import MultiPairAnalysisPanel
from spatialtx_desktop.version import __version__


class QCHelpTests(unittest.TestCase):
    def test_rules_widget_contains_cautions_and_remains_read_only(self):
        root = tk.Tk()
        root.withdraw()
        try:
            panel = MultiPairAnalysisPanel(root, get_genes=lambda: (['CD8A'], ['COL1A1']),
                get_quantiles=lambda: (.75,.75,.5), get_scoring_options=lambda: None,
                get_output=lambda: '.')
            panel.pack(fill='both', expand=True)
            root.update_idletasks()
            content = panel.rules_text.get('1.0','end')
            for phrase in ['Metric-level PASS describes usable inputs',
                           'Negative Direction is not evidence of immune absence',
                           'A positive difference can be extremely close to zero',
                           'Balance depends on the analyzed spot population']:
                self.assertIn(phrase, content)
            self.assertEqual(str(panel.rules_text.cget('state')), 'disabled')
            self.assertFalse(panel.reliability_layer_var.get())
            self.assertEqual(__version__, '0.7.2-preview')
        finally:
            root.destroy()
