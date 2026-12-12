"""Regression tests for wrong results in the GAMESS spectra/NMR dialogs."""

import os
import sys
import unittest
from unittest.mock import MagicMock

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness

N = gui_harness.load_isolated("nmr_analysis")
NMRDialog = N.NMRDialog


def _methanol_like_dialog(merged):
    """C0 and two H atoms, shown in the H view against TMS."""
    dlg = NMRDialog.__new__(NMRDialog)
    dlg.data = [
        {"atom_idx": 0, "atom_sym": "C", "shielding": 152.05},
        {"atom_idx": 1, "atom_sym": "H", "shielding": 29.15},
        {"atom_idx": 2, "atom_sym": "H", "shielding": 29.23},
    ]
    dlg.displayed_data = [d for d in dlg.data if d["atom_sym"] == "H"]
    dlg.delta_ref = 0.0
    dlg.sigma_ref = 31.80
    dlg.merged_peaks = merged
    return dlg


class TestStaleMergeGroups(unittest.TestCase):
    """A merge file saved for an earlier molecule under the same job name
    must not average shieldings of different nuclei or count missing atoms."""

    def test_group_mixing_nuclei_is_not_averaged(self):
        dlg = _methanol_like_dialog([{"indices": [0, 1]}])
        peaks = NMRDialog._get_current_peaks(dlg)
        shifts = sorted(round(p[0], 2) for p in peaks)
        self.assertEqual(shifts, [2.57, 2.65])
        self.assertTrue(all(p[1] == 1.0 for p in peaks))

    def test_group_with_missing_atom_does_not_inflate_the_count(self):
        dlg = _methanol_like_dialog([{"indices": [2, 7]}])
        peaks = NMRDialog._get_current_peaks(dlg)
        self.assertEqual(sum(p[1] for p in peaks), 2.0)

    def test_valid_group_is_still_merged(self):
        dlg = _methanol_like_dialog([{"indices": [1, 2]}])
        peaks = NMRDialog._get_current_peaks(dlg)
        self.assertEqual(len(peaks), 1)
        self.assertAlmostEqual(peaks[0][0], 31.80 - (29.15 + 29.23) / 2)
        self.assertEqual(peaks[0][1], 2.0)

    def test_table_matches_the_plot(self):
        dlg = _methanol_like_dialog([{"indices": [0, 1]}])
        cells = {}
        dlg.table = MagicMock()
        dlg.table.setItem.side_effect = lambda r, c, item: cells.__setitem__(
            (r, c), item.text()
        )
        dlg.plot_spectrum = MagicMock()
        NMRDialog.recalc(dlg)
        shifts = sorted(v for (_, c), v in cells.items() if c == 3)
        self.assertEqual(shifts, ["2.57", "2.65"])


if __name__ == "__main__":
    unittest.main()
