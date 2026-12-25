"""Raman depolarization ratios of RUNTYP=RAMAN, from water_raman.out to the screen.

GAMESS prints a DEPOLARIZATION row under RAMAN ACTIVITY. Modes 1 to 6 of the water
job are translations and rotations (0.750 0.750 0.750 0.499 0.750 0.750); the three
vibrations, modes 7 to 9, read 0.530, 0.183 and 0.750.
"""

import contextlib
import csv
import importlib
import io
import json
import os
import sys
import tempfile
import types
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gui_harness

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_SAMPLES = os.path.join(_ROOT, "tests", "sample_outputs", "basic")
_PKG = "_gamess_depolarization"

F = gui_harness.load_isolated("freq_analysis")
CLI = gui_harness.load_isolated("cli")

#: (mode number, frequency, Raman activity, depolarization) as GAMESS prints them
_PRINTED = [
    (7, 1826.54, 5.724, 0.530),
    (8, 4070.48, 75.517, 0.183),
    (9, 4188.73, 39.091, 0.750),
]
_COORDS = [[0.0, 0.0, 0.0], [0.76, 0.59, 0.0], [-0.76, 0.59, 0.0]]


def _parse(name):
    """Parser data from one fixture, read without running the plugin's __init__."""
    if _PKG not in sys.modules:
        package = types.ModuleType(_PKG)
        package.__path__ = [os.path.join(_ROOT, "gamess_result_analyzer")]
        package.PLUGIN_VERSION = "test"
        sys.modules[_PKG] = package
    parser = importlib.import_module(f"{_PKG}.parser").GAMESSParser()
    path = os.path.join(_SAMPLES, name + ".out")
    with open(path, encoding="utf-8") as handle:
        parser.load_from_memory(handle.read(), path)
    return parser.data


class TestParser(unittest.TestCase):
    def test_each_vibration_has_its_printed_ratio(self):
        modes = _parse("water_raman")["frequencies"]
        self.assertEqual(
            [(m["number"], m["depolarization"]) for m in modes],
            [(n, d) for n, _f, _r, d in _PRINTED],
        )

    def test_translations_and_rotations_are_left_out(self):
        numbers = [m["number"] for m in _parse("water_raman")["frequencies"]]
        self.assertNotIn(4, numbers)  # the 0.499 of mode 4

    def test_the_activities_are_unchanged(self):
        modes = _parse("water_raman")["frequencies"]
        self.assertEqual([m["raman"] for m in modes], [r for _n, _f, r, _d in _PRINTED])

    def test_a_job_without_raman_has_no_ratio(self):
        modes = _parse("water_opt_freq")["frequencies"]
        self.assertTrue(modes)
        self.assertTrue(all("depolarization" not in m for m in modes))


class _DialogCase(unittest.TestCase):
    fixture = "water_raman"

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = self._tmp.name
        self.addCleanup(self._tmp.cleanup)
        saved = F.__file__
        F.__file__ = os.path.join(self.tmp, "freq_analysis.py")
        self.addCleanup(lambda: setattr(F, "__file__", saved))
        mw = MagicMock()
        mw.init_manager.current_file_path = os.path.join(self.tmp, "job.out")
        self.dlg = F.FrequencyDialog(
            mw, _parse(self.fixture)["frequencies"], ["O", "H", "H"], _COORDS
        )
        self.dlg.settings_file = os.path.join(self.tmp, "settings.json")

    def headers(self):
        """The mode list's column titles."""
        tree = self.dlg.tree
        return [tree.headerItem().text(i) for i in range(tree.columnCount())]

    def rows(self):
        """The mode list's rows, as their cell texts."""
        root = self.dlg.tree.invisibleRootItem()
        width = self.dlg.tree.columnCount()
        return [
            [root.child(i).text(c) for c in range(width)]
            for i in range(root.childCount())
        ]


class TestModeList(_DialogCase):
    def test_the_ratio_follows_the_raman_activity(self):
        self.assertEqual(
            self.headers(),
            [
                "Mode",
                "Freq (cm⁻¹)",
                "Unscaled (cm⁻¹)",
                "IR (km/mol)",
                "Raman (Å⁴/amu)",
                "Depol. ratio",
            ],
        )

    def test_each_row_shows_the_printed_ratio(self):
        self.assertEqual(
            [(r[0], r[4], r[5]) for r in self.rows()],
            [(str(n), f"{a:.2f}", f"{d:.3f}") for n, _f, a, d in _PRINTED],
        )

    def test_scaling_leaves_the_ratio_alone(self):
        self.dlg.spin_sf_a.setValue(0.9)
        self.dlg.update_data()
        self.assertEqual([r[5] for r in self.rows()], ["0.530", "0.183", "0.750"])
        self.assertEqual(self.rows()[0][1], f"{1826.54 * 0.9:.2f}")


class TestWithoutRaman(_DialogCase):
    fixture = "water_opt_freq"

    def test_no_column_for_what_the_job_did_not_print(self):
        self.assertNotIn("Depol. ratio", self.headers())
        self.assertEqual(len(self.headers()), 5)


class TestStickExport(_DialogCase):
    def _sticks(self, raman):
        win = F.FreqSpectrumWindow(self.dlg, self.dlg.frequencies)
        win.radio_raman.setChecked(raman)
        win.switch_spectrum_type()
        path = os.path.join(self.tmp, "sticks.csv")
        with patch.object(F.QFileDialog, "getSaveFileName", return_value=(path, "")):
            win.save_sticks()
        with open(path, encoding="utf-8", newline="") as handle:
            return list(csv.reader(handle))

    def test_raman_sticks_carry_the_ratio(self):
        rows = self._sticks(raman=True)
        self.assertEqual(
            rows[0], ["Raman Shift (cm-1)", "Activity (Å⁴/amu)", "Depol. ratio"]
        )
        self.assertEqual(
            [[float(v) for v in row] for row in rows[1:]],
            [[f, a, d] for _n, f, a, d in _PRINTED],
        )

    def test_ir_sticks_are_unchanged(self):
        rows = self._sticks(raman=False)
        self.assertEqual(rows[0], ["Frequency (cm-1)", "Intensity (km/mol)"])
        self.assertTrue(all(len(row) == 2 for row in rows))


class TestCommandLine(unittest.TestCase):
    def test_json_carries_the_ratios(self):
        out = io.StringIO()
        path = os.path.join(_SAMPLES, "water_raman.out")
        with contextlib.redirect_stdout(out):
            code = CLI.main(["parse", path, "--json", "-s", "frequencies"])
        self.assertEqual(code, 0)
        modes = json.loads(out.getvalue())["frequencies"]
        self.assertEqual(
            [m["depolarization"] for m in modes], [d for _n, _f, _r, d in _PRINTED]
        )


if __name__ == "__main__":
    unittest.main()
