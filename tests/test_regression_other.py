"""
tests/test_bugfix_gamess_other.py
Regression tests on real GAMESS samples for the force viewer, the convergence
graph and the Properties panel.
"""

import csv
import os
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser

F = gui_harness.load_isolated("force_analysis")
PROPS = gui_harness.load_isolated("property_analysis")
_P = load_standalone_parser("gamess_parser_bugfix_other")
_SAMPLES = os.path.join(os.path.dirname(__file__), "sample_outputs", "basic")


def _parse(name):
    parser = _P.GAMESSParser()
    with open(os.path.join(_SAMPLES, name), encoding="utf-8", errors="replace") as fh:
        parser.load_from_memory(fh.read())
    parser.filename = None
    return parser


class _TmpCase(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = self._tmp.name
        self.addCleanup(self._tmp.cleanup)
        saved = F.__file__
        F.__file__ = os.path.join(self.tmp, "force_analysis.py")
        self.addCleanup(lambda: setattr(F, "__file__", saved))


class TestConvergenceGraphReadsGamessMetrics(_TmpCase):
    """GAMESS steps carry "Maximum Gradient" / "RMS Gradient"."""

    def setUp(self):
        super().setUp()
        self.steps = _parse("water_named_opt.out").data["scan_steps"]
        self.dlg = F.ConvergenceGraphDialog(MagicMock(), self.steps)

    def test_the_csv_holds_the_gradient_values_and_tolerances(self):
        path = os.path.join(self.tmp, "conv.csv")
        file_dialog = MagicMock()
        file_dialog.getSaveFileName.return_value = (path, "")
        with gui_harness.qt_available(QFileDialog=file_dialog):
            with patch.object(F, "QMessageBox", MagicMock()):
                self.dlg.export_csv()
        with open(path, encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        self.assertEqual(len(rows), len(self.steps))
        first = self.steps[0]["convergence"]
        self.assertAlmostEqual(
            float(rows[0]["MAX Grad Value"]),
            float(first["Maximum Gradient"]["value"]),
        )
        self.assertAlmostEqual(
            float(rows[0]["RMS Grad Value"]), float(first["RMS Gradient"]["value"])
        )
        self.assertAlmostEqual(float(rows[0]["MAX Grad Tolerance"]), 1.0e-4)
        self.assertEqual(rows[0]["MAX Grad Converged"], "NO")
        self.assertEqual(rows[-1]["MAX Grad Converged"], "YES")

    def test_the_graph_plots_the_gradients(self):
        figure = MagicMock()
        ax = MagicMock()
        ax.plot.return_value = [MagicMock()]
        ax.get_yticks.return_value = []
        figure.add_subplot.return_value = ax
        ax.twinx.return_value = ax
        self.dlg.figure = figure
        self.dlg.plot_data(self.steps, None, "MAX Grad")
        ax.text.assert_not_called()
        plotted = ax.plot.call_args_list[0].args
        self.assertEqual(plotted[0], list(range(1, len(self.steps) + 1)))
        self.assertAlmostEqual(plotted[1][0], 0.0601616)


class TestForceViewerFinalFrame(_TmpCase):
    def _final_frame(self, name):
        parser = _parse(name)
        dlg = F.ForceViewerDialog(MagicMock(), parser.data["gradients"], parser=parser)
        dlg.on_trajectory_change(len(dlg.traj_steps))
        return dlg

    def test_a_failed_optimization_ends_on_its_last_computed_point(self):
        # The parser reports the last computed point, so its gradient and its
        # unconverged criteria belong to the final frame.
        dlg = self._final_frame("water_failed_opt.out")
        self.assertEqual(dlg.force_table.item(0, 0).text(), "O1")
        self.assertAlmostEqual(float(dlg.force_table.item(0, 3).text()), -0.0181727)
        self.assertIn("NO", dlg.traj_conv.text())
        self.assertNotIn("optimized", dlg.traj_info.text())

    def test_an_unevaluated_final_geometry_gets_no_borrowed_gradient(self):
        # A final geometry that differs from every step was never evaluated;
        # the last gradient belongs to the step before it.
        parser = _parse("water_failed_opt.out")
        parser.data["coords"] = [
            [x + 0.05, y, z] for x, y, z in parser.data["coords"]
        ]
        dlg = F.ForceViewerDialog(MagicMock(), parser.data["gradients"], parser=parser)
        dlg.on_trajectory_change(len(dlg.traj_steps))
        self.assertEqual(dlg.gradients, [])
        self.assertIn("No gradient data", dlg.force_table.item(0, 0).text())
        self.assertEqual(dlg.traj_conv.text(), "")
        self.assertNotIn("optimized", dlg.traj_info.text())

    def test_a_converged_final_geometry_keeps_its_gradient(self):
        dlg = self._final_frame("water_named_opt.out")
        self.assertEqual(dlg.force_table.item(0, 0).text(), "O1")
        self.assertAlmostEqual(float(dlg.force_table.item(0, 3).text()), -1.6e-6)
        self.assertIn("optimized", dlg.traj_info.text())


class TestPropertiesRows(unittest.TestCase):
    def _rows(self, name):
        captured = {}

        def fake_table(headers, rows, weights=None):  # pylint: disable=unused-argument
            captured["rows"] = rows
            return MagicMock()

        with patch.object(PROPS, "_make_table", fake_table):
            PROPS.PropertiesDialog(None, _parse(name).data)
        return dict(captured["rows"])

    def test_the_scf_energy_of_an_mp2_job_is_not_called_the_final_energy(self):
        rows = self._rows("water_mp2.out")
        self.assertNotIn("Final Single Point Energy (Eh)", rows)
        self.assertEqual(rows["SCF Energy (Eh)"], "-76.01050500")

    def test_a_single_point_is_not_reported_as_unconverged(self):
        rows = self._rows("water_rhf_mo.out")
        self.assertNotIn("Converged", rows)
        self.assertNotIn("Optimization converged", rows)

    def test_an_optimization_reports_its_convergence(self):
        self.assertEqual(
            self._rows("water_named_opt.out")["Optimization converged"], "Yes"
        )
        self.assertEqual(
            self._rows("water_failed_opt.out")["Optimization converged"], "No"
        )


if __name__ == "__main__":
    unittest.main()
