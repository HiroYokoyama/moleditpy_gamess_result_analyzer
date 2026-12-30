"""Fixes that only real Qt shows, each checked in a child process.

Skipped without PySide6 and the scientific packages, unless REQUIRE_REAL_QT=1,
which the Real Qt workflow sets.
"""

import os
import subprocess
import sys
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PREFIX = """
import sys
from unittest.mock import MagicMock
try:
    import matplotlib, numpy, pyvista, rdkit
    from PySide6.QtWidgets import QApplication, QWidget
except ImportError as error:
    print(error, file=sys.stderr)
    sys.exit(77)
app = QApplication([])
"""


class TestRealQt(unittest.TestCase):
    def _run(self, body):
        env = dict(os.environ, QT_QPA_PLATFORM="offscreen", PYVISTA_OFF_SCREEN="true")
        env.update(PYTHONPATH=ROOT, PYTHONUTF8="1")
        result = subprocess.run(
            [sys.executable, "-X", "faulthandler", "-c", PREFIX + body],
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            cwd=ROOT,
            env=env,
            timeout=120,
            check=False,
        )
        if result.returncode == 77 and os.environ.get("REQUIRE_REAL_QT") != "1":
            self.skipTest("real Qt and the scientific packages are not installed")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    TDDFT = """
from gamess_result_analyzer import tddft_analysis as T
T.load_section = lambda *a: {}
T.save_section = lambda *a: None
parent = QWidget()
parent.mw, parent.context, parent.file_path = MagicMock(), MagicMock(), "job.out"
parent.parser = MagicMock()
states = [{"state": 1, "energy_ev": 4.0, "energy_nm": 309.96, "energy_cm": 32262.0,
           "osc": 0.1, "mult": 1, "transitions": []}]
"""

    def test_reset_defaults_draws_the_sticks_again(self):
        self._run(
            self.TDDFT
            + """
d = T.TDDFTDialog(parent, states)
d.chk_sticks.setChecked(True)
d.chk_sticks.setChecked(False)
assert d.spectrum.show_sticks is False
d.reset_defaults()
assert d.chk_sticks.isChecked() and d.spectrum.show_sticks is True
"""
        )

    def test_a_narrow_band_keeps_its_width_in_ev(self):
        self._run(
            self.TDDFT
            + """
d = T.TDDFTDialog(parent, states)
d.combo_sigma_unit.setCurrentIndex(0)
d.spin_sigma.setValue(500.0)
d.combo_sigma_unit.setCurrentIndex(1)
assert abs(d.spin_sigma.value() - 0.062) < 1e-4, d.spin_sigma.value()
assert abs(d.spectrum.sigma * T.FWHM_TO_SIGMA - 500.0) < 1.0
d.combo_sigma_unit.setCurrentIndex(0)
assert abs(d.spin_sigma.value() - 500.0) < 1.0

T.load_section = lambda *a: {"sigma": 0.05, "sigma_unit_idx": 1}
d = T.TDDFTDialog(parent, states)
d.settings_file = sys.executable  # any file that exists
d.load_settings()
assert abs(d.spin_sigma.value() - 0.05) < 1e-9, d.spin_sigma.value()
"""
        )

    POTENTIAL = """
import os, tempfile
import numpy as np
from gamess_result_analyzer import density as D, esp_view as V, mo_engine

def shell(exps, coeffs):
    return {"type": 0, "center": np.zeros(3), "exps": np.array(exps),
            "coeffs": np.array(coeffs), "cartesian": False}

def run(shells, charge, symbol, margin, isovalue, n=25):
    \"\"\"The isosurface of two electrons in one orbital, on a grid of n^3 points.\"\"\"
    engine = mo_engine.BasisSetEngine(shells)
    matrix = np.ones((engine.n_basis, 1))
    matrix = matrix / np.sqrt(D.orbital_norms(engine, matrix))
    source = (engine, matrix, [2.0])
    half = margin / V.BOHR_TO_ANG
    axis = np.linspace(-half, half, n)
    points = np.stack(np.meshgrid(axis, axis, axis, indexing="ij"), axis=-1)
    rho = D.DensityEngine(*source).evaluate_mo_on_grid(None, points.reshape(-1, 3))
    step = axis[1] - axis[0]
    head = ["title", "title", f"1 {-half} {-half} {-half}", f"{n} {step} 0 0",
            f"{n} 0 {step} 0", f"{n} 0 0 {step}", "1 0 0 0 0"]
    path = os.path.join(tempfile.mkdtemp(), "density.cube")
    with open(path, "w") as handle:
        handle.write("\\n".join(head + [f"{value:.8e}" for value in rho]))
    surface = V.density_surface(
        MagicMock(), path, isovalue, source, [symbol], [charge], np.zeros((1, 3)))
    return source, surface
"""

    def test_the_potential_belongs_to_the_isosurface(self):
        self._run(
            self.POTENTIAL
            + """
source, surface = run([shell([0.8], [1.0])], 2.0, "He", 3.0, 0.002)
contour = np.array(surface.points)
worker = V.PotentialWorker(source, [2.0], np.zeros((1, 3)), contour, 0.002,
                           float(surface.field_data["spacing"][0]))
worker.run()
assert worker.values is not None
density = D.DensityEngine(*source)
def off(points):
    rho = density.evaluate_mo_on_grid(None, np.array(points, float) / V.BOHR_TO_ANG)
    return np.abs(rho / 0.002 - 1.0).max()
assert off(contour) > 0.05, off(contour)
assert off(worker.points) < 1e-3, off(worker.points)
surface.points = worker.points
plotter = pyvista.Plotter(off_screen=True)
V.draw_potential(plotter, surface, worker.values, (-1.0, 1.0), "jet_r")
assert V.ACTOR in plotter.actors
plotter.close()
"""
        )

    def test_a_surface_that_does_not_fit_is_refused(self):
        self._run(
            self.POTENTIAL
            + """
try:
    run([shell([0.8], [1.0])], 2.0, "He", 1.0, 0.002)
except D.ClippedSurfaceError as error:
    assert "Increase the margin" in str(error)
else:
    raise AssertionError("a cut-off surface was drawn")
"""
        )

    def test_no_shell_is_left_around_the_core_that_an_ecp_replaces(self):
        self._run(
            self.POTENTIAL
            + """
hollow = [shell([0.25, 0.45], [1.0, -0.64])]
_source, surface = run(hollow, 5.0, "Bi", 5.0, 0.02, n=61)
radius = np.linalg.norm(surface.points, axis=1)
assert surface.n_points and radius.min() > 0.95 * radius.max(), (radius.min(), radius.max())
"""
        )


if __name__ == "__main__":
    unittest.main()
