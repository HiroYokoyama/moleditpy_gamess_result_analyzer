"""What the plugin computes itself, against the same quantity written by GAMESS.

Electron density and electrostatic potential are compared at every one of the 1,728
points of the cube-format grids that GAMESS punched in the same job ($ELDENS and
$ELPOT). GAMESS has no spin-density grid; it is compared with twice the sum of the
alpha orbital densities, each punched by GAMESS (MORB), minus the total density.
The jobs in sample_outputs/program_grids (xz-compressed) were run with GAMESS 2024 R2.
The log prints six decimals per coefficient and the grids six significant digits,
which sets the tolerances.
"""

import lzma
import os
import sys
import unittest
from unittest.mock import MagicMock

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import gui_harness
from _parser_loader import load_standalone_parser

FOLDER = os.path.join(HERE, "sample_outputs", "program_grids")
BOHR = 0.52917724924  # the constant GAMESS converts its geometry with

#: Job: electrons
SYSTEMS = {
    "h2co": 16,
    "nh2": 9,
    "feo": 34,  # f functions on a transition metal
    "agcl": 26,  # effective core potentials on both atoms
    "oh": 9,
    "o2": 16,  # ROHF triplet
}


def _read(name):
    with lzma.open(os.path.join(FOLDER, name + ".xz"), "rt", encoding="utf-8") as fh:
        return fh.read()


def _cube(name):
    """(points in Bohr, values, volume element) of a cube file."""
    lines = _read(name + ".cube").split("\n")
    count, *origin = lines[2].split()
    axes = [line.split() for line in lines[3:6]]
    shape = [int(a[0]) for a in axes]
    steps = np.array([[float(x) for x in a[1:4]] for a in axes])
    values = np.array(" ".join(lines[6 + int(count) :]).split(), dtype=float)
    points = np.array(origin[:3], dtype=float) + (
        np.indices(shape).reshape(3, -1).T @ steps
    )
    if len(values) != len(points):
        raise AssertionError("incomplete cube file")
    return points, values, abs(np.linalg.det(steps))


class TestAgainstGamessGrids(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mo = gui_harness.load_isolated("mo_analysis")
        cls.density = gui_harness.load_isolated("density")
        cls.esp = gui_harness.load_isolated("esp")
        cls.parsers = {}
        for name in SYSTEMS:
            parser = load_standalone_parser("grids").GAMESSParser()
            parser.load_from_memory(_read(name + ".out"), name + ".out")
            cls.parsers[name] = parser

    def _orbitals(self, parser, spin=False):
        """(engine of the orbital window, coefficient matrix, weights)."""
        dialog = self.mo.MODialog.__new__(self.mo.MODialog)
        dialog.parent_dlg = MagicMock()
        dialog.parent_dlg.parser = parser
        engine = self.mo.MODialog.get_engine(dialog)
        rows, weights = self.density.occupied_orbitals(
            parser.data["mo_coeffs"], parser.data["orbital_energies"], spin
        )
        return engine, np.column_stack(rows), weights

    def test_occupied_orbitals_are_normalised(self):
        """Every shell type, contraction and position enters the overlap."""
        for name, parser in self.parsers.items():
            engine, matrix, _weights = self._orbitals(parser)
            with self.subTest(job=name):
                norms = self.density.orbital_norms(engine, matrix)
                self.assertLess(np.abs(norms - 1.0).max(), 1e-4)

    def test_electron_density_at_every_grid_point(self):
        for name, electrons in SYSTEMS.items():
            with self.subTest(job=name):
                engine, matrix, weights = self._orbitals(self.parsers[name])
                self.assertAlmostEqual(sum(weights), electrons, 6)
                points, expected, volume = _cube(name + ".density")
                self.assertEqual(len(points), 1728)
                found = self.density.DensityEngine(
                    engine, matrix, weights
                ).evaluate_mo_on_grid("", points)
                difference = np.abs(found - expected)
                large = expected > 1e-3
                self.assertLess((difference[large] / expected[large]).max(), 2e-5)
                self.assertLess(difference[~large].max(), 1e-8)
                self.assertLess(abs(found.sum() - expected.sum()) * volume, 2e-4)

    def test_spin_density_at_every_grid_point(self):
        for name in ("nh2", "oh"):
            with self.subTest(job=name):
                engine, matrix, weights = self._orbitals(self.parsers[name], True)
                self.assertAlmostEqual(sum(weights), 1, 6)
                points, total, _volume = _cube(name + ".density")
                expected = -total
                for k in range(1, 6):
                    _points, orbital, _volume = _cube(f"{name}.alpha{k}")
                    expected = expected + 2.0 * orbital
                found = self.density.DensityEngine(
                    engine, matrix, weights
                ).evaluate_mo_on_grid("", points)
                self.assertLess(np.abs(found - expected).max(), 1e-5)

    def test_electrostatic_potential_at_every_grid_point(self):
        for name in SYSTEMS:
            with self.subTest(job=name):
                parser = self.parsers[name]
                data = parser.data
                engine, matrix, weights = self._orbitals(parser)
                charges = data["nuclear_charges"]
                self.assertAlmostEqual(sum(charges) - sum(weights), data["charge"])
                points, expected, _volume = _cube(name + ".potential")
                potential = self.esp.ElectrostaticPotential(
                    engine, matrix, weights, charges, np.array(data["coords"]) / BOHR
                )
                difference = np.abs(potential.evaluate(points) - expected)
                # Close to a nucleus the six digits of its position count.
                allowed = 1e-5 + 1e-5 * np.abs(expected)
                self.assertLess((difference - allowed).max(), 0.0)

    def test_spin_density_without_a_beta_set_is_refused(self):
        """ROHF prints one set; summing it would show the electron density."""
        data = self.parsers["o2"].data
        with self.assertRaises(self.density.IncompleteOrbitalsError):
            self.density.occupied_orbitals(
                data["mo_coeffs"], data["orbital_energies"], True
            )


if __name__ == "__main__":
    unittest.main()
