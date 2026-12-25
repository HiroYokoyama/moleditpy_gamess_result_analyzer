"""Regressions found re-verifying the MO code against real GAMESS output."""

import os
import sys
import unittest
from unittest.mock import MagicMock

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gui_harness
from _parser_loader import load_standalone_parser

E = gui_harness.load_isolated("energy_diag")
M = gui_harness.load_isolated("mo_analysis")

_ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))


class _Point:
    def __init__(self, x, y):
        self._x, self._y = x, y

    def x(self):
        return self._x

    def y(self):
        return self._y


class _Rect:
    def __init__(self, x, y, w, h):
        self._x, self._y, self._w, self._h = x, y, w, h

    def left(self):
        return self._x

    def right(self):
        return self._x + self._w

    def center(self):
        return _Point(self._x + self._w // 2, self._y + self._h // 2)


def _gvb_orbitals():
    """(energies, occupations) of the methylene GVB sample, as the parser reads them."""
    parser = load_standalone_parser().GAMESSParser()
    path = os.path.join(_ROOT, "tests", "sample_outputs", "basic", "methylene_gvb.out")
    with open(path, encoding="utf-8") as handle:
        parser.load_from_memory(handle.read(), "methylene_gvb.out")
    mos = sorted(parser.data["mo_coeffs"].values(), key=lambda mo: mo["id"])
    return [mo["energy"] for mo in mos], [mo["occ"] for mo in mos]


class TestDiagramFrontierMatchesTheMoTable(unittest.TestCase):
    """A GVB pair's 0.06-occupied orbital is a virtual in the MO table.

    The diagram counted any occupation above zero as occupied, so it labelled
    that orbital HOMO (and drew it doubly occupied) while the MO table called
    it LUMO; clicking the diagram's HOMO generated the table's LUMO.
    """

    def setUp(self):
        saved = E.QRect
        E.QRect = _Rect
        self.addCleanup(lambda: setattr(E, "QRect", saved))

    def _dialog(self):
        energies, occs = _gvb_orbitals()
        self.assertAlmostEqual(occs[4], 0.06017, places=5)
        dlg = E.EnergyDiagramDialog(
            {"type": "RHF", "energies": energies, "occupations": occs}
        )
        dlg.width = lambda: 500
        dlg.height = lambda: 600
        dlg.unit_combo = MagicMock()
        dlg.unit_combo.currentText.return_value = "eV"
        return dlg, energies

    def test_default_view_centres_on_the_table_homo_and_lumo(self):
        dlg, energies = self._dialog()
        self.assertEqual(dlg.homo_energy, energies[3])
        self.assertEqual(dlg.lumo_energy, energies[4])

    def test_paint_labels_the_same_homo_and_lumo_as_the_table(self):
        dlg, _ = self._dialog()
        dlg.current_min, dlg.current_max = -12.0, 2.0
        dlg.paintEvent(object())
        labels = {zone[1]: zone[2] for zone in dlg.hit_zones}
        self.assertEqual(labels[3], "HOMO")
        self.assertEqual(labels[4], "LUMO")
        self.assertEqual(labels[5], "LUMO+1")

    def test_the_mo_table_agrees(self):
        energies, occs = _gvb_orbitals()
        mos = {
            f"{i}_restricted": {"id": i, "energy": e, "occ": o, "spin": "restricted"}
            for i, (e, o) in enumerate(zip(energies, occs))
        }
        dlg = M.MODialog(MagicMock(), mos)
        tree = dlg.tree
        rows = {
            tree.topLevelItem(i).text(0): tree.topLevelItem(i).text(1)
            for i in range(tree.topLevelItemCount())
        }
        self.assertEqual(rows["4"], "HOMO")
        self.assertEqual(rows["5"], "LUMO")


class TestMoTableElectronvolts(unittest.TestCase):
    """The MO table converted with 27.2114 while the diagram uses CODATA."""

    def test_core_orbital_energy_uses_the_codata_hartree(self):
        mos = {"0": {"id": 0, "energy": -100.0, "occ": 2.0, "spin": "restricted"}}
        dlg = M.MODialog(MagicMock(), mos)
        self.assertEqual(dlg.tree.topLevelItem(0).text(3), "-2721.139")
        self.assertEqual(
            f"{-100.0 * E.HARTREE_TO_EV:.3f}", dlg.tree.topLevelItem(0).text(3)
        )


if __name__ == "__main__":
    unittest.main()
