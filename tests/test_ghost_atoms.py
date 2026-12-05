"""Ghost centres (nuclear charge 0, e.g. NICS points) are told apart from atoms.

Water with two charge-0 points, in the layout GAMESS prints its $DATA geometry
and GIAO shielding tensors.
"""

import contextlib
import io
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness

M = gui_harness.load_isolated("cli")


def _tensor(n, sym, iso):
    return (
        f"    {n} {sym}         X    {iso:8.4f}        0.0000        0.0000\n"
        f"                Y      0.0000    {iso:8.4f}        0.0000\n"
        f"                Z      0.0000        0.0000    {iso:8.4f}\n"
        f"                                                                 {iso:.4f}\n"
        f"     EIGENVALS:    {iso:8.4f}    {iso:8.4f}    {iso:8.4f}\n"
        f"                                                            (      0.0000 )\n\n"
    )


WATER_WITH_GHOSTS = (
    """
 ATOM      ATOMIC                      COORDINATES (BOHR)
           CHARGE         X                   Y                   Z
 O           8.0     0.0000000000        0.0000000000        0.2216640000
 H           1.0     0.0000000000        1.4309180000       -0.8866560000
 H           1.0     0.0000000000       -1.4309180000       -0.8866560000
 BQ          0.0     0.0000000000        0.0000000000        2.1113900000
 BQ          0.0     0.0000000000        0.0000000000        4.0011160000

             GIAO CHEMICAL SHIELDING TENSOR (PPM):
                                                                ISOTROPIC
                          X             Y             Z         SHIELDING
                                                            (  ANISOTROPY )

"""
    + _tensor(1, "O", 330.0)
    + _tensor(2, "H", 31.0)
    + _tensor(3, "H", 31.0)
    + _tensor(4, "BQ", 4.5)
    + _tensor(5, "BQ", -1.25)
    + " ..... DONE WITH NMR SHIELDINGS .....\n"
    + " EXECUTION OF GAMESS TERMINATED NORMALLY\n"
)


class TestGhostCentres(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory()
        cls.path = os.path.join(cls._tmp.name, "water_nics.out")
        with open(cls.path, "w", encoding="utf-8") as fh:
            fh.write(WATER_WITH_GHOSTS)
        cls.data = M.parse_file(cls.path)

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()

    def test_ghosts_are_flagged_beside_the_atom_list(self):
        self.assertEqual(self.data["atom_ghost"], [False, False, False, True, True])

    def test_each_shielding_says_whether_it_is_a_ghost(self):
        flags = [e["ghost"] for e in self.data["nmr_shielding"]]
        self.assertEqual(flags, [False, False, False, True, True])

    def test_nics_is_minus_sigma_at_the_ghost_points(self):
        nics = self.data["nics"]
        self.assertEqual([p["atom_idx"] for p in nics], [3, 4])
        self.assertEqual([p["nics"] for p in nics], [-4.5, 1.25])

    def test_summary_leaves_ghosts_out_of_the_formula(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            self.assertEqual(M.main(["parse", self.path]), 0)
        self.assertIn("Molecule:    H2O, 3 atoms (+2 ghost)", out.getvalue())
        self.assertIn("NMR:         3 shieldings, 2 NICS points", out.getvalue())


if __name__ == "__main__":
    unittest.main()
